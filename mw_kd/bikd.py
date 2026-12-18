from collections import namedtuple
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import multiprocessing
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

from astropy.io import fits
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

from .co_fits import axis_scale, linear_axis, validate_co_header
from .inputs import ensemble_snapshots, read_snapshot

Sightline = namedtuple("Sightline", ["velocity", "emission"])
Observation = namedtuple(
    "Observation", ["longitude", "longitude_step", "distance", "slab_index", "sightlines", "observed"],
    defaults=[None],
)
PreparedModel = namedtuple(
    "PreparedModel", ["position", "direction", "fallback_velocity", "projection", "area", "mass_factor"]
)
Footprints = namedtuple("Footprints", ["pixel", "bin", "fraction", "group", "group_count", "pixel_count"])


def prepare_observation(path, config):
    """Build the velocity-channel weights for each distinct latitude cut."""
    empty_pixels = config.get("empty_observed_pixels", "nan")
    if empty_pixels not in ("nan", "zero"):
        raise ValueError('empty_observed_pixels must be "nan" or "zero"')
    step = config["distance_step_kpc"]
    distance = np.arange(config["distance_min_kpc"], config["distance_max_kpc"] + 1e-12, step)
    if len(distance) < 2:
        raise ValueError("BIKD requires at least two distance bins")

    with fits.open(path, memmap=False) as hdus:
        image = hdus[0]
        header = image.header
        _, (dv_native, dl_native, db_native) = validate_co_header(image)
        velocity_scale = axis_scale(header, 1, "km/s")
        longitude_scale = axis_scale(header, 2, "deg")
        latitude_scale = axis_scale(header, 3, "deg")
        velocity = linear_axis(header, 1, dv_native) * velocity_scale
        longitude = np.deg2rad(linear_axis(header, 2, dl_native) * longitude_scale)
        latitude = np.deg2rad(linear_axis(header, 3, db_native) * latitude_scale)
        dl = abs(np.deg2rad(dl_native * longitude_scale))
        db = abs(np.deg2rad(db_native * latitude_scale))
        dv = abs(dv_native * velocity_scale)
        tracer_hi = config.get("tracer") == "hi"
        channels = slice(None)
        threshold = 0.0
        if tracer_hi:
            # The all-sky LAB grid repeats the longitude at the seam.
            if np.isclose(abs(longitude[-1] - longitude[0]), 2 * np.pi, rtol=0, atol=1e-8):
                longitude = longitude[:-1]
            channels = (velocity >= config["hi_velocity_min_kms"]) & (velocity <= config["hi_velocity_max_kms"])
            velocity = velocity[channels]
            if not len(velocity):
                raise ValueError("The H I cube has no channels inside the configured velocity interval")
            threshold = config["hi_min_brightness_k"]
        height = config["hi_height_max_kpc"] if tracer_hi else config["co_height_max_kpc"]
        limit = np.arcsin(np.minimum(1.0, height / distance))
        order = np.argsort(latitude)
        if tracer_hi:
            order = order[np.abs(latitude[order]) <= np.deg2rad(config["hi_latitude_max_deg"])]
            if not len(order):
                raise ValueError("The H I cube has no latitude pixels inside the configured limit")
        bottom = np.searchsorted(latitude[order], -limit)
        top = np.searchsorted(latitude[order], limit, side="right")
        if empty_pixels == "nan":
            # Match the archived latitude clipping. In coverage mode an empty
            # intersection with the slab must stay empty instead.
            bottom = bottom.clip(0, len(order) - 1)
            top = top.clip(1, len(order))
        slabs, slab_index = np.unique(np.column_stack((bottom, top)), axis=0, return_inverse=True)
        cos_latitude = np.cos(latitude[order])

        observed = np.zeros((len(longitude), len(distance)), dtype=bool) if empty_pixels == "zero" else None
        sightlines = []
        # Astropy sections reproduce the float32 FITS scaling in the notebook
        # without keeping all longitudes of the scaled cube in memory.
        for start in range(0, len(longitude), 24):
            stop = min(start + 24, len(longitude))
            block = image.section[:, start:stop, :]
            for index in range(stop - start):
                temperature = block[order, index, :][:, channels].astype(float)
                finite = np.isfinite(temperature)
                if observed is not None:
                    latitude_count = np.r_[0, np.cumsum(finite.any(axis=1))]
                    in_slab = latitude_count[slabs[:, 1]] > latitude_count[slabs[:, 0]]
                    observed[start + index] = in_slab[slab_index]
                usable = finite & (temperature > threshold)
                active = usable.any(axis=0)
                weighted = np.where(usable[:, active], temperature[:, active], 0.0)
                weighted = ((weighted * dv) * cos_latitude[:, None]) * db
                cumulated = np.vstack((np.zeros((1, weighted.shape[1])), np.cumsum(weighted, axis=0)))
                emission = cumulated[slabs[:, 1]] - cumulated[slabs[:, 0]]
                emission[slabs[:, 0] >= slabs[:, 1]] = 0.0
                sightlines.append(Sightline(velocity[active], np.ascontiguousarray(emission.T)))
    return Observation(longitude, dl, distance, slab_index, sightlines, observed)


def grid_velocity(snapshot, tree, theta, xy, config):
    """Evaluate the notebook's mass-weighted planar SPH kernel in bounded batches."""
    c, s = np.cos(theta), np.sin(theta)
    rotation = np.array([[c, -s], [s, c]])
    x, y = np.meshgrid(xy, xy)
    points = np.column_stack((x.ravel(), y.ravel())) @ rotation
    field = np.full((len(points), 4), np.nan)
    neighbors = min(config["velocity_neighbors"], len(snapshot.mass))
    h = config["velocity_smoothing_kpc"]
    for start in range(0, len(points), 8192):
        selection = slice(start, start + 8192)
        d, index = tree.query(
            points[selection], k=np.arange(1, neighbors + 1), distance_upper_bound=2 * h
        )
        q = np.minimum(d / h, 2.0)
        index = np.minimum(index, len(snapshot.mass) - 1)
        kernel = np.where(q < 1, 1 - 1.5 * q**2 + 0.75 * q**3, 0.25 * (2 - q)**3)
        weights = snapshot.mass[index] * kernel
        total = weights.sum(axis=1)
        enough = total > 0
        weights = weights[enough] / total[enough, None]
        velocity = snapshot.velocity[index[enough]]
        mean = np.einsum("ij,ijk->ik", weights, velocity)
        variance = np.einsum("ij,ijk->i", weights, (velocity - mean[:, None, :]) ** 2)
        values = field[selection]
        values[enough, :2] = mean[:, :2] @ rotation.T
        values[enough, 2] = mean[:, 2]
        values[enough, 3] = np.sqrt(variance)
    return field.reshape(len(xy), len(xy), 4)


def prepare_model(observation, xy, config):
    """Precompute sightline geometry and the longitude-bin footprints."""
    lon, dl, distance = observation.longitude, observation.longitude_step, observation.distance
    r0, v0 = config["r0_kpc"], config["v0_kms"]
    direction = np.column_stack((-np.sin(lon), np.cos(lon)))
    position = direction[:, None, :] * distance[None, :, None]
    position[:, :, 1] -= r0
    inner_upper = xy[-1] - 1e-10 * (xy[-1] - xy[0])
    x, y = np.clip(position, xy[0], inner_upper).transpose(2, 0, 1)
    radius = np.maximum(np.sqrt(x*x + y*y), 1e-6)
    fallback_vx, fallback_vy = v0 * (y / radius), -v0 * (x / radius)
    fallback_velocity = (fallback_vx + v0) * direction[:, :1] + fallback_vy * direction[:, 1:]

    cell = xy[1] - xy[0]
    edges = np.r_[xy - cell / 2, xy[-1] + cell / 2]
    counts = np.ceil(distance * dl / cell).astype(int).clip(1, config["footprint_max_subsamples"])
    s_edges = np.r_[distance[0] - (distance[1] - distance[0]) / 2,
                    (distance[:-1] + distance[1:]) / 2,
                    distance[-1] + (distance[-1] - distance[-2]) / 2]
    widths = np.diff(s_edges)
    radial_count = config.get("footprint_radial_subsamples", 1)
    radial_offsets = (np.arange(radial_count) + 0.5) / radial_count - 0.5
    rows, columns, fractions, groups = [], [], [], []
    pixel_count = len(xy)**2
    for count in np.unique(counts):
        chosen = np.flatnonzero(counts == count)
        index = np.arange(len(lon))[:, None] * len(distance) + chosen
        angular_offsets = (np.arange(count) + 0.5) / count - 0.5
        for angular_offset, radial_offset in product(angular_offsets, radial_offsets):
            angle = lon[:, None] + angular_offset * dl
            sample_distance = distance[chosen] + radial_offset * widths[chosen]
            x = -np.sin(angle) * sample_distance
            y = -r0 + np.cos(angle) * sample_distance
            ix = np.searchsorted(edges, x) - 1
            iy = np.searchsorted(edges, y) - 1
            inside = (ix >= 0) & (ix < len(xy)) & (iy >= 0) & (iy < len(xy))
            pixel = (iy * len(xy) + ix)[inside]
            rows.append(pixel)
            columns.append(index[inside])
            fractions.append(np.full(np.count_nonzero(inside), 1.0 / (count * radial_count)))
            # In the notebook each longitude, footprint size and angular
            # subsample is a separate indexed += operation.
            call = (len(rows) - 1) * len(lon) + np.nonzero(inside)[0]
            groups.append(call * pixel_count + pixel)
    unique, group = np.unique(np.concatenate(groups), return_inverse=True)
    projection = Footprints(np.concatenate(rows), np.concatenate(columns), np.concatenate(fractions),
                            group, len(unique), pixel_count)
    area = distance * dl * widths
    tracer_hi = config.get("tracer") == "hi"
    column_conversion = config["x_hi_cm2_k_kms"] if tracer_hi else config["x_co_cm2_k_kms"]
    particle_mass_g = 1.6735575e-24 if tracer_hi else 2 * 1.6735575e-24
    mass_factor = (
        column_conversion * config["helium_factor"] * particle_mass_g
        / 1.98847e33 * (distance * 3.085677581e21)**2 * dl
    )
    return PreparedModel(position, direction, fallback_velocity, projection, area, mass_factor)


def posterior(velocity, model_velocity, variance, log_weight, jacobian=None, step=1.0):
    """Normalize the distance-bin probability after Jacobian reweighting."""
    probability = velocity[:, None] - model_velocity
    np.square(probability, out=probability)
    probability *= -0.5 / variance
    probability += log_weight - 0.5 * np.log(variance)
    probability -= probability.max(axis=1, keepdims=True)
    np.exp(probability, out=probability)
    probability *= step
    probability /= probability.sum(axis=1, keepdims=True)
    if jacobian is not None:
        probability *= jacobian
        probability /= probability.sum(axis=1, keepdims=True)
    return probability


def deposit_footprints(intensity, model, update="archived", observed=None):
    """Deposit mass and its matching area, optionally counting empty coverage."""
    projection = model.projection
    brightness = intensity.ravel()
    positive = brightness[projection.bin] > 0
    covered = observed.ravel()[projection.bin] if observed is not None else None
    if update == "archived":
        active = np.flatnonzero(positive)
        last = np.full(projection.group_count, -1)
        np.maximum.at(last, projection.group[active], active)
        if covered is not None:
            # Empty bins add coverage without replacing a positive contribution
            # to the same pixel in the same archived indexed update.
            otherwise_empty = np.flatnonzero(covered & (last[projection.group] < 0))
            np.maximum.at(last, projection.group[otherwise_empty], otherwise_empty)
        kept = last[last >= 0]
    elif update == "accumulate":
        kept = np.flatnonzero(positive if covered is None else positive | covered)
    else:
        raise ValueError('footprint_update must be "archived" or "accumulate"')
    pixel = projection.pixel[kept]
    fraction = projection.fraction[kept]
    bin_number = projection.bin[kept]
    distance_index = bin_number % intensity.shape[1]
    mass = brightness[bin_number] * model.mass_factor[distance_index] * fraction
    area = model.area[distance_index] * fraction
    return (np.bincount(pixel, weights=mass, minlength=projection.pixel_count),
            np.bincount(pixel, weights=area, minlength=projection.pixel_count))


def reconstruct(field, xy, observation, model, config):
    interpolation = RegularGridInterpolator((xy, xy), field, bounds_error=False, fill_value=np.nan)
    pos = model.position
    values = interpolation(pos[..., ::-1])
    inside = (pos >= xy[0]) & (pos < xy[-1] - 1e-10 * (xy[-1] - xy[0]))
    usable = inside.all(axis=-1) & np.isfinite(values).all(axis=-1)
    velocity = np.einsum("ijk,ik->ij", values[..., :2], model.direction)
    velocity += config["v0_kms"] * model.direction[:, :1]
    sigma2 = config["sigma_inst_kms"]**2 + config["sigma_th_kms"]**2
    fallback_variance = config["fallback_sigma_kms"]**2 + sigma2
    variance = np.where(
        usable, values[..., 3]**2 / config["dispersion_variance_divisor"] + sigma2, fallback_variance
    )
    main_velocity = np.where(usable, velocity, model.fallback_velocity)
    base = config["prior_power"] * np.log(observation.distance)
    jac_floor = config["jacobian_floor_kms_kpc"]
    jac_power = config["jacobian_power"]
    step = config["distance_step_kpc"]
    distance = observation.distance
    main_jacobian = np.maximum(np.abs(np.gradient(main_velocity, distance, axis=1)), jac_floor)**jac_power
    fallback_jacobian = np.maximum(
        np.abs(np.gradient(model.fallback_velocity, distance, axis=1)), jac_floor
    )**jac_power

    intensity = np.zeros_like(main_velocity)
    for index, (channel, emission) in enumerate(observation.sightlines):
        if not len(channel):
            continue
        available = velocity[index, usable[index]]
        in_range = np.zeros(len(channel), dtype=bool)
        if len(available):
            pad = config["reachability_pad_kms"]
            in_range = (channel >= available.min() - pad) & (channel <= available.max() + pad)
        for choice, v_model, var, jacobian in (
            (in_range, main_velocity[index], variance[index], main_jacobian[index]),
            (~in_range, model.fallback_velocity[index], fallback_variance, fallback_jacobian[index]),
        ):
            if not choice.any():
                continue
            probability = posterior(channel[choice], v_model, var, base, jacobian, step)
            intensity[index] += np.einsum("vs,vs->s", probability, emission[choice][:, observation.slab_index])

    mass, area = deposit_footprints(intensity, model, config.get("footprint_update", "archived"),
                                    observation.observed)
    density = np.divide(mass, area * 1e6, out=np.full(mass.shape, np.nan), where=area > 0)
    return density.reshape(len(xy), len(xy))


def save_array(path, data):
    with NamedTemporaryFile(dir=path.parent, suffix=".npy", delete=False) as stream:
        temporary = Path(stream.name)
        try:
            np.save(stream, data, allow_pickle=False)
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


# Workers share the prepared observation and projection on Linux (read-only).
def init_worker(observation, xy, prepared, config, cache):
    global _worker_inputs
    _worker_inputs = observation, xy, prepared, config, cache


def solve_snapshot(task):
    omega, time, snapshot_path = task
    observation, xy, prepared, config, cache = _worker_inputs
    label = "H I BIKD" if config.get("tracer") == "hi" else "Fig. 8(c)"
    path = cache / f"omega-{omega:g}_time-{time:g}.npy"
    if path.is_file():
        print(f"{label}: Omega={omega:g}, t={time:g} (cached)", flush=True)
        return path
    snapshot = read_snapshot(snapshot_path, config)
    tree = cKDTree(snapshot.position[:, :2])
    maps = []
    for phi in config["bar_angles_deg"]:
        theta = np.deg2rad(phi - config["reference_bar_angle_deg"])
        field = grid_velocity(snapshot, tree, theta, xy, config)
        maps.append(reconstruct(field, xy, observation, prepared, config))
        print(f"{label}: Omega={omega:g}, t={time:g}, phi={phi:g}", flush=True)
    save_array(path, np.stack(maps))
    return path


def radial_profile(density, ring, bins):
    finite = np.isfinite(density) & (ring < bins)
    indices = ring[finite]
    counts = np.bincount(indices, minlength=bins)
    sums = np.bincount(indices, weights=density[finite], minlength=bins)
    return np.divide(sums, counts, out=np.full(bins, np.nan), where=counts > 0)


def pixel_percentiles(stack, counts):
    """Linear 16th/84th percentiles across the finite models at each cell."""
    ordered = np.sort(stack, axis=0)
    result = []
    for q in (0.16, 0.84):
        rank = np.maximum(counts - 1, 0) * q
        lower = np.floor(rank).astype(int)
        upper = np.ceil(rank).astype(int)
        low = np.take_along_axis(ordered, lower[None], axis=0)[0]
        high = np.take_along_axis(ordered, upper[None], axis=0)[0]
        result.append(low + (high - low) * (rank - lower))
    return result


def summarize(stack, xy, config):
    valid_count = np.isfinite(stack).sum(axis=0)
    # The archived weighted sum has a finite mean only with full coverage.
    mean = np.divide(
        np.nansum(stack, axis=0), valid_count, out=np.full(stack.shape[1:], np.nan),
        where=valid_count == len(stack),
    )
    p16, p84 = pixel_percentiles(stack, valid_count)
    bins = config["profile_bins"]
    edges = np.linspace(0, config["map_max_kpc"], bins + 1)
    radii = np.sqrt(xy[:, None]**2 + xy**2)
    ring = np.searchsorted(edges, radii, side="right") - 1
    profiles = np.stack([radial_profile(density, ring, bins) for density in stack])
    covered = np.isfinite(profiles).any(axis=0)
    profile_percentiles = np.full((2, bins), np.nan)
    profile_percentiles[:, covered] = np.nanpercentile(profiles[:, covered], (16, 84), axis=0)

    # Fig. 8 uses azimuthal averages of the ensemble mean and the pixelwise
    # percentile maps. Percentiles of the model profiles are also exported.
    return {
        "xy_kpc": xy,
        "mean_density_msun_pc2": mean,
        "density_p16_msun_pc2": p16,
        "density_p84_msun_pc2": p84,
        "models_per_pixel": valid_count,
        "radius_kpc": (edges[1:] + edges[:-1]) / 2,
        "radial_mean_msun_pc2": radial_profile(mean, ring, bins),
        "radial_p16_msun_pc2": radial_profile(p16, ring, bins),
        "radial_p84_msun_pc2": radial_profile(p84, ring, bins),
        "radial_profiles_msun_pc2": profiles,
        "model_profile_p16_msun_pc2": profile_percentiles[0],
        "model_profile_p84_msun_pc2": profile_percentiles[1],
        "model_count": len(stack),
    }


def compute(snapshot_root, cube, config, workers, cache):
    tasks = [(omega, time, snapshot_root / path) for omega, time, path in ensemble_snapshots(config)]
    limit = config["map_max_kpc"]
    xy = np.linspace(-limit, limit, config["map_points"])
    cache.mkdir(parents=True, exist_ok=True)
    observation = prepare_observation(cube, config)
    prepared = prepare_model(observation, xy, config)
    inputs = observation, xy, prepared, config, cache
    if workers == 1:
        init_worker(*inputs)
        paths = list(map(solve_snapshot, tasks))
    else:
        context = multiprocessing.get_context("fork" if sys.platform.startswith("linux") else "spawn")
        with ProcessPoolExecutor(
            max_workers=workers, mp_context=context, initializer=init_worker, initargs=inputs
        ) as pool:
            paths = list(pool.map(solve_snapshot, tasks))
    stack = np.concatenate([np.load(path, allow_pickle=False) for path in paths])
    if not np.isfinite(stack).any():
        raise ValueError("The BIKD ensemble has no finite surface-density pixels")
    result = summarize(stack, xy, config)
    if observation.observed is not None:
        projection = prepared.projection
        observed_bins = observation.observed.ravel()[projection.bin]
        observed_pixels = np.zeros(projection.pixel_count, dtype=bool)
        observed_pixels[projection.pixel[observed_bins]] = True
        result["observed_mask"] = observed_pixels.reshape(len(xy), len(xy))
    result["model_parameters"] = np.array(
        [(omega, phi, time) for omega, time, _ in tasks for phi in config["bar_angles_deg"]]
    )
    return result
