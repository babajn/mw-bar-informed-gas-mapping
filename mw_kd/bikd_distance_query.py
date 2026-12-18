"""Point and catalogue distance posteriors from the Fig. 8(c) BIKD ensemble."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
import multiprocessing
from pathlib import Path
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import cKDTree

from .bikd import posterior
from .inputs import ensemble_snapshots, read_snapshot


@dataclass(frozen=True)
class Sightlines:
    distance: np.ndarray
    xy: np.ndarray
    position: np.ndarray
    direction: np.ndarray
    channel: np.ndarray
    nodes: np.ndarray
    inside: np.ndarray
    fallback_velocity: np.ndarray


def _jacobian(velocity, distance, config):
    gradient = np.abs(np.gradient(velocity, distance, axis=-1))
    return np.maximum(gradient, config["jacobian_floor_kms_kpc"]) ** config["jacobian_power"]


def _prepare_sightlines(longitude, latitude, channel, distance, xy, config):
    r0, v0 = config["r0_kpc"], config["v0_kms"]
    direction = np.column_stack((-np.sin(longitude), np.cos(longitude))) * np.cos(latitude)[:, None]
    position = direction[:, None, :] * distance[None, :, None]
    position[:, :, 1] -= r0

    # Same field boundary and flat-rotation fallback as the Fig. 8(c) map.
    upper = xy[-1] - 1e-10 * (xy[-1] - xy[0])
    inside = ((position >= xy[0]) & (position < upper)).all(axis=-1)
    x, y = np.clip(position, xy[0], upper).transpose(2, 0, 1)
    radius = np.maximum(np.hypot(x, y), 1e-6)
    fallback = (v0 * (y / radius) + v0) * direction[:, :1] - v0 * (x / radius) * direction[:, 1:]

    # Bilinear interpolation needs four Cartesian nodes per occupied cell.
    lower = np.searchsorted(xy, position[inside], side="right") - 1
    ix, iy = lower.T
    first = iy * len(xy) + ix
    nodes = np.unique(np.concatenate((first, first + 1, first + len(xy), first + len(xy) + 1)))
    return Sightlines(distance, xy, position, direction, channel, nodes, inside, fallback)


def _sparse_velocity_field(snapshot, tree, theta, sightlines, config):
    """Evaluate the bikd.grid_velocity SPH kernel on the required grid nodes."""
    xy, nodes = sightlines.xy, sightlines.nodes
    field = np.full((len(xy)**2, 4), np.nan)
    c, s = np.cos(theta), np.sin(theta)
    rotation = np.array([[c, -s], [s, c]])
    neighbors = min(config["velocity_neighbors"], len(snapshot.mass))
    h = config["velocity_smoothing_kpc"]
    for start in range(0, len(nodes), 8192):
        batch = nodes[start:start + 8192]
        iy, ix = np.divmod(batch, len(xy))
        points = np.column_stack((xy[ix], xy[iy])) @ rotation
        d, index = tree.query(points, k=np.arange(1, neighbors + 1), distance_upper_bound=2 * h)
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
        field[batch[enough], :2] = mean[:, :2] @ rotation.T
        field[batch[enough], 2] = mean[:, 2]
        field[batch[enough], 3] = np.sqrt(variance)
    return field.reshape(len(xy), len(xy), 4)


def _model_posterior(field, sightlines, config):
    xy, distance = sightlines.xy, sightlines.distance
    interpolate = RegularGridInterpolator((xy, xy), field, bounds_error=False, fill_value=np.nan)
    values = interpolate(sightlines.position[..., ::-1])
    usable = sightlines.inside & np.isfinite(values).all(axis=-1)
    velocity = np.einsum("ijk,ik->ij", values[..., :2], sightlines.direction)
    velocity += config["v0_kms"] * sightlines.direction[:, :1]

    smallest = np.min(velocity, axis=1, where=usable, initial=np.inf)
    largest = np.max(velocity, axis=1, where=usable, initial=-np.inf)
    pad = config["reachability_pad_kms"]
    in_range = (sightlines.channel >= smallest - pad) & (sightlines.channel <= largest + pad)
    usable &= in_range[:, None]

    # If the simulated field cannot reach the observed velocity, use the
    # archived circular fallback along the whole sightline for this model.
    base_variance = config["sigma_inst_kms"]**2 + config["sigma_th_kms"]**2
    fallback_variance = config["fallback_sigma_kms"]**2 + base_variance
    streaming_variance = values[..., 3]**2 / config["dispersion_variance_divisor"] + base_variance
    variance = np.where(usable, streaming_variance, fallback_variance)
    velocity = np.where(usable, velocity, sightlines.fallback_velocity)
    jacobian = _jacobian(velocity, distance, config)
    base = config["prior_power"] * np.log(distance)
    probability = posterior(sightlines.channel, velocity, variance, base, jacobian,
                            config["distance_step_kpc"])
    fallback_probability = np.sum(probability, axis=1, where=~usable)
    return probability, ~in_range, fallback_probability


def _query_snapshot(task, sightlines, config):
    _, _, snapshot_path = task
    snapshot = read_snapshot(snapshot_path, config)
    tree = cKDTree(snapshot.position[:, :2])
    probability_sum = np.zeros_like(sightlines.fallback_velocity)
    fallback_count = np.zeros(len(sightlines.channel), dtype=int)
    fallback_probability_sum = np.zeros(len(sightlines.channel))
    for phi in config["bar_angles_deg"]:
        theta = np.deg2rad(phi - config["reference_bar_angle_deg"])
        field = _sparse_velocity_field(snapshot, tree, theta, sightlines, config)
        probability, fallback, fallback_probability = _model_posterior(field, sightlines, config)
        probability_sum += probability
        fallback_count += fallback
        fallback_probability_sum += fallback_probability
    return probability_sum, fallback_count, fallback_probability_sum


def _init_worker(sightlines, config):
    global _worker_inputs
    _worker_inputs = sightlines, config


def _solve_snapshot(task):
    return _query_snapshot(task, *_worker_inputs)


def query(snapshot_root, config, longitude_deg, vlsr_kms, *, latitude_deg=None, workers=1):
    """Return the equally weighted BIKD distance-bin probabilities for (l, b, v_LSR).

    Coordinates are broadcast in degrees and km/s; an omitted latitude means
    b=0. The field is the archived planar model. A supplied latitude projects
    the planar position and velocity onto the sightline for |b| < 1 degree.
    Each model is normalized before averaging. No emission cube is needed.

    The distance grid and bin edges use kpc. The model parameter
    columns are pattern speed (km/s/kpc), bar angle (deg), and time (Myr).
    """
    if not isinstance(workers, int) or workers < 1:
        raise ValueError("BIKD workers must be a positive integer")
    latitude = 0.0 if latitude_deg is None else latitude_deg
    longitude, latitude, velocity = np.broadcast_arrays(
        np.asarray(longitude_deg, dtype=float), np.asarray(latitude, dtype=float),
        np.asarray(vlsr_kms, dtype=float),
    )
    if not velocity.size or not (np.isfinite(longitude).all() and np.isfinite(latitude).all()
                                 and np.isfinite(velocity).all()):
        raise ValueError("BIKD coordinates must be nonempty and finite")
    if np.any(np.abs(latitude) >= 1):
        raise ValueError("This planar BIKD query requires |b| < 1 degree")

    # Accept longitude either as a signed angle or in the [0, 360) convention.
    longitude = (longitude + 180) % 360 - 180
    config = {"dispersion_variance_divisor": 3.0, **config}
    step = config["distance_step_kpc"]
    if not np.isfinite(step) or step <= 0:
        raise ValueError("BIKD distance_step_kpc must be positive and finite")
    distance = np.arange(config["distance_min_kpc"], config["distance_max_kpc"] + 1e-12, step)
    limit = config["map_max_kpc"]
    xy = np.linspace(-limit, limit, config["map_points"])
    if len(distance) < 2 or distance[0] <= 0 or len(xy) < 2 or limit <= 0:
        raise ValueError("BIKD requires a positive distance grid and a nonempty Cartesian grid")
    edges = np.r_[distance[0] - step / 2, (distance[:-1] + distance[1:]) / 2, distance[-1] + step / 2]
    sightlines = _prepare_sightlines(np.deg2rad(longitude.ravel()), np.deg2rad(latitude.ravel()),
                                    velocity.ravel(), distance, xy, config)
    tasks = [(omega, time, Path(snapshot_root) / path) for omega, time, path in ensemble_snapshots(config)]
    missing = [path for _, _, path in tasks if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing {len(missing)} BIKD snapshot(s); first missing path: {missing[0]}")
    parameters = np.array([(omega, phi, time) for omega, time, _ in tasks for phi in config["bar_angles_deg"]])
    count = len(parameters)
    if not count:
        raise ValueError("BIKD requires at least one snapshot and one bar angle")

    probability = np.zeros_like(sightlines.fallback_velocity)
    fallback_count = np.zeros(velocity.size, dtype=int)
    fallback_probability = np.zeros(velocity.size)

    def accumulate(results):
        for result, fallback, fallback_mass in results:
            probability[:] += result
            fallback_count[:] += fallback
            fallback_probability[:] += fallback_mass

    if workers == 1:
        accumulate(_query_snapshot(task, sightlines, config) for task in tasks)
    else:
        context = multiprocessing.get_context("fork" if sys.platform.startswith("linux") else "spawn")
        with ProcessPoolExecutor(max_workers=workers, mp_context=context, initializer=_init_worker,
                                 initargs=(sightlines, config)) as pool:
            # Bound the number of catalogue-sized results held by the pool.
            for start in range(0, len(tasks), 2 * workers):
                accumulate(pool.map(_solve_snapshot, tasks[start:start + 2 * workers]))

    if not np.isfinite(probability).all():
        raise ValueError("The BIKD likelihood could not be normalized for the supplied coordinates and model")
    return {
        "distance_kpc": distance,
        "distance_edges_kpc": edges,
        "probability_per_bin": (probability / count).reshape((*velocity.shape, len(distance))),
        "model_count": count,
        "model_parameters": parameters,
        "longitude_deg": longitude,
        "vlsr_kms": velocity,
        "adopted_latitude_deg": latitude,
        "assumes_midplane": latitude_deg is None,
        "fallback_model_fraction": (fallback_count / count).reshape(velocity.shape),
        "fallback_probability": np.clip(fallback_probability / count, 0., 1.).reshape(velocity.shape),
    }
