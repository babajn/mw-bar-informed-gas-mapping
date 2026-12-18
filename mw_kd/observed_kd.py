"""CO reconstruction from kd_NS2016.ipynb, cells 3, 8 and 10."""

from astropy.io import fits
import numpy as np

from .co_fits import axis_scale, linear_axis, validate_co_header


ROTATION_TABLES = {
    "sofue2017": "Sofue2017.dat",
    "baba2025": "mw_circular_speed_JB.dat",
}
ROTATION_LABELS = {"sofue2017": "Sofue (2017)", "baba2025": "Baba (2025)"}
SOLAR_MASS_G = 1.98847e33
HYDROGEN_MASS_G = 1.6735575e-24
KPC_TO_CM = 3.085677581e21


def rotation_curve(path, config):
    """Use the original linear interpolation, clamped to the table ends."""
    r0 = config["r0_kpc"]
    v0 = config["v0_kms"]
    if config["rotation_curve"] == "sofue2017":
        radius, speed = np.loadtxt(path, skiprows=1, usecols=(0, 2), unpack=True)
        radius *= r0 / config["sofue_native_r0_kpc"]
        speed *= v0 / config["sofue_native_v0_kms"]
    else:
        radius, speed = np.loadtxt(path, usecols=(0, 1), unpack=True)
        radius *= r0
        speed *= v0
    order = np.argsort(radius)
    radius, speed = radius[order], speed[order]

    def vc(r):
        return np.interp(r, radius, speed)

    return vc


def inverse_branch(model_velocity, distance, channel):
    """Invert one velocity branch with the original tie handling."""
    if len(model_velocity) < 2:
        return np.full_like(channel, np.nan, dtype=float)
    order = np.argsort(model_velocity)
    values, index = np.unique(model_velocity[order], return_index=True)
    return np.interp(channel, values, distance[order][index], left=np.nan, right=np.nan)


def sightline_model(longitude, distance, vc, config):
    sin_lon, cos_lon = np.sin(longitude), np.cos(longitude)
    x, y = -distance * sin_lon, -config["r0_kpc"] + distance * cos_lon
    radius = np.maximum(np.sqrt(x*x + y*y), config["radius_floor_kpc"])
    speed = vc(radius)
    vx, vy = speed * y / radius, -speed * x / radius
    velocity = (vx + config["v0_kms"]) * (-sin_lon) + vy * cos_lon
    sign = 1 if sin_lon >= 0 else -1
    tangent = np.argmax(sign * velocity)
    return velocity, tangent, sign


def kinematic_branches(longitude, channel, distance, vc, config):
    velocity, tangent, sign = sightline_model(longitude, distance, vc, config)
    near = inverse_branch(velocity[:tangent + 1], distance[:tangent + 1], channel)
    far = inverse_branch(velocity[tangent:], distance[tangent:], channel)
    slack = config["forbidden_sigma"] * config["sigma_eff_kms"]
    forbidden = sign * channel > sign * velocity[tangent] + slack
    near[forbidden] = distance[tangent]
    far[forbidden] = np.nan
    return near, far, forbidden


def face_on_widths(longitude, distance, vc, config, near, far, dv, gradient_floor):
    """Map the channel width to distance separately on the near and far branches."""
    velocity, tangent, _ = sightline_model(longitude, distance, vc, config)
    widths = []
    for selection, solution in ((slice(None, tangent + 1), near), (slice(tangent, None), far)):
        branch_distances = distance[selection]
        if len(branch_distances) > 1:
            gradient = np.gradient(velocity[selection], branch_distances)
            speed_gradient = np.abs(np.interp(solution, branch_distances, gradient))
            widths.append(dv / np.maximum(speed_gradient, gradient_floor))
        else:
            widths.append(np.full_like(solution, dv / gradient_floor, dtype=float))
    return widths


def nnls_two_columns(near, far, brightness):
    """Solve the notebook's two-component nonnegative least-squares problem."""
    nn, ff, nf = np.dot(near, near), np.dot(far, far), np.dot(near, far)
    nb, fb = np.dot(near, brightness), np.dot(far, brightness)
    determinant = nn * ff - nf * nf
    if determinant > 0:
        a_near = (nb * ff - fb * nf) / determinant
        a_far = (-nb * nf + fb * nn) / determinant
        if a_near >= 0 and a_far >= 0:
            return a_near, a_far
    a_near = max(nb / nn, 0.0) if nn > 0 else 0.0
    a_far = max(fb / ff, 0.0) if ff > 0 else 0.0
    residual_near = brightness - a_near * near
    residual_far = brightness - a_far * far
    if np.dot(residual_near, residual_near) <= np.dot(residual_far, residual_far):
        return a_near, 0.0
    return 0.0, a_far


def near_far_weights(brightness, sin_latitude, near, far, dv, config):
    """Fit the latitude profile, using the archived 5-sample and 0.8 kpc cuts."""
    both = np.isfinite(near) & np.isfinite(far)
    eligible = np.isfinite(brightness).sum(axis=0) >= config["min_fit_latitude_samples"]
    weights = np.full((2, len(near)), np.nan)
    one = eligible & (np.isfinite(near) ^ np.isfinite(far))
    weights[:, one] = [np.isfinite(near[one]), np.isfinite(far[one])]
    close = both & (abs(far - near) < config["min_branch_separation_kpc"])
    weights[:, close] = 0.5

    k = np.log(1 + np.sqrt(2.0)) / config["vertical_half_width_kpc"]
    z0 = config["vertical_centroid_kpc"]
    for index in np.flatnonzero(eligible & both & ~close):
        good = np.isfinite(brightness[:, index])
        sin_b = sin_latitude[good]
        shape_near = 1.0 / np.cosh(k * (near[index] * sin_b - z0))**2 * dv
        shape_far = 1.0 / np.cosh(k * (far[index] * sin_b - z0))**2 * dv
        a_near, a_far = nnls_two_columns(shape_near, shape_far, brightness[good, index].astype(float))
        amplitude = a_near + a_far
        weights[:, index] = (a_near / amplitude, a_far / amplitude) if amplitude > 0 else (0.5, 0.5)
    return weights


def deposit(mass, area, edges, longitude, dl, db, distance, weights,
            brightness, cos_latitude, dv, config, *, radial_width_kpc=None):
    """Deposit each positive voxel at its projected position in its map cell."""
    usable = np.isfinite(distance) & (weights > 0)
    channel, latitude = np.where((brightness.T > 0) & usable[:, None])
    s, w = distance[channel], weights[channel]
    cos_b = cos_latitude[latitude]
    s_xy = s * cos_b
    x = -s_xy * np.sin(longitude)
    y = -config["r0_kpc"] + s_xy * np.cos(longitude)
    ix = np.searchsorted(edges, x) - 1
    iy = np.searchsorted(edges, y) - 1
    inside = (ix >= 0) & (ix < mass.shape[1]) & (iy >= 0) & (iy < mass.shape[0])

    integrated = brightness[latitude, channel] * dv
    column = config["x_co_cm2_k_kms"] * integrated
    surface_mass = config["helium_factor"] * (2.0 * HYDROGEN_MASS_G) * column
    solid_angle = cos_b * dl * db
    voxel_mass = surface_mass * ((s * KPC_TO_CM)**2 * solid_angle) / SOLAR_MASS_G
    if radial_width_kpc is None:
        voxel_area_pc2 = s_xy**2 * dl * db * 1e6
    else:
        # Each channel on this sightline and branch has a single face-on
        # footprint. Share it among the emitting latitude pixels before
        # excluding contributions outside the map.
        temperature = brightness[latitude, channel]
        channel_temperature = np.bincount(channel, weights=temperature, minlength=len(distance))
        latitude_fraction = temperature / channel_temperature[channel]
        voxel_area_pc2 = s_xy * dl * radial_width_kpc[channel] * latitude_fraction * 1e6
    np.add.at(mass, (iy[inside], ix[inside]), voxel_mass[inside] * w[inside])
    np.add.at(area, (iy[inside], ix[inside]), voxel_area_pc2[inside] * w[inside])


def compute(cube_path, curve_path, config):
    vc = rotation_curve(curve_path, config)
    distance = np.linspace(config["distance_min_kpc"], config["distance_max_kpc"], config["distance_points"])
    limit = config["map_max_kpc"]
    edges = np.linspace(-limit, limit, config["map_bins"] + 1)
    shape = (len(edges) - 1, len(edges) - 1)
    masses = np.zeros((2, *shape))
    areas = np.zeros_like(masses)
    print(f"Fig. 1(b,c): {ROTATION_LABELS[config['rotation_curve']]}, V0 = {config['v0_kms']:.3f} km/s", flush=True)
    try:
        with fits.open(cube_path, memmap=False) as hdus:
            forbidden_channels = accumulate_co(hdus[0], masses, areas, edges, distance, vc, config)
    except (KeyError, IndexError) as exc:
        raise ValueError(f"Missing CO cube header or data in {cube_path}: {exc}") from exc
    mass, area = masses.sum(axis=0), areas.sum(axis=0)
    if not np.any(area):
        raise ValueError("No CO emission was assigned to the map grid")
    density = np.divide(mass, area, out=np.full_like(mass, np.nan), where=area > 0)
    return {
        "xy_edges_kpc": edges,
        "surface_density_msun_pc2": density,
        "mass_msun": mass,
        "covered_area_kpc2": area / 1e6,
        "rotation_radius_kpc": distance,
        "circular_speed_kms": vc(distance),
        "v0_kms": config["v0_kms"],
        "vc_r0_kms": vc(config["r0_kpc"]),
        "rotation_curve": config["rotation_curve"],
        "forbidden_channels": forbidden_channels,
    }


def accumulate_co(hdu, masses, areas, edges, distance, vc, config):
    header = hdu.header
    _, (dv_native, dl_native, db_native) = validate_co_header(hdu)
    longitude_scale = axis_scale(header, 2, "deg")
    latitude_scale = axis_scale(header, 3, "deg")
    velocity = linear_axis(header, 1, dv_native) * axis_scale(header, 1, "km/s")
    lon_degree = linear_axis(header, 2, dl_native) * longitude_scale
    lat_degree = linear_axis(header, 3, db_native) * latitude_scale
    longitude = np.deg2rad((lon_degree + 180) % 360 - 180)
    latitude = np.deg2rad(lat_degree)
    fit = abs(lat_degree) <= config["latitude_limit_deg"]
    if not fit.any():
        raise ValueError("The CO cube has no latitude pixels inside the configured limit")
    sin_fit, cos_latitude = np.sin(latitude[fit]), np.cos(latitude)
    dv = float(np.median(abs(np.diff(velocity)))) if len(velocity) > 1 else 1.0
    dl = np.deg2rad(np.median(abs(np.diff(lon_degree))) if len(lon_degree) > 1 else abs(dl_native * longitude_scale))
    db = np.deg2rad(np.median(abs(np.diff(lat_degree))) if len(lat_degree) > 1 else abs(db_native * latitude_scale))

    area_definition = config.get("area_definition", "sky_footprint")
    if area_definition not in ("sky_footprint", "face_on"):
        raise ValueError("area_definition must be 'sky_footprint' or 'face_on'")
    gradient_floor = None
    if area_definition == "face_on":
        gradient_floor = config.get("face_on_gradient_floor_kms_kpc", 2.0)
        if (not isinstance(gradient_floor, (int, float))
                or not np.isfinite(gradient_floor) or gradient_floor <= 0):
            raise ValueError("face_on_gradient_floor_kms_kpc must be positive and finite")

    forbidden_channels = 0
    # HDU sections apply Astropy's original FITS scaling and BLANK handling
    # without materializing the full float32 cube.
    for start in range(0, len(longitude), 24):
        end = min(start + 24, len(longitude))
        block = hdu.section[:, start:end, :]
        for index, lon in enumerate(longitude[start:end]):
            brightness = block[:, index, :]
            active = (brightness[fit] > 0).any(axis=0)
            if not active.any():
                continue
            brightness = brightness[:, active]
            near, far, forbidden = kinematic_branches(lon, velocity[active], distance, vc, config)
            forbidden_channels += int(np.count_nonzero(forbidden))
            weights = near_far_weights(brightness[fit], sin_fit, near, far, dv, config)
            widths = (None, None) if gradient_floor is None else face_on_widths(
                lon, distance, vc, config, near, far, dv, gradient_floor
            )
            for mass, area, s, weight, width in zip(masses, areas, (near, far), weights, widths):
                deposit(mass, area, edges, lon, dl, db, s, weight, brightness, cos_latitude,
                        dv, config, radial_width_kpc=width)
    return forbidden_channels
