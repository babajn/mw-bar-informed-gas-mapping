from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.interpolate import CubicSpline

from .inputs import load_potential, read_snapshot


def circular_speed(potential_path):
    potential = load_potential(potential_path)
    radii = np.linspace(0.1, 20.0, 500)
    points = np.column_stack((radii, np.zeros_like(radii), np.zeros_like(radii)))
    return CubicSpline(radii, np.sqrt(-radii * potential.force(points)[:, 0]))


def infer_distances(position, velocity, curve, config, v0):
    r0 = config["r0_kpc"]
    observer = np.array([0, -r0, 0])
    offset = position - observer
    true_distance = np.linalg.norm(offset, axis=1)
    direction = offset / true_distance[:, None]
    observed = np.einsum("ij,ij->i", velocity + [v0, 0, 0], direction)
    grid = np.linspace(
        config["distance_min_kpc"], config["distance_max_kpc"], config["distance_points"]
    )
    x = direction[:, 0, None] * grid
    y = -r0 + direction[:, 1, None] * grid
    radius = np.hypot(x, y)
    vlos = direction[:, 0, None] * (v0 - r0 * curve(radius) / np.maximum(radius, 1e-12))
    residual = np.abs(vlos - observed[:, None])

    # With a flat prior, each likelihood peak is a minimum of |v - v_model|.
    # The first and last connected intervals within the notebook's 2-sigma
    # window define the near and far candidates. Empty windows use the global MAP.
    close = residual <= config["branch_width_sigma"] * config["sigma_turb_kms"]
    first = close.argmax(axis=1)
    last = len(grid) - 1 - close[:, ::-1].argmax(axis=1)
    index = np.arange(len(grid))
    first_gap = (~close & (index > first[:, None])).argmax(axis=1)
    last_gap = len(grid) - 1 - (~close & (index < last[:, None]))[:, ::-1].argmax(axis=1)
    first_gap = np.where(first_gap == 0, len(grid), first_gap)
    last_gap = np.where(last_gap == len(grid) - 1, -1, last_gap)
    near = grid[np.where(index < first_gap[:, None], residual, np.inf).argmin(axis=1)]
    far = grid[np.where(index > last_gap[:, None], residual, np.inf).argmin(axis=1)]
    chosen = np.where(np.abs(near - true_distance) <= np.abs(far - true_distance), near, far)
    chosen = np.where(close.any(axis=1), chosen, grid[residual.argmin(axis=1)])
    return true_distance, chosen, observer + direction * chosen[:, None]


def compute(snapshot_path, potential_path, config, workers):
    snapshot = read_snapshot(snapshot_path, config)
    print(f"Fig. 5: {len(snapshot.mass):,} particles passed the gas cuts", flush=True)
    curve = circular_speed(potential_path)
    r0 = config["r0_kpc"]
    v0 = float(curve(r0))
    limit = config["map_max_kpc"]
    edges = np.linspace(-limit, limit, config["map_bins"] + 1)
    shape = (len(edges) - 1, len(edges) - 1)

    # Return small histograms from each task and sum them in input order.
    def chunk(bounds):
        start, stop = bounds
        position = snapshot.position[start:stop]
        velocity = snapshot.velocity[start:stop]
        mass = snapshot.mass[start:stop]
        valid = np.linalg.norm(position - [0, -r0, 0], axis=1) > 0
        position, velocity, mass = position[valid], velocity[valid], mass[valid]
        distance, inferred, kd_position = infer_distances(position, velocity, curve, config, v0)
        difference = inferred - distance

        def bins(points, values):
            return np.histogram2d(points[:, 1], points[:, 0], bins=(edges, edges), weights=values)[0]

        return (
            bins(position, mass),
            bins(kd_position, mass),
            bins(position, mass * difference),
            bins(position, mass * difference / distance),
        )

    # Bound the number of futures: each result has four full map arrays.
    chunk_rows = 1024
    bounds = [(i, min(i + chunk_rows, len(snapshot.mass))) for i in range(0, len(snapshot.mass), chunk_rows)]
    totals = np.zeros((4, *shape))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for start in range(0, len(bounds), 2 * workers):
            for result in pool.map(chunk, bounds[start:start + 2 * workers]):
                totals += result
    mass, kd_mass, error_mass, fraction_mass = totals
    area_pc2 = ((edges[1] - edges[0]) * 1000) ** 2
    return {
        "x_edges_kpc": edges,
        "y_edges_kpc": edges,
        "true_density_msun_pc2": mass / area_pc2,
        "kd_density_msun_pc2": kd_mass / area_pc2,
        "mean_error_kpc": np.divide(error_mass, mass, out=np.full(shape, np.nan), where=mass > 0),
        "mean_relative_error": np.divide(fraction_mass, mass, out=np.full(shape, np.nan), where=mass > 0),
        "v0_kms": v0,
        "particles": len(snapshot.mass),
    }
