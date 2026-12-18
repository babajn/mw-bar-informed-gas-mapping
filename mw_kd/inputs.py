from collections import namedtuple
from itertools import islice
from pathlib import Path

import numpy as np

Snapshot = namedtuple("Snapshot", ["position", "velocity", "mass"])


def read_snapshot(path, config, chunk_rows=150_000):
    """Read the published workflows' headerless ASURA gas export."""
    batches = []
    with Path(path).open("rb") as stream:
        while lines := list(islice(stream, chunk_rows)):
            if not any(line.strip() for line in lines):
                continue
            values = np.loadtxt(lines, usecols=(0, 1, 2, 3, 4, 5, 9, 10, 11), ndmin=2)
            selected = (
                np.isfinite(values).all(axis=1)
                & (values[:, 6] > 0)
                & (values[:, 8] < config["temperature_max_k"])
                & (values[:, 7] > config["number_density_min_cm3"])
                & (np.abs(values[:, 2]) < config["height_max_kpc"])
            )
            batches.append(values[selected, :7])
    if not batches or not any(map(len, batches)):
        raise ValueError(f"No gas particles passed the configured cuts in {path}")
    data = np.concatenate(batches)
    return Snapshot(data[:, :3].copy(), data[:, 3:6].copy(), data[:, 6].copy())


def load_potential(path):
    try:
        import agama
    except ImportError as exc:
        raise RuntimeError("AGAMA is required to evaluate the model potential. See README.md.") from exc
    return agama.Potential(str(path))


def ensemble_snapshots(config):
    for omega in config["pattern_speeds_kms_kpc"]:
        directory = config["snapshot_directory"]
        if omega != 37.5:
            directory += f"_Wp{omega:.1f}"
        for time in config["snapshot_times_myr"]:
            file_id = int(time) + 1
            path = Path(directory) / "out" / f"MilkyWayGasPA25FileID{file_id:04d}.dat"
            yield omega, time, path
