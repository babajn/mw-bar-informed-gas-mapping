import argparse
import hashlib
from importlib.metadata import PackageNotFoundError, version
import json
from pathlib import Path
import sys
import tomllib

import numpy as np

from . import output_basename
from .cache import cache_identity, cache_session, lock_bikd_outputs
from .inputs import ensemble_snapshots
from .observed_kd import ROTATION_TABLES

ROOT = Path(__file__).resolve().parent.parent


def positive_integer(value):
    count = int(value)
    if count < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return count


def paths_for(args, config):
    if args.figure == "fig1":
        rotation_table = ROTATION_TABLES[config["rotation_curve"]]
        return {
            "fig1_co": [args.co_cube],
            "fig1_rotation_curve": [ROOT / "rotation_curves" / rotation_table],
            "fig1_potential": [args.potential_dir / config["barred_potential"]],
        }
    potential_dir = args.potential_dir
    if args.figure == "fig5":
        return {
            "fig5_snapshot": [args.snapshot_root / config["snapshot"]],
            "fig5_potential": [potential_dir / config["axisymmetric_potential"]],
        }
    if args.figure == "bikd-hi":
        if args.verify_inputs:
            cube_role = "bikd_hi_raw_cube"
            cube = args.hi_raw_cube or ROOT / "data" / "lab2.fit"
        else:
            cube_role, cube = "bikd_hi_cube", args.hi_cube
    else:
        cube_role, cube = "fig8c_co", args.co_cube
    return {
        "fig8c_snapshot": [args.snapshot_root / path for _, _, path in ensemble_snapshots(config)],
        cube_role: [cube],
        "fig8c_potential": [potential_dir / config["barred_potential"]],
    }


def relative_input_path(role, path, snapshot_root):
    return path.relative_to(snapshot_root).as_posix() if role.endswith("_snapshot") else path.name


def file_digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def verify(paths, snapshot_root):
    manifest = json.loads((ROOT / "inputs.sha256.json").read_text())
    records = {(row["role"], row["path"]): row for row in manifest}
    for role, files in paths.items():
        for path in files:
            relative = relative_input_path(role, path, snapshot_root)
            record = records.get((role, relative))
            if role in ("fig1_co", "fig8c_co"):
                record = next(row for row in manifest if row["role"] == "fig8c_co")
            elif role == "bikd_hi_raw_cube":
                record = next(row for row in manifest if row["role"] == "bikd_hi_raw_cube")
            elif role == "fig1_potential":
                record = records.get(("fig8c_potential", relative))
            if record is None or path.stat().st_size != record["bytes"]:
                raise ValueError(f"File does not match the input manifest: {path}")
            if file_digest(path) != record["sha256"]:
                raise ValueError(f"SHA-256 mismatch: {path}")
            print(f"OK {role} {relative}", flush=True)


def input_metadata(role, path, snapshot_root):
    stats = path.stat()
    return {
        "path": str(path.resolve()),
        "relative_path": relative_input_path(role, path, snapshot_root),
        "bytes": stats.st_size,
        "mtime_ns": stats.st_mtime_ns,
        # A custom input can have the manifest filename and length but different content.
        "sha256": file_digest(path),
    }


def agama_version():
    try:
        import agama
    except ImportError:
        return None
    runtime_version = getattr(agama, "__version__", None)
    if runtime_version is not None:
        return str(runtime_version)
    try:
        return version("agama")
    except PackageNotFoundError:
        return None


def metadata(paths, config, snapshot_root):
    return {
        "config": config,
        "inputs": {role: [input_metadata(role, path, snapshot_root) for path in files]
                   for role, files in paths.items()},
        "python": sys.version.split()[0],
        "packages": {name: version(name) for name in ("numpy", "scipy", "astropy", "matplotlib")},
        "agama": agama_version(),
    }


def validate_bikd_config(config, tracer="co"):
    if config.get("tracer", "co") != tracer:
        raise ValueError(f"This BIKD workflow requires a {tracer.upper()} configuration.")
    radial_count = config.get("footprint_radial_subsamples", 1)
    if type(radial_count) is not int or radial_count < 1:
        raise ValueError("footprint_radial_subsamples must be a positive integer.")
    helium_factor = config.get("helium_factor")
    if isinstance(helium_factor, str) and helium_factor.startswith("<<"):
        raise ValueError("The paper-text helium_factor is undecided. "
                         "Copy the TOML and set helium_factor to a number.")
    if tracer == "hi":
        for key in ("x_hi_cm2_k_kms", "hi_height_max_kpc", "hi_latitude_max_deg",
                    "hi_min_brightness_k", "hi_velocity_min_kms", "hi_velocity_max_kms"):
            value = config.get(key)
            if not isinstance(value, (int, float)) or not np.isfinite(value):
                raise ValueError(f"{key} must be a finite number in the H I configuration.")
        if (config["x_hi_cm2_k_kms"] <= 0 or config["hi_height_max_kpc"] <= 0
                or not 0 < config["hi_latitude_max_deg"] <= 90 or config["hi_min_brightness_k"] < 0
                or config["hi_velocity_min_kms"] >= config["hi_velocity_max_kms"]):
            raise ValueError("Invalid H I conversion factor, coverage or brightness threshold.")


def main():
    parser = argparse.ArgumentParser(description="Reproduce the Baba (2026a,b) figures or make an H I BIKD map.")
    parser.add_argument("figure", choices=("fig1", "fig5", "fig8c", "bikd-hi"))
    parser.add_argument("--snapshot-root", type=Path,
                        help="directory containing the simulation run directories")
    parser.add_argument("--potential-dir", default=ROOT / "potentials", type=Path,
                        help="directory containing the Baba25LightE19_GC20 INI files")
    parser.add_argument("--co-cube", type=Path, help="path to the Dame et al. FITS cube (fig1 and fig8c)")
    parser.add_argument("--hi-cube", type=Path, help="path to a normalized 21-cm FITS cube (bikd-hi)")
    parser.add_argument("--hi-raw-cube", type=Path,
                        help="LAB source cube for bikd-hi --verify-inputs (default: data/lab2.fit)")
    parser.add_argument("--rotation-curve", choices=ROTATION_TABLES, help="override the rotation curve for fig1")
    parser.add_argument("--config", type=Path, help="override the bundled TOML configuration")
    parser.add_argument("--output", type=Path, default=Path("outputs"), help="directory for numerical data and figures")
    parser.add_argument("--workers", type=positive_integer, default=1,
                        help="worker count for the simulation and BIKD workflows")
    parser.add_argument("--verify-inputs", action="store_true", help="check SHA-256 and exit without computing")
    parser.add_argument("--ns16", action="store_true",
                        help="overlay the published Nakanishi & Sofue (2016) profile on a BIKD figure")
    parser.add_argument("--reid2019-loci", action="store_true",
                        help="save a CO BIKD figure with the Reid et al. (2019) maser-parallax spiral loci")
    parser.add_argument("--plot-only", action="store_true",
                        help="redraw a BIKD figure from its saved numerical output")
    parser.add_argument("--clear-cache", action="store_true",
                        help="remove stale managed BIKD caches under --output before this run")
    args = parser.parse_args()
    is_bikd = args.figure in ("fig8c", "bikd-hi")
    if args.clear_cache and (not is_bikd or args.verify_inputs or args.plot_only):
        parser.error("--clear-cache requires a BIKD calculation without --verify-inputs or --plot-only")
    if (args.ns16 or args.plot_only) and not is_bikd:
        parser.error("--ns16 and --plot-only apply to BIKD maps")
    if args.reid2019_loci and args.figure != "fig8c":
        parser.error("--reid2019-loci applies to the CO BIKD map (fig8c)")
    if args.plot_only and args.verify_inputs:
        parser.error("--plot-only and --verify-inputs are mutually exclusive")
    config_name = "bikd_hi" if args.figure == "bikd-hi" else args.figure
    config_path = args.config or ROOT / "configs" / f"{config_name}.toml"
    reference_path = ROOT / "reference_profiles" / "nakanishi_sofue_2016.csv" if args.ns16 else None
    try:
        with config_path.open("rb") as stream:
            config = tomllib.load(stream)
        if args.plot_only:
            plot_saved_bikd(args, config, reference_path)
            return
        if args.figure in ("fig1", "fig8c") and args.co_cube is None:
            parser.error(f"{args.figure} requires --co-cube")
        if args.figure == "bikd-hi" and (args.co_cube is not None
                                        or (not args.verify_inputs and args.hi_cube is None)):
            parser.error("bikd-hi requires --hi-cube for reconstruction and uses LAB for verification")
        if args.hi_raw_cube is not None and (args.figure != "bikd-hi" or not args.verify_inputs):
            parser.error("--hi-raw-cube applies to bikd-hi --verify-inputs")
        if args.figure != "bikd-hi" and args.hi_cube is not None:
            parser.error("--hi-cube applies to bikd-hi")
        if (args.figure == "fig5" or is_bikd) and args.snapshot_root is None:
            parser.error(f"{args.figure} requires --snapshot-root")
        if args.figure == "fig1":
            config["rotation_curve"] = args.rotation_curve or config["rotation_curve"]
            if config["rotation_curve"] not in ROTATION_TABLES:
                parser.error("fig1 rotation_curve must be sofue2017 or baba2025")
        elif args.rotation_curve is not None:
            parser.error("--rotation-curve applies to fig1")
        if is_bikd:
            config.setdefault("dispersion_variance_divisor", 3.0)
            if not args.verify_inputs:
                validate_bikd_config(config, "hi" if args.figure == "bikd-hi" else "co")
        paths = paths_for(args, config)
        missing = [path for files in paths.values() for path in files if not path.is_file()]
        if missing:
            parser.error("missing input files:\n" + "\n".join(map(str, missing)))
        if args.verify_inputs:
            verify(paths, args.snapshot_root)
            return
        run(args, paths, config, reference_path)
        if args.reid2019_loci:
            plot_saved_bikd(args, config, reference_path)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


def plot_saved_bikd(args, config, reference_path):
    from . import figures

    stem = args.output / output_basename(args.figure)
    plot_stem = args.output / output_basename(args.figure, reid2019_loci=args.reid2019_loci)
    record = stem.with_suffix(".json")
    with lock_bikd_outputs(args.output / ".cache"):
        if record.is_file():
            config = json.loads(record.read_text(encoding="utf-8"))["config"]
        potential = args.potential_dir / config["barred_potential"]
        with np.load(stem.with_suffix(".npz"), allow_pickle=False) as result:
            figures.fig8c(result, config, potential, plot_stem, reference_path,
                          reid2019_loci=args.reid2019_loci)
    print(f"Redrew {plot_stem} (PDF and PNG) from its saved arrays.", flush=True)


def run(args, paths, config, reference_path=None):
    from . import figures

    args.output.mkdir(parents=True, exist_ok=True)
    rotation_curve = config["rotation_curve"] if args.figure == "fig1" else None
    stem = args.output / output_basename(args.figure, rotation_curve)
    record = metadata(paths, config, args.snapshot_root)
    if args.figure == "fig1":
        from . import observed_kd

        result = observed_kd.compute(args.co_cube, paths["fig1_rotation_curve"][0], config)
        label = observed_kd.ROTATION_LABELS[config["rotation_curve"]]
        plot_args = (result, config, label, paths["fig1_potential"][0], stem)
        plot = figures.fig1
    elif args.figure == "fig5":
        from . import kd

        result = kd.compute(paths["fig5_snapshot"][0], paths["fig5_potential"][0], config, args.workers)
        plot_args = (result, config, stem)
        plot = figures.fig5
    else:
        from . import bikd, co_fits, inputs

        key, cache_inputs = cache_identity(record, (bikd, co_fits, inputs))
        with cache_session(args.output / ".cache", key, cache_inputs, clear=args.clear_cache) as cache:
            cube = args.hi_cube if args.figure == "bikd-hi" else args.co_cube
            result = bikd.compute(args.snapshot_root, cube, config, args.workers, cache)
            plot_args = (result, config, paths["fig8c_potential"][0], stem, reference_path)
            write_products(stem, result, record, figures.fig8c, plot_args)
        return
    write_products(stem, result, record, plot, plot_args)


def write_products(stem, result, record, plot, plot_args):
    np.savez_compressed(stem.with_suffix(".npz"), **result)
    stem.with_suffix(".json").write_text(json.dumps(record, indent=2) + "\n")
    plot(*plot_args)
    print(f"Wrote {stem} (PDF, PNG, NPZ and JSON).", flush=True)


if __name__ == "__main__":
    main()
