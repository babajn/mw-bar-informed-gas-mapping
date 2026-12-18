"""Query KD error or BIKD distance distributions for an observed sightline."""

import argparse
import json
import math
from pathlib import Path
import sys
import tomllib

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
DEFAULT_KD_LOOKUP = ROOT / "reference_distributions" / "fig5_kd_lookup.npz"


def _kd_result(args):
    from .kd_error_query import KDErrorLookup

    lookup = KDErrorLookup(args.lookup)
    result = lookup.query(
        args.l_deg, args.v_lsr_kms, d_kd_kpc=args.d_kd_kpc,
        branch=args.branch, latitude_deg=args.b_deg, potential_path=args.potential_path,
        min_particles=args.min_particles,
    )
    return {
        "method": "kd_error",
        "longitude_deg": (args.l_deg + 180) % 360 - 180,
        "velocity_lsr_kms": args.v_lsr_kms,
        "input_latitude_deg": args.b_deg,
        "calibration": lookup.metadata,
        **result.to_dict(),
    }


def _bikd_result(args):
    from .bikd_distance_query import query

    default_config = "bikd_hi_extended_height.toml" if args.tracer == "hi" else "fig8c.toml"
    config_path = args.config or ROOT / "configs" / default_config
    with config_path.open("rb") as stream:
        config = tomllib.load(stream)
    tracer = config.get("tracer", "co")
    if tracer not in ("co", "hi") or (args.tracer is not None and tracer != args.tracer):
        raise ValueError("The BIKD configuration must match the requested CO or H I tracer.")
    config.setdefault("dispersion_variance_divisor", 3.0)
    result = query(
        args.snapshot_root, config, args.l_deg, args.v_lsr_kms,
        latitude_deg=args.b_deg, workers=args.workers,
    )
    velocity = result.pop("vlsr_kms")
    return {
        "method": "bikd",
        "tracer": tracer,
        "velocity_lsr_kms": velocity,
        "config": config,
        **result,
    }


def _json_values(value):
    if isinstance(value, dict):
        return {key: _json_values(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [_json_values(item) for item in value]
    if isinstance(value, np.ndarray):
        return _json_values(value.tolist())
    if isinstance(value, np.generic):
        return _json_values(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    methods = parser.add_subparsers(dest="method", required=True)
    kd = methods.add_parser("kd", help="look up the signed and fractional errors for an adopted KD")
    bikd = methods.add_parser("bikd", help="calculate an ensemble BIKD distance posterior")
    for method in (kd, bikd):
        method.add_argument("--l-deg", type=float, required=True, help="Galactic longitude in degrees")
        method.add_argument("--v-lsr-kms", type=float, required=True, help="LSR radial velocity in km/s")
        method.add_argument("--b-deg", type=float, help="Galactic latitude in degrees; defaults to the midplane for the inversion")
        method.add_argument("--output", type=Path, help="write JSON to this file instead of stdout")

    kd_distance = kd.add_mutually_exclusive_group(required=True)
    kd_distance.add_argument("--d-kd-kpc", type=float, help="distance adopted in the observational analysis")
    kd_distance.add_argument("--branch", choices=("near", "far"), help="use this solution of the calibration curve")
    kd.add_argument("--lookup", type=Path, default=DEFAULT_KD_LOOKUP, help="KD lookup NPZ; defaults to the supplied Fig. 5 calibration")
    kd.add_argument("--potential-path", type=Path, help="axisymmetric potential for a legacy lookup without a stored curve")
    kd.add_argument("--min-particles", type=int, default=30, help="minimum particle count in the calibration bin (default: 30)")
    kd.set_defaults(run=_kd_result)

    bikd.add_argument("--tracer", choices=("co", "hi"), help="use the CO (default) or H I notebook settings")
    bikd.add_argument("--snapshot-root", type=Path, default=ROOT / "data" / "snapshots", help="directory containing the BIKD simulation runs")
    bikd.add_argument("--config", type=Path, help="override the notebook TOML configuration")
    bikd.add_argument("--workers", type=int, default=1, help="number of concurrent snapshot workers (default: 1)")
    bikd.set_defaults(run=_bikd_result)

    args = parser.parse_args(argv)
    try:
        result = _json_values(args.run(args))
        encoded = json.dumps(result, indent=2, allow_nan=False) + "\n"
        if args.output is None:
            sys.stdout.write(encoded)
        else:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(encoded, encoding="utf-8")
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
