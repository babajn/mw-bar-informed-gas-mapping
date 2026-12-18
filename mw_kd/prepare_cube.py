"""Normalize a Galactic line survey FITS cube for the KD/BIKD readers."""

import argparse
from pathlib import Path

from astropy.io import fits
import numpy as np

from .co_fits import axis_scale, is_antenna_temperature, validate_co_header


def convert_cube(source, output, *, main_beam_efficiency=None, force_main_beam_efficiency=False):
    """Reorder the cube and normalize units without transforming sky or velocity frames."""
    if main_beam_efficiency is not None and not 0 < main_beam_efficiency <= 1:
        raise ValueError("Main-beam efficiency must be greater than zero and at most one")
    if force_main_beam_efficiency and main_beam_efficiency is None:
        raise ValueError("--force-main-beam-efficiency requires --main-beam-efficiency")
    with fits.open(source, memmap=False) as hdus:
        hdu = hdus[0]
        order, increments = validate_co_header(hdu, allow_reorder=True)
        source_header = hdu.header
        antenna = is_antenna_temperature(source_header.get("BUNIT", ""))
        if antenna and main_beam_efficiency is None:
            raise ValueError("BUNIT indicates antenna temperature (T_A*). Specify --main-beam-efficiency")
        if main_beam_efficiency is not None and not antenna and not force_main_beam_efficiency:
            raise ValueError(
                "BUNIT does not indicate antenna temperature (T_A*). "
                "Use --force-main-beam-efficiency only if the input still needs correction"
            )
        axes = tuple(3 - index for index in reversed(order))
        data = hdu.data.transpose(axes)
        if main_beam_efficiency is not None:
            data = data / main_beam_efficiency

        header = fits.Header()
        for key in ("BMAJ", "BMIN", "BPA", "RESTFRQ", "RESTFREQ", "SPECSYS", "TELESCOP",
                    "INSTRUME", "OBJECT", "REFERENC"):
            if key in source_header:
                header[key] = (source_header[key], source_header.comments[key])
        angular_types = ("GLON-CAR", "GLAT-CAR")
        velocity_type = str(source_header[f"CTYPE{order[0]}"]).strip().upper()
        if velocity_type == "VRAD-LSR":
            velocity_type = "VRAD"
        for new, old, unit, ctype in zip(
            (1, 2, 3), order, ("km/s", "deg", "deg"), (velocity_type, *angular_types)
        ):
            scale = axis_scale(source_header, old, unit)
            header[f"CTYPE{new}"] = ctype
            header[f"CUNIT{new}"] = unit
            header[f"CRPIX{new}"] = source_header[f"CRPIX{old}"]
            header[f"CRVAL{new}"] = source_header[f"CRVAL{old}"] * scale
            header[f"CDELT{new}"] = increments[old - 1] * scale
        header["BUNIT"] = "K"
        header.add_history("Reordered Galactic line cube to velocity, longitude, latitude in FITS order.")
        if main_beam_efficiency is not None:
            header.add_history(f"Divided antenna temperatures by main-beam efficiency {main_beam_efficiency:g}.")
        fits.PrimaryHDU(np.ascontiguousarray(data), header).writeto(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Galactic line primary FITS cube in K")
    parser.add_argument("output", type=Path, help="path for the normalized FITS cube")
    parser.add_argument("--main-beam-efficiency", type=float,
                        help="divide antenna temperatures by this efficiency to obtain T_mb")
    parser.add_argument("--force-main-beam-efficiency", action="store_true",
                        help="apply the correction even if BUNIT does not indicate antenna temperature")
    args = parser.parse_args()
    try:
        convert_cube(args.source, args.output, main_beam_efficiency=args.main_beam_efficiency,
                     force_main_beam_efficiency=args.force_main_beam_efficiency)
    except (KeyError, OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
