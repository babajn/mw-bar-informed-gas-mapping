"""FITS geometry shared by the two observed CO workflows."""

import re
import warnings

from astropy import units as u
import numpy as np


def axis_order(header):
    """Return FITS axis indices in velocity, Galactic longitude, latitude order."""
    types = [str(header.get(f"CTYPE{axis}", "")).strip().upper() for axis in (1, 2, 3)]
    groups = (("VELO", "VELO-LSR", "VRAD", "VRAD-LSR"),
              ("GLON", "GLON-CAR"), ("GLAT", "GLAT-CAR"))
    matches = [[i for i, ctype in enumerate(types, 1) if ctype in group] for group in groups]
    if any(len(indices) != 1 for indices in matches):
        raise ValueError("Expected a velocity axis (VELO or VRAD) and Galactic CAR axes (GLON and GLAT)")
    return tuple(indices[0] for indices in matches)


def is_antenna_temperature(bunit):
    """Recognize common antenna-temperature labels in a FITS BUNIT."""
    label = "".join(str(bunit).upper().split())
    return re.fullmatch(r"K?(?:\(T_?A\*?\)|T_?A\*?)", label) is not None


def validate_co_header(hdu, *, allow_reorder=False):
    """Check the cube layout and return its axis order and linear increments."""
    header = hdu.header
    if len(hdu.shape) != 3:
        raise ValueError("Expected a three-dimensional primary FITS image")
    order = axis_order(header)
    if not allow_reorder and order != (1, 2, 3):
        raise ValueError("Expected FITS axes velocity, Galactic longitude and Galactic latitude in that order")
    brightness = str(header.get("BUNIT", "")).strip().upper()
    antenna = is_antenna_temperature(brightness)
    if antenna and not allow_reorder:
        raise ValueError(
            "BUNIT indicates antenna temperature (T_A*). Convert to main-beam temperature with "
            "python -m mw_kd.prepare_cube INPUT OUTPUT --main-beam-efficiency ETA"
        )
    if not antenna and not re.fullmatch(r"K(?:\s*(?:\([^()]+\)|T_?MB))?", brightness):
        raise ValueError("Expected line brightness temperature in K")

    frame = str(header.get("SPECSYS", "")).strip().upper()
    if frame and frame != "LSRK":
        message = f"SPECSYS={frame}; convert velocities to LSRK before reconstruction"
        if not allow_reorder:
            raise ValueError(message)
        warnings.warn(message, stacklevel=2)

    axes = (1, 2, 3)
    matrix = {"CD": {}, "PC": {}}
    for key in header:
        item = re.fullmatch(r"(CD|PC)([1-3])_([1-3])", key)
        if item:
            kind, row, col = item.groups()
            row, col = int(row), int(col)
            value = float(header[key])
            if row != col and value != 0.0:
                raise ValueError("Rotated or sheared CD/PC matrices must be regridded before reconstruction")
            matrix[kind][row, col] = value
    if any(header.get(f"CROTA{axis}", 0) != 0 for axis in axes):
        raise ValueError("Rotated CROTA axes must be regridded before reconstruction")
    if matrix["CD"] and matrix["PC"]:
        raise ValueError("Use a CD matrix or a PC matrix, not both")
    if matrix["CD"]:
        increments = [matrix["CD"].get((axis, axis), 0.) for axis in axes]
    else:
        increments = [
            float(header[f"CDELT{axis}"]) * matrix["PC"].get((axis, axis), 1.)
            for axis in axes
        ]
    if any(not np.isfinite(value) or value == 0 for value in increments):
        raise ValueError("FITS axis increments must be finite and nonzero")
    return order, increments


def axis_scale(header, axis, unit):
    """Use degrees for angles and km/s for velocity when legacy units are absent."""
    declared = str(header.get(f"CUNIT{axis}") or unit).strip() or unit
    # The LAB survey uses these legacy uppercase spellings.
    declared = {"DEG": "deg", "M/S": "m/s", "KM/S": "km/s"}.get(declared, declared)
    return u.Unit(declared).to(unit)


def linear_axis(header, axis, increment):
    pixel = np.arange(1, header[f"NAXIS{axis}"] + 1)
    return header[f"CRVAL{axis}"] + (pixel - header[f"CRPIX{axis}"]) * increment
