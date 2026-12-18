"""Reproduce the selected KD and BIKD figures from Baba (2026a,b)."""

_OUTPUT_BASENAMES = {
    "fig1": "observed_co_kd_map",
    "fig5": "axisymmetric_kd_distance_errors",
    "fig8c": "bikd_model_ensemble_map",
    "bikd-hi": "bikd_hi_map",
}


def output_basename(figure, rotation_curve=None):
    """Return the filename without its extension for a calculation."""
    basename = _OUTPUT_BASENAMES[figure]
    if rotation_curve is not None:
        basename = f"{basename}_{rotation_curve}"
    return basename
