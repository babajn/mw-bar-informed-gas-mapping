# Kinematic-distance error reference distribution

[`fig5_kd_lookup.npz`](fig5_kd_lookup.npz) stores the SPH-mass-weighted distribution of true distance in Galactic longitude and LSR velocity bins from the simulation used in Baba (2026a), Fig. 5. The `python -m mw_kd.distance_query kd` command reads this lookup to estimate the error distribution of a kinematic distance adopted for an observed source. This is a new analysis of the Fig. 5 simulation.

## Arrays

| Name | Shape | Unit | Contents |
| --- | --- | --- | --- |
| `longitude_edges_deg` | `(122,)` | degree | Bin edges from −60.5 to 60.5 in steps of 1. |
| `velocity_edges_kms` | `(141,)` | km/s | LSR velocity bin edges from −350 to 350 in steps of 5. |
| `true_distance_edges_kpc` | `(201,)` | kpc | True heliocentric distance bin edges from 0 to 40 in steps of 0.2. |
| `true_distance_mass_msun` | `(121, 140, 200)` | M☉ | SPH mass in each longitude, velocity and true-distance bin, in that axis order. |
| `particle_count` | `(121, 140)` | particles | Number of selected particles in each longitude–velocity bin. |
| `mass_msun` | `(121, 140)` | M☉ | Total SPH mass in each longitude–velocity bin, summed over true distance. |
| `rotation_radius_knots_kpc` | `(500,)` | kpc | Galactocentric radius knots from 0.1 to 20. |
| `rotation_spline_coefficients` | `(4, 499)` | km/s/kpc³ through km/s | Cubic-polynomial coefficients, in descending power order, for each radial interval. `scipy.interpolate.PPoly(coefficients, knots)` gives the circular speed in km/s. |
| `metadata` | `()` | — | JSON string with the simulation and inversion settings, `v0_kms`, `latitude_limit_deg`, `weight` and provenance. |

## Gas selection

The lookup applies the Fig. 5 gas cuts in [`configs/fig5.toml`](../configs/fig5.toml), including $|z|<0.1$ kpc, and selects $|b|<1^\circ$ in the longitude–velocity footprint. It contains 3,259,029 particles. By default, queries require at least 30 particles in a bin. Of the 16,940 longitude–velocity bins, 4,633 meet that threshold.

## How the lookup was generated

The numerical arrays come from `axisymmetric_kd_distance_errors_lv.npz`, produced by the [longitude–velocity notebook](../notebooks/axisymmetric_kd_distance_errors_lv.ipynb). They matched exactly when regenerated in the checked run. To query an NPZ computed with other settings, pass its path with `--lookup`.

## Example

Run these examples from the repository root. They use $\ell=-27^\circ$, $v_{\rm LSR}=-77.5$ km/s and an adopted KD of 9.85 kpc.

```sh
python -m mw_kd.distance_query kd --l-deg -27 --v-lsr-kms -77.5 --d-kd-kpc 9.85
```

```python
from mw_kd.kd_error_query import KDErrorLookup

lookup = KDErrorLookup("reference_distributions/fig5_kd_lookup.npz")
result = lookup.query(-27.0, -77.5, d_kd_kpc=9.85)
print(result.quantiles()["signed_error_kpc"])
```

## Interpretation

The probabilities represent fractions of simulated gas mass. The lookup uses one simulation and one axisymmetric rotation curve. Modelling tracer emission or applying a survey selection function requires additional information.

## License and citation

The lookup is available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite [Baba (2025)](https://doi.org/10.3847/1538-4357/adf2a3) and [Baba (2026a)](https://doi.org/10.1093/pasj/psag021) when using it.

See [Distance distributions for a source](../README.md#distance-distributions-for-a-source) or [観測天体の距離と誤差の分布を求める](../README.ja.md#観測天体の距離と誤差の分布を求める) for the full query options.
