"""Query simulation-conditioned KD errors for one observed longitude and velocity.

Each occupied true-distance interval has an SPH-mass probability. Within that
interval the true distance is uniform. The signed and fractional error intervals
are monotonic transformations of the same probability masses. The fractional
error density therefore includes the Jacobian of the distance transformation.
"""

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class KDErrorQuery:
    """Occupied intervals in ascending true-distance order for one query."""

    d_kd_kpc: float
    longitude_bin_deg: tuple[float, float]
    velocity_bin_kms: tuple[float, float]
    particle_count: int
    gas_mass_msun: float
    latitude_limit_deg: float
    kd_branch: str | None
    latitude_for_kd_deg: float | None
    true_distance_lo_kpc: np.ndarray
    true_distance_hi_kpc: np.ndarray
    signed_error_lo_kpc: np.ndarray
    signed_error_hi_kpc: np.ndarray
    relative_error_lo: np.ndarray
    relative_error_hi: np.ndarray
    probability: np.ndarray

    def quantiles(self, probabilities=(0.16, 0.5, 0.84)):
        """Interpolate quantiles in distance before transforming into error."""
        levels = np.asarray(probabilities, dtype=float)
        if not np.all(np.isfinite(levels) & (levels >= 0) & (levels <= 1)):
            raise ValueError("Quantile probabilities must be between zero and one.")

        cumulative = np.cumsum(self.probability)
        cumulative[-1] = 1.0
        preceding = np.r_[0.0, cumulative[:-1]]

        def distance_at(quantile, side):
            index = np.minimum(np.searchsorted(cumulative, quantile, side=side), len(cumulative) - 1)
            lo = self.true_distance_lo_kpc[index]
            hi = self.true_distance_hi_kpc[index]
            fraction = np.clip((quantile - preceding[index]) / self.probability[index], 0.0, 1.0)
            return lo + fraction * (hi - lo)

        distance = distance_at(levels, "left")
        # The lower inverse CDF of a decreasing transform uses the upper
        # distance quantile at gaps between occupied intervals.
        reverse_distance = distance_at(1.0 - levels, "right")
        relative = np.divide(self.d_kd_kpc, reverse_distance,
                             out=np.full_like(reverse_distance, np.inf), where=reverse_distance > 0) - 1.0
        return {
            "probabilities": levels,
            "true_distance_kpc": distance,
            "signed_error_kpc": self.d_kd_kpc - reverse_distance,
            "relative_error": relative,
        }

    def to_dict(self):
        """Return JSON-ready interval columns with null for an unbounded upper edge."""
        columns = {
            name: [float(value) if np.isfinite(value) else None for value in getattr(self, name)]
            for name in (
                "true_distance_lo_kpc", "true_distance_hi_kpc", "signed_error_lo_kpc",
                "signed_error_hi_kpc", "relative_error_lo", "relative_error_hi", "probability",
            )
        }
        return {
            "d_kd_kpc": self.d_kd_kpc,
            "longitude_bin_deg": self.longitude_bin_deg,
            "velocity_bin_kms": self.velocity_bin_kms,
            "particle_count": self.particle_count,
            "gas_mass_msun": self.gas_mass_msun,
            "latitude_limit_deg": self.latitude_limit_deg,
            "kd_branch": self.kd_branch,
            "latitude_for_kd_deg": self.latitude_for_kd_deg,
            **columns,
            "quantiles": {name: values.tolist() for name, values in self.quantiles().items()},
        }


def _check_edges(edges, label):
    if edges.ndim != 1 or len(edges) < 2 or not np.isfinite(edges).all() or np.any(np.diff(edges) <= 0):
        raise ValueError(f"{label} edges must be finite and strictly increasing.")


def _bin_index(edges, value, label):
    index = int(np.searchsorted(edges, value, side="right") - 1)
    if not 0 <= index < len(edges) - 1:
        raise ValueError(f"{label} {value:g} is outside the lookup interval [{edges[0]:g}, {edges[-1]:g}).")
    return index


def _distance_pair(longitude_deg, latitude_deg, velocity, curve, config, v0):
    from scipy.optimize import brentq

    r0 = float(config["r0_kpc"])
    ell, b = np.deg2rad([longitude_deg, latitude_deg])
    sin_l, cos_l = np.sin(ell), np.cos(ell)
    cos_b = np.cos(b)
    tangent_radius = r0 * abs(sin_l)
    projected_sine = sin_l * cos_b

    message = "This sightline and velocity do not give two distinct circular KD solutions. Supply d_kd_kpc."
    if abs(longitude_deg) >= 90 or tangent_radius <= 1e-12 or velocity * projected_sine <= 0:
        raise ValueError(message)

    def model(radius):
        return (r0 * curve(radius) / radius - v0) * abs(projected_sine)

    speed = abs(velocity)
    if speed >= model(tangent_radius):
        raise ValueError(message)

    radius = brentq(lambda value: model(value) - speed, tangent_radius, r0)
    extent = np.sqrt((radius - tangent_radius) * (radius + tangent_radius))
    near = (r0 * cos_l - extent) / cos_b
    far = (r0 * cos_l + extent) / cos_b
    if not float(config["distance_min_kpc"]) <= near < far <= float(config["distance_max_kpc"]):
        raise ValueError(message)
    return float(near), float(far)


class KDErrorLookup:
    """Reusable SPH-mass lookup exported by the longitude–velocity notebook."""

    def __init__(self, source):
        with np.load(source, allow_pickle=False) as archive:
            try:
                self.longitude_edges_deg = np.asarray(archive["longitude_edges_deg"], dtype=float)
                self.velocity_edges_kms = np.asarray(archive["velocity_edges_kms"], dtype=float)
                self.true_distance_edges_kpc = np.asarray(archive["true_distance_edges_kpc"], dtype=float)
                self._mass = np.asarray(archive["true_distance_mass_msun"], dtype=float)
                self._count = np.asarray(archive["particle_count"])
                self.metadata = json.loads(archive["metadata"].item())
            except (KeyError, json.JSONDecodeError) as exc:
                raise ValueError(f"Invalid longitude–velocity distance lookup: {exc}") from exc
            self._rotation_parameters = None
            if "rotation_radius_knots_kpc" in archive and "rotation_spline_coefficients" in archive:
                self._rotation_parameters = (archive["rotation_spline_coefficients"],
                                             archive["rotation_radius_knots_kpc"])

        _check_edges(self.longitude_edges_deg, "Longitude")
        _check_edges(self.velocity_edges_kms, "Velocity")
        _check_edges(self.true_distance_edges_kpc, "True distance")
        if self.true_distance_edges_kpc[0] < 0:
            raise ValueError("True-distance intervals must be nonnegative.")
        shape = (len(self.longitude_edges_deg) - 1, len(self.velocity_edges_kms) - 1)
        if self._count.shape != shape or self._mass.shape != (*shape, len(self.true_distance_edges_kpc) - 1):
            raise ValueError("Lookup array shapes must match the longitude, velocity and distance edges.")
        if not isinstance(self.metadata, dict) or "latitude_limit_deg" not in self.metadata:
            raise ValueError("The lookup must specify its latitude_limit_deg in metadata.")
        self.latitude_limit_deg = float(self.metadata["latitude_limit_deg"])
        if not 0 < self.latitude_limit_deg <= 90:
            raise ValueError("The lookup latitude limit must be within (0, 90] degrees.")

    def _rotation_curve(self, potential_path):
        if self._rotation_parameters is not None:
            from scipy.interpolate import PPoly

            return PPoly(*self._rotation_parameters)

        from .kd import circular_speed

        if potential_path is None:
            filename = Path(self.metadata["config"]["axisymmetric_potential"]).name
            potential_path = Path(__file__).resolve().parents[1] / "potentials" / filename
        return circular_speed(potential_path)

    def query(self, longitude_deg, velocity_lsr_kms, *, d_kd_kpc=None, branch=None,
              latitude_deg=None, potential_path=None, min_particles=30):
        """Transform p(d_true | l, v_LSR, |b| < limit) for a fixed KD estimate.

        Pass a positive catalog distance or choose the near or far circular
        branch. The branch uses the exact input l and v and b=0 when omitted.
        The latitude-marginal gas histogram applies for either form of query.
        Older exports obtain the spline from their AGAMA potential, which can
        be specified with potential_path. Bins use half-open intervals.
        """
        if not np.isfinite(longitude_deg) or not np.isfinite(velocity_lsr_kms):
            raise ValueError("Longitude and LSR velocity must be finite.")
        if not isinstance(min_particles, (int, np.integer)) or isinstance(min_particles, bool) or min_particles < 1:
            raise ValueError("min_particles must be a positive integer.")
        if latitude_deg is not None and (not np.isfinite(latitude_deg) or abs(latitude_deg) >= self.latitude_limit_deg):
            raise ValueError(f"Latitude must satisfy |b| < {self.latitude_limit_deg:g} degrees for this lookup.")
        if (d_kd_kpc is None) == (branch is None):
            raise ValueError("Supply exactly one of d_kd_kpc or branch.")
        if branch is not None and branch not in ("near", "far"):
            raise ValueError("branch must be near or far.")
        if d_kd_kpc is not None and (not np.isfinite(d_kd_kpc) or d_kd_kpc <= 0):
            raise ValueError("d_kd_kpc must be finite and positive.")

        ell = (longitude_deg + 180.0) % 360.0 - 180.0
        i = _bin_index(self.longitude_edges_deg, ell, "Longitude (deg)")
        j = _bin_index(self.velocity_edges_kms, velocity_lsr_kms, "LSR velocity (km/s)")
        count = int(self._count[i, j])
        if count < min_particles:
            raise ValueError(f"Longitude–velocity bin has {count} particles and requires at least {min_particles}.")
        mass = self._mass[i, j]
        total = float(mass.sum())
        if not np.isfinite(total) or total <= 0 or np.any(mass < 0):
            raise ValueError("Selected longitude–velocity bin has no valid positive mass distribution.")

        branch_latitude = None
        if branch is not None:
            branch_latitude = 0.0 if latitude_deg is None else float(latitude_deg)
            config = self.metadata["config"]
            v0 = float(self.metadata["v0_kms"])
            curve = self._rotation_curve(potential_path)
            if not np.isclose(curve(config["r0_kpc"]), v0, rtol=1e-8, atol=1e-6):
                raise ValueError("The rotation curve does not match the lookup's circular LSR speed.")
            near, far = _distance_pair(ell, branch_latitude, velocity_lsr_kms, curve, config, v0)
            d_kd_kpc = near if branch == "near" else far

        distance = float(d_kd_kpc)
        occupied = mass > 0
        lo = self.true_distance_edges_kpc[:-1][occupied]
        hi = self.true_distance_edges_kpc[1:][occupied]
        return KDErrorQuery(
            d_kd_kpc=distance,
            longitude_bin_deg=tuple(map(float, self.longitude_edges_deg[i:i + 2])),
            velocity_bin_kms=tuple(map(float, self.velocity_edges_kms[j:j + 2])),
            particle_count=count,
            gas_mass_msun=total,
            latitude_limit_deg=self.latitude_limit_deg,
            kd_branch=branch,
            latitude_for_kd_deg=branch_latitude,
            true_distance_lo_kpc=lo,
            true_distance_hi_kpc=hi,
            signed_error_lo_kpc=distance - hi,
            signed_error_hi_kpc=distance - lo,
            relative_error_lo=distance / hi - 1.0,
            relative_error_hi=np.divide(distance, lo, out=np.full_like(lo, np.inf), where=lo > 0) - 1.0,
            probability=mass[occupied] / total,
        )


def query_kd_errors(source, longitude_deg, velocity_lsr_kms, **options):
    """Load a lookup and query one source. See KDErrorLookup.query for options."""
    return KDErrorLookup(source).query(longitude_deg, velocity_lsr_kms, **options)
