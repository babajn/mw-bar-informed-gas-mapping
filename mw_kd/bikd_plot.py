from matplotlib import patheffects
import numpy as np
from scipy.ndimage import gaussian_filter

from .inputs import load_potential


MAP_COLORMAP = "Blues"
MAP_DENSITY_LIMITS = (0.1, 100)
MAP_UNOBSERVED_COLOR = "0.86"

# Reid et al. (2019), Table 2 (doi:10.3847/1538-4357/ab4a11), restricted to the
# six segments in Baba (2026b), Fig. 9(a). Columns are name, measured azimuth
# range, kink azimuth, kink radius, pitch angles on either side, and colour.
REID2019_LOCI = (
    ("3-kpc(N)", (15, 18), 15, 3.52, -4.2, -4.2, "yellow"),
    ("Norma", (5, 54), 18, 4.46, -1.0, 19.5, "red"),
    ("Sct–Cen", (0, 104), 23, 4.91, 14.1, 12.1, "blue"),
    ("Sgr–Car", (2, 97), 24, 6.04, 17.1, 1.0, "magenta"),
    ("Local", (-8, 34), 9, 8.26, 11.4, 11.4, "cyan"),
    ("Perseus", (-23, 115), 40, 8.87, 10.3, 8.7, "white"),
)


def plot_reid2019_loci(ax):
    """Draw the parallax-constrained spiral loci in Baba's Galactocentric frame."""
    outline = [patheffects.Stroke(linewidth=2.8, foreground="0.15"), patheffects.Normal()]
    for name, beta_range, beta_kink, radius_kink, pitch_before, pitch_after, color in REID2019_LOCI:
        beta_deg = np.linspace(*beta_range, 400)
        beta = np.deg2rad(beta_deg)
        pitch = np.deg2rad(np.where(beta_deg <= beta_kink, pitch_before, pitch_after))
        radius = radius_kink * np.exp(-(beta - np.deg2rad(beta_kink)) * np.tan(pitch))
        # Zero azimuth points toward the Sun on the negative Y axis. Keep the
        # tabulated radii (Reid et al. adopt R0 = 8.15 kpc) without rescaling
        # to the map's R0, as in Fig. 9(a).
        ax.plot(-radius * np.sin(beta), -radius * np.cos(beta), color=color,
                linewidth=1.6, label=name, zorder=6, path_effects=outline)


def sightline_grid(ax, r0, alpha, linewidth=0.5):
    """Draw distance circles and Galactic-longitude rays centered on the Sun."""
    angle = np.linspace(0, 2 * np.pi, 512)
    for radius in (2, 4, 6, 8, 10, 12, 15, 20, 25, 30):
        ax.plot(radius * np.cos(angle), -r0 + radius * np.sin(angle),
                color="k", lw=linewidth, alpha=alpha)
    for longitude in np.deg2rad(np.arange(-180, 180, 15)):
        ax.plot([0, -36 * np.sin(longitude)], [-r0, -r0 + 36 * np.cos(longitude)],
                color="k", lw=linewidth, alpha=alpha)


def smooth_gas_map(density, covered=None):
    if covered is None:
        return gaussian_filter(np.nan_to_num(density, nan=0), sigma=1)
    smoothed = gaussian_filter(np.where(covered, density, 0.0), sigma=1)
    weights = gaussian_filter(covered.astype(float), sigma=1)
    np.divide(smoothed, weights, out=smoothed, where=covered)
    return np.ma.array(smoothed, mask=~covered)


def plot_gas_contours(ax, xy, density):
    return ax.contour(xy, xy, np.ma.masked_less_equal(density, 0),
                      levels=np.geomspace(*MAP_DENSITY_LIMITS, 6),
                      colors="black", linewidths=0.6, alpha=0.7, zorder=4)


def stellar_projection(potential_path):
    """Sample the projected stellar component in the potential's bar frame."""
    grid = np.linspace(-15, 15, 101)
    x, y = np.meshgrid(grid, grid)
    potential = load_potential(potential_path)
    stellar = potential[0].projectedDensity(
        np.column_stack((x.ravel(), y.ravel())), gamma=0.0,
    ).reshape(x.shape)
    with np.errstate(divide="ignore", invalid="ignore"):
        magnitude = 2.5 * np.log10(stellar / np.nanmax(stellar))
    return x, y, magnitude


def plot_stellar_contours(ax, projection, reference_bar_angle_deg):
    x, y, magnitude = projection
    theta = np.deg2rad(-reference_bar_angle_deg)
    xr = x * np.cos(theta) - y * np.sin(theta)
    yr = x * np.sin(theta) + y * np.cos(theta)
    return ax.contour(xr, yr, magnitude.T, levels=np.linspace(-6, 2, 17), colors="red",
                      linestyles="--", linewidths=[1, 0.5])


def plot_ns16_profile(ax, reference, species, *, scale=1.0, color="0.16",
                      label="Nakanishi & Sofue (2016)"):
    """Draw the digitized NS16 markers and bars in the panel's mass units."""
    radius = reference["radius_kpc"]
    density = reference[f"sigma_{species}_msun_pc2"] * scale
    lower = reference[f"sigma_{species}_lower_msun_pc2"] * scale
    upper = reference[f"sigma_{species}_upper_msun_pc2"] * scale
    clipped = np.isnan(lower)
    drawn_lower = np.where(clipped, 0.1 * scale, lower)
    series = ax.errorbar(
        radius, density, xerr=0.5, yerr=(density - drawn_lower, upper - density),
        fmt="o", markersize=4, color=color, mfc=color if species == "hi" else "white",
        elinewidth=0.9, label=label, zorder=4,
    )
    ax.plot(radius[clipped], drawn_lower[clipped], linestyle="none", marker="v",
            markersize=3, color=color, clip_on=False, zorder=4)
    return series
