import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.patches import Patch
from matplotlib.ticker import MultipleLocator
import numpy as np
from scipy.ndimage import gaussian_filter

from .bikd_plot import (
    MAP_COLORMAP, MAP_DENSITY_LIMITS, MAP_UNOBSERVED_COLOR, plot_gas_contours,
    plot_ns16_profile, plot_reid2019_loci, plot_stellar_contours, sightline_grid, smooth_gas_map,
    stellar_projection,
)
from .inputs import load_potential


def map_axes(ax, limit, r0, sun_color="black"):
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit), xlabel="X [kpc]")
    ax.set_aspect("equal")
    ax.xaxis.set_major_locator(MultipleLocator(4))
    ax.yaxis.set_major_locator(MultipleLocator(4))
    ax.xaxis.set_minor_locator(MultipleLocator(1))
    ax.yaxis.set_minor_locator(MultipleLocator(1))
    ax.scatter([0], [-r0], marker=r"$\odot$", s=38, color=sun_color, zorder=8)


def save(fig, output_stem):
    for extension in ("pdf", "png"):
        fig.savefig(output_stem.with_suffix(f".{extension}"), dpi=220)
    plt.close(fig)


def co_density_label(label, config):
    units = r" [$M_\odot\,\mathrm{pc}^{-2}$]"
    helium = " (incl. He)" if config["helium_factor"] != 1.0 else ""
    return label + units + helium


def fig1(data, config, curve_label, potential_path, output_stem):
    edges = data["xy_edges_kpc"]
    extent = (edges[0], edges[-1], edges[0], edges[-1])
    smoothing = config["display_smoothing_pixels"]
    density = np.nan_to_num(data["surface_density_msun_pc2"], nan=0)
    density = gaussian_filter(density, sigma=config["first_smoothing_pixels"])
    density = gaussian_filter(density, sigma=smoothing)
    contour_map = gaussian_filter(density, sigma=smoothing, mode="nearest")
    positive = contour_map[contour_map > 0]
    lower, upper = np.percentile(positive, [10, 99.7])
    contour_levels = np.geomspace(lower, upper, 10) if lower < upper else []

    grid = np.linspace(-15, 15, 101)
    x, y = np.meshgrid(grid, grid)
    stellar = load_potential(potential_path)[0].projectedDensity(
        np.column_stack((x.ravel(), y.ravel())), gamma=0.0
    ).reshape(x.shape)
    theta = np.deg2rad(-config["bar_angle_deg"])
    xr = x * np.cos(theta) - y * np.sin(theta)
    yr = x * np.sin(theta) + y * np.cos(theta)
    with np.errstate(divide="ignore", invalid="ignore"):
        stellar_levels = 2.5 * np.log10(stellar / np.max(stellar))

    r0 = config["r0_kpc"]
    angle = np.linspace(0, 2 * np.pi, 512)
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 4.6), layout="constrained")
    fig.suptitle(f"CO kinematic distances · {curve_label} rotation curve", fontsize=11)
    for panel, ax, limit in zip("bc", axes, (config["zoom_max_kpc"], config["map_max_kpc"])):
        image = ax.imshow(density, origin="lower", extent=extent, interpolation="nearest",
                          cmap="jet", norm=LogNorm(0.1, 10))
        if len(contour_levels):
            coordinates = np.linspace(edges[0], edges[-1], density.shape[0])
            ax.contour(coordinates, coordinates, np.ma.masked_less_equal(contour_map, 0),
                       levels=contour_levels, linewidths=0.6, alpha=0.3)
        sightline_grid(ax, r0, 0.3)
        ax.contour(xr, yr, stellar_levels.T, levels=np.linspace(-6, 2, 17), colors="k",
                   linewidths=0.65, linestyles="--")
        if panel == "c":
            ax.plot(r0 * np.cos(angle), r0 * np.sin(angle), "k-", lw=0.65)
            ax.plot(r0 * np.cos(angle) / 2, r0 * (np.sin(angle) - 1) / 2, "k--", lw=0.65)
        ax.set(title=rf"({panel}) Observed H$_2$ gas surface density", ylabel="Y [kpc]")
        ax.title.set_fontsize(10)
        map_axes(ax, limit, r0)
        colorbar = fig.colorbar(image, ax=ax, orientation="horizontal", pad=0.09, shrink=0.82)
        colorbar.set_label(co_density_label(r"$\Sigma_{\rm H_2}$", config))
    save(fig, output_stem)


def fig5(data, config, output_stem):
    fig, axs = plt.subplots(1, 3, figsize=(11.6, 4.3), layout="constrained")
    edges = data["x_edges_kpc"]
    centers = (edges[:-1] + edges[1:]) / 2
    extent = (edges[0], edges[-1], edges[0], edges[-1])
    true_density = gaussian_filter(data["true_density_msun_pc2"], sigma=2)
    r0 = config["r0_kpc"]
    angle = np.linspace(0, 2 * np.pi, 512)
    data_panels = (
        (data["kd_density_msun_pc2"] + 1, "Greens", LogNorm(1, 50),
         r"(a) KD surface density $\Sigma_{\rm gas,KD}$", r"$\Sigma_{\rm gas}$ [$M_\odot\,\mathrm{pc}^{-2}$]"),
        (data["mean_error_kpc"], "bwr", plt.Normalize(-5, 5),
         r"(b) Mean KD error $\Delta d$", r"$\Delta d$ [kpc]"),
        (100 * data["mean_relative_error"], "bwr", plt.Normalize(-50, 50),
         r"(c) Mean relative KD error $\epsilon_d$", r"$\epsilon_d$ [%]"),
    )
    for index, (ax, (panel, cmap, norm, title, label)) in enumerate(zip(axs, data_panels)):
        image = ax.imshow(panel, origin="lower", extent=extent, cmap=cmap, norm=norm)
        sightline_grid(ax, r0, 0.28)
        ax.plot(r0 / 2 * np.cos(angle), r0 / 2 * (np.sin(angle) - 1), "k:", lw=1)
        ax.contour(centers, centers, true_density, levels=np.geomspace(10, 50, 5),
                   colors="black", linewidths=0.55)
        ax.set_title(title, fontsize=10)
        map_axes(ax, config["plot_max_kpc"], r0)
        colorbar = fig.colorbar(image, ax=ax, orientation="horizontal", pad=0.10, fraction=0.07, shrink=0.72)
        if index:
            colorbar.set_ticks(np.linspace(norm.vmin, norm.vmax, 11))
        colorbar.set_label(label)
    save(fig, output_stem)


def fig8c(data, config, potential_path, output_stem, reference_path=None, *, reid2019_loci=False):
    fig, (ax, profile_ax) = plt.subplots(
        2, 1, figsize=(6.4, 7.4), gridspec_kw={"height_ratios": (3.4, 1.35)}, layout="constrained"
    )
    xy = data["xy_kpc"]
    radius = data["radius_kpc"]
    r0, limit = config["r0_kpc"], config["map_max_kpc"]
    dx = xy[1] - xy[0]
    extent = [xy[0] - dx / 2, xy[-1] + dx / 2] * 2
    mean_density = data["mean_density_msun_pc2"]
    covered = None
    cmap = plt.colormaps[MAP_COLORMAP]
    if "observed_mask" in data:
        covered = data["observed_mask"] & np.isfinite(mean_density)
        cmap = cmap.with_extremes(bad=MAP_UNOBSERVED_COLOR)
    density = smooth_gas_map(mean_density, covered)
    display = np.ma.maximum(density, MAP_DENSITY_LIMITS[0]) if covered is not None else density
    image = ax.imshow(display, origin="lower", extent=extent, cmap=cmap,
                      norm=LogNorm(*MAP_DENSITY_LIMITS))
    plot_gas_contours(ax, xy, density)
    sightline_grid(ax, r0, 0.2, linewidth=0.8)
    plot_stellar_contours(ax, stellar_projection(potential_path), config["reference_bar_angle_deg"])
    ax.set_ylabel("Y [kpc]")
    tracer_hi = config.get("tracer") == "hi"
    species = r"H\,I" if tracer_hi else r"H_2"
    title = ("Exploratory H I BIKD · Unpublished and unvalidated" if tracer_hi
             else r"(c) $\Omega_{\rm b}$ and $\phi_{\rm bar}$ marginalized")
    if reid2019_loci:
        title = "CO BIKD with HMSFR spiral-arm loci"
        plot_reid2019_loci(ax)
        ax.legend(title="Reid et al. (2019)", loc="upper right", fontsize=7, title_fontsize=8)
    ax.set_title(title, loc="left")
    if tracer_hi:
        ax.legend(handles=[Patch(facecolor=MAP_UNOBSERVED_COLOR, edgecolor="0.5",
                                 label="No coverage")], loc="upper right", fontsize=8)
    map_axes(ax, limit, r0, sun_color="red")
    fig.colorbar(image, ax=ax, shrink=0.9,
                 label=co_density_label(rf"$\overline{{\Sigma}}_{{\rm {species}}}$", config))

    profile_ax.plot(radius, data["radial_mean_msun_pc2"], color="blue", lw=1.6, label="mean")
    profile_ax.fill_between(radius, data["radial_p16_msun_pc2"], data["radial_p84_msun_pc2"],
                            color="C0", alpha=0.3, linewidth=0, label="16–84%")
    profile_ax.set(xlim=(0, limit), ylim=(0.1, 300), yscale="log", xlabel="R [kpc]",
                   ylabel=co_density_label(rf"$\langle\overline{{\Sigma}}_{{\rm {species}}}\rangle_\phi$", config))
    profile_ax.grid(alpha=0.3)
    profile_ax.legend(frameon=False, loc="upper right")
    if reference_path is not None:
        # Keep the original axes positions when adding the literature legend.
        fig.draw_without_rendering()
        fig.set_layout_engine("none")
        reference = np.genfromtxt(reference_path, delimiter=",", names=True)
        reference = reference[reference["radius_kpc"] < limit]
        plot_ns16_profile(profile_ax, reference, "hi" if tracer_hi else "h2",
                          scale=config["helium_factor"])
        profile_ax.legend(frameon=False, loc="upper right", fontsize=8, ncols=3)
    save(fig, output_stem)
