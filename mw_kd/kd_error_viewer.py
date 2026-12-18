"""Export the notebook's KD error clouds as offline interactive HTML figures."""

import argparse
from base64 import b64encode
import gzip
from html import escape
import json
from pathlib import Path

import numpy as np


HTML_CONFIG = {"scrollZoom": True, "displaylogo": False}


def _figure(lv_data, mass_key, titles, *, min_particles, colour_limit, highlight, include_single=False):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    longitude_edges = lv_data["longitude_edges_deg"]
    velocity_edges = lv_data["velocity_edges_kms"]
    longitude = (longitude_edges[:-1] + longitude_edges[1:]) / 2
    velocity = (velocity_edges[:-1] + velocity_edges[1:]) / 2
    support = lv_data["branch_particle_count"] >= min_particles
    panels = [(mass, lv_data["branch_error_edges_kpc"], support) for mass in lv_data[mass_key]]
    if include_single:
        panels.insert(0, (lv_data["single_branch_error_mass_msun"], lv_data["single_branch_error_edges_kpc"],
                          lv_data["single_branch_particle_count"] >= min_particles))
        titles = ("Single KD solution", *titles)

    selected_l = np.searchsorted(longitude_edges, highlight[0], side="right") - 1
    selected_v = np.searchsorted(velocity_edges, highlight[1], side="right") - 1
    plot = make_subplots(rows=1, cols=len(panels), specs=[[{"type": "scene"} for _ in panels]],
                         subplot_titles=titles, horizontal_spacing=0.035 if include_single else 0.05)
    velocity_limits, error_limits = [], []
    for column, (mass, error_edges, support) in enumerate(panels, start=1):
        i, j, k = np.nonzero((mass > 0) & support[:, :, None])
        if not len(i):
            continue
        error = (error_edges[:-1] + error_edges[1:]) / 2
        points = {"x": longitude[i].astype("f4"), "y": error[k].astype("f4"), "z": velocity[j].astype("f4")}
        velocity_limits.append((velocity_edges[j.min()], velocity_edges[j.max() + 1]))
        error_limits.append((error_edges[k.min()], error_edges[k.max() + 1]))
        plot.add_trace(go.Scatter3d(
            **points, mode="markers", showlegend=False,
            marker={"size": 2.8, "opacity": 0.85, "color": points["y"], "coloraxis": "coloraxis"},
            customdata=mass[i, j, k].astype("f4"),
            hovertemplate=("ℓ %{x:g}°<br>Δd %{y:+.2f} kpc<br>v<sub>LSR</sub> %{z:g} km/s"
                           "<br>Bin mass %{customdata:,.0f} M☉<extra></extra>"),
        ), row=1, col=column)
        selected = (i == selected_l) & (j == selected_v)
        if selected.any():
            plot.add_trace(go.Scatter3d(
                **{axis: values[selected] for axis, values in points.items()},
                mode="markers", showlegend=False, hoverinfo="skip",
                marker={"size": 5.5, "symbol": "circle-open", "color": "#202020", "line": {"width": 2}},
            ), row=1, col=column)

    if not velocity_limits:
        raise ValueError("No KD error bins meet the display threshold.")
    if mass_key == "branch_error_mass_msun":
        error_limits.append(tuple(lv_data["branch_error_edges_kpc"][[0, -1]]))
    plot.update_scenes(
        xaxis={"title": "ℓ (deg)", "range": [longitude_edges[-1], longitude_edges[0]]},
        yaxis={"title": "Δd (kpc)", "range": [min(lo for lo, _ in error_limits), max(hi for _, hi in error_limits)]},
        zaxis={"title": "v<sub>LSR</sub> (km/s)",
               "range": [min(lo for lo, _ in velocity_limits), max(hi for _, hi in velocity_limits)]},
        aspectmode="manual", aspectratio={"x": 1.15, "y": 1.0, "z": 0.85},
        camera={"eye": {"x": 1.25, "y": -2.05, "z": 1.08}}, dragmode="orbit",
    )
    plot.update_layout(
        template="plotly_white", height=590, margin={"l": 50, "r": 85, "t": 65, "b": 12},
        coloraxis={"colorscale": "RdBu_r", "cmin": -colour_limit, "cmax": colour_limit,
                   "colorbar": {"title": "Δd (kpc)", "len": 0.8}},
    )
    return plot


def _figures(source, *, min_particles=30, colour_limit=5.0, highlight=(12.0, 85.0), include_single=False):
    if min_particles < 1 or not np.isfinite(colour_limit) or colour_limit <= 0:
        raise ValueError("The minimum particle count and colour limit must be positive.")
    keys = ("longitude_edges_deg", "velocity_edges_kms", "branch_error_edges_kpc",
            "branch_particle_count", "branch_error_mass_msun", "matched_branch_error_mass_msun")
    if include_single:
        keys += ("single_branch_error_mass_msun", "single_branch_error_edges_kpc", "single_branch_particle_count")
    with np.load(source, allow_pickle=False) as archive:
        missing = [name for name in keys if name not in archive]
        if missing:
            raise ValueError("Run the notebook's longitude–velocity analysis to generate the 3D error bins.")
        lv_data = {name: archive[name] for name in keys}

    comparisons = (
        ("branch_error_mass_msun", ("Adopt the near solution", "Adopt the far solution"),
         "branch_errors_3d.html"),
        ("matched_branch_error_mass_msun",
         ("True near side · near solution", "True far side · far solution"),
         "true_side_errors_3d.html"),
    )
    for mass_key, titles, filename in comparisons:
        figure = _figure(lv_data, mass_key, titles, min_particles=min_particles,
                         colour_limit=colour_limit, highlight=highlight, include_single=include_single)
        yield filename, figure


def export_figures(source, output_dir, **options):
    """Write the two near/far comparisons using the previously computed NPZ."""
    output_dir.mkdir(parents=True, exist_ok=True)
    for filename, figure in _figures(source, **options):
        path = output_dir / filename
        figure.write_html(path, include_plotlyjs=True, config=HTML_CONFIG)
        print(f"Wrote {path}", flush=True)


def _comparison_figure(source, **options):
    (_, all_particles), (_, true_sides) = _figures(source, include_single=True, **options)
    initial_count = len(true_sides.data)
    for trace in all_particles.data:
        if trace.scene == "scene":
            continue  # Leave the single-root panel visible in both comparisons.
        trace.visible = False
        true_sides.add_trace(trace)

    for figure in (true_sides, all_particles):
        figure.add_annotation(
            x=0.5, y=-0.08, xref="paper", yref="paper", showarrow=False,
            text="x: ℓ (deg) · y: Δd (kpc) · z: v<sub>LSR</sub> (km/s)",
        )
    buttons = []
    for label, show_true_sides, layout in (
        ("True near and far sides", True, true_sides.layout),
        ("Near and far on all particles", False, all_particles.layout),
    ):
        titles_and_ranges = {"annotations": [item.to_plotly_json() for item in layout.annotations]}
        for scene in ("scene", "scene2", "scene3"):
            for axis in ("yaxis", "zaxis"):
                titles_and_ranges[f"{scene}.{axis}.range"] = layout[scene][axis].range
        visible = [trace.scene == "scene" or ((i < initial_count) == show_true_sides)
                   for i, trace in enumerate(true_sides.data)]
        buttons.append({"label": label, "method": "update", "args": [{"visible": visible}, titles_and_ranges]})

    true_sides.update_layout(
        height=540, margin={"t": 100, "b": 42},
        updatemenus=[{"buttons": buttons, "type": "buttons", "direction": "right",
                      "x": 0.0, "xanchor": "left", "y": 1.17, "yanchor": "top"}],
    )
    true_sides.update_scenes(
        camera={"eye": {"x": 2.12, "y": -3.47, "z": 1.82}},
        xaxis_title_font_size=10, yaxis_title_font_size=10, zaxis_title_font_size=10,
        xaxis_tickfont_size=10, yaxis_tickfont_size=10, zaxis_tickfont_size=10,
    )
    return true_sides


def notebook_figure(source, output_dir, **options):
    """Return a native Plotly notebook output and save a standalone browser view."""
    figure = _comparison_figure(source, **options)
    output_dir.mkdir(parents=True, exist_ok=True)
    figure.write_html(output_dir / "kd_errors_3d.html", include_plotlyjs=True, config=HTML_CONFIG)
    # Plain arrays also render with notebook frontends using older Plotly.js.
    spec = json.loads(figure.to_json())
    for trace, data in zip(figure.data, spec["data"], strict=True):
        for axis in ("x", "y", "z"):
            data[axis] = trace[axis].tolist()
        if trace.customdata is not None:
            data["customdata"] = np.rint(trace.customdata).astype(np.int64).tolist()
            data["marker"]["color"] = data["y"]
    spec["config"] = HTML_CONFIG
    return {"application/vnd.plotly.v1+json": spec}


def inline_html(source, **options):
    """Embed both near/far comparisons in one offline notebook iframe."""
    document = _comparison_figure(source, **options).to_html(include_plotlyjs=True, config=HTML_CONFIG)
    # Compress the bundled Plotly script and point data for notebook transport.
    payload = b64encode(gzip.compress(document.encode("utf-8"), mtime=0)).decode("ascii")
    page = f"""<!doctype html><meta charset="utf-8">
<p id="status">Loading the interactive KD comparison…</p>
<script>
(async () => {{
    const bytes = Uint8Array.from(atob("{payload}"), character => character.charCodeAt(0));
    const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
    const documentHtml = await new Response(stream).text();
    document.open();
    document.write(documentHtml);
    document.close();
}})().catch(() => {{
    document.getElementById("status").textContent = "This browser could not load the embedded 3D plot.";
}});
</script>"""
    return ('<iframe title="Interactive single, near and far KD errors" sandbox="allow-scripts allow-downloads" '
            'style="width:100%;height:565px;border:0" loading="lazy" '
            f'srcdoc="{escape(page, quote=True)}"></iframe>')


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="longitude–velocity error NPZ from the notebook")
    parser.add_argument("--output-dir", type=Path, help="defaults to the directory containing the NPZ")
    parser.add_argument("--min-particles", type=int, default=30)
    parser.add_argument("--colour-limit-kpc", type=float, default=5.0)
    parser.add_argument("--highlight", type=float, nargs=2, default=(12.0, 85.0), metavar=("L_DEG", "V_LSR_KMS"))
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--inline", action="store_true", help="emit one embeddable HTML view on stdout")
    mode.add_argument("--notebook", action="store_true", help="emit a Plotly MIME bundle and save a browser view")
    args = parser.parse_args(argv)
    options = {"min_particles": args.min_particles, "colour_limit": args.colour_limit_kpc,
               "highlight": args.highlight}
    try:
        if args.inline:
            print(inline_html(args.source, **options))
        elif args.notebook:
            bundle = notebook_figure(args.source, args.output_dir or args.source.parent, **options)
            print(json.dumps(bundle, separators=(",", ":")))
        else:
            export_figures(args.source, args.output_dir or args.source.parent, **options)
    except ModuleNotFoundError as exc:
        if exc.name == "plotly":
            parser.exit(1, "Install Plotly in the calculation Python with 'python -m pip install plotly'.\n")
        raise
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{parser.prog}: {exc}\n")


if __name__ == "__main__":
    main()
