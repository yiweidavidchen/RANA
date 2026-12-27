"""Render the publication view from the sealed M9.5 plotting table."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import numpy as np

from .plot_ramachandran_detail import GLOBAL, ZOOM, STYLES, digest, inside, label_points

EVIDENCE = Path(__file__).with_name("m95_evidence")
TABLE = "ramachandran-data.csv"


def draw(rows):
    figure, axes = plt.subplots(1, 2, figsize=(11.5, 6.9))
    figure.subplots_adjust(left=.09, right=.965, top=.74, bottom=.17, wspace=.24)
    figure.text(.09, .945, "Observed backbone conformations", fontsize=18, weight="bold")
    figure.text(.09, .9, "Native AIB and exploratory RNase S reference observations", fontsize=10.5)
    counts = []
    for axis, title, bounds in zip(axes, ("A  All observations", "B  Magnified region"),
                                   (GLOBAL, ZOOM), strict=True):
        selected = [row for row in rows if inside(row, bounds)]
        counts.append(len(selected))
        axis.set(xlim=bounds[:2], ylim=bounds[2:], xlabel="φ (°)", ylabel="ψ (°)", aspect="equal")
        axis.set_title(title, loc="left", fontsize=11, pad=8)
        axis.grid(color="#dce5e8", linewidth=.65)
        axis.set_axisbelow(True)
        for row in selected:
            style = row["style"]
            color, marker, _ = STYLES[style]
            points = axis.scatter(*row["point"], s=40, marker=marker, edgecolors=color,
                                  facecolors="white" if style in {"1JOH B", "exploratory"} else color,
                                  linewidths=1.1, zorder=3)
            np.testing.assert_array_equal(points.get_offsets(), np.asarray([row["point"]]))
        if bounds == GLOBAL:
            axis.set_xticks(range(-180, 181, 60))
            axis.set_yticks(range(-180, 181, 60))
            axis.add_patch(Rectangle((ZOOM[0], ZOOM[2]), ZOOM[1]-ZOOM[0], ZOOM[3]-ZOOM[2],
                                     fill=False, ls="--", ec="#465c66", lw=1.1))
            label_points(figure, axis, [row for row in selected if not inside(row, ZOOM)])
        else:
            axis.set_xticks(range(-80, -34, 5))
            axis.set_yticks(range(-65, -9, 5))
            label_points(figure, axis, selected)
    observed_styles = {row["style"] for row in rows}
    handles = [Line2D([], [], marker=marker, color=color, ls="", markersize=6,
                      markerfacecolor="white" if style in {"1JOH B", "exploratory"} else color,
                      label=label) for style, (color, marker, label) in STYLES.items() if style in observed_styles]
    legend = figure.legend(handles=handles, loc="center", ncols=4, bbox_to_anchor=(.515, .825),
                           frameon=False, fontsize=8.6)
    figure.text(.09, .077, "Site IDs use author numbering. F = 1FEV, A/B = 1JOH, V = 1RNV, U = 1RNU, S = 2RNS.",
                fontsize=8.5)
    figure.text(.09, .047, "Both 1JOH chains are related copies. All 16 positions use measured angles.",
                fontsize=8.5)
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    legend_box = legend.get_window_extent(renderer)
    reserved = [axis.get_tightbbox(renderer) for axis in axes]
    reserved.extend(artist.get_window_extent(renderer) for artist in figure.texts)
    if any(legend_box.overlaps(box) for box in reserved):
        raise ValueError("Legend overlaps a title, axis label or footer")
    return figure, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for SVG, PNG and verification record")
    args = parser.parse_args()
    pinned = json.loads((EVIDENCE/"figure-refinement.json").read_bytes())
    path = EVIDENCE/TABLE
    input_sha = digest(path)
    if input_sha != pinned["inputs_sha256"][TABLE]:
        raise ValueError("Sealed plotting-table hash differs")
    with path.open(encoding="utf-8", newline="") as handle:
        rows = [dict(row, point=(float(row["phi_deg"]), float(row["psi_deg"]))) for row in csv.DictReader(handle)]
    if [row["label"] for row in rows] != pinned["observation_labels"]:
        raise ValueError("Sealed site identity order differs")

    args.output.mkdir()
    with plt.rc_context({"font.family": "DejaVu Sans", "svg.fonttype": "none",
                         "svg.hashsalt": "RANA-M9.8-publication", "text.color": "#152b35"}):
        figure, counts = draw(rows)
        if counts != pinned["observations_per_panel"] or [row["label"] for row in rows
                if not inside(row, ZOOM)] != ["B2"]:
            raise ValueError("Publication panels do not preserve the sealed observations")
        svg, png = (args.output/f"ramachandran-observations.{extension}" for extension in ("svg","png"))
        figure.savefig(svg, metadata={"Date": None})
        figure.savefig(png, dpi=300)
        plt.close(figure)
    if digest(path) != input_sha:
        raise ValueError("Measured angle bytes changed")
    record = dict(table_sha256=input_sha, plotted_labels=pinned["observation_labels"],
                  points_per_panel=counts, legend_groups=sorted({row["style"] for row in rows}),
                  layout="header legend, zoom carries labels for dense points",
                  output_sha256={name.name:digest(name) for name in (svg,png)})
    (args.output/"verification.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
