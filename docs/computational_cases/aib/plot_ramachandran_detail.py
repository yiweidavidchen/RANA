"""Render a two-panel view from the sealed M9.5 plotting CSV."""

import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import Bbox
import numpy as np

from .plot_ramachandran import STYLES

GLOBAL = (-180, 180, -180, 180)
ZOOM = (-80, -35, -65, -10)
FILES = ("results.json", "ramachandran-data.csv", "audit_seal.json", "ramachandran.svg", "ramachandran.png")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def inside(row, bounds):
    x, y = row["point"]
    xmin, xmax, ymin, ymax = bounds
    return xmin <= x <= xmax and ymin <= y <= ymax


def label_points(fig, ax, rows):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    area = ax.get_window_extent(renderer).expanded(.98, .98)
    occupied = []
    for row in rows:
        x, y = ax.transData.transform(row["point"])
        occupied.append(Bbox.from_bounds(x-6, y-6, 12, 12))
    # Check measured markers and earlier text boxes in display space.
    radii = (13, 20, 28, 38, 49, 63, 79, 97, 116)
    angles = np.deg2rad([45, 315, 135, 225, 0, 90, 180, 270, 22.5, 67.5, 112.5, 157.5,
                         202.5, 247.5, 292.5, 337.5])
    offsets = [(r * np.cos(t), r * np.sin(t)) for r in radii for t in angles]
    for row in sorted(rows, key=lambda item: item["point"]):
        color = STYLES[row["style"]][0]
        artist = ax.annotate(row["label"], row["point"], xytext=(0, 0),
                             textcoords="offset points", ha="center", va="center",
                             color=color, fontsize=8.5, zorder=6,
                             bbox=dict(facecolor="white", edgecolor="none", pad=.65),
                             arrowprops=dict(arrowstyle="-", color=color, shrinkA=1,
                                             shrinkB=4, lw=.65))
        for offset in offsets:
            artist.set_position(offset)
            artist.update_positions(renderer)
            artist.update_bbox_position_size(renderer)
            box = artist.get_bbox_patch().get_window_extent(renderer).expanded(1.13, 1.15)
            if (area.contains(box.x0, box.y0) and area.contains(box.x1, box.y1)
                    and all(not box.overlaps(other) for other in occupied)):
                occupied.append(box)
                break
        else:
            raise ValueError(f"No non-overlapping label position for {row['label']}")
    return len(rows)


def render(rows, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none",
                         "svg.hashsalt": "RANA-M9.5-zoom", "axes.labelcolor": "#152b35",
                         "text.color": "#152b35", "axes.linewidth": .8})
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 6.3))
    fig.subplots_adjust(left=.075, right=.975, top=.81, bottom=.21, wspace=.23)
    fig.text(.075, .952, "Observed backbone conformations", fontsize=21, weight="bold")
    fig.text(.075, .903, "Native AIB and exploratory canonical RNase S references", fontsize=11)
    panel_sizes = []
    for ax, title, bounds in zip(axes, ("A  Global", "B  Magnified region"), (GLOBAL, ZOOM), strict=True):
        subset = [row for row in rows if inside(row, bounds)]
        ax.set(xlim=bounds[:2], ylim=bounds[2:], xlabel="φ (degrees)", ylabel="ψ (degrees)", aspect="equal")
        ax.set_title(title, loc="left", fontsize=12, weight="bold", pad=10)
        ax.grid(True, color="#dce5e8", linewidth=.65)
        ax.set_axisbelow(True)
        for spine in ax.spines.values():
            spine.set_color("#7d949b")
        if bounds == GLOBAL:
            ax.set_xticks(range(-180, 181, 60))
            ax.set_yticks(range(-180, 181, 60))
            ax.axhline(0, color="#93a9b0", linewidth=.7)
            ax.axvline(0, color="#93a9b0", linewidth=.7)
            ax.add_patch(Rectangle((ZOOM[0], ZOOM[2]), ZOOM[1]-ZOOM[0], ZOOM[3]-ZOOM[2],
                                   fill=False, ls=(0, (4, 3)), ec="#4c5f68", lw=1.15, zorder=2))
        else:
            ax.set_xticks(range(-80, -34, 5))
            ax.set_yticks(range(-65, -9, 5))
        for row in subset:
            style = row["style"]
            color, marker, _ = STYLES[style]
            ax.scatter(*row["point"], marker=marker, s=43, edgecolors=color, linewidths=1.2,
                       facecolors="white" if style in {"1JOH B", "exploratory"} else color, zorder=4)
        panel_sizes.append(label_points(fig, ax, subset))
    styles = {row["style"] for row in rows}
    handles = [Line2D([], [], color=color, marker=marker, ls="", markersize=6, label=label,
                      markerfacecolor="white" if style in {"1JOH B", "exploratory"} else color)
               for style, (color, marker, label) in STYLES.items() if style in styles]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False,
               bbox_to_anchor=(.5, .105), fontsize=9)
    fig.text(.075, .075, "Site IDs use author residue numbers. F = 1FEV, A/B = 1JOH chains, V = 1RNV, U = 1RNU, S = 2RNS.",
             fontsize=8.5, color="#465c66")
    fig.text(.075, .043, "Each marker shows a deposited observation. The two 1JOH chains are related copies.",
             fontsize=8.5, color="#465c66")
    fig.savefig(output / "ramachandran-detail.svg", metadata={"Date": None})
    fig.savefig(output / "ramachandran-detail.png", dpi=350)
    plt.close(fig)
    return panel_sizes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis", type=Path, help="Directory holding the sealed M9.5 analysis")
    parser.add_argument("output", type=Path, help="New directory for the refinement")
    args = parser.parse_args()
    manifest = json.loads((args.analysis / "manifest.json").read_text(encoding="utf-8"))
    before = {name: digest(args.analysis / name) for name in FILES}
    if any(h != manifest["outputs"][name] for name, h in before.items()):
        raise ValueError("Sealed results, plot data, or global figure hash mismatch")
    with (args.analysis / "ramachandran-data.csv").open(newline="", encoding="utf-8") as handle:
        rows = [dict(row, point=(float(row["phi_deg"]), float(row["psi_deg"])))
                for row in csv.DictReader(handle) if row["phi_deg"] and row["psi_deg"]]
    args.output.mkdir()
    counts = render(rows, args.output)
    if counts[0] != len(rows) or "B2" not in {r["label"] for r in rows if inside(r, GLOBAL)}:
        raise ValueError("Global plot does not retain the complete sealed observations")
    after = {name: digest(args.analysis / name) for name in FILES}
    if after != before:
        raise ValueError("Sealed source bytes changed during rendering")
    outputs = {name: digest(args.output / name) for name in ("ramachandran-detail.svg", "ramachandran-detail.png")}
    record = dict(inputs_sha256=before, input_bytes_reverified=True, matplotlib=matplotlib.__version__,
                  global_bounds_deg=GLOBAL, magnified_bounds_deg=ZOOM, observations_per_panel=counts,
                  observation_labels=[r["label"] for r in rows],
                  magnified_labels=[r["label"] for r in rows if inside(r, ZOOM)], png_dpi=350,
                  script_sha256=digest(Path(__file__)), outputs_sha256=outputs)
    (args.output / "figure-refinement.json").write_bytes((json.dumps(record, indent=2) + "\n").encode())
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
