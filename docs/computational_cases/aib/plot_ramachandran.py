"""Render the descriptive M9.5 Ramachandran scatter and its source tables."""

import argparse
from collections import defaultdict
import csv
from hashlib import sha256
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

STYLES = {
    "1FEV": ("#ad3c1b", "D", "1FEV · native AIB"),
    "1JOH A": ("#005f63", "o", "1JOH A · native AIB"),
    "1JOH B": ("#005f63", "s", "1JOH B · native AIB"),
    "matched": ("#513a83", "^", "Canonical · matched"),
    "exploratory": ("#513a83", "^", "Canonical · exploratory"),
}


def observation_rows(results):
    rows = []
    for item in results["native_sites"] + results["canonical_sites"]:
        if "backbone" not in item:
            continue
        entry, identity = item["entry"], item["identity"]
        chain, number = identity["author_chain"], identity["author_number"]
        code = {"1FEV": "F", "1RNV": "V", "1RNU": "U", "2RNS": "S"}.get(entry, chain)
        role = item["role"]
        style = (("1JOH " + chain) if entry == "1JOH" else entry) if "canonical" not in role else role.split("_")[0]
        backbone = item["backbone"]
        row = dict(label=f'{code}{number}{identity["insertion"]}', entry=entry, role=role, style=style,
                   model=identity["model"], label_chain=identity["chain"], label_seq=identity["seq"],
                   author_chain=chain, author_number=number, insertion=identity["insertion"], component=identity["comp"])
        for angle in ("phi", "psi", "omega_to_next"):
            obs = backbone[angle]
            row.update({angle+"_deg": obs["degrees"], angle+"_status": obs["status"], angle+"_detail": obs["detail"]})
        rows.append(row)
    return rows


def write_csv(path, rows, headers):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=headers)
        writer.writeheader()
        writer.writerows(rows)


def draw(rows, svg, png):
    """A fixed-axis observation plot and identity key with no modeled densities."""
    plt.rcParams.update({"font.family": "DejaVu Sans", "svg.fonttype": "none", "svg.hashsalt": "RANA-M9.5",
                         "font.size": 10, "axes.linewidth": .8, "axes.labelcolor": "#152b35",
                         "text.color": "#152b35", "xtick.color": "#344c57", "ytick.color": "#344c57"})
    fig = plt.figure(figsize=(10.7, 6.8), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=(1.0, .42), left=.10, right=.98, top=.81, bottom=.17, wspace=.11)
    ax, key_ax = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    ax.set(xlim=(-180, 180), ylim=(-180, 180), aspect="equal",
           xlabel="φ (degrees)", ylabel="ψ (degrees)")
    ax.set_xticks(range(-180, 181, 60))
    ax.set_yticks(range(-180, 181, 60))
    ax.grid(True, color="#dce5e8", lw=.65)
    ax.axhline(0, color="#9cb0b7", linewidth=.8)
    ax.axvline(0, color="#9cb0b7", linewidth=.8)
    for spine in ax.spines.values():
        spine.set_edgecolor("#7d949b")
    key_ax.set_axis_off()
    measured = [r for r in rows if r["phi_deg"] is not None and r["psi_deg"] is not None]
    missing = len(rows) - len(measured)
    fig.text(.10, .945, "Observed backbone conformations", fontsize=22, fontweight="bold")
    fig.text(.10, .895, "Experimental AIB sites and canonical RNase S reference observations", fontsize=11)
    fig.text(.10, .070, f"{len(measured)} plotted sites · {missing} with unavailable φ or ψ reported in a separate table.",
             fontsize=8.5, color="#465c66")
    fig.text(.10, .042, "Deposited coordinates · 1JOH chains A and B are related copies of one construct.",
             fontsize=8.5, color="#465c66")

    by_style = defaultdict(list)
    for row in measured:
        by_style[row["style"]].append(row)
    for style, group in by_style.items():
        color, marker, _ = STYLES[style]
        ax.scatter([row["phi_deg"] for row in group], [row["psi_deg"] for row in group],
                   marker=marker, s=52, facecolors="white" if style in {"1JOH B", "exploratory"} else color,
                   edgecolors=color, linewidths=1.35, zorder=4)
    handles = [Line2D([], [], color=color, marker=marker, ls="", markersize=5.5, label=label,
                      markerfacecolor="white" if style in {"1JOH B", "exploratory"} else color)
               for style, (color, marker, label) in STYLES.items() if style in by_style]
    if handles:
        key_ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(0, 1.05), frameon=False,
                      fontsize=8.5, borderaxespad=0)
    key_ax.text(.01, .80, "Site identity", fontsize=10, weight="bold", transform=key_ax.transAxes)
    for index, row in enumerate(rows):
        color = STYLES[row["style"]][0]
        y = .745 - .045*index
        key_ax.text(.015, y, row["label"], fontsize=8.1, color=color, weight="bold", transform=key_ax.transAxes)
        suffix = " · unavailable" if row["phi_deg"] is None or row["psi_deg"] is None else ""
        key_ax.text(.20, y, f'{row["entry"]} {row["author_chain"]}:{row["author_number"]}{row["insertion"]}{suffix}',
                    fontsize=8.1, transform=key_ax.transAxes)

    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    area = ax.get_window_extent(renderer)
    used = []
    offsets = [(round(radius*x), round(radius*y)) for radius in (11, 20, 32, 45, 60, 76)
               for x, y in ((1, 1), (1, -1), (-1, 1), (-1, -1), (1, 0), (-1, 0), (0, 1), (0, -1))]
    for row in measured:
        color = STYLES[row["style"]][0]
        annotation = ax.annotate(row["label"], (row["phi_deg"], row["psi_deg"]),
                                 xytext=(0, 0), textcoords="offset points", ha="center", va="center",
                                 fontsize=7.3, color=color, zorder=6,
                                 bbox=dict(facecolor="white", edgecolor="none", pad=.45),
                                 arrowprops=dict(arrowstyle="-", color=color, lw=.45, shrinkA=1, shrinkB=3))
        for offset in offsets:
            annotation.set_position(offset)
            annotation.update_positions(renderer)
            box = annotation.get_bbox_patch()
            annotation.update_bbox_position_size(renderer)
            bbox = box.get_window_extent(renderer).expanded(1.12, 1.18)
            if (area.contains(bbox.x0, bbox.y0) and area.contains(bbox.x1, bbox.y1)
                    and all(not prior.overlaps(bbox) for prior in used)):
                used.append(bbox)
                break
    fig.savefig(svg, metadata={"Date": None, "Description": "Measured site observations only"})
    fig.savefig(png, dpi=250)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analysis_directory", type=Path)
    root = parser.parse_args().analysis_directory
    rows = observation_rows(json.loads((root / "results.json").read_text(encoding="utf-8")))
    headers = list(rows[0])
    outputs = ["ramachandran-data.csv", "unavailable-angles.csv", "ramachandran.svg", "ramachandran.png"]
    artifacts = [root / name for name in outputs]
    if any(path.exists() for path in artifacts):
        raise ValueError("Plot artifacts already exist; use a fresh output directory")
    write_csv(artifacts[0], rows, headers)
    write_csv(artifacts[1], [r for r in rows if r["phi_deg"] is None or r["psi_deg"] is None], headers)
    draw(rows, *artifacts[2:])
    (root / "plot_provenance.json").write_text(json.dumps({
        "matplotlib": matplotlib.__version__, "axes_deg": [-180, 180],
        "results_sha256": sha256((root / "results.json").read_bytes()).hexdigest(),
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "outputs": {p.name: sha256(p.read_bytes()).hexdigest() for p in artifacts},
    }, indent=2) + "\n", encoding="utf-8")
