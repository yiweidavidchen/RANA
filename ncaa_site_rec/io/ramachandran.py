"""Optional descriptive Ramachandran plot exports for measured PDB backbones."""

from collections import Counter
import csv
import hashlib
import json
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

from .peptide_pdb import PEPTIDE_CN_A, read_pdb_backbone

GLOBAL_BOUNDS = (-180., 180., -180., 180.)
PNG_DPI = 300


def _validate_zoom(zoom: tuple[float, float, float, float] | None) -> None:
    if zoom is None:
        return
    lo_phi, hi_phi, lo_psi, hi_psi = zoom
    if (not all(isfinite(limit) for limit in zoom)
            or not -180 <= lo_phi < hi_phi <= 180
            or not -180 <= lo_psi < hi_psi <= 180):
        raise ValueError("Zoom needs increasing phi and psi bounds inside [-180, 180] degrees.")


def _load_plotting():
    try:
        import matplotlib
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure
        from matplotlib.patches import Rectangle
    except ImportError as exc:
        raise ValueError("Ramachandran plotting requires Matplotlib. Install RANA with the [case-figures] extra.") from exc
    return matplotlib, FigureCanvasAgg, Figure, Rectangle


def export_ramachandran(
    pdb: Path, output: Path, *, model: int | None = None,
    zoom: tuple[float, float, float, float] | None = None, png: bool = False,
) -> dict:
    """Export exact observed angles and unavailable rows plus a global or zoomed figure."""
    _validate_zoom(zoom)
    if pdb.suffix.lower() not in {".pdb", ".ent"}:
        raise ValueError("Ramachandran plotting accepts uncompressed PDB (.pdb or .ent) input.")
    raw = pdb.read_bytes()
    result = read_pdb_backbone(raw.decode("utf-8", errors="replace"), model)
    matplotlib, canvas, figure_type, rectangle = _load_plotting()
    rows = result.rows
    measured = [row for row in rows if row["plotted"]]
    points = [(row["phi_deg"], row["psi_deg"]) for row in measured]
    bounds = [GLOBAL_BOUNDS] + ([zoom] if zoom is not None else [])
    zoom_count = None if zoom is None else sum(
        zoom[0] <= phi <= zoom[1] and zoom[2] <= psi <= zoom[3] for phi, psi in points
    )
    with matplotlib.rc_context({"svg.fonttype": "none", "svg.hashsalt": "rana-observed-backbone-v1"}):
        figure = figure_type(figsize=(6.0 * len(bounds), 5.6), layout="constrained")
        canvas(figure)
        axes = figure.subplots(1, len(bounds), squeeze=False)[0]
        for index, (axis, (x0, x1, y0, y1)) in enumerate(zip(axes, bounds, strict=True)):
            axis.set(xlim=(x0, x1), ylim=(y0, y1), xlabel="φ (°)", ylabel="ψ (°)", aspect="equal")
            axis.grid(alpha=0.25, linewidth=0.6)
            axis.scatter([p[0] for p in points], [p[1] for p in points], s=18, marker="o",
                         color="#16476B", alpha=0.7, zorder=3)
            axis.set_title(f"{'A  ' if zoom else ''}Observed backbone angles · {len(points)}"
                           if index == 0 else f"B  Magnified region · {zoom_count}", loc="left", pad=10)
        axes[0].set_xticks(range(-180, 181, 60))
        axes[0].set_yticks(range(-180, 181, 60))
        if zoom is not None:
            axes[0].add_patch(rectangle((zoom[0], zoom[2]), zoom[1]-zoom[0], zoom[3]-zoom[2],
                                       fill=False, edgecolor="#983E24", linewidth=1.3, linestyle="--", zorder=4))
        output.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=output.parent) as scratch:
            temporary = Path(scratch)
            bundle = [(temporary/"observations.csv", output.parent/f"{output.name}.csv"),
                      (temporary/"figure.svg", output.parent/f"{output.name}.svg")]
            with bundle[0][0].open("w", encoding="utf-8", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            figure.savefig(bundle[1][0], format="svg", metadata={"Date": None})
            if png:
                png_path = temporary/"figure.png"
                figure.savefig(png_path, format="png", dpi=PNG_DPI)
                bundle.append((png_path, output.parent/f"{output.name}.png"))
            metadata = {
                "schema_version": "1.0", "input": str(pdb), "input_sha256": hashlib.sha256(raw).hexdigest(),
                "model": result.model, "model_policy": "explicit MODEL serial or first in file; implicit model is 1",
                "format": "PDB ATOM and HETATM with matching peptide MODRES",
                "connectivity": {
                    "policy": "within PDB record order, chain and TER segment; selected C to next N",
                    "cn_distance_angstrom_inclusive": PEPTIDE_CN_A, "verified_links": result.verified_links,
                },
                "altloc_policy": "finite positive occupancy; highest mean backbone occupancy; lexical ties; blank atoms shared",
                "phi_definition": "C(previous)–N–CA–C", "psi_definition": "N–CA–C–N(next)",
                "angle_units": "degrees", "signed_interval": "[-180, 180)",
                "global_bounds": GLOBAL_BOUNDS, "zoom_bounds": zoom, "n_zoom": zoom_count,
                "n_residues": len(rows), "n_plotted": len(measured), "n_unplottable": len(rows)-len(measured),
                "angle_status_counts": {angle: dict(Counter(row[f"{angle}_status"] for row in rows))
                                        for angle in ("phi", "psi")},
                "matplotlib": matplotlib.__version__, "png_dpi": PNG_DPI if png else None,
                "outputs_sha256": {dest.name: hashlib.sha256(src.read_bytes()).hexdigest() for src, dest in bundle},
            }
            note = temporary/"metadata.json"
            note.write_text(json.dumps(metadata, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
            bundle.append((note, output.parent/f"{output.name}.metadata.json"))
            for src, dest in bundle:
                src.replace(dest)
    return metadata
