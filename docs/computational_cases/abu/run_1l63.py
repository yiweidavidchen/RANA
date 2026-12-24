"""Run the research-only Abu grid comparison on pinned 1L63 chain A."""
from argparse import ArgumentParser
from dataclasses import asdict
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import pandas as pd

from ncaa_site_rec import __version__
from ncaa_site_rec.features.aba import ABA_TEMPLATE
from ncaa_site_rec.features.aba_scoring import INTERNAL_FILTER, RESIDUE_KEYS, scan_aba_sites
from ncaa_site_rec.io.run_metadata import sha256_file
from ncaa_site_rec.io.structure import pdb_to_atom_table


ROOT = Path(__file__).resolve().parents[3]
PDB_SHA256 = "dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825"
CHAIN = "A"
STEPS = {"coarse": 30, "fine": 10, "reference": 1}
MINIMUM_TOLERANCE_A2 = 1e-10
NEAR_ZERO_TOLERANCE_A2 = 1e-6


def distribution(values: pd.Series) -> dict:
    """Summarize finite values using the default linear quantile interpolation."""
    values = values.dropna()
    if values.empty:
        return {"count": 0}
    return {
        "count": len(values), "mean": float(values.mean()),
        **{name: float(values.quantile(q)) for name, q in (
            ("min", 0), ("p25", .25), ("median", .5), ("p75", .75), ("max", 1)
        )},
    }


def summarize(sites: pd.DataFrame, states: pd.DataFrame, elapsed: float) -> dict:
    complete = sites.loc[sites.status.eq("complete")]
    minima = complete.min_steric_score
    ties = minima.value_counts()
    per_conformer = states.merge(complete[RESIDUE_KEYS], on=RESIDUE_KEYS, validate="many_to_one")
    return {
        "site_status": {s: int(sites.status.eq(s).sum()) for s in ("complete", "incomplete", "failed")},
        "expected_conformer_evaluations": int(sites.n_conformers_expected.sum()),
        "attempted_conformer_evaluations": len(states),
        "valid_conformer_evaluations": int(sites.n_conformers_scored.sum()),
        "elapsed_seconds": elapsed,
        "site_minimum_a2": distribution(minima),
        "site_mean_a2": distribution(complete.mean_steric_score),
        "site_median_a2": distribution(complete.median_steric_score),
        "conformer_score_a2_complete_sites": distribution(per_conformer.steric_score),
        "exact_zero_minima": int(minima.eq(0).sum()),
        "positive_near_zero_minima": int((minima.gt(0) & minima.le(NEAR_ZERO_TOLERANCE_A2)).sum()),
        "tied_rank_groups": int(ties.gt(1).sum()),
        "sites_in_tied_rank_groups": int(ties[ties.gt(1)].sum()),
        "largest_rank_tie": int(ties.max()) if len(ties) else 0,
    }


def compare(old: tuple, new: tuple, coarser: str, finer: str) -> tuple[dict, pd.DataFrame]:
    old_sites, old_states = old
    new_sites, new_states = new
    shared = old_states.merge(
        new_states, on=RESIDUE_KEYS + ["conformer_id"], how="left",
        validate="one_to_one", suffixes=("_old", "_new"), indicator=True,
    )
    both_valid = shared.steric_score_old.notna() & shared.steric_score_new.notna()
    mismatches = shared.loc[both_valid, "steric_score_old"].ne(shared.loc[both_valid, "steric_score_new"])
    if shared._merge.ne("both").any() or mismatches.any():
        raise ValueError(f"Shared conformer identity or score mismatch for {coarser}/{finer}")

    columns = RESIDUE_KEYS + ["status", "min_steric_score", "steric_rank", "best_conformer_id"]
    paired = old_sites[columns].merge(new_sites[columns], on=RESIDUE_KEYS, how="outer",
                                      validate="one_to_one", suffixes=("_coarser", "_finer"), indicator=True)
    if paired._merge.ne("both").any():
        raise ValueError(f"Different site coverage for {coarser}/{finer}")
    paired = paired.drop(columns="_merge").assign(coarser=coarser, finer=finer)
    complete = paired.status_coarser.eq("complete") & paired.status_finer.eq("complete")
    paired["minimum_delta_a2"] = (paired.min_steric_score_finer - paired.min_steric_score_coarser).where(complete)
    paired["rank_delta"] = (paired.steric_rank_finer - paired.steric_rank_coarser).where(complete)
    delta = paired.loc[complete, "minimum_delta_a2"]
    rank_delta = paired.loc[complete, "rank_delta"]
    if delta.gt(MINIMUM_TOLERANCE_A2).any():
        raise ValueError(f"Nested minimum bound violated for {coarser}/{finer}")
    return {
        "paired_complete_sites": int(complete.sum()),
        "shared_valid_scores_identical": int(both_valid.sum()),
        "minimum_delta_a2": distribution(delta),
        "minima_decreased_beyond_tolerance": int(delta.lt(-MINIMUM_TOLERANCE_A2).sum()),
        "minima_within_tolerance": int(delta.abs().le(MINIMUM_TOLERANCE_A2).sum()),
        "sites_with_changed_rank": int(rank_delta.ne(0).sum()),
        "max_absolute_rank_change": float(rank_delta.abs().max()) if len(rank_delta) else None,
        "sites_with_changed_best_conformer": int(
            paired.loc[complete, "best_conformer_id_coarser"].ne(paired.loc[complete, "best_conformer_id_finer"]).sum()
        ),
    }, paired


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--pdb", type=Path, default=ROOT / "data/raw/1L63.pdb")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    pdb, output = args.pdb.resolve(), args.output.resolve()
    if sha256_file(pdb) != PDB_SHA256:
        raise ValueError("Input bytes differ from the pinned 1L63 PDB")
    output.mkdir(parents=True)
    started = perf_counter()
    atoms = pdb_to_atom_table(pdb)
    runs, grids = {}, {}
    summary = {"near_zero_tolerance_a2": NEAR_ZERO_TOLERANCE_A2,
               "minimum_tolerance_a2": MINIMUM_TOLERANCE_A2, "grids": {}, "comparisons": {}}

    for resolution, step in STEPS.items():
        grid_start = perf_counter()
        sites, states, library = scan_aba_sites(atoms, CHAIN, resolution)
        elapsed = perf_counter() - grid_start
        runs[resolution] = sites, states
        summary["grids"][resolution] = summarize(sites, states, elapsed)
        grids[resolution] = {
            "spacing_deg": step,
            "ordered_conformers": [{"id": c.id, "chi1_deg": c.chi1_deg} for c in library],
        }

    pairs = []
    for coarser, finer in (("coarse", "fine"), ("fine", "reference"), ("coarse", "reference")):
        comparison, paired = compare(runs[coarser], runs[finer], coarser, finer)
        summary["comparisons"][f"{coarser}_to_{finer}"] = comparison
        pairs.append(paired)

    pd.concat([sites.assign(resolution=grid) for grid, (sites, _) in runs.items()],
              ignore_index=True).to_csv(output / "sites.csv", index=False)
    pd.concat([states.assign(resolution=grid) for grid, (_, states) in runs.items()],
              ignore_index=True).to_csv(output / "conformers.csv", index=False)
    pd.concat(pairs, ignore_index=True).to_csv(output / "paired_sites.csv", index=False)
    summary["elapsed_seconds_total"] = perf_counter() - started
    (output / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")

    sources = sorted((ROOT / "ncaa_site_rec").rglob("*.py")) + [Path(__file__).resolve()]
    metadata = {
        "input": {"path": str(pdb), "sha256": PDB_SHA256, "chain": CHAIN},
        "template": {**asdict(ABA_TEMPLATE), "coordinates": "CCD ideal free-amino-acid geometry"},
        "software": {
            "rana": __version__, "python": platform.python_version(), "platform": platform.platform(),
            **{name: version(name) for name in ("numpy", "pandas", "biopython", "rdkit")},
            "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
            "git_status": subprocess.check_output(
                ["git", "--no-optional-locks", "status", "--porcelain", "--untracked-files=all"],
                cwd=ROOT, text=True,
            ).splitlines(),
            "source_sha256": {p.relative_to(ROOT).as_posix(): sha256_file(p) for p in sources},
        },
        "sampling": {"policy": "aba-chi1-uniform-v1", "periodic_interval_deg": "[-180, 180)",
                     "deduplication": "none", "seed": None, "grids": grids},
        "scoring": {
            "policy": "aba-heavy-atom-overlap-v1", "units": "angstrom squared",
            "formula": "sum(max(0, radius_i + radius_j - distance_ij)**2)",
            "radii_angstrom": {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80},
            "scored_atoms": list(ABA_TEMPLATE.sidechain_heavy),
            "environment": "first PDB model; standard protein residues across supplied chains; exclude H and D",
            "target_environment_atoms": ["N", "C", "O", "OXT"],
            "pair_exclusions": ["CB to target N", "CB to target C"],
            "internal_filter": INTERNAL_FILTER, "eligible_internal_pairs": 0,
            "ranking": "complete sites only; ascending minimum; exact ties share minimum rank",
            "best_conformer_tie_break": "first in ascending grid order",
            "classification": "unconfigured",
        },
        "outputs_sha256": {p.name: sha256_file(p) for p in sorted(output.iterdir())},
    }
    (output / "run.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(output / "summary.json")


if __name__ == "__main__":
    main()
