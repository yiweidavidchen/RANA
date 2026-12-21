"""Reproduce the finite M7 pBpA case through the production CLI.

Run from the repository root. Inputs are public, hash-pinned, unmodified PDBs.
Outputs must use a new directory; historical evidence is never overwritten.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
from importlib.metadata import version
import json
import platform
from pathlib import Path
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
INPUTS = {
    "1L63": "dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825",
    "7RSA": "d8d8a22d3260fb1c72a805d9f8a6affcc496ec65c8aadcb4d7ea8dccf6c63b5f",
}
KEYS = ["chain", "residue_number", "insertion_code", "residue_name"]
JOBS = (("1L63", "coarse", 162, 48), ("1L63", "fine", 162, 384), ("7RSA", "coarse", 124, 48))
ACTIVE = ("__init__.py", "cli.py", "features/chemistry.py", "features/pbpa.py", "features/pazf.py",
          "features/geometry.py", "features/structural.py", "features/asa_reference.py",
          "features/site_scan.py", "features/site_features.py", "features/site_ranking.py",
          "io/structure.py", "io/run_metadata.py")
MINIMUM_TOLERANCE_A2 = 1e-10


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_hashes(root: Path) -> dict[str, str]:
    """Normalize text line endings; exclude prose, HEAD and inactive scaffolding."""
    return {name: hashlib.sha256((root/"ncaa_site_rec"/name).read_text(encoding="utf-8").encode()).hexdigest()
            for name in ACTIVE}


def check_frozen_source(root: Path, expected: dict) -> None:
    if source_hashes(root) != expected["active_source_text_sha256"]:
        raise ValueError("Active execution source differs from the frozen run; do not backfill its hashes")


def write_json(path: Path, value: dict) -> None:
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n", encoding="utf-8")


def inclusive_top(frame: pd.DataFrame, k: int = 10) -> pd.DataFrame:
    """Use the kth score boundary and retain every exact tie, not k rows."""
    scored = frame.loc[frame.status.eq("scored")]
    if scored.empty:
        return scored.copy()
    values = scored.min_steric_score
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite score at a supposedly complete site")
    cutoff = values.sort_values().iloc[min(k, len(values))-1]
    return scored.loc[values <= cutoff].sort_values(KEYS)


def check_output(csv: Path, metadata_path: Path, pdb: Path, count: int, n_conformers: int) -> tuple[pd.DataFrame, dict]:
    frame = pd.read_csv(csv, keep_default_na=False)
    meta = json.loads(metadata_path.read_text(encoding="utf-8"))
    if len(frame) != count or frame.duplicated(KEYS).any():
        raise ValueError("Unexpected site coverage or duplicate residue identity")
    ordered = frame.sort_values(KEYS).reset_index(drop=True)
    if frame[KEYS].to_dict("records") != ordered[KEYS].to_dict("records"):
        raise ValueError("Residue row order changed")
    if not frame.status.isin(["scored", "failed", "skipped"]).all():
        raise ValueError("Unknown scoring status")
    scored = frame.status.eq("scored")
    for col in ("n_conformers_expected", "n_conformers_scored", "n_rotamers"):
        if not frame.loc[scored, col].eq(n_conformers).all():
            raise ValueError("Incomplete scored conformer set")
    for col in ("min_steric_score", "mean_steric_score", "median_steric_score", "steric_rank", "rsa_rank"):
        if not np.isfinite(pd.to_numeric(frame.loc[scored, col])).all():
            raise ValueError("Missing complete-site statistics/ranks")
    if not frame.loc[scored, "reason"].eq("").all():
        raise ValueError("Scored site carries a failure diagnostic")
    if not frame.loc[~scored, "reason"].ne("").all():
        raise ValueError("Unscored site lost its diagnostic")
    for col in ("low_clash_fraction", "rotamer_robustness_rank"):
        if not frame[col].eq("").all():
            raise ValueError("Unconfigured fraction/rank was produced")
    if not frame.loc[scored, "candidate_tier"].eq("not_classified").all() or not frame.loc[scored, "classification_status"].eq("not_configured").all():
        raise ValueError("Unconfigured geometric classification was produced")
    if meta["input"]["pdb_sha256"] != sha(pdb) or meta["output"]["csv_sha256"] != sha(csv):
        raise ValueError("Input/output provenance mismatch")
    if meta["configuration"]["low_clash_threshold"] is not None or meta["configuration"]["favorable_fraction"] is not None:
        raise ValueError("Classification parameters must remain unset")
    if meta["classification_policy"] != {"cutoff":None, "favorable_fraction":None, "fraction_defined":False, "tiers_configured":False}:
        raise ValueError("Unexpected classification policy")
    if meta["sampling"]["policy_version"] != "pbpa-fixed-grid-v1" or meta["sampling"]["retained"] != n_conformers:
        raise ValueError("Unexpected sampling policy")
    if meta["results"]["status_counts"] != frame.status.value_counts().to_dict():
        raise ValueError("Metadata/CSV status counts differ")
    return frame, meta


def check_scored_coverage(run: dict, label: str, frame: pd.DataFrame, expected: int, out: Path) -> bool:
    """Keep diagnostic rows, but never call a partially scored fixed case complete."""
    scored = frame.status.eq("scored")
    passed = len(frame) == expected and int(scored.sum()) == expected
    run["jobs"][label]["coverage_check"] = {
        "status": "passed" if passed else "failed", "expected_sites": expected,
        "observed_sites": len(frame), "scored_sites": int(scored.sum()),
        "unscored_sites": frame.loc[~scored, KEYS+["status", "reason"]].to_dict("records"),
    }
    if not passed:
        run.update(status="coverage_failed", failed_job=label,
                   finished_utc=datetime.now(timezone.utc).isoformat())
        write_json(out/"run.json", run)
        print(f"Fixed-case coverage check failed: {label}. See the saved diagnostics and run record.",
              file=sys.stderr)
    return passed


def compare(coarse: pd.DataFrame, fine: pd.DataFrame, out: Path) -> dict:
    """Pair all residues first; describe only complete common-site rank changes."""
    fields = KEYS + ["status", "reason", "n_conformers_scored", "min_steric_score", "mean_steric_score",
                     "median_steric_score", "steric_rank", "rsa_rank", "best_conformer_id"]
    paired = coarse[fields].merge(fine[fields], on=KEYS, how="outer", validate="one_to_one",
                                 suffixes=("_coarse", "_fine"), indicator=True)
    if not paired._merge.eq("both").all():
        raise ValueError("Coarse/fine coverage identities differ")
    complete = paired.status_coarse.eq("scored") & paired.status_fine.eq("scored")
    for label in ("coarse", "fine"):
        for field in ("min_steric_score", "mean_steric_score", "median_steric_score", "steric_rank", "rsa_rank"):
            paired[f"{field}_{label}"] = pd.to_numeric(paired[f"{field}_{label}"], errors="coerce")
    paired["minimum_change_A2"] = paired.min_steric_score_fine-paired.min_steric_score_coarse
    paired["steric_rank_change"] = paired.steric_rank_fine-paired.steric_rank_coarse
    delta = paired.loc[complete, "minimum_change_A2"]
    violations = paired.loc[complete & paired.minimum_change_A2.gt(MINIMUM_TOLERANCE_A2), KEYS].to_dict("records")
    if violations:
        raise ValueError(f"Nested minimum bound failed: {violations}")
    paired.drop(columns="_merge").sort_values(KEYS).to_csv(out/"site_comparison.csv", index=False)
    tops = {}
    top_rows = []
    for label, frame in (("coarse", coarse), ("fine", fine)):
        top = inclusive_top(frame)
        tops[label] = {tuple(row) for row in top[KEYS].itertuples(index=False, name=None)}
        for row in top.itertuples(index=False):
            top_rows.append({"sampling":label, **{key:getattr(row,key) for key in KEYS},
                             "min_steric_score":float(row.min_steric_score), "steric_rank":float(row.steric_rank)})
    pd.DataFrame(top_rows).to_csv(out/"inclusive_top10.csv", index=False)
    x = paired.loc[complete,"min_steric_score_coarse"].rank(method="average")
    y = paired.loc[complete,"min_steric_score_fine"].rank(method="average")
    rho = float(np.corrcoef(x,y)[0,1]) if len(x)>1 and np.ptp(x)>0 and np.ptp(y)>0 else None
    return {"common_complete_sites":int(complete.sum()), "paired_sites":len(paired),
            "minimum_tolerance_A2":MINIMUM_TOLERANCE_A2, "minimum_bound_violations":violations,
            "minimum_decreased_beyond_tolerance":int((delta < -MINIMUM_TOLERANCE_A2).sum()),
            "minimum_unchanged_within_tolerance":int((delta.abs() <= MINIMUM_TOLERANCE_A2).sum()),
            "largest_minimum_decrease_A2":float(-delta.min()), "median_minimum_change_A2":float(delta.median()),
            "steric_rank_changed_sites":int(paired.loc[complete,"steric_rank_change"].ne(0).sum()),
            "steric_score_spearman_average_ties":rho,
            "inclusive_top10": {"coarse_count":len(tops["coarse"]), "fine_count":len(tops["fine"]),
                                "shared_count":len(tops["coarse"] & tops["fine"]),
                                "coarse_only":[list(k) for k in sorted(tops["coarse"]-tops["fine"])],
                                "fine_only":[list(k) for k in sorted(tops["fine"]-tops["coarse"])]}}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=Path("data/raw"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--verify-against", type=Path, help="Optional frozen run.json; checks active source, not prose or HEAD")
    args = parser.parse_args()
    if Path.cwd().resolve() != ROOT:
        raise ValueError("Run from the repository root")
    if args.output.exists():
        raise FileExistsError("Use a new output directory; never overwrite a historical run")
    if args.verify_against:
        check_frozen_source(ROOT, json.loads(args.verify_against.read_text()))
    for pdb, expected in INPUTS.items():
        if sha(args.input_dir/f"{pdb}.pdb") != expected:
            raise ValueError(f"{pdb} input SHA-256 differs from the pinned public input")
    args.output.mkdir(parents=True)
    snapshot = args.output/"executed_sources"
    for name in ACTIVE:
        target = snapshot/"ncaa_site_rec"/name
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(ROOT/"ncaa_site_rec"/name, target)
    shutil.copyfile(__file__, snapshot/"run_case.py")
    resource = Path("ncaa_site_rec/data/ncaa/PBF.cif")
    shutil.copyfile(resource, snapshot/"PBF.cif")
    run = {"status":"running", "started_utc":datetime.now(timezone.utc).isoformat(),
           "base_git_commit":subprocess.check_output(["git","rev-parse","HEAD"],text=True).strip(),
           "active_source_text_sha256":source_hashes(ROOT), "runner_sha256":sha(Path(__file__)),
           "package_version":(ROOT/"ncaa_site_rec/__init__.py").read_text().strip(),
           "versions":{"python":platform.python_version(), **{name:version(name) for name in ("numpy","pandas","biopython","rdkit")}},
           "inputs":{pdb:{"url":f"https://files.rcsb.org/download/{pdb}.pdb", "sha256":expected} for pdb,expected in INPUTS.items()},
           "template_sha256":sha(resource), "jobs":{}, "classification_parameters":"unset",
           "note":"Executed source snapshots and content hashes identify this run independently of the base Git commit. Prose is not an execution guard."}
    write_json(args.output/"run.json", run)
    frames = {}
    for pdb,resolution,n_sites,n_conformers in JOBS:
        label = f"{pdb.lower()}_{resolution}"
        csv = args.output/f"{label}.csv"
        command = ["-B","-m","ncaa_site_rec.cli","rank","--pdb",str(args.input_dir/f"{pdb}.pdb"),
                   "--chain","A","--ncaa","pbpa","--sampling",resolution,"--output",str(csv)]
        start=time.monotonic()
        process=subprocess.run([sys.executable,*command],capture_output=True,text=True)
        (args.output/f"{label}.stdout.txt").write_text(process.stdout,encoding="utf-8")
        (args.output/f"{label}.stderr.txt").write_text(process.stderr,encoding="utf-8")
        metadata_path=csv.with_suffix(".metadata.json")
        # The production CLI writes diagnostic artifacts and exits 1 when no
        # site scored; inspect those rows so this is recorded as coverage failure.
        diagnostic_exit = process.returncode == 1 and csv.is_file() and metadata_path.is_file()
        if process.returncode != 0 and not diagnostic_exit:
            run.update(status="failed", failed_job=label)
            write_json(args.output/"run.json",run)
            raise RuntimeError(f"Production CLI failed: {label}; inspect saved diagnostics")
        frame,meta=check_output(csv,metadata_path,args.input_dir/f"{pdb}.pdb",n_sites,n_conformers)
        frames[label]=frame
        record={"command":["python",*command], "returncode":process.returncode,"seconds":time.monotonic()-start,
                "rows":len(frame),"status_counts":frame.status.value_counts().to_dict(),
                "diagnostic_counts":frame.reason.value_counts().to_dict(),"actual_scored_conformer_counts":sorted(frame.n_conformers_scored.unique().tolist()),
                "sampling":{k:meta["sampling"][k] for k in ("policy_version","resolution","raw","internal_rejected","duplicates","retained","coordinate_sha256")},
                "csv_sha256":sha(csv),"metadata_sha256":sha(metadata_path), "output_csv":csv.name,"metadata":metadata_path.name}
        run["jobs"][label]=record
        if not check_scored_coverage(run, label, frame, n_sites, args.output):
            return 1
        if process.returncode != 0:
            run.update(status="failed", failed_job=label)
            write_json(args.output/"run.json", run)
            raise RuntimeError(f"Production CLI exited nonzero despite complete coverage: {label}")
        write_json(args.output/"run.json",run)
        print(json.dumps({"job":label,**{k:record[k] for k in ("rows","status_counts","actual_scored_conformer_counts","seconds")}}),flush=True)
    comparison=compare(frames["1l63_coarse"],frames["1l63_fine"],args.output)
    write_json(args.output/"comparison.json",comparison)
    run.update(status="completed", completed_utc=datetime.now(timezone.utc).isoformat(), comparison=comparison,
               derived_output_sha256={name:sha(args.output/name) for name in ("comparison.json","site_comparison.csv","inclusive_top10.csv")})
    write_json(args.output/"run.json",run)
    print(json.dumps(comparison),flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
