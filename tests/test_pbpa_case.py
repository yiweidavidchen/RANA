"""Finite-case bookkeeping; no extra protein scans or parameter search."""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


@pytest.fixture
def case():
    path=Path(__file__).resolve().parents[1]/"docs/computational_cases/pbpa/run_case.py"
    spec=importlib.util.spec_from_file_location("pbpa_case_runner",path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def frame(values):
    count=len(values)
    return pd.DataFrame({"chain":["A"]*count,"residue_number":range(1,count+1),
                         "insertion_code":[""]*count,"residue_name":["ALA"]*count,
                         "status":["scored"]*count,"reason":[""]*count,
                         "n_conformers_scored":[48]*count,"min_steric_score":values,
                         "mean_steric_score":values,"median_steric_score":values,
                         "steric_rank":pd.Series(values).rank(method="min"),"rsa_rank":[1]*count,
                         "best_conformer_id":["G0074"]*count})


def test_inclusive_top_retains_boundary_ties_and_failed_rows(case):
    data=frame([0.]*11+[1.])
    assert len(case.inclusive_top(data))==11
    data.loc[0,"status"]="failed"
    assert len(case.inclusive_top(data))==10
    data["status"]="failed"
    assert case.inclusive_top(data).empty


def test_paired_minimum_tolerance_and_unchanged_ranks(case,tmp_path):
    coarse=frame([1.,2.,3.]); fine=frame([1.+5e-11,1.5,3.])
    result=case.compare(coarse,fine,tmp_path)
    assert result["minimum_decreased_beyond_tolerance"]==1
    assert result["minimum_unchanged_within_tolerance"]==2
    assert result["minimum_bound_violations"]==[]
    assert len(pd.read_csv(tmp_path/"site_comparison.csv"))==3
    fine.loc[0,"min_steric_score"]=1.+2e-10
    with pytest.raises(ValueError,match="Nested minimum"):
        case.compare(coarse,fine,tmp_path)


def test_compare_preserves_unscored_identity_and_rejects_missing_site(case,tmp_path):
    coarse=frame([1.,2.]); fine=frame([.5,2.])
    for table in (coarse,fine):
        table.loc[1,"status"]="failed"
        table.loc[1,"reason"]="incomplete_conformer_scoring"
        table.loc[1,"min_steric_score"]=np.nan
    result=case.compare(coarse,fine,tmp_path)
    assert result["paired_sites"]==2 and result["common_complete_sites"]==1
    with pytest.raises(ValueError,match="coverage identities"):
        case.compare(coarse,fine.iloc[:1],tmp_path)


def test_source_guard_excludes_prose_and_head_but_protects_active_source(case,tmp_path):
    for name in case.ACTIVE:
        path=tmp_path/"ncaa_site_rec"/name
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_bytes(b"# source\r\nvalue = 1\r\n")
    expected={"active_source_text_sha256":case.source_hashes(tmp_path)}
    (tmp_path/"README.md").write_text("updated prose")
    (tmp_path/"HEAD").write_text("a different documentation-only commit")
    case.check_frozen_source(tmp_path,expected)
    (tmp_path/"ncaa_site_rec/cli.py").write_text("# source\nvalue = 1\n")
    case.check_frozen_source(tmp_path,expected)  # line-ending normalization
    (tmp_path/"ncaa_site_rec/cli.py").write_text("# changed execution\n")
    with pytest.raises(ValueError,match="Active execution source"):
        case.check_frozen_source(tmp_path,expected)


def test_output_validation_rejects_implicit_fraction(case,tmp_path):
    pdb=tmp_path/"small.pdb"; pdb.write_text("input fixture")
    data=frame([1.])
    data["n_conformers_expected"]=48; data["n_rotamers"]=48
    data["low_clash_fraction"]=np.nan; data["rotamer_robustness_rank"]=np.nan
    data["candidate_tier"]="not_classified"; data["classification_status"]="not_configured"
    csv=tmp_path/"scan.csv"; data.to_csv(csv,index=False)
    metadata={"input":{"pdb_sha256":case.sha(pdb)},"output":{"csv_sha256":case.sha(csv)},
              "configuration":{"low_clash_threshold":None,"favorable_fraction":None},
              "classification_policy":{"cutoff":None,"favorable_fraction":None,"fraction_defined":False,"tiers_configured":False},
              "sampling":{"policy_version":"pbpa-fixed-grid-v1","retained":48},
              "results":{"status_counts":{"scored":1}}}
    path=tmp_path/"metadata.json"; path.write_text(json.dumps(metadata))
    case.check_output(csv,path,pdb,1,48)
    data["low_clash_fraction"]=.5; data.to_csv(csv,index=False)
    with pytest.raises(ValueError,match="Unconfigured fraction"):
        case.check_output(csv,path,pdb,1,48)


@pytest.mark.parametrize("status,reason",[("failed","incomplete_conformer_scoring"),
                                          ("skipped","incomplete_backbone")])
@pytest.mark.parametrize("cli_exit", [0, 1])
def test_fixed_case_non_scored_output_records_failed_coverage(
    case, tmp_path, monkeypatch, capsys, status, reason, cli_exit
):
    import subprocess
    import sys

    for name in (*case.ACTIVE, "data/ncaa/PBF.cif"):
        path = tmp_path / "ncaa_site_rec" / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("synthetic source")
    pdb = tmp_path / "1L63.pdb"
    pdb.write_text("synthetic input")
    out = tmp_path / "result"
    data=frame([1.,2.])
    data.loc[1,"status"]=status
    data.loc[1,"reason"]=reason
    data.loc[1,["min_steric_score","mean_steric_score","median_steric_score","steric_rank"]]=np.nan
    if cli_exit:
        data.loc[0, ["status", "reason"]] = [status, reason]
    scored = data.status.eq("scored")
    data["n_conformers_expected"] = 48
    data["n_rotamers"] = 48
    data.loc[~scored, "n_conformers_scored"] = 0
    data["low_clash_fraction"] = np.nan
    data["rotamer_robustness_rank"] = np.nan
    data["candidate_tier"] = np.where(scored, "not_classified", "not_evaluated")
    data["classification_status"] = np.where(scored, "not_configured", "not_scored")
    original = data.to_csv(index=False)

    def synthetic_cli(command, **kwargs):
        csv = Path(command[-1])
        csv.write_bytes(original.encode("utf-8"))
        metadata = {
            "input": {"pdb_sha256": case.sha(pdb)},
            "output": {"csv_sha256": case.sha(csv)},
            "configuration": {"low_clash_threshold": None, "favorable_fraction": None},
            "classification_policy": {"cutoff": None, "favorable_fraction": None,
                                      "fraction_defined": False, "tiers_configured": False},
            "sampling": {"policy_version": "pbpa-fixed-grid-v1", "resolution": "coarse",
                         "raw": 192, "internal_rejected": 0, "duplicates": 144,
                         "retained": 48, "coordinate_sha256": "fixture"},
            "results": {"status_counts": data.status.value_counts().to_dict()},
        }
        csv.with_suffix(".metadata.json").write_text(json.dumps(metadata))
        return subprocess.CompletedProcess(command, cli_exit, "", "synthetic diagnostic")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(case, "ROOT", tmp_path)
    monkeypatch.setattr(case, "INPUTS", {"1L63": case.sha(pdb)})
    monkeypatch.setattr(case, "JOBS", (("1L63", "coarse", 2, 48),))
    monkeypatch.setattr(subprocess, "check_output", lambda *args, **kwargs: "fixture-ref")
    monkeypatch.setattr(subprocess, "run", synthetic_cli)
    monkeypatch.setattr(sys, "argv", ["run_case.py", "--input-dir", str(tmp_path), "--output", str(out)])
    assert case.main() == 1
    assert "coverage check failed" in capsys.readouterr().err
    saved=json.loads((out/"run.json").read_text())
    assert saved["status"]=="coverage_failed" and "completed_utc" not in saved
    assert "Uncommitted implementation" not in saved["note"]
    coverage=saved["jobs"]["1l63_coarse"]["coverage_check"]
    assert coverage["status"]=="failed" and coverage["scored_sites"]==int(scored.sum())
    assert coverage["unscored_sites"] == data.loc[~scored, case.KEYS + ["status", "reason"]].to_dict("records")
    assert (out/"1l63_coarse.csv").read_bytes() == original.encode("utf-8")
    assert not (out/"comparison.json").exists()


def test_fixed_case_all_scored_output_passes_coverage(case,tmp_path):
    run={"status":"running","jobs":{"synthetic":{"returncode":0}}}
    assert case.check_scored_coverage(run,"synthetic",frame([1.,2.]),2,tmp_path)
    assert run["jobs"]["synthetic"]["coverage_check"]=={
        "status":"passed","expected_sites":2,"observed_sites":2,"scored_sites":2,"unscored_sites":[]}
    assert run["status"]=="running"  # final completion follows comparison, not this one job
