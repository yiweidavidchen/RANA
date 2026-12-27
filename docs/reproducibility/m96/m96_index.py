"""Index completed M9.6 verification artifacts and export a compact case table."""

import argparse
import csv
from pathlib import Path

from m96_capture import atomic_json, digest, hashes
from m96_compare import read_json


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("scratch",type=Path)
    opts=cli.parse_args()
    out=opts.scratch.resolve()
    primary=read_json(out/"comparison.json")
    controls=read_json(out/"control-verification.json")
    assert not primary["totals"]["missing_cases"] and not primary["totals"]["failed_checks"]
    assert not primary["totals"]["mismatch_count"] and not controls["failed_cases"]
    assert not any(controls["failed_assertions"].values())
    cases={**primary["cases"],**controls["additional_cases"]}
    columns=("case","matrix","site_rows","ordered_scores","metrics","mismatch_count","max_absolute",
             "max_relative_nonzero_baseline","baseline_seconds","candidate_seconds","baseline_csv_sha256",
             "candidate_csv_sha256")
    with (out/"case-summary.csv").open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream,columns)
        writer.writeheader()
        for name, case in sorted(cases.items()):
            coverage=(case["coverage"] or [{}])[0]
            metrics=list(case["metrics"].values())
            writer.writerow(dict(case=name,matrix="frozen" if name in primary["cases"] else "supplemental_identity",
                site_rows=coverage.get("sites"),ordered_scores=coverage.get("scores"),metrics=len(metrics),
                mismatch_count=sum(m["mismatch_count"] for m in metrics),
                max_absolute=max((m["maximum_absolute"] for m in metrics if "maximum_absolute" in m), default=None),
                max_relative_nonzero_baseline=max((m["maximum_relative_nonzero_baseline"] for m in metrics
                                                   if "maximum_relative_nonzero_baseline" in m),default=None),
                baseline_seconds=case["seconds"]["baseline"],candidate_seconds=case["seconds"]["candidate"],
                baseline_csv_sha256=case["artifacts_sha256"]["baseline"].get("result.csv"),
                candidate_csv_sha256=case["artifacts_sha256"]["candidate"].get("result.csv")))
    records=("matrix/preflight.json","identity-verified/preflight.json","comparison.json","comparison.csv",
             "case-summary.csv","control-verification.json","formal-durations.csv","verification.json",
             "formal/baseline/execution.json","formal/candidate/execution.json","protected-preflight.txt",
             "protected-postflight.txt","packaging/toolchain.json","packaging/baseline/verification.json",
             "packaging/candidate/verification.json")
    packages={}
    for side in ("baseline","candidate"):
        work=out/"packaging"/side
        seal=read_json(work/"verification.json")
        current=hashes(work)
        del current["verification.json"]
        assert seal["artifact_sha256"] == current
        packages[side] = seal["archive_sha256"]
    atomic_json(out/"output-index.json",dict(sha256={name:digest(out/name) for name in records},
        packages=packages,checks=dict(paired_cases=len(cases),metrics=sum(len(case["metrics"]) for case in cases.values()),
                                      mismatches=0)))


if __name__=="__main__":
    main()

