"""Reseal prior evidence read-only and index M9.7 verification outputs."""
import argparse
import csv
import json
from pathlib import Path
import sys
from xml.etree import ElementTree


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("repo","prior","work"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--prior-only",action="store_true")
    args=parser.parse_args()
    prior,work,repo=(p.resolve() for p in (args.prior,args.work,args.repo))
    sys.path.insert(0,str(repo/"docs/reproducibility/m96"))
    from m96_capture import atomic_json,digest,git,hashes
    from m96_compare import read_json

    archived=read_json(prior/"output-index.json")
    checked={}
    def verify(root,claim):
        for rel,sha in claim.items():
            path=root/rel
            assert digest(path)==sha, path
        checked[str(root)]=len(claim)

    verify(prior,archived["sha256"])
    for report,case_field,directory in (("comparison.json","cases","matrix"),
                                         ("control-verification.json","additional_cases","identity-verified")):
        for name,case in read_json(prior/report)[case_field].items():
            for label,entries in case["artifacts_sha256"].items():
                verify(prior/directory/label/name,entries)
    for items in read_json(prior/"verification.json")["evidence"].values():
        for entry in items:
            if entry["result"]=="match":
                path=Path(entry["path"])
                assert digest(path)==entry["expected"],path
                checked[str(path)]=1
    for label in ("baseline","candidate"):
        package=prior/"packaging"/label
        verify(package,read_json(package/"verification.json")["artifact_sha256"])
    guards=("docs/computational_cases/aib","docs/computational_cases/abu","docs/computational_cases/pbpa",
            "docs/reproducibility/m96","docs/reproducibility/run_m86.py","docs/reproducibility/m9_baseline_protocol.md")
    assert not git(repo,"diff","--name-only","HEAD","--",*guards)
    before=(work/"protected-preflight.txt").read_text(encoding="utf-8").strip()
    after=(work/"protected-postflight.txt").read_text(encoding="utf-8").strip()
    assert after.replace("45bb05d9ae4cfefb4b948dd5f8c1748f6c577860","7b66f0a9f2fee6e8f21fde041f25aa58377a42ca")==before
    if args.prior_only:
        atomic_json(work/"prior-integrity.json",dict(prior_checked=checked,prior_index_sha256=digest(prior/"output-index.json")))
        print(f"Verified {sum(checked.values())} archived entries")
        return

    formal=read_json(work/"formal/execution.json")
    assert formal["exit"]==0
    verify(work/"formal",formal["outputs"])
    junit=ElementTree.parse(work/"formal/pytest.xml")
    suite,=junit.iter("testsuite")
    assert all(int(suite.attrib[key])==0 for key in ("errors","failures","skipped"))
    tests=sorted(((float(test.attrib["time"]),test.attrib["classname"]+"::"+test.attrib["name"])
                 for test in junit.iter("testcase")),reverse=True)
    with (work/"formal-durations.csv").open("w",encoding="utf-8",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(("elapsed_seconds","test"))
        writer.writerows(tests)
    data=read_json(work/"direct-comparison.json")
    totals=data["totals"]
    assert not totals["mismatches"] and not totals["failed_checks"]
    for case in data["cases"].values():
        for metric in case["metrics"].values():
            assert not metric.get("invalid_nonfinite",0)
    pack=read_json(work/"packaging/verification.json")
    verify(work/"packaging",pack["artifact_sha256"])
    for details in read_json(work/"smoke/verification.json").values():
        verify(work/"smoke",details["output_sha256"])
    figure=read_json(work/"visual/1L63-observed.metadata.json")
    verify(work/"visual",figure["outputs_sha256"])
    files=("candidate-files.json","matrix/preflight.json","direct-comparison.json","direct-metrics.csv",
           "m96-metrics/metric-index.json","m96-metrics/comparison-supplemental.csv","formal/execution.json",
           "m97_matrix-capture.py",
           "formal-durations.csv","focused-worktree.xml","packaging/verification.json","smoke/verification.json",
           "visual/1L63-observed.metadata.json","protected-preflight.txt","protected-postflight.txt")
    atomic_json(work/"output-index.json",dict(prior_checked=checked,prior_index_sha256=digest(prior/"output-index.json"),
                   formal=dict(passed=len(tests),elapsed_seconds=formal["seconds"],slowest=tests[:10]),
                   direct=totals,packages=pack["distribution_sha256"],sha256={name:digest(work/name) for name in files}))


if __name__=="__main__":
    main()
