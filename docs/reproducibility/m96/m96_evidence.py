"""Check existing M7/M8/M9 evidence and formal outputs by reading their seals."""

import argparse
import csv
import json
from pathlib import Path
import re
from xml.etree import ElementTree

from m96_capture import atomic_json, digest, git


def json_at(path):
    return json.loads(path.read_text(encoding="utf-8"))


def items(root, claims):
    results = []
    for key, expected in sorted(claims.items()):
        path = root/key
        actual = digest(path) if path.is_file() else None
        results.append(dict(path=str(path),expected=expected,actual=actual,
                            result="match" if actual==expected else "missing" if actual is None else "different"))
    return results


def formals(root):
    results = {}
    rows = []
    for name, required in (("baseline",367),("candidate",447)):
        work=root/"formal"/name
        execution=json_at(work/"execution.json")
        assert execution["exit"] == 0 and all(r["result"]=="match" for r in items(work,execution["hashes"]))
        tests=ElementTree.parse(work/"pytest.xml")
        durations=[(float(x.attrib["time"]),x.attrib["classname"]+"::"+x.attrib["name"])
                   for x in tests.iter("testcase")]
        suite, = tests.iter("testsuite")
        assert len(durations)==required and all(int(suite.attrib[k])==0 for k in ("errors","failures","skipped"))
        rows.extend((name,test,time) for time,test in sorted(durations,reverse=True))
        results[name]=dict(passed=required,pytest_seconds=float(suite.attrib["time"]),
                           command_seconds=execution["seconds"], slowest=sorted(durations,reverse=True)[:10],
                           log_and_junit_sha256=execution["hashes"])
    with (root/"formal-durations.csv").open("w",encoding="utf-8",newline="") as handle:
        writer=csv.writer(handle)
        writer.writerow(("checkout","test","elapsed_seconds"))
        writer.writerows(rows)
    return results


def historical(repo, original, m8):
    m7 = original/"data/processed/m7_feasibility_2026-11-01/worktree/data/processed/m7_pbpa_case_2026-11-01"
    m7_frozen=repo/"docs/computational_cases/pbpa/evidence/2026-11-01"
    m7_run=json_at(m7_frozen/"run.json")
    claims=dict(m7_run["derived_output_sha256"])
    for job in m7_run["jobs"].values():
        filename=Path(job["output_csv"]).name
        claims[filename]=job["csv_sha256"]
        claims[Path(filename).with_suffix(".metadata.json").name]=job["metadata_sha256"]
    evidence={"M7 archived":items(m7,claims)}
    evidence["M7 tracked derived"] = items(m7_frozen, {k:v for k,v in claims.items()
                                                           if k in {"site_comparison.csv","inclusive_top10.csv"}})
    archived=m8/"data/processed"
    abu=json_at(repo/"docs/computational_cases/abu/evidence.json")
    for name, directory in (("sampling","m83_abu_1l63"),("native","m84_bpti_reconstruction"),
                            ("canonical","m85_wt_bpti")):
        evidence[directory]=items(archived/directory,abu[name]["provenance"]["outputs_sha256"])
    for directory in ("m86_legacy_regression","m87_legacy_regression"):
        path=archived/directory
        old=json_at(path/"comparison.json")
        assert old["exact"] and not old["issues"]
        for side in ("baseline","candidate"):
            evidence[f"{directory}/{side}"]=items(path/side,old[side+"_sha256"])
    evidence["M8.7 smoke"]=[]
    path=archived/"m87_abu_smoke"
    for name in ("1L63_fine","7RSA_reference"):
        metadata=json_at(path/f"{name}.metadata.json")
        evidence["M8.7 smoke"].extend(items(path,{f"{name}.csv":metadata["output"]["csv_sha256"]}))
    return evidence


def m95(repo, prior):
    package=repo/"docs/computational_cases/aib/m95_evidence"
    manifest=json_at(package/"manifest.json")
    figure=json_at(package/"figure-refinement.json")
    refs={entry["filename"]:entry["sha256"] for entry in manifest["inputs"]}
    output=items(prior/"raw",refs)+items(prior,manifest["outputs"])+items(prior,figure["inputs_sha256"])
    output+=items(package,{name:manifest["outputs"][name]
                           for name in manifest["packaged_evidence"] if name in manifest["outputs"]})
    output+=items(package,figure["outputs_sha256"])
    output+=items(package.parent,{"plot_ramachandran_detail.py":figure["script_sha256"],
                                 "M9.5-protocol.md":manifest["protocol_freeze"]["protocol_sha256"],
                                 "ding-literature-context.md":digest(prior/"ding-literature-context.md")})
    return output


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    for arg in ("candidate","original","m8","scratch","prior"):
        cli.add_argument(arg,type=Path)
    opts=cli.parse_args()
    observed=historical(opts.candidate,opts.original,opts.m8)
    observed["M9.5"] = m95(opts.candidate,opts.prior)
    timing=formals(opts.scratch)
    counts={k:{key:sum(r["result"]==key for r in v) for key in ("match","missing","different")}
            for k,v in observed.items()}
    protected=["docs/reproducibility/m9_baseline_protocol.md","docs/reproducibility/run_m86.py",
               "docs/reproducibility/m86_legacy_regression.md","docs/computational_cases/pbpa",
               "docs/computational_cases/abu"]
    unchanged_paths=git(opts.candidate,"diff","--name-only","580fa9c7a266236e748b1060fc0d3587b0ccaa43",
                        "7b66f0a9f2fee6e8f21fde041f25aa58377a42ca","--",*protected[1:])==""
    assert not git(opts.candidate,"diff","--name-only","7b66f0a9f2fee6e8f21fde041f25aa58377a42ca","--",*protected)
    atomic_json(opts.scratch/"verification.json",dict(formal=timing, evidence=observed, counts=counts,
                                                     historical_tracked_paths_unchanged=unchanged_paths))
    print(json.dumps(counts,indent=2))
    return int(not unchanged_paths or any(row["different"] for row in counts.values()))


if __name__=="__main__":
    raise SystemExit(main())

