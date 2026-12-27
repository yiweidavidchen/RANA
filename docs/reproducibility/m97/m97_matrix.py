"""Repeat the frozen M9 matrix with explicit, case-specific M9.7 interface allowances."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import re
import subprocess
import sys

RELEASE = "580fa9c7a266236e748b1060fc0d3587b0ccaa43"
CHECKPOINT = "45bb05d9ae4cfefb4b948dd5f8c1748f6c577860"
OLD_SUPPORT = "RANA currently supports pAzF / AzF / 4II, pBpA / Bpa / PBF, and Abu / ABA.\n"
NEW_SUPPORT = "RANA currently supports pAzF / AzF / 4II, pBpA / Bpa / PBF, Abu / ABA, and experimental AIB.\n"
HELP_CASES = {"help", "rank_help", "reject_unknown", "reject_aib"}


def candidate_record(root, frozen, changed, m96):
    if m96.git(root,"rev-parse","HEAD") != CHECKPOINT:
        raise ValueError(f"Unexpected M9.6 checkpoint for {root}")
    for filename,expected in changed.items():
        if m96.digest(root/filename) != expected:
            raise ValueError(f"Changed source bytes: {filename}")
    status=subprocess.check_output(["git","--no-optional-locks","status","--porcelain=v1","--untracked-files=all"],
                                   cwd=root,text=True).rstrip("\n")
    if {line[3:] for line in status.splitlines()} != set(changed):
        raise ValueError("Candidate worktree differs from the frozen review files")
    probe = """import json,pathlib,sys,ncaa_site_rec
from importlib.metadata import version
from rdkit import rdBase
from ncaa_site_rec.features import pazf,pbpa,aba_geometry,aib_scoring
from ncaa_site_rec.io import prepare_structure
modules=[ncaa_site_rec,pazf,pbpa,aba_geometry,prepare_structure,aib_scoring]
print(json.dumps(dict(origins={m.__name__:str(pathlib.Path(m.__file__).resolve()) for m in modules},
 python=sys.version.split()[0],rana=ncaa_site_rec.__version__,rdkit_runtime=rdBase.rdkitVersion,
 versions={n:version(n) for n in ('numpy','pandas','biopython','rdkit','pytest')})))"""
    software=json.loads(subprocess.check_output([sys.executable,"-B","-c",probe],cwd=root,env=m96.ENV))
    if any(not Path(path).is_relative_to(root/"ncaa_site_rec") for path in software["origins"].values()):
        raise ValueError("Wrong import origin for candidate")
    for key in ("python","rana","rdkit_runtime","versions"):
        if software[key]!=frozen["software"][key]:
            raise ValueError(f"Mismatched environment field: {key}")
    return dict(root=str(root),commit=CHECKPOINT,software=software,source_sha256=m96.hashes(root/"ncaa_site_rec"),
                worktree_status=status,changed_files=changed)


def normalized_help(name,text):
    if name=="rank_help":
        return (text
            .replace("pAzF, pBpA, Abu (ABA), or experimental AIB","pAzF, pBpA, or Abu (ABA)")
            .replace("Rotamer sampling seed (default: 42). Experimental AIB\n"
                     "                        is seed-independent.","Rotamer sampling seed (default: 42)"))
    replacement=text.replace("{rank,inspect,rama}","{rank,inspect}")
    replacement=replacement.replace("    rama               Plot measured peptide backbone angles\n","")
    for token in ("rank","inspect","-h, --help","--version"):
        replacement=re.sub(r"(?m)^(\s*"+re.escape(token)+r") {6,}",r"\1"+{
            "rank":" "*10,"inspect":" "*7,"-h, --help":" "*6,"--version":" "*7,
        }[token],replacement)
    return replacement


def explicit_cli(root,name,m96,spec,manifest):
    before,after=(root/side/name for side in ("baseline","candidate"))
    evidence={}
    for side,path in (("baseline",before),("candidate",after)):
        seal=json.loads((path/"execution.json").read_bytes())
        expected=0 if name=="reject_aib" and side=="candidate" else spec["expected"]
        assert seal["commit"]==manifest["sides"][side]["commit"] and seal["exit"]==expected
        assert m96.hashes(path,("execution.json",))==seal["hashes"]
        evidence[side]={**seal["hashes"],"execution.json":m96.digest(path/"execution.json")}
    old_stdout=(before/"stdout.txt").read_text(encoding="utf-8")
    new_stdout=(after/"stdout.txt").read_text(encoding="utf-8")
    old_stderr=(before/"stderr.txt").read_text(encoding="utf-8")
    new_stderr=(after/"stderr.txt").read_text(encoding="utf-8")
    if name in {"help","rank_help"}:
        assert old_stderr==new_stderr==""
        assert old_stdout!=new_stdout and normalized_help(name,new_stdout)==old_stdout
        assert set(evidence["baseline"])==set(evidence["candidate"])=={"execution.json","stdout.txt","stderr.txt"}
        policy="Only the new command and experimental-AIB option descriptions"
    elif name=="reject_unknown":
        assert old_stdout==new_stdout=="" and old_stderr==OLD_SUPPORT and new_stderr==NEW_SUPPORT
        assert set(evidence["baseline"])==set(evidence["candidate"])=={"execution.json","stdout.txt","stderr.txt"}
        policy="Unsupported identity remains rejected; supported list includes experimental AIB"
    else:
        assert old_stdout=="" and old_stderr==OLD_SUPPORT and new_stderr==""
        assert set(evidence["baseline"])=={"execution.json","stdout.txt","stderr.txt"}
        assert set(evidence["candidate"])==set(evidence["baseline"])|{"result.csv","result.metadata.json"}
        with (after/"result.csv").open(encoding="utf-8",newline="") as file:
            row,=csv.DictReader(file)
        assert row["status"]=="scored" and row["best_conformer_id"]=="AIB-000" and row["candidate_tier"]=="not_classified"
        assert row["conformer_scores"]=="[0.0]" and row["torsion_angles_deg"]=="{}"
        metadata=json.loads((after/"result.metadata.json").read_bytes())
        assert metadata["configuration"]["experimental"] and metadata["configuration"]["ncaa_canonical"]=="aib"
        assert metadata["output"]["csv_sha256"]==evidence["candidate"]["result.csv"]
        policy="The former AIB rejection is replaced by an explicitly selected, unclassified single-state evaluation"
    return dict(policy=policy,artifacts_sha256=evidence)


def exact_case(root,name,spec,manifest,compare):
    case=compare.pair(root,name,spec,manifest)
    for label in ("baseline","candidate"):
        path=root/label/name
        sidecar=path/"result.metadata.json"
        if sidecar.is_file():
            software=json.loads(sidecar.read_bytes())["software"]
            side=manifest["sides"][label]
            assert software["git_commit"]==side["commit"]
            assert software["tracked_worktree_modified"] is (label=="candidate")
            assert all(side["source_sha256"].get(k)==v for k,v in software["source_sha256"].items())
    if "result.metadata.json.source_identity" in case["checks"]:
        case["checks"]["result.metadata.json.source_identity"].update(
            baseline=True,candidate=True,passed=True,
            expectation="Exact origin and digests; candidate has the explicitly frozen uncommitted changes")
    if name.endswith("_other_chain_rejected"):
        # Source line offsets change in edited files, while frame names, code and diagnostic remain exact.
        pattern=r'(ncaa_site_rec[\\/](?:cli\.py|features[\\/]site_features\.py)", line )\d+'
        logs=[]
        worker = Path(manifest["sides"]["candidate"]["root"])/"docs/reproducibility/m96/m96_worker.py"
        for label in ("baseline","candidate"):
            path=root/label/name
            log=(path/"stderr.txt").read_text(encoding="utf-8")
            # Both probes used this same wrapper file, outside the baseline checkout.
            log=log.replace(f'File "{worker}"', 'File "<frozen-matrix-worker>"')
            log=compare.mask_case_path(log,Path(manifest["sides"][label]["root"]))
            logs.append(re.sub(pattern,r"\g<1><source-line>",log))
        assert logs[0]==logs[1] and logs[1].splitlines()[-1]=="ValueError: Missing functional residue(s): [('B', 20, 'A')]"
        case["metrics"]["stderr.txt"]=compare.discrete(*([log] for log in logs))
        case["expected_provenance_differences"]["stderr.txt:source_lines"]=(
            "Same frozen worker path in both cases; cli.py and site_features.py source line offsets")
    return case


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("baseline","candidate","prior","work"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--workers",type=int,default=6)
    ap.add_argument("--compare-only",action="store_true",help="Reverify completed capture seals without executing cases")
    args=ap.parse_args()
    work,prior,candidate,baseline=[p.resolve() for p in (args.work,args.prior,args.candidate,args.baseline)]
    sys.path.insert(0,str(candidate/"docs/reproducibility/m96"))
    import m96_capture as m96
    import m96_compare as compare

    old=compare.read_json(prior/"matrix/preflight.json")
    seal=compare.read_json(prior/"output-index.json")
    for item in ("matrix/preflight.json","identity-verified/preflight.json"):
        assert m96.digest(prior/item)==seal["sha256"][item]
    for item in old["inputs"].values():
        assert m96.digest(item["path"])==item["sha256"]
    assert m96.digest(m96.WORKER)==old["worker_sha256"]
    changed=compare.read_json(work/"candidate-files.json")
    sides={
        "baseline":m96.side_record(baseline,RELEASE),
        "candidate":candidate_record(candidate, old["sides"]["baseline"], changed, m96),
    }
    assert sides["baseline"]==old["sides"]["baseline"]
    for item,expected in (("configs/2fg8_assembly1.json",m96.PROFILE),("tests/fixtures/mini_protein.pdb",m96.MINI)):
        assert m96.digest(candidate/item)==expected
    assert m96.git(baseline,"rev-parse","v0.2.0^{commit}")==RELEASE
    jobs={**old["jobs"],**compare.read_json(prior/"identity-verified/preflight.json")["jobs"]}
    assert len(jobs)==62
    out=work/"matrix"
    out.mkdir(exist_ok=True)
    manifest=dict(sides=sides, inputs=old["inputs"], environment=m96.CONTROLS, jobs=jobs,worker_sha256=old["worker_sha256"],
                  script_sha256=m96.digest(__file__),allowlisted_cli=sorted(HELP_CASES),prior_index_sha256=m96.digest(prior/"output-index.json"))
    if (out/"preflight.json").exists():
        sealed=compare.read_json(out/"preflight.json")
        if args.compare_only:
            capture_script=work/"m97_matrix-capture.py"
            assert m96.digest(capture_script)==sealed["script_sha256"]
            manifest["script_sha256"]=sealed["script_sha256"]
        assert sealed==manifest
    else:
        if args.compare_only:
            raise ValueError("Missing sealed capture plan")
        m96.atomic_json(out/"preflight.json",manifest)
    for label in sides:
        (out/label).mkdir(exist_ok=True)
    historical=compare.read_json(prior/"comparison.json")["cases"]
    names=sorted(jobs,key=lambda name: -historical.get(name,{}).get("seconds",{}).get("baseline",0))
    tasks=[]
    for name in names:
        for label,side in sides.items():
            spec=jobs[name]
            if name=="reject_aib" and label=="candidate":
                spec={**spec,"expected":0}
            tasks.append((out/label,side,name,spec,old["worker_sha256"]))
    if args.compare_only:
        for base, side, name, spec, worker_sha256 in tasks:
            path=base/name
            record=compare.read_json(path/"execution.json")
            actual=dict(spec,args=list(spec["args"]))
            if spec["mode"] in {"rank","inspect"}:
                actual["args"] += ["--output",str(path/"result.csv")]
            assert record["job"]==actual and record["exit"]==spec["expected"],path
            assert record["commit"]==side["commit"] and record["worker_sha256"]==worker_sha256,path
            assert record["hashes"]==m96.hashes(path,("execution.json",)),path
    else:
        with ThreadPoolExecutor(max_workers=args.workers) as pool:
            if not all(list(pool.map(lambda task:m96.run_case(*task), tasks))):
                raise ValueError("Unexpected case exit. Check retained per-side execution records.")
    assert candidate_record(candidate,old["sides"]["baseline"],changed,m96)==sides["candidate"]
    cases, intentional={},{}
    for name,spec in jobs.items():
        if name in HELP_CASES:
            intentional[name]=explicit_cli(out,name,m96,spec,manifest)
        else:
            cases[name]=exact_case(out,name,spec,manifest,compare)
    totals=dict(exact_cases=len(cases),intentional_interface_cases=len(intentional),
                metrics=sum(len(r["metrics"]) for r in cases.values()),
                mismatches=sum(x["mismatch_count"] for r in cases.values() for x in r["metrics"].values()),
                failed_checks=[(name,key) for name,r in cases.items() for key,check in r["checks"].items() if not check["passed"]])
    m96.atomic_json(work/"direct-comparison.json",dict(totals=totals,cases=cases,intended_interface=intentional,
                      preflight_sha256=m96.digest(out/"preflight.json"),comparator_sha256=m96.digest(__file__)))
    columns=("case","metric","values","compared_finite","missing_baseline","missing_candidate","missingness_mismatches",
             "invalid_nonfinite","finite_mismatches","signed_zero_mismatches","mismatch_count","maximum_absolute",
             "maximum_relative_nonzero_baseline","changed_with_zero_baseline","earliest_index","earliest_difference")
    with (work/"direct-metrics.csv").open("w",encoding="utf-8",newline="") as handle:
        writer=csv.DictWriter(handle,columns,extrasaction="ignore")
        writer.writeheader()
        for name,case in cases.items():
            writer.writerows(dict(fields,case=name,metric=key) for key,fields in case["metrics"].items())
    print(json.dumps(totals,indent=2))
    return int(bool(totals["mismatches"] or totals["failed_checks"]))


if __name__=="__main__":
    raise SystemExit(main())
