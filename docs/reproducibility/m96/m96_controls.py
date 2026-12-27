"""Verify the matrix controls exercised the released behaviors they were designed to test."""

import argparse
import ast
from collections import Counter
import json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

from m96_capture import atomic_json, digest, run_case
from m96_compare import pair, read_json, records, scores


def job(original, chain, annotation, expected):
    args = original["args"].copy()
    args[args.index("--chain")+1] = chain
    args += ["--functional-residues", annotation]
    return dict(original, args=args, expected=expected)


def supplemented(matrix, plan):
    # Reuse the exact sealed fixture. A/B and A/A differ in chain or insertion code only.
    output = matrix.parent/"identity-verified"
    output.mkdir(exist_ok=True)
    sides = plan["sides"]
    specs = {f"{chemistry}_{name}":job(plan["jobs"][f"{chemistry}_ties"], chain, reference, expected)
             for chemistry in ("pazf","pbpa","abu")
             for name,chain,reference,expected in (("chain_A","A","A:20B",0),("chain_B","B","B:20A",0),
                                                   ("other_chain_rejected","A","B:20A",1))}
    specs["inspect_insertion_and_chain"] = dict(mode="inspect",expected=0,args=[
        "inspect","--pdb",plan["inputs"]["ties"]["path"],"--functional-residues","B:20A"])
    mini={**plan,"jobs":specs}
    seal=output/"preflight.json"
    if seal.exists():
        assert read_json(seal)==mini
    else:
        atomic_json(seal,mini)
    for side in sides:
        (output/side).mkdir(exist_ok=True)
    pending=[(output/label,side,name,spec,plan["worker_sha256"])
             for name,spec in specs.items() for label,side in sides.items()]
    with ThreadPoolExecutor(max_workers=4) as executor:
        assert all(list(executor.map(lambda item:run_case(*item),pending)))
    compared={k:pair(output,k,v,mini) for k,v in specs.items()}
    return output, compared


def run(matrix, output, label):
    checks={}
    base=matrix/label
    def rows(name):
        return records(base/name/"result.csv")[1]
    def metadata(name):
        return read_json(base/name/"result.metadata.json")
    def same_rows(*names):
        return len({digest(base/name/"result.csv") for name in names})==1
    checks["pazf_defaults_aliases_csv"] = same_rows("pazf_default","pazf_explicit","pazf_alias_azf","pazf_alias_4ii")
    for name in ("pazf_default","pazf_explicit","pazf_alias_azf","pazf_alias_4ii"):
        meta=metadata(name)
        config=meta["configuration"]
        expected=(name=="pazf_explicit")
        checks[f"{name}_resolved"]=(config["ncaa_canonical"]=="pazf" and config["seed"]==42
            and config["cutoff_explicit"]==config["favorable_fraction_explicit"]==expected
            and meta["sampling"]["retained"]==12 and meta["sampling"]["seed_used"]
            and meta["classification_policy"]==dict(cutoff=10.,favorable_fraction=.5,
                                                    fraction_defined=True,tiers_configured=True))
    checks["pbpa_coarse_default_csv"]=same_rows("pbpa_default","pbpa_explicit_coarse")
    for name,resolution,raw,retained in (("pbpa_default","coarse",192,48),
        ("pbpa_explicit_coarse","coarse",192,48),("pbpa_explicit_fine","fine",1536,384)):
        meta=metadata(name)
        sampling=meta["sampling"]
        checks[f"{name}_resolved"]=(sampling["resolution"]==resolution and sampling["retained"]==retained
            and sampling["raw"]==raw and len(sampling["raw_states"])==raw
            and len(sampling["conformer_order"])==retained
            and meta["classification_policy"]["cutoff"] is None and not meta["classification_policy"]["tiers_configured"])
    for name,classified in (("pbpa_cutoff_only",False),("pbpa_classified",True)):
        meta=metadata(name)
        checks[f"{name}_resolution_policy"]=(meta["configuration"]["ncaa_canonical"]=="pbpa"
            and meta["classification_policy"]==dict(cutoff=10.,favorable_fraction=.5 if classified else None,
                                                    fraction_defined=True,tiers_configured=classified)
            and rows(name)[0]["classification_status"]==("classified" if classified else "not_configured"))
    checks["abu_fine_default_aliases_seed_csv"]=same_rows("abu_default","abu_explicit_fine","abu_seed_7")
    for name,seed in (("abu_default",42),("abu_explicit_fine",42),("abu_seed_7",7)):
        meta=metadata(name)
        checks[f"{name}_resolved"]=(meta["configuration"]["seed"]==seed
            and meta["configuration"]["ncaa_canonical"]=="abu"
            and meta["sampling"]["resolution"]=="fine" and not meta["sampling"]["seed_used"]
            and meta["sampling"]["expected_count"]==36
            and rows(name)[0]["classification_status"]=="not_configured")
    for name, status, expected, scored, failure in (
        ("pbpa_incomplete","failed",48,47,"nonfinite_conformer_score"),
        ("abu_incomplete","incomplete",12,11,"invalid_conformer_score"),
    ):
        row,=rows(name)
        trace=read_json(base/name/"score_trace.json")
        checks[f"{name}_failure"]=(row["status"]==status and row["classification_status"]=="not_scored"
            and int(row["n_conformers_expected"])==expected and int(row["n_conformers_scored"])==scored
            and [x["ordinal"] for x in trace]==list(range(expected))
            and [x["ordinal"] for x in trace if x["injected_nonfinite"] and x["score"] is None]==[1]
            and sum(x["score"] is not None for x in trace)==scored
            and failure in row["reason"] and len(ast.literal_eval(row["conformer_failures"]))==1
            and all(row[k]=="" for k in ("min_steric_score","mean_steric_score","median_steric_score",
                "low_clash_fraction","best_conformer_id","rotamer_scores","steric_rank")))
    for chem,expected in (("pazf",12),("pbpa",48),("abu",36)):
        two=rows(f"{chem}_ties")
        beginning=metadata(f"{chem}_ties")["sampling"]["conformer_order"][0]
        checks[f"{chem}_exact_site_and_conformer_ties"]=(
            [(x["chain"],x["residue_number"],x["insertion_code"]) for x in two]==[("A","20","A"),("A","20","B")]
            and [x["special_residue_flag"] for x in two]==["glycine_backbone_caution","proline_backbone_caution"]
            and all(x["status"]=="scored" and scores(x,"rotamer_scores")==[0.]*expected
                    and float(x["steric_rank"])==1. and float(x["min_steric_score"])==0.
                    and float(x["best_chi1"])==beginning["angles_deg"]["chi1"]
                    and ("best_conformer_id" not in x or x["best_conformer_id"]==beginning["id"]) for x in two))
        mixed=rows(f"{chem}_mixed")
        checks[f"{chem}_mixed"] = (
            [r["status"] for r in mixed]==["scored","scored","failed" if chem=="abu" else "skipped","failed"]
            and all(x["reason"] and not x["steric_rank"] and not x["min_steric_score"] for x in mixed[2:]))
        for bad in ("missing","degenerate"):
            row,=rows(f"{chem}_{bad}")
            checks[f"{chem}_{bad}_zero_scored"]=row["status"] in {"failed","skipped"} and bool(row["reason"]) and (
                row["steric_rank"]==row["rotamer_scores"]==row["min_steric_score"]=="")
        for chain,expected_rows in (("A",[("A","20","A",30.),("A","20","B",0.)]),("B",[("B","20","A",0.)])):
            _, identities=records(output/label/f"{chem}_chain_{chain}"/"result.csv")
            checks[f"{chem}_chain_{chain}_qualified_distance"]=(
                [(r["chain"],r["residue_number"],r["insertion_code"],float(r["distance_to_functional_site_ca"]))
                 for r in identities]==expected_rows)
        diagnostics=(output/label/f"{chem}_other_chain_rejected"/"stderr.txt").read_text(encoding="utf-8")
        checks[f"{chem}_functional_annotation_on_non_target_chain_rejected"]=(
            diagnostics.splitlines()[-1]=="ValueError: Missing functional residue(s): [('B', 20, 'A')]")
    _, inspected=records(output/label/"inspect_insertion_and_chain"/"result.csv")
    checks["inspect_distinguishes_chain_and_insertion_code"]=(
        [(r["chain"],r["residue_number"],r["insertion_code"],float(r["distance_to_functional_site_ca"]))
         for r in inspected]==[("A","20","A",90.),("A","20","B",60.),("B","20","A",0.)])
    check_inspect=rows("inspect")
    checks["inspect_qualified_annotation"] = [float(r["distance_to_functional_site_ca"]) for r in check_inspect]==[0.,3.,0.,12.]
    return checks


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("matrix",type=Path)
    opts=cli.parse_args()
    matrix=opts.matrix.resolve()
    plan=read_json(matrix/"preflight.json")
    output, other=supplemented(matrix,plan)
    checks={label:run(matrix,output,label) for label in plan["sides"]}
    problems={label:[key for key,ok in tests.items() if not ok] for label,tests in checks.items()}
    failures=[name for name,c in other.items() if any(m["mismatch_count"] for m in c["metrics"].values())
              or any(not x["passed"] for x in c["checks"].values())]
    atomic_json(matrix.parent/"control-verification.json",dict(assertions=checks,failed_assertions=problems,
                additional_cases=other,failed_cases=failures,identity_manifest_sha256=digest(output/"preflight.json")))
    print(json.dumps(dict(checks={k:len(v) for k,v in checks.items()},failed_assertions=problems,
                          failed_cases=failures),indent=2))
    return int(bool(failures or any(problems.values())))


if __name__=="__main__":
    raise SystemExit(main())

