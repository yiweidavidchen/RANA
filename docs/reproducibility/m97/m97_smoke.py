"""Compare authorized public AIB smoke scans with the preserved research path."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys

PIN = {
    "1L63": "dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825",
    "7RSA": "d8d8a22d3260fb1c72a805d9f8a6affcc496ec65c8aadcb4d7ea8dccf6c63b5f",
}


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle,"sha256").hexdigest()


def verify_pdb(path, tag, out, candidate, environment):
    from docs.computational_cases.aib.scoring import evaluate_aib_site
    from ncaa_site_rec.io.structure import pdb_to_atom_table

    assert sha(path)==PIN[tag]
    output=out/f"{tag}.csv"
    args=[sys.executable,"-B","-m","ncaa_site_rec.cli","rank","--pdb",str(path),"--chain","A",
          "--ncaa","AiB","--output",str(output)]
    with (out/f"{tag}.log").open("wb") as log:
        subprocess.run(args,cwd=candidate,env=environment,stdout=log,stderr=subprocess.STDOUT,check=True)
    with output.open(encoding="utf-8",newline="") as stream:
        rows=list(csv.DictReader(stream))
    atoms=pdb_to_atom_table(path)
    keys=("chain","residue_number","insertion_code","residue_name")
    targets=(atoms.loc[atoms.chain.eq("A"),list(keys)].drop_duplicates()
             .sort_values(["residue_number","insertion_code"]))
    assert len(rows)==len(targets)==({"1L63":162,"7RSA":124}[tag])
    assert [tuple(row[key] for key in keys) for row in rows] == [
        tuple(str(row[key]) for key in keys) for row in targets.to_dict("records")]
    scores={}
    research=[]
    n_xyz=0
    n_angles=0
    for index,row in enumerate(rows):
        original=evaluate_aib_site(atoms,row["chain"],int(row["residue_number"]),row["insertion_code"],seed=7)
        assert row["status"]==("scored" if original.status=="complete" else original.status) and row["reason"]==original.reason
        assert int(row["n_conformers_expected"])==1 and int(row["n_conformers_scored"])==original.n_conformers_scored
        assert row["classification_status"]==("not_configured" if original.sterics is not None else "not_scored")
        record={key:row[key] for key in keys}
        record.update(status=original.status, diagnostic=original.reason)
        if original.placement is not None:
            xyz={name:pos.tolist() for name,pos in original.placement.methyl_coordinates.items()}
            angles={"-".join(names):dict(ideal=angle.ideal_deg,realized=angle.realized_deg,delta=angle.delta_deg)
                    for names,angle in original.placement.angles.items()}
            assert json.loads(row["placed_methyls_a"])==xyz
            assert json.loads(row["realized_angles_deg"])==angles
            assert json.loads(row["torsion_angles_deg"])==original.placement.torsion_angles_deg=={}
            n_xyz += sum(len(point) for point in xyz.values())
            n_angles += sum(len(angle) for angle in angles.values())
            record.update(methyls=xyz,angles=angles)
        if original.sterics is not None:
            score=original.sterics.overlap_a2
            assert row["best_conformer_id"]==original.placement.conformer_id=="AIB-000"
            assert json.loads(row["conformer_scores"])==[score] and json.loads(row["conformer_ids"])==["AIB-000"]
            assert all(float(row[key])==score for key in ("min_steric_score","mean_steric_score","median_steric_score"))
            assert json.loads(row["methyl_overlap_a2"])==original.sterics.methyl_overlap_a2
            scores[index]=score
            record.update(overlap_a2=score,methyl_overlap_a2=original.sterics.methyl_overlap_a2)
        else:
            assert row["steric_rank"]==row["min_steric_score"]==row["best_conformer_id"]==""
        research.append(record)
    for index,score in scores.items():
        expected_rank=1+sum(value<score for value in scores.values())
        assert float(rows[index]["steric_rank"])==expected_rank
        research[index]["steric_rank"]=expected_rank
    research_path=out/f"{tag}-reference.json"
    research_path.write_text(json.dumps(research,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    metadata=json.loads(output.with_suffix(".metadata.json").read_bytes())
    assert metadata["input"]["pdb_sha256"]==PIN[tag] and metadata["output"]["csv_sha256"]==sha(output)
    assert metadata["template"]["source"]["sha256"]=="13312008b6e9737a3e20a4a51a0089b97ab4ad9827d9569c759a7848e02400aa"
    assert metadata["classification_policy"]["status"]=="not_configured"
    assert metadata["configuration"]["experimental"] and not metadata["sampling"]["seed_used"]
    return dict(input_sha256=PIN[tag],site_rows=len(rows),statuses=dict(Counter(row["status"] for row in rows)),
                scores=len(scores),methyl_coordinate_scalars=n_xyz,angle_values=n_angles,command=args,
                output_sha256={file.name:sha(file) for file in sorted(out.glob(f"{tag}*"))})


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for flag in ("repo","input_dir","output"):
        ap.add_argument(flag,type=Path)
    args=ap.parse_args()
    repo,inputs,out=[p.resolve() for p in (args.repo,args.input_dir,args.output)]
    sys.path.insert(0,str(repo))
    sys.path.insert(0,str(repo/"docs/reproducibility/m96"))
    from m96_capture import ENV, atomic_json,git
    import ncaa_site_rec
    assert Path(ncaa_site_rec.__file__).resolve()==repo/"ncaa_site_rec/__init__.py"
    assert not git(repo,"diff","--name-only","HEAD","--","docs/computational_cases/aib")
    out.mkdir()
    reports={tag:verify_pdb(inputs/f"{tag}.pdb",tag,out,repo,ENV) for tag in PIN}
    atomic_json(out/"verification.json",reports)
    print(json.dumps(reports,indent=2))


if __name__=="__main__":
    main()
