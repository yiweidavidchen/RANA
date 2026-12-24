"""Contracts for the first finite pBpA policy, independent of ignored probe files."""
import json

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from ncaa_site_rec.features import pbpa
from ncaa_site_rec.features.chemistry import (
    BACKBONE, PBPA_SIDECHAIN, PBPA_TORSIONS, PBF_INCHIKEY,
    atom_names, load_pbf_template, pazf_atom_names, resolve_ncaa,
)
from ncaa_site_rec.features.pazf import build_pazf_molecule, generate_rotamer_grid
from ncaa_site_rec.features.site_scan import scan_sites
from ncaa_site_rec.features.site_ranking import rank_sites
from ncaa_site_rec.features.site_features import build_ranked_table
from ncaa_site_rec.cli import main


def backbone(name="ALA", number=20, code="", chain="A", offset=(0.,0.,0.)):
    coordinates = {"N": (0.,1.46,0.), "CA": (0.,0.,0.), "C": (1.52,0.,0.), "O": (2.1,-1.,0.)}
    return pd.DataFrame([
        {"chain":chain,"residue_number":number,"insertion_code":code,"residue_name":name,
         "atom_name":atom,"element":atom[0],**dict(zip(("x","y","z"),np.array(point)+offset))}
        for atom,point in coordinates.items()])


def pdb_file(tmp_path, name="ALA", missing=None):
    path = tmp_path / "small.pdb"
    rows = backbone(name)
    lines = []
    for i,row in enumerate(rows.itertuples(),1):
        if row.atom_name == missing:
            continue
        lines.append(f"ATOM  {i:5d} {row.atom_name:^4s} {name} A  20    {row.x:8.3f}{row.y:8.3f}{row.z:8.3f}  1.00 20.00          {row.element:>2s}\n")
    path.write_text("".join(lines)+"END\n")
    return path


def with_coordinates(mol, xyz):
    result = Chem.Mol(mol)
    for i,point in enumerate(xyz):
        result.GetConformer().SetAtomPosition(i,point)
    return result


def test_chemical_identity_mapping_and_partition():
    mol = load_pbf_template()
    lookup = atom_names(mol)
    Chem.SanitizeMol(mol)
    assert Chem.MolToInchiKey(mol) == PBF_INCHIKEY
    assert rdMolDescriptors.CalcMolFormula(mol) == "C16H15NO3"
    assert mol.GetAtomWithIdx(lookup["CA"]).GetProp("_CIPCode") == "S"
    assert len(PBPA_SIDECHAIN) == 15 and set(PBPA_SIDECHAIN).isdisjoint(BACKBONE)
    assert {a.GetProp("ccd_atom_id") for a in mol.GetAtoms() if a.GetAtomicNum()>1} == set(PBPA_SIDECHAIN)|set(BACKBONE)
    assert mol.GetBondBetweenAtoms(lookup["CN1"],lookup["ON2"]).GetBondType() == Chem.BondType.DOUBLE
    assert resolve_ncaa("Bpa").id == resolve_ncaa("PBF").id == "pbpa"
    assert resolve_ncaa("4II").id == "pazf"
    assert pazf_atom_names(build_pazf_molecule())["C"] == 12
    assert generate_rotamer_grid() == [(a,b) for a in (-60.,60.,180.) for b in (-90.,0.,90.,180.)]


@pytest.mark.parametrize("kind",["same","symmetry","different"])
def test_independent_reordering_and_fixed_anchor_symmetry(kind):
    mol = load_pbf_template()
    left = pbpa.set_angles(mol,dict(zip(PBPA_TORSIONS,(-60,-90,-45,-45))))
    changes = {"same":{},"symmetry":{"tau2":135},"different":{"chi1":60}}[kind]
    right = pbpa.set_angles(left,changes)
    baseline = pbpa.fixed_anchor_rmsd(left,right)
    assert (baseline < .02) if kind != "different" else (baseline > .1)
    rng = np.random.default_rng(142)
    for left_order,right_order in ((list(reversed(range(35))),list(range(35))),
                                    (list(range(35)),rng.permutation(35).tolist()),
                                    (rng.permutation(35).tolist(),rng.permutation(35).tolist())):
        a,b = Chem.RenumberAtoms(left,left_order),Chem.RenumberAtoms(right,right_order)
        assert pbpa.fixed_anchor_rmsd(a,b) == pytest.approx(baseline,abs=1e-12)
        assert pbpa.fixed_anchor_rmsd(b,a) == pytest.approx(baseline,abs=1e-12)
    right.GetConformer().SetAtomPosition(atom_names(right)["N"],(100.,100.,100.))
    with pytest.raises(ValueError,match="anchors"):
        pbpa.fixed_anchor_rmsd(left,right)


def test_grid_contract_nested_coordinates_and_order():
    coarse,fine = pbpa.sample_pbpa(),pbpa.sample_pbpa("fine")
    assert (len(coarse.states),len(coarse.conformers)) == (192,48)
    assert (len(fine.states),len(fine.conformers)) == (1536,384)
    assert [c.id for c in coarse.conformers] == [c.id for c in fine.conformers[:48]]
    for a,b in zip(coarse.conformers,fine.conformers):
        np.testing.assert_array_equal(a.coordinates,b.coordinates)
        assert not a.coordinates.flags.writeable
    assert pbpa.sample_pbpa() is coarse
    mol=load_pbf_template()
    for conf in fine.conformers:
        angles=pbpa.named_angles(with_coordinates(mol,conf.coordinates))
        assert all(abs((angles[k]-v+180)%360-180)<1e-8 for k,v in zip(PBPA_TORSIONS,conf.angles))
    metadata=coarse.metadata()
    assert metadata["duplicates"] == 144 and metadata["internal_rejected"] == 0
    assert metadata["policy_version"] == "pbpa-fixed-grid-v1"


def test_internal_filter_strict_boundary_and_zero_effective_set(monkeypatch):
    pbpa._sample_pbpa.cache_clear()
    monkeypatch.setattr(pbpa,"minimum_internal_ratio",lambda *args:.60)
    assert len(pbpa.sample_pbpa().conformers)==48  # equality is retained
    pbpa._sample_pbpa.cache_clear()
    monkeypatch.setattr(pbpa,"minimum_internal_ratio",lambda *args:np.nextafter(.60,0))
    try:
        with pytest.raises(ValueError,match="no_valid_conformers"):
            pbpa.sample_pbpa()
        result=scan_sites(backbone(),ncaa="pbpa")
        assert result.status.tolist()==["failed"] and "no_valid_conformers" in result.reason.iloc[0]
    finally:
        pbpa._sample_pbpa.cache_clear()


def test_internal_contacts_ignore_template_end_groups():
    mol=load_pbf_template(); lookup=atom_names(mol)
    xyz=np.array(mol.GetConformer().GetPositions())
    original=pbpa.minimum_internal_ratio(mol,xyz)
    xyz[lookup["OXT"]]=xyz[lookup["CB"]]
    assert pbpa.minimum_internal_ratio(mol,xyz)==original
    xyz[lookup["CL"]]=xyz[lookup["CB"]]
    assert pbpa.minimum_internal_ratio(mol,xyz)==0.


@pytest.mark.parametrize("name",["ALA","GLY","PRO"])
def test_placement_chirality_geometry_and_caution(name):
    mol=load_pbf_template(); lookup=atom_names(mol)
    conf=pbpa.sample_pbpa().conformers[0]
    n,ca,c=np.array([0.,1.46,0.]),np.zeros(3),np.array([1.52,0.,0.])
    placed=pbpa.place_pbpa(mol,conf.coordinates,n,ca,c)
    for key,value in (("N",n),("CA",ca),("C",c)):
        np.testing.assert_array_equal(placed[lookup[key]],value)
    old=conf.coordinates; cb=placed[lookup["CB"]]
    assert np.linalg.norm(cb-ca)==pytest.approx(np.linalg.norm(old[lookup["CB"]]-old[lookup["CA"]]),abs=1e-12)
    assert pbpa._angle(n,ca,cb)==pytest.approx(pbpa._angle(old[lookup["N"]],old[lookup["CA"]],old[lookup["CB"]]),abs=1e-10)
    assert pbpa._angle(c,ca,cb)==pytest.approx(pbpa._angle(old[lookup["C"]],old[lookup["CA"]],old[lookup["CB"]]),abs=1e-10)
    # Build HA from the three heavy substituents solely for a coordinate-CIP check.
    direction=-sum((v-ca)/np.linalg.norm(v-ca) for v in (n,c,cb))
    placed[lookup["HA"]]=ca+direction/np.linalg.norm(direction)
    actual=with_coordinates(mol,placed)
    Chem.AssignAtomChiralTagsFromStructure(actual,replaceExistingTags=True)
    Chem.AssignStereochemistry(actual,cleanIt=True,force=True)
    assert actual.GetAtomWithIdx(lookup["CA"]).GetProp("_CIPCode")=="S"
    angles=pbpa.named_angles(actual)
    assert abs((angles["chi1"]-conf.angles[0]+180)%360-180)<1e-10
    assert abs((angles["chi2"]-conf.angles[1]+180)%360-180)<1e-10
    ranked=rank_sites(scan_sites(backbone(name),ncaa="pbpa").assign(rsa=.5),"pbpa")
    assert ranked.status.iloc[0]=="scored"
    expected={"ALA":"","GLY":"glycine_backbone_caution","PRO":"proline_backbone_caution"}[name]
    assert ranked.special_residue_flag.iloc[0]==expected


def test_rigid_transform_and_identity_specific_exclusions():
    atoms=pd.concat([backbone(code="A"),backbone(number=21,chain="B",offset=(3.,2.,1.))],ignore_index=True)
    baseline=pbpa.score_pbpa_site(atoms,insertion_code="A")
    rotation=np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
    moved=atoms.copy(); moved[["x","y","z"]]=atoms[["x","y","z"]].to_numpy()@rotation.T+[5.,-3.,11.]
    transformed=pbpa.score_pbpa_site(moved,insertion_code="A")
    np.testing.assert_allclose([r["steric_score"] for r in baseline["rotamers"]],
                               [r["steric_score"] for r in transformed["rotamers"]],rtol=0,atol=1e-10)
    collision=pd.concat([backbone(code="A"),backbone(code="",offset=(2.,3.,1.)),
                         backbone(code="B",offset=(4.,1.,1.)),backbone(chain="B",code="A",offset=(2.,1.,3.))],ignore_index=True)
    scanned=scan_sites(collision,ncaa="pbpa")
    assert scanned.insertion_code.tolist()==["","A","B"]
    for row in scanned.itertuples():
        relabeled=collision.copy()
        target=(relabeled.chain=="A") & (relabeled.residue_number==20) & (relabeled.insertion_code==row.insertion_code)
        relabeled.loc[target,"chain"]="Z"
        relabeled.loc[target,"residue_number"]=47
        relabeled.loc[target,"insertion_code"]=""
        reference=pbpa.score_pbpa_site(relabeled,chain="Z",residue_number=47)
        np.testing.assert_allclose(row.rotamer_scores,[r["steric_score"] for r in reference["rotamers"]],rtol=0,atol=1e-12)


def test_missing_degenerate_and_incomplete_scoring_diagnostics(monkeypatch):
    missing=backbone().loc[lambda df:df.atom_name!="N"]
    assert scan_sites(missing,ncaa="pbpa").reason.iloc[0]=="incomplete_backbone"
    degenerate=backbone(); degenerate.loc[degenerate.atom_name=="N",["x","y","z"]]=0.
    result=scan_sites(degenerate,ncaa="pbpa")
    assert result.status.iloc[0]=="failed" and "degenerate_backbone" in result.reason.iloc[0]
    calls=0
    original=pbpa.compute_steric_score
    def one_failure(overlaps):
        nonlocal calls
        calls+=1
        if calls==2:
            raise ValueError("injected_conformer_failure")
        return original(overlaps)
    monkeypatch.setattr(pbpa,"compute_steric_score",one_failure)
    result=scan_sites(backbone(),ncaa="pbpa",low_clash_threshold=10.)
    assert result.n_conformers_scored.iloc[0]==47 and result.n_conformers_expected.iloc[0]==48
    assert result.status.iloc[0]=="failed" and result.rotamer_scores.iloc[0] is None
    assert result[["min_steric_score","mean_steric_score","median_steric_score","low_clash_fraction"]].isna().all().all()
    ranked=rank_sites(result.assign(rsa=.5),"pbpa",10.,.5)
    assert ranked[["steric_rank","rsa_rank","rotamer_robustness_rank"]].isna().all().all()
    assert ranked.classification_status.iloc[0]=="not_scored"


@pytest.mark.parametrize("options,has_fraction,has_tier",[([],False,False),
    (["--low-clash-threshold","10"],True,False),
    (["--low-clash-threshold","10","--favorable-fraction","0.5"],True,True)])
def test_real_cli_policies_csv_and_metadata(tmp_path,options,has_fraction,has_tier):
    pdb=pdb_file(tmp_path)
    output=tmp_path/"out.csv"
    assert main(["rank","--pdb",str(pdb),"--ncaa","Bpa","--output",str(output),*options])==0
    frame=pd.read_csv(output)
    metadata=json.loads(output.with_suffix(".metadata.json").read_text())
    assert frame.status.iloc[0]=="scored" and frame.steric_rank.iloc[0]==1 and frame.rsa_rank.iloc[0]==1
    assert frame.low_clash_fraction.notna().all()==has_fraction
    assert frame.rotamer_robustness_rank.notna().all()==has_fraction
    assert (frame.candidate_tier.iloc[0]!="not_classified")==has_tier
    assert metadata["classification_policy"]["fraction_defined"]==has_fraction
    assert metadata["classification_policy"]["tiers_configured"]==has_tier
    assert metadata["configuration"]["ncaa_input"]=="Bpa"
    assert metadata["configuration"]["ncaa_canonical"]=="pbpa"
    assert metadata["sampling"]["retained"]==48 and metadata["sampling"]["n_conformers_scored_observed"]==[48]
    assert metadata["sampling"]["conformer_order"][0]["id"]==frame.best_conformer_id.iloc[0]
    assert metadata["template"]["ccd"]=="PBF"
    assert set(metadata["sampling"]["torsion_definitions"])==set(PBPA_TORSIONS)


def test_cli_fine_and_policy_rejections(tmp_path):
    pdb=pdb_file(tmp_path)
    output=tmp_path/"fine.csv"
    assert main(["rank","--pdb",str(pdb),"--ncaa","PBF","--sampling","fine","--output",str(output)])==0
    assert pd.read_csv(output).n_rotamers.iloc[0]==384
    with pytest.raises(SystemExit,match="requires an explicit"):
        main(["rank","--pdb",str(pdb),"--ncaa","pbpa","--favorable-fraction",".5","--output",str(output)])
    with pytest.raises(SystemExit,match="unavailable for pAzF"):
        main(["rank","--pdb",str(pdb),"--ncaa","pazf","--sampling","coarse","--output",str(output)])
    with pytest.raises(ValueError,match="explicit"):
        rank_sites(pd.DataFrame(),"pbpa",None,.5)


def test_scored_without_policy_distinct_from_missing_backbone(tmp_path):
    pdb=pdb_file(tmp_path,missing="N")
    result=build_ranked_table(pdb,ncaa="pbpa")
    assert result.status.iloc[0]=="skipped"
    assert result.candidate_tier.iloc[0]=="not_evaluated"
    assert result.classification_status.iloc[0]=="not_scored"
    assert result.reason.iloc[0]=="incomplete_backbone"


def test_only_cb_to_target_n_c_contacts_are_excluded(monkeypatch):
    atoms=pd.concat([backbone(code="A"),backbone(code="",offset=(3.,3.,3.)),
                     backbone(chain="B",code="A",offset=(5.,5.,5.))],ignore_index=True)
    monkeypatch.setattr(pbpa,"compute_vdw_overlap_matrix",lambda distances,*args:np.ones_like(distances))
    result=pbpa.score_pbpa_site(atoms,insertion_code="A")
    # Target has N/C/O (3); the other two full residues retain all four atoms each.
    # Of 15*11 unit penalties, only target-CB/N and target-CB/C are removed.
    assert all(r["steric_score"]==15*11-2 for r in result["rotamers"])


def test_cli_incomplete_scoring_exports_failure_not_partial_statistics(tmp_path,monkeypatch):
    pdb=pdb_file(tmp_path)
    output=tmp_path/"failed.csv"
    original=pbpa.compute_steric_score
    calls=0
    def nonfinite_once(overlaps):
        nonlocal calls
        calls+=1
        return float("nan") if calls==2 else original(overlaps)
    monkeypatch.setattr(pbpa,"compute_steric_score",nonfinite_once)
    assert main(["rank","--pdb",str(pdb),"--ncaa","pbpa","--low-clash-threshold","10",
                 "--favorable-fraction",".5","--output",str(output)])==1
    frame=pd.read_csv(output)
    metadata=json.loads(output.with_suffix(".metadata.json").read_text())
    assert frame.status.iloc[0]=="failed" and frame.n_conformers_scored.iloc[0]==47
    assert frame[["min_steric_score","mean_steric_score","median_steric_score","low_clash_fraction",
                  "steric_rank","rsa_rank","rotamer_robustness_rank","best_conformer_id"]].isna().all().all()
    assert metadata["results"]["status_counts"]=={"failed":1}
    assert metadata["sampling"]["n_conformers_scored_observed"]==[47]
