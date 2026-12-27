"""Experimental AIB registry, package resource, scoring and CLI contracts."""

import hashlib
from importlib.resources import files
import json

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from docs.computational_cases.aib.chemistry import load_aib_template as load_research_template
from ncaa_site_rec.cli import main
from ncaa_site_rec.features.aib import AIB_CHEMISTRY, load_aib_template
from ncaa_site_rec.features.aib_geometry import compare_aib_methyls
from ncaa_site_rec.features.aib_scoring import aib_topology_policy
from ncaa_site_rec.features.chemistry import atom_names, resolve_ncaa


def write_targets(path, *, missing=False):
    lines = []
    for number, code, residue, offset in ((20, "A", "GLY", 0), (20, "B", "PRO", 30), (21, " ", "ALA", 60)):
        coords = [("N", (offset, 4, 0)), ("CA", (offset, 0, 0)), ("C", (offset+4, 0, 0))]
        if number == 21 and missing:
            coords.pop(0)
        for name, (x,y,z) in coords:
            lines.append(f"ATOM  {len(lines)+1:5d} {name:^4} {residue} A{number:4d}{code}   "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {name[0]:>2}")
    path.write_text("\n".join([*lines,"END",""]), encoding="ascii")


def rank(input_file, output, *options):
    return main(["rank", "--pdb", str(input_file), "--ncaa", "aIB", "--output", str(output), *options])


def test_packaged_aib_identity_and_permutations():
    spec = AIB_CHEMISTRY
    assert resolve_ncaa("AiB") == spec.source.identity
    package = files("ncaa_site_rec").joinpath("data/ncaa")
    assert hashlib.sha256(package.joinpath("AIB.cif").read_bytes()).hexdigest() == spec.source.sha256
    assert "wwPDB" in package.joinpath("AIB_NOTICE.md").read_text(encoding="utf-8")
    template = load_aib_template()
    assert rdMolDescriptors.CalcMolFormula(template) == "C4H9NO2"
    assert Chem.MolToInchiKey(template) == "FUOOLUPWFVMBKG-UHFFFAOYSA-N"
    assert Chem.FindMolChiralCenters(template, includeUnassigned=True) == []
    assert spec.torsions == ()
    lookup = atom_names(template)
    xyz = template.GetConformer().GetPositions()
    np.testing.assert_array_equal(xyz, load_research_template().GetConformer().GetPositions())
    placed = {name: xyz[lookup[name]] for name in spec.sidechain_heavy}
    swapped = {"CB1": placed["CB2"], "CB2": placed["CB1"]}
    comparison = compare_aib_methyls(placed, swapped)
    assert comparison.rmsd_a == 0.0 and comparison.mapping == {"CB1": "CB2", "CB2": "CB1"}
    assert aib_topology_policy(template) == ((("CB1","N"),("CB1","C"),("CB2","N"),("CB2","C")),0)


@pytest.mark.parametrize("options, diagnostic", [
    (["--sampling", "coarse"], "sampling is unavailable"),
    (["--low-clash-threshold", "10"], "AIB is unclassified"),
    (["--favorable-fraction", "0.5"], "AIB is unclassified"),
])
def test_aib_options_fail_explicitly(tmp_path, options, diagnostic):
    with pytest.raises(SystemExit, match=diagnostic):
        rank(tmp_path/"unused.pdb", tmp_path/"out.csv", *options)
    assert not (tmp_path/"out.csv").exists()


def test_public_aib_exact_ties_diagnostics_and_seed_independence(tmp_path):
    pdb = tmp_path/"sites.pdb"
    write_targets(pdb, missing=True)
    first, second = tmp_path/"first.csv", tmp_path/"second.csv"
    assert rank(pdb, first) == rank(pdb, second, "--seed", "7") == 0
    assert first.read_bytes() == second.read_bytes()
    rows = pd.read_csv(first, keep_default_na=False)
    assert rows.insertion_code.tolist() == ["A","B",""]
    assert rows.status.tolist() == ["scored","scored","failed"]
    assert rows.steric_rank.tolist() == ["1.0","1.0",""]
    assert rows.n_conformers_expected.tolist() == [1,1,1]
    assert rows.n_conformers_scored.tolist() == [1,1,0]
    assert rows.best_conformer_id.tolist() == ["AIB-000","AIB-000",""]
    assert rows.candidate_tier.tolist() == ["not_classified","not_classified","not_evaluated"]
    assert rows.torsion_angles_deg.tolist() == ["{}","{}",""]
    assert "Expected exactly one N atom" in rows.reason.iloc[2]
    assert all(json.loads(scores) == [0.0] for scores in rows.conformer_scores.iloc[:2])
    assert set(json.loads(rows.placed_methyls_a.iloc[0])) == {"CB1","CB2"}
    assert "best_chi1" not in rows and "n_rotamers" not in rows
    metadata = json.loads(first.with_suffix(".metadata.json").read_text(encoding="utf-8"))
    assert metadata["configuration"]["experimental"] and metadata["configuration"]["ncaa_canonical"] == "aib"
    assert not metadata["sampling"]["seed_used"]
    assert metadata["sampling"]["conformer_order"] == [{"id":"AIB-000","angles_deg":{}}]
    assert metadata["scoring"]["eligible_internal_pairs"] == 0
    assert metadata["output"]["csv_sha256"] == hashlib.sha256(first.read_bytes()).hexdigest()


def test_public_aib_incomplete_without_false_aggregates(tmp_path, monkeypatch):
    from ncaa_site_rec.features import aib_scoring

    pdb, output = tmp_path/"sites.pdb", tmp_path/"out.csv"
    write_targets(pdb)
    def unavailable(*args, **kwargs):
        raise ValueError("test scoring failure")
    monkeypatch.setattr(aib_scoring,"score_aib_coordinates",unavailable)
    assert rank(pdb, output) == 1
    rows = pd.read_csv(output, keep_default_na=False)
    assert set(rows.status) == {"incomplete"}
    assert set(rows.reason) == {"ValueError: test scoring failure"}
    assert rows.placed_methyls_a.str.startswith("{").all()
    for column in ("min_steric_score","mean_steric_score","median_steric_score","steric_rank","conformer_scores"):
        assert rows[column].eq("").all()
