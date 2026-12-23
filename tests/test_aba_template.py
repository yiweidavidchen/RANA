"""Chemical and package-resource checks for the internal ABA template."""
from hashlib import sha256
from importlib.resources import files
from io import StringIO

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from ncaa_site_rec.cli import main
from ncaa_site_rec.features import aba
from ncaa_site_rec.features.chemistry import atom_names


def test_aba_template_provenance_and_ideal_coordinates():
    spec = aba.ABA_TEMPLATE
    package = files("ncaa_site_rec")
    content = package.joinpath(spec.resource).read_bytes()
    assert sha256(content).hexdigest() == spec.sha256
    assert spec.source_url == "https://files.rcsb.org/ligands/view/ABA.cif"
    notice = package.joinpath("data/ncaa/ABA_NOTICE.md").read_text(encoding="utf-8")
    for value in (spec.source_url, spec.sha256, spec.modified_date, spec.retrieved_date):
        assert value in notice

    ccd = MMCIF2Dict(StringIO(content.decode("utf-8")))
    assert ccd["_chem_comp.id"] == [spec.identity.ccd] == ["ABA"]
    assert ccd["_chem_comp.pdbx_modified_date"] == [spec.modified_date]
    mol = aba.load_aba_template()
    lookup = atom_names(mol)
    for row, name in enumerate(ccd["_chem_comp_atom.atom_id"]):
        ideal = [float(ccd[f"_chem_comp_atom.pdbx_model_Cartn_{axis}_ideal"][row]) for axis in "xyz"]
        np.testing.assert_array_equal(mol.GetConformer().GetPositions()[lookup[name]], ideal)


def test_aba_rejects_changed_resource_bytes(tmp_path, monkeypatch):
    spec = aba.ABA_TEMPLATE
    content = files("ncaa_site_rec").joinpath(spec.resource).read_bytes()
    staged = tmp_path / spec.resource
    staged.parent.mkdir(parents=True)
    staged.write_bytes(content + b"\n")
    monkeypatch.setattr(aba, "files", lambda package: tmp_path)
    aba._aba_template.cache_clear()
    try:
        with pytest.raises(ValueError, match="ABA resource hash mismatch"):
            aba.load_aba_template()
    finally:
        aba._aba_template.cache_clear()


def test_aba_chemical_identity_and_named_topology():
    spec = aba.ABA_TEMPLATE
    mol = aba.load_aba_template()
    lookup = atom_names(mol)
    assert spec.identity.name == "L-alpha-aminobutyric acid"
    assert rdMolDescriptors.CalcMolFormula(mol) == "C4H9NO2"
    assert Chem.MolToInchiKey(mol) == spec.inchikey == "QWCKQJZIFLGMSD-VKHMYHEASA-N"
    assert mol.GetAtomWithIdx(lookup["CA"]).GetProp("_CIPCode") == spec.ca_cip == "S"
    assert not any(bond.GetIsAromatic() for bond in mol.GetBonds())

    assert spec.backbone_heavy == ("N", "CA", "C", "O")
    assert spec.terminal_heavy == ("OXT",)
    assert spec.sidechain_heavy == ("CB", "CG")
    heavy = set(spec.backbone_heavy + spec.terminal_heavy + spec.sidechain_heavy)
    assert heavy == {name for name, i in lookup.items() if mol.GetAtomWithIdx(i).GetAtomicNum() > 1}
    assert set(lookup) - heavy == {"H", "H2", "HA", "HB2", "HB3", "HG1", "HG2", "HG3", "HXT"}
    expected_bonds = {
        ("CA", "N"): "SINGLE",
        ("C", "CA"): "SINGLE",
        ("C", "O"): "DOUBLE",
        ("C", "OXT"): "SINGLE",
        ("CA", "CB"): "SINGLE",
        ("CB", "CG"): "SINGLE",
    }
    actual_bonds = {}
    for bond in mol.GetBonds():
        names = tuple(sorted(atom.GetProp("ccd_atom_id") for atom in (bond.GetBeginAtom(), bond.GetEndAtom())))
        if heavy.issuperset(names):
            actual_bonds[names] = str(bond.GetBondType())
    assert actual_bonds == expected_bonds
    assert spec.torsions == (("chi1", ("N", "CA", "CB", "CG")),)


def test_aba_atom_mapping_survives_reordering():
    mol = aba.load_aba_template()
    reversed_mol = Chem.RenumberAtoms(mol, list(reversed(range(mol.GetNumAtoms()))))
    lookup, reversed_lookup = atom_names(mol), atom_names(reversed_mol)
    assert lookup != reversed_lookup
    assert set(lookup) == set(reversed_lookup)
    for name, index in lookup.items():
        np.testing.assert_array_equal(
            mol.GetConformer().GetPositions()[index],
            reversed_mol.GetConformer().GetPositions()[reversed_lookup[name]],
        )
    assert Chem.MolToInchiKey(reversed_mol) == aba.ABA_TEMPLATE.inchikey


def test_aba_template_copies_isolate_coordinates_and_atom_names():
    mol = aba.load_aba_template()
    cb = atom_names(mol)["CB"]
    original = mol.GetConformer().GetPositions()[cb].copy()
    mol.GetConformer().SetAtomPosition(cb, (100.0, 0.0, 0.0))
    mol.GetAtomWithIdx(cb).SetProp("ccd_atom_id", "CHANGED")

    again = aba.load_aba_template()
    np.testing.assert_array_equal(again.GetConformer().GetPositions()[atom_names(again)["CB"]], original)


@pytest.mark.parametrize("alias", ["abu", "ABA"])
def test_aba_rank_is_rejected_before_output(tmp_path, alias):
    pdb = tmp_path / "example.pdb"
    pdb.write_text("", encoding="utf-8")
    output = tmp_path / "out.csv"
    with pytest.raises(SystemExit, match="currently supports"):
        main(["rank", "--pdb", str(pdb), "--ncaa", alias, "--output", str(output)])
    assert list(tmp_path.iterdir()) == [pdb]
