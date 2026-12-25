"""Shared CCD chemistry contracts for the two pinned residue templates."""

from dataclasses import replace
from hashlib import sha256
from io import StringIO
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
import pytest
from rdkit import Chem

from docs.computational_cases.aib.chemistry import AIB_CHEMISTRY, load_aib_template
from ncaa_site_rec.features.aba import ABA_CHEMISTRY, load_aba_template
from ncaa_site_rec.features.ccd_template import (
    IDEAL_COORDINATE_COLUMNS,
    PolymerConnection,
    load_ccd_template,
    validate_residue_graph,
)
from ncaa_site_rec.features.chemistry import atom_names, resolve_ncaa

AIB_CIF = Path(__file__).resolve().parents[1] / "docs/computational_cases/aib/AIB.cif"


@pytest.mark.parametrize("spec,load,hydrogens", [
    (AIB_CHEMISTRY, load_aib_template, 0),
    (ABA_CHEMISTRY, load_aba_template, 1),
])
def test_named_chemistry_survives_reordering_and_coordinate_mutation(spec, load, hydrogens):
    molecule = load()
    lookup = atom_names(molecule)
    positions = molecule.GetConformer().GetPositions()
    reversed_mol = Chem.RenumberAtoms(molecule, list(reversed(range(molecule.GetNumAtoms()))))
    validate_residue_graph(spec, reversed_mol)
    indices = atom_names(reversed_mol)
    assert indices != lookup
    assert reversed_mol.GetAtomWithIdx(indices["CA"]).GetTotalNumHs(includeNeighbors=True) == hydrogens
    np.testing.assert_array_equal(reversed_mol.GetConformer().GetPositions()[
        [indices[name] for name in lookup]
    ], positions)
    molecule.GetConformer().SetAtomPosition(lookup["CA"], (1.0, 2.0, 3.0))
    molecule.GetAtomWithIdx(lookup["CA"]).SetProp("ccd_atom_id", "altered")
    fresh = load()
    assert atom_names(fresh) == lookup
    np.testing.assert_array_equal(fresh.GetConformer().GetPositions(), positions)


def test_aib_and_aba_have_distinct_chemical_contracts():
    aib, aba = AIB_CHEMISTRY, ABA_CHEMISTRY
    assert aib.anchors == aba.anchors == ("N", "CA", "C")
    assert aib.n_connection == aba.n_connection == PolymerConnection("N", ("H2",))
    assert aib.c_connection == aba.c_connection == PolymerConnection("C", ("OXT", "HXT"))
    assert aib.attachments == (("CA", "CB1"), ("CA", "CB2"))
    assert aba.attachments == (("CA", "CB"),)
    assert aib.stereochemistry == (("CA", "achiral"),)
    assert aba.stereochemistry == (("CA", "S"),)
    assert aib.sidechain_permutations == (("CB1", "CB2"), ("CB2", "CB1"))
    assert aba.sidechain_permutations == (("CB", "CG"),)
    assert aib.torsions == ()
    assert aba.torsions == (("chi1", ("N", "CA", "CB", "CG")),)
    molecule = load_aib_template()
    assert Chem.FindMolChiralCenters(molecule, includeUnassigned=True) == []
    assert Chem.MolToInchiKey(molecule) == aib.source.inchikey
    with pytest.raises(ValueError, match="RANA currently supports"):
        resolve_ncaa("aib")


def test_aib_uses_pinned_ideal_coordinates():
    ccd = MMCIF2Dict(StringIO(AIB_CIF.read_text(encoding="utf-8")))
    expected = np.array([ccd[column] for column in IDEAL_COORDINATE_COLUMNS], dtype=float).T
    np.testing.assert_array_equal(load_aib_template().GetConformer().GetPositions(), expected)


@pytest.mark.parametrize("field,value,message", [
    ("backbone_heavy", ("N", "CA", "C", "O", "O"), "partition"),
    ("anchors", ("C", "CA", "N"), "anchors"),
    ("n_connection", PolymerConnection("CA", ("H2",)), "connection atoms"),
    ("c_connection", PolymerConnection("C", ("OXT",)), "leaving group"),
    ("n_connection", PolymerConnection("N", ("HXT",)), "leaving group"),
    ("attachments", (("CA", "CB1"),), "attachment"),
    ("torsions", (("chi1", ("N", "CA", "CB1", "CB2")),), "torsion path"),
    ("stereochemistry", (("CA", "S"),), "stereochemistry"),
    ("sidechain_permutations", (("CB1", "CB1"),), "label permutations"),
])
def test_reject_inconsistent_aib_roles(field, value, message):
    spec = replace(AIB_CHEMISTRY, **{field: value})
    if field == "n_connection" and value.atom == "N":
        spec = replace(spec, c_connection=PolymerConnection("C", ("OXT", "H2")))
    with pytest.raises(ValueError, match=message):
        validate_residue_graph(spec, load_aib_template())


def test_non_equivalent_atoms_cannot_be_swapped():
    spec = replace(ABA_CHEMISTRY, sidechain_permutations=(("CB", "CG"), ("CG", "CB")))
    with pytest.raises(ValueError, match="preserve the chemical graph"):
        validate_residue_graph(spec, load_aba_template())


def test_equivalent_graph_positions_must_preserve_atom_attributes():
    molecule = load_aib_template()
    molecule.GetAtomWithIdx(atom_names(molecule)["CB1"]).SetIsotope(13)
    spec = replace(AIB_CHEMISTRY, stereochemistry=(("CA", "unspecified"),))
    with pytest.raises(ValueError, match="preserve the chemical graph"):
        validate_residue_graph(spec, molecule)


def test_achiral_is_distinct_from_unspecified():
    molecule = load_aba_template()
    Chem.RemoveStereochemistry(molecule)
    validate_residue_graph(replace(ABA_CHEMISTRY, stereochemistry=(("CA", "unspecified"),)), molecule)
    for state in ("achiral", "S"):
        with pytest.raises(ValueError, match="CA stereochemistry mismatch"):
            validate_residue_graph(replace(ABA_CHEMISTRY, stereochemistry=(("CA", state),)), molecule)


@pytest.mark.parametrize("change,diagnostic", [
    (lambda content: b"data_AIB\n", "_chem_comp.id"),
    (lambda content: content.replace(b"2024-09-27", b"2024-09-28"), "revision mismatch"),
    (lambda content: content.replace(b"-1.298", b"nan"), "invalid ideal coordinates"),
    (lambda content: content.replace(b"AIB C   O    DOUB", b"AIB C   O    UNKN"), "UNKN"),
])
def test_rejects_invalid_resource_even_with_matching_hash(change, diagnostic):
    content = change(AIB_CIF.read_bytes())
    spec = replace(AIB_CHEMISTRY, source=replace(AIB_CHEMISTRY.source, sha256=sha256(content).hexdigest()))
    with pytest.raises(ValueError, match=diagnostic):
        load_ccd_template(spec, content)


def test_reject_changed_resource_bytes():
    with pytest.raises(ValueError, match="AIB resource hash mismatch"):
        load_ccd_template(AIB_CHEMISTRY, AIB_CIF.read_bytes() + b"\n")
