"""Controlled fixtures for validation-only native ABA reconstruction."""
from copy import deepcopy

import numpy as np
import pandas as pd
import pytest

from docs.computational_cases.abu.bpti_structure import parse_bpti, select_residue_atoms
from docs.computational_cases.abu.run_bpti import (
    ca_handedness, circular_error, longest_periodic_run, observed_chi1, position_errors, reconstruct,
)
from ncaa_site_rec.features.aba_geometry import place_aba_sidechain, sample_aba
from ncaa_site_rec.features.aba_scoring import prepare_aba_environment, score_aba_coordinates


@pytest.fixture
def bpti_cif():
    cif = {}

    def columns(category, fields, data):
        for name, column in zip(fields.split(), zip(*data, strict=True), strict=True):
            cif[f"_{category}.{name}"] = [str(value) for value in column]

    columns("entity", "id pdbx_description pdbx_mutation", [
        ("1", "Trypsin II", "S195A"), ("2", "Pancreatic trypsin inhibitor", "ABA"), ("3", "ligand", "?"),
    ])
    columns("entity_poly", "entity_id type", [("1", "polypeptide(L)"), ("2", "polypeptide(L)")])
    columns("struct_asym", "id entity_id", [("T", "1"), ("P", "2"), ("L", "3")])
    columns("entity_poly_seq", "entity_id num mon_id", [("1", 1, "ALA"), ("2", 5, "ABA"), ("2", 6, "ABA")])
    columns("chem_comp", "id type", [("ABA", "L-peptide linking")])
    columns("pdbx_struct_mod_residue", "label_asym_id label_seq_id label_comp_id auth_asym_id auth_seq_id PDB_ins_code",
            [("P", 5, "ABA", "B", 20, "A"), ("P", 6, "ABA", "B", 20, "?")])
    atoms = []
    n, ca, c = np.array([[0., 1.46, 0.], [0., 0., 0.], [1.52, 0., 0.]])
    sidechain = place_aba_sidechain(sample_aba()[4].molecule, n, ca, c)
    for label, entity, seq, name, auth, num, ins, offset in (
        ("P", "2", 5, "ABA", "B", 20, "A", 0), ("P", "2", 6, "ABA", "B", 20, "?", 4),
        ("T", "1", 1, "ALA", "A", 20, "A", 8), ("L", "3", ".", "ABA", "B", 20, "A", 0),
    ):
        for atom, xyz in {"N": n, "CA": ca, "C": c, "O": c + [0., 1.2, 0.], **sidechain}.items():
            atoms.append((label, entity, seq, name, auth, num, ins, atom, ".", atom[0],
                          1, *(xyz + [offset, 0., 0.]), 1))
    columns("atom_site", "label_asym_id label_entity_id label_seq_id label_comp_id auth_asym_id auth_seq_id "
            "pdbx_PDB_ins_code label_atom_id label_alt_id type_symbol occupancy Cartn_x Cartn_y Cartn_z "
            "pdbx_PDB_model_num", atoms)
    cif.update({"_entry.id": ["TEST"], "_exptl.method": ["X-RAY DIFFRACTION"],
                "_refine.ls_d_res_high": ["1.7"], "_refine.ls_R_factor_R_work": [".2"],
                "_refine.ls_R_factor_R_free": [".22"], "_citation.pdbx_database_id_DOI": ["test"],
                "_pdbx_audit_revision_history.revision_date": ["2026-12-23"]})
    return cif


def test_polymer_aba_identity_observed_coordinates_and_environment(bpti_cif):
    atoms, manifest = parse_bpti(bpti_cif)
    t, neighbor = manifest["aba_targets"]
    assert [(x["label_chain"], x["label_sequence"], x["chain"], x["residue_number"], x["insertion_code"])
            for x in (t, neighbor)] == [("P", 5, "B", 20, "A"), ("P", 6, "B", 20, "")]
    assert manifest["excluded_atom_records"] == {"ABA": 6}
    assert set(atoms.label_chain) == {"P", "T"}
    for atom in ("CB", "CG"):
        selected = atoms.loc[atoms.label_chain.eq("P") & atoms.label_sequence.eq(5) & atoms.atom_name.eq(atom)]
        assert t["atoms"][atom]["xyz"] == selected[["x", "y", "z"]].iloc[0].tolist()
    coords, elements, mask = prepare_aba_environment(atoms, "B", 20, "A")
    assert len(coords) == len(elements) == 15
    assert sum(mask) == 2
    retained = [np.array(neighbor["atoms"][atom]["xyz"]) for atom in ("CB", "CG")]
    assert all(np.any(np.all(coords == point, axis=1)) for point in retained)


def test_altloc_selects_one_residue_conformer_and_reports_ties():
    atoms = pd.DataFrame([
        ("N", "", 1), ("CB", "A", .6), ("CG", "A", .4), ("CB", "B", .3), ("CG", "B", .7),
        ("O", "", 1), ("O", "B", .5),
    ], columns=["atom_name", "altloc", "occupancy"])
    chosen, decision = select_residue_atoms(atoms)
    assert decision["selected_altloc"] == "A"
    assert decision["occupancy_tie"] == ["A", "B"]
    assert chosen.altloc.tolist() == ["", "A", "A", ""]
    atoms.loc[4, "occupancy"] = .8
    chosen, decision = select_residue_atoms(atoms)
    assert decision["selected_altloc"] == "B"
    assert decision["occupancy_tie"] == []
    assert chosen.altloc.tolist() == ["", "B", "B", "B"]
    assert chosen.atom_name.is_unique


def test_reports_missing_target_atom(bpti_cif):
    cif = deepcopy(bpti_cif)
    for key in cif:
        if key.startswith("_atom_site."):
            del cif[key][5]
    atoms, manifest = parse_bpti(cif)
    t = manifest["aba_targets"][0]
    assert t["missing_atoms"] == ["CG"]
    site, states = reconstruct(atoms, t, sample_aba(), "coarse", 1.)
    assert site["status"] == "failed" and site["reason"] == "missing_atoms: CG"
    assert states == []


def test_refuses_multiple_models_and_identity_conflicts(bpti_cif):
    cif = deepcopy(bpti_cif)
    cif["_atom_site.pdbx_PDB_model_num"][0] = "2"
    with pytest.raises(ValueError, match="Deposited models"):
        parse_bpti(cif)
    bpti_cif["_atom_site.auth_seq_id"][0] = "21"
    with pytest.raises(ValueError, match="Ambiguous auth residue identities"):
        parse_bpti(bpti_cif)


def test_circular_error_named_rmsd_and_periodic_run():
    assert circular_error(179, -179) == 2
    assert circular_error(-180, 180) == 0
    modeled = {"CG": np.array([3., 0., 0.]), "CB": np.array([0., 0., 0.])}
    observed = {"CB": np.array([0., 4., 0.]), "CG": np.array([0., 0., 0.])}
    assert position_errors(modeled, observed) == pytest.approx(
        {"cb_error_a": 4., "cg_error_a": 3., "rmsd_a": np.sqrt(12.5)}
    )
    assert longest_periodic_run([True, False, True, True]) == 3


def test_reconstruction_keeps_coverage_and_score_selection_separate(bpti_cif):
    atoms, manifest = parse_bpti(bpti_cif)
    target = manifest["aba_targets"][0]
    observed = {n: np.array(row["xyz"]) for n, row in target["atoms"].items()}
    library = sample_aba()
    assert observed_chi1(observed) == pytest.approx(-60)
    site, states = reconstruct(atoms, target, library, "coarse", ca_handedness(observed))
    assert site["status"] == "complete"
    assert site["nearest_angle_conformer_id"] == site["nearest_geometry_conformer_id"] == "ABA-120"
    assert site["nearest_geometry_rmsd_a"] == pytest.approx(0, abs=1e-12)
    env = prepare_aba_environment(atoms, "B", 20, "A")
    assert site["observed_steric_score_a2"] == score_aba_coordinates(observed, env)
    assert site["observed_steric_score_a2"] == site["nearest_geometry_steric_score_a2"]
    assert site["minimum_overlap_steric_rank"] == 1
    assert len(states) == 12
