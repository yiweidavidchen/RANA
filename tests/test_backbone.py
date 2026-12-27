"""Synthetic geometry and verified connectivity checks for backbone descriptors."""

from dataclasses import replace
import math

from Bio.PDB.vectors import Vector, calc_dihedral
import numpy as np
import pandas as pd
import pytest

from docs.computational_cases.aib.scoring import evaluate_aib_site
from ncaa_site_rec.features.backbone import (
    BackboneAtom,
    BackboneResidue,
    PeptideLink,
    ResidueKey,
    describe_backbone,
    signed_dihedral,
    wrap_degrees,
)
from ncaa_site_rec.features.site_ranking import rank_sites


def torsion_points(angle):
    angle = math.radians(angle)
    return np.array([[0, 1, 0], [0, 0, 0], [1, 0, 0], [1, math.cos(angle), math.sin(angle)]])


@pytest.mark.parametrize("angle,expected", [
    (0, 0), (30, 30), (-120, -120), (90, 90), (-90, -90), (180, -180), (-180, -180),
])
def test_signed_dihedral_conventions(angle, expected):
    points = torsion_points(angle)
    result = signed_dihedral(*points)
    assert result.status == "measured"
    assert result.degrees == pytest.approx(expected, abs=1e-12)
    if 0 < abs(expected) < 180:
        independent = math.degrees(calc_dihedral(*(Vector(*point) for point in points)))
        assert wrap_degrees(independent) == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("angle,expected", [
    (-540, -180), (540, -180), (181, -179), (-181, 179), (720 + 35, 35), (-1e-14, -1e-14),
])
def test_wrapping_is_periodic_and_preserves_small_signed_values(angle, expected):
    assert wrap_degrees(angle) == expected


def test_proper_motion_preserves_angle_and_reflection_flips_sign():
    points = torsion_points(57)
    rotation = np.array([[0., -1., 0.], [.6, 0., -.8], [.8, 0., .6]])
    translation = np.array([5., -7., 2.])
    moved = points @ rotation.T + translation
    reflected = moved * [-1, 1, 1]
    assert signed_dihedral(*moved).degrees == pytest.approx(57, abs=1e-12)
    assert signed_dihedral(*reflected).degrees == pytest.approx(-57, abs=1e-12)


@pytest.mark.parametrize("change,status", [
    ([1, 0], "invalid_coordinate"),
    (["invalid", 1, 1], "invalid_coordinate"),
    ([1, 1, np.inf], "nonfinite_coordinate"),
    ([1, 0, 0], "degenerate_geometry"),
    ([2, 0, 0], "degenerate_geometry"),
    ([2, 0, 1e-10], "degenerate_geometry"),
])
def test_invalid_dihedrals_have_no_numerical_value(change, status):
    first, second, third, _ = torsion_points(45)
    result = signed_dihedral(first, second, third, change)
    assert result.status == status
    assert result.degrees is None
    assert result.detail


def polymer(*atoms, **options):
    return BackboneResidue(tuple(BackboneAtom(*atom) for atom in atoms), is_polymer=True, **options)


def linked_fragment():
    previous, middle, following = (ResidueKey(1, "A", 10), ResidueKey(1, "A", 10, "B"), ResidueKey(1, "A", 27))
    residues = {
        middle: polymer(("N", (0, 0, 0)), ("CA", (1, 0, 0)), ("C", (1, 0, 1))),
        following: polymer(("N", (1, 1, 1)), ("CA", (2, 1, 1)), ("C", (2, 1, 2)), c_boundary="terminus"),
        previous: polymer(("N", (-1, 0, 0)), ("CA", (-1, 1, 0)), ("C", (0, 1, 0)), n_boundary="terminus"),
    }
    return residues, (PeptideLink(previous, middle), PeptideLink(middle, following)), (previous, middle, following)


def test_explicit_links_resolve_nonconsecutive_and_insertion_code_positions():
    residues, links, (previous, middle, following) = linked_fragment()
    result = describe_backbone(residues, reversed(links), include_omega=True)
    descriptor = result[middle]
    assert (descriptor.previous, descriptor.following) == (previous, following)
    assert (descriptor.phi.degrees, descriptor.psi.degrees, descriptor.omega_to_next.degrees) == (90, -90, -90)
    assert result[previous].phi.status == result[following].psi.status == "terminus"
    assert result[following].omega_to_next.status == "terminus"
    assert describe_backbone(residues, links)[middle].omega_to_next is None


def test_chain_break_and_unknown_links_are_distinct_and_never_inferred():
    residues, links, (previous, middle, following) = linked_fragment()
    residues[middle] = replace(residues[middle], c_boundary="chain_break")
    residues[following] = replace(residues[following], n_boundary="chain_break")
    unrelated = ResidueKey(1, "A", 11)
    residues[unrelated] = polymer(("N", (1, 1, 1)), ("CA", (2, 1, 1)), ("C", (2, 1, 2)))
    result = describe_backbone(residues, links[:1], include_omega=True)
    assert result[middle].phi.degrees == 90
    assert result[middle].psi.status == result[middle].omega_to_next.status == "chain_break"
    assert result[following].phi.status == "chain_break"
    assert result[unrelated].phi.status == result[unrelated].psi.status == "unverified_link"
    assert result[middle].psi.degrees is None


def test_polymer_membership_and_model_chain_scope_are_explicit():
    residues, links, (_, middle, following) = linked_fragment()
    same_number_other_chain = replace(middle, chain="B")
    same_number_other_model = replace(middle, model=2)
    colocated_ligand = replace(middle, chain="L")
    residues[same_number_other_chain] = residues[middle]
    residues[same_number_other_model] = residues[middle]
    residues[colocated_ligand] = replace(residues[middle], is_polymer=False)
    result = describe_backbone(residues, links, include_omega=True)
    assert result[middle].phi.degrees == 90
    for key in (same_number_other_chain, same_number_other_model):
        assert result[key].psi.status == "unverified_link"
    assert result[colocated_ligand].phi.status == result[colocated_ligand].omega_to_next.status == "non_polymer"
    for key in (same_number_other_chain, same_number_other_model):
        with pytest.raises(ValueError, match="one model and chain"):
            describe_backbone(residues, [PeptideLink(key, following)])
    with pytest.raises(ValueError, match="non-polymer"):
        describe_backbone(residues, [PeptideLink(colocated_ligand, following)])


def test_conflicting_duplicate_and_unknown_links_are_rejected():
    residues, links, (previous, middle, following) = linked_fragment()
    with pytest.raises(ValueError, match="Duplicate or ambiguous"):
        describe_backbone(residues, [*links, PeptideLink(previous, following)])
    with pytest.raises(ValueError, match="missing residue"):
        describe_backbone(residues, [PeptideLink(ResidueKey(1, "A", 99), middle)])
    residues[middle] = replace(residues[middle], n_boundary="chain_break")
    with pytest.raises(ValueError, match="declared boundary"):
        describe_backbone(residues, links)


def test_missing_atom_disables_only_angles_that_use_it():
    residues, links, (previous, middle, following) = linked_fragment()
    residues[following] = replace(residues[following], atoms=residues[following].atoms[:1])
    result = describe_backbone(residues, links, include_omega=True)
    assert result[middle].phi.degrees == 90
    assert result[middle].psi.degrees == -90
    assert result[middle].omega_to_next.status == "missing_atom"
    assert "No CA" in result[middle].omega_to_next.detail
    residues[previous] = replace(residues[previous], atoms=())
    result = describe_backbone(residues, links)
    assert result[middle].phi.status == "missing_atom"
    assert result[middle].previous == previous
    assert result[middle].psi.degrees == -90


def test_altloc_requires_coherent_residue_choice_and_only_uses_shared_fallback():
    residues, links, (_, middle, _) = linked_fragment()
    atoms = (
        BackboneAtom("N", (0, 0, 0)), BackboneAtom("CA", (1, 0, 0)),
        BackboneAtom("C", (1, 0, 2)), BackboneAtom("C", (1, 0, 1), "A"),
        BackboneAtom("C", (1, 0, -1), "B"),
    )
    residues[middle] = replace(residues[middle], atoms=atoms)
    assert describe_backbone(residues, links)[middle].phi.status == "ambiguous_altloc"
    for label, expected in (("A", 90), ("B", -90), ("", 90)):
        residues[middle] = replace(residues[middle], selected_altloc=label)
        result = describe_backbone(residues, links)[middle]
        assert result.selected_altloc == label and result.phi.degrees == expected
    residues[middle] = replace(residues[middle], atoms=atoms[:2] + atoms[-1:], selected_altloc="A")
    assert describe_backbone(residues, links)[middle].phi.status == "missing_atom"
    residues[middle] = replace(residues[middle], selected_altloc=None)
    assert describe_backbone(residues, links)[middle].selected_altloc == "B"
    residues[middle] = replace(residues[middle], atoms=atoms[:2] + atoms[-1:] * 2)
    assert describe_backbone(residues, links)[middle].phi.status == "ambiguous_atom"


def test_nonfinite_coordinate_and_collinear_plane_are_local_diagnostics():
    residues, links, (previous, middle, _) = linked_fragment()
    residues[previous] = polymer(("C", (float("nan"), 1, 0)))
    result = describe_backbone(residues, links)[middle]
    assert result.phi.status == "nonfinite_coordinate" and result.phi.degrees is None
    assert result.psi.degrees == -90
    residues[previous] = polymer(("C", (-1, 0, 0)))
    assert describe_backbone(residues, links)[middle].phi.status == "degenerate_geometry"


def test_missing_descriptors_do_not_change_aib_overlap_or_legacy_ranks():
    residues, _, (_, middle, _) = linked_fragment()
    atoms = pd.DataFrame([
        dict(chain="A", residue_number=10, insertion_code="B", residue_name="ALA",
             atom_name=atom.name, element=atom.name[0], **dict(zip(("x", "y", "z"), atom.xyz)))
        for atom in residues[middle].atoms
    ])
    scored = evaluate_aib_site(atoms, "A", 10, "B")
    assert scored.status == "complete"
    table = pd.DataFrame({"status": ["scored", "scored"], "min_steric_score": [1., 0.], "residue_name": ["ALA", "GLY"]})
    ranks = rank_sites(table, ncaa="abu")
    unavailable = describe_backbone({middle: residues[middle]}, [])[middle]
    assert unavailable.phi.status == unavailable.psi.status == "unverified_link"
    assert evaluate_aib_site(atoms, "A", 10, "B").sterics == scored.sterics
    pd.testing.assert_frame_equal(rank_sites(table, ncaa="abu"), ranks)
