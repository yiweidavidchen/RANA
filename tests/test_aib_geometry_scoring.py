"""Synthetic checks for the research-only AIB fixed geometry model."""

import math

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from docs.computational_cases.aib.chemistry import AIB_CHEMISTRY, load_aib_template
from docs.computational_cases.aib.geometry import (
    AIB_STATE_ID,
    compare_aib_methyls,
    place_aib,
)
from docs.computational_cases.aib.scoring import evaluate_aib_site, score_aib_coordinates
from ncaa_site_rec.features.chemistry import atom_names, resolve_ncaa

METHYLS = AIB_CHEMISTRY.sidechain_heavy


def named_template(template):
    xyz = template.GetConformer().GetPositions()
    return {name: xyz[index] for name, index in atom_names(template).items()}


def anchor_points():
    return {"N": np.array([0.4, 1.8, 0.0]), "CA": np.zeros(3), "C": np.array([1.7, 0.0, 0.0])}


def angle_at_ca(first, second):
    dot = np.dot(first, second) / (np.linalg.norm(first) * np.linalg.norm(second))
    return math.degrees(math.acos(float(np.clip(dot, -1, 1))))


def test_ideal_anchors_reproduce_both_methyl_coordinates_and_angles():
    template = load_aib_template()
    ideal = named_template(template)
    anchors = {name: ideal[name] for name in AIB_CHEMISTRY.anchors}
    placement = place_aib(template, anchors)
    for name in METHYLS:
        np.testing.assert_allclose(placement.methyl_coordinates[name], ideal[name], rtol=0, atol=1e-14)
    assert len(placement.angles) == 6
    for measurement in placement.angles.values():
        assert measurement.delta_deg == pytest.approx(0, abs=1e-12)


def test_distorted_anchors_preserve_the_methyl_pair_and_report_angle_deltas():
    template = load_aib_template()
    ideal = named_template(template)
    anchors = anchor_points()
    placed = place_aib(template, anchors)
    methyl_vectors = []
    ideal_vectors = []
    for name in METHYLS:
        methyl_vectors.append(placed.methyl_coordinates[name] - anchors["CA"])
        ideal_vectors.append(ideal[name] - ideal["CA"])
        assert np.linalg.norm(methyl_vectors[-1]) == pytest.approx(np.linalg.norm(ideal_vectors[-1]), abs=1e-12)
        for anchor in ("N", "C"):
            pair = placed.angles[anchor, "CA", name]
            assert pair.realized_deg == pytest.approx(angle_at_ca(anchors[anchor] - anchors["CA"], methyl_vectors[-1]))
            assert pair.ideal_deg == pytest.approx(angle_at_ca(ideal[anchor] - ideal["CA"], ideal_vectors[-1]))
    assert angle_at_ca(*methyl_vectors) == pytest.approx(angle_at_ca(*ideal_vectors), abs=1e-12)
    assert placed.angles["N", "CA", "C"].realized_deg == pytest.approx(77.47119229, abs=1e-8)
    assert abs(placed.angles["N", "CA", "CB1"].delta_deg) > 1


def proper_transform():
    return np.array([[0.0, -1.0, 0.0], [0.6, 0.0, -0.8], [0.8, 0.0, 0.6]]), np.array([5., -7., 2.])


def test_global_proper_transform_is_equivariant_with_the_same_angles():
    template = load_aib_template()
    anchors = anchor_points()
    rotation, translation = proper_transform()
    transformed = {name: rotation @ point + translation for name, point in anchors.items()}
    original = place_aib(template, anchors)
    moved = place_aib(template, transformed)
    for name in METHYLS:
        np.testing.assert_allclose(moved.methyl_coordinates[name],
                                   rotation @ original.methyl_coordinates[name] + translation,
                                   rtol=0, atol=1e-13)
    for angle, measurement in original.angles.items():
        assert moved.angles[angle].realized_deg == pytest.approx(measurement.realized_deg, abs=1e-12)
    # Test a signed volume so a reflected construction cannot pass bond-length checks alone.
    ideal = named_template(template)
    def volume(points):
        n, ca, c, cb = (points[name] for name in ("N", "CA", "C", "CB1"))
        return np.dot(np.cross(n - ca, c - ca), cb - ca)
    assert volume(ideal) * volume({**anchors, **original.methyl_coordinates}) > 0


def test_atom_order_seed_and_output_mutation_do_not_change_the_one_state():
    template = load_aib_template()
    ideal = named_template(template)
    anchors = anchor_points()
    reordered = Chem.RenumberAtoms(template, list(reversed(range(template.GetNumAtoms()))))
    initial = place_aib(template, anchors, seed=0)
    second = place_aib(reordered, dict(reversed(list(anchors.items()))), seed=99)
    assert initial.conformer_id == second.conformer_id == AIB_STATE_ID
    assert initial.torsion_angles_deg == second.torsion_angles_deg == {}
    assert tuple(initial.methyl_coordinates) == METHYLS
    assert initial.angles == second.angles
    for name in METHYLS:
        np.testing.assert_array_equal(initial.methyl_coordinates[name], second.methyl_coordinates[name])
    initial.methyl_coordinates["CB1"][:] = 100
    initial.torsion_angles_deg["spurious"] = 50
    assert initial.torsion_angles_deg == {}
    third = place_aib(template, anchors)
    np.testing.assert_array_equal(third.methyl_coordinates["CB1"], second.methyl_coordinates["CB1"])
    for name, point in named_template(template).items():
        np.testing.assert_array_equal(point, ideal[name])
    for name, point in anchors.items():
        np.testing.assert_array_equal(point, anchor_points()[name])


@pytest.mark.parametrize("changes,message", [
    ({"N": [0.0, float("nan"), 0.0]}, "nonfinite coordinates for N"),
    ({"C": [1.0, 0.0]}, "expected three coordinates for C"),
    ({"CA": [1.7, 0.0, 0.0]}, "coincident"),
    ({"N": [1.7, 0.0, 0.0]}, "coincident"),
    ({"N": [0.0, 1e-9, 0.0]}, "numerically indistinct"),
    ({"N": [-1.0, 0.0, 0.0]}, "collinear"),
    ({"N": [-1.0, 1e-10, 0.0]}, "numerically degenerate anchor angle"),
])
def test_invalid_frames_have_explicit_diagnostics(changes, message):
    with pytest.raises(ValueError, match=message):
        place_aib(load_aib_template(), {**anchor_points(), **changes})


def test_missing_anchor_is_distinct_from_bad_coordinate_precision():
    template = load_aib_template()
    with pytest.raises(ValueError, match="missing N"):
        place_aib(template, {"CA": [0, 0, 0], "C": [1, 0, 0]})
    anchors = {name: point * 4 + 1e16 for name, point in anchor_points().items()}
    with pytest.raises(ValueError, match="coordinate precision"):
        place_aib(template, anchors)


def test_nearly_collinear_but_resolvable_frame_is_placeable():
    template = load_aib_template()
    anchors = {**anchor_points(), "N": [-1.0, 2e-8, 0.0]}
    result = place_aib(template, anchors)
    for name in METHYLS:
        ideal = named_template(template)
        assert np.linalg.norm(result.methyl_coordinates[name] - anchors["CA"]) == pytest.approx(
            np.linalg.norm(ideal[name] - ideal["CA"]), abs=1e-12
        )
    assert result.angles["N", "CA", "C"].realized_deg > 179.9


def test_fixed_frame_comparison_uses_only_label_permutations():
    reference = {"CB1": [2, 0, 0], "CB2": [0, 1, 0]}
    same = compare_aib_methyls(reference, reference)
    swapped = compare_aib_methyls(reference, {"CB2": reference["CB1"], "CB1": reference["CB2"]})
    assert same.rmsd_a == swapped.rmsd_a == 0
    assert swapped.mapping == {"CB1": "CB2", "CB2": "CB1"}
    assert swapped.residuals_a == {"CB1": 0.0, "CB2": 0.0}
    displaced = compare_aib_methyls(reference, {"CB1": [2, 0, 0.25], "CB2": [0, 1, 0]})
    assert displaced.rmsd_a == pytest.approx(0.25 / math.sqrt(2))
    assert displaced.residuals_a == {"CB1": 0.25, "CB2": 0.0}
    reflected = compare_aib_methyls(reference, {"CB1": [-2, 0, 0], "CB2": [0, 1, 0]})
    assert reflected.rmsd_a > 0
    translated = compare_aib_methyls(reference, {"CB1": [2, 0, 1], "CB2": [0, 1, 1]})
    assert translated.rmsd_a == pytest.approx(1)


def test_exact_symmetry_tie_prefers_identity():
    result = compare_aib_methyls(
        {"CB1": [-1, 0, 0], "CB2": [1, 0, 0]},
        {"CB1": [0, 1, 0], "CB2": [0, -1, 0]},
    )
    assert result.mapping == {"CB1": "CB1", "CB2": "CB2"}
    assert result.rmsd_a == pytest.approx(math.sqrt(2))


def atom(name, xyz, *, chain="A", number=10, code="B", element=None):
    return dict(chain=chain, residue_number=number, insertion_code=code, residue_name="ALA",
                atom_name=name, element=element or name[0], x=xyz[0], y=xyz[1], z=xyz[2])


def test_hand_calculated_overlap_excludes_only_target_bonded_pairs():
    template = load_aib_template()
    methyls = {"CB1": [0, 0, 0], "CB2": [4, 0, 0]}
    atoms = pd.DataFrame([
        atom("N", [2, 0, 0]), atom("C", [2, 0, 0]),
        atom("CA", [0, 0, 0]), atom("CB", [0, 0, 0]),
        atom("O", [-1, 0, 0]), atom("OXT", [5.5, 0, 0]),
        atom("N", [-2, 0, 0], code="A"), atom("C", [5, 0, 0], chain="B"),
        atom("S", [6, 0, 0], number=11), atom("H", [0, 0, 0], chain="B"),
        atom("D", [4, 0, 0], chain="B"),
    ])
    snapshot = atoms.copy(deep=True)
    result = score_aib_coordinates(template, methyls, atoms, "A", 10, "B")
    expected_cb1 = (3.22 - 1)**2 + (3.25 - 2)**2
    expected_cb2 = (3.22 - 1.5)**2 + (3.40 - 1)**2 + (3.50 - 2)**2
    assert result.methyl_overlap_a2 == pytest.approx({"CB1": expected_cb1, "CB2": expected_cb2})
    assert result.overlap_a2 == pytest.approx(expected_cb1 + expected_cb2)
    assert result.excluded_target_pairs == (("CB1", "N"), ("CB1", "C"), ("CB2", "N"), ("CB2", "C"))
    assert result.eligible_internal_pairs == 0
    reordered = Chem.RenumberAtoms(template, list(reversed(range(template.GetNumAtoms()))))
    swapped = score_aib_coordinates(reordered, {"CB2": methyls["CB1"], "CB1": methyls["CB2"]}, atoms, "A", 10, "B")
    assert swapped.overlap_a2 == result.overlap_a2
    assert swapped.methyl_overlap_a2 == {
        "CB1": result.methyl_overlap_a2["CB2"], "CB2": result.methyl_overlap_a2["CB1"],
    }
    pd.testing.assert_frame_equal(atoms, snapshot)


def test_site_evaluation_remains_internal_and_is_transform_and_seed_invariant():
    atoms = pd.DataFrame([atom(name, point) for name, point in anchor_points().items()]
                         + [atom("O", [-1, -1, 1], chain="B")])
    original = evaluate_aib_site(atoms, "A", 10, "B", seed=1)
    rotation, translation = proper_transform()
    moved_atoms = atoms.copy()
    moved_atoms[["x", "y", "z"]] = atoms[["x", "y", "z"]].to_numpy() @ rotation.T + translation
    moved = evaluate_aib_site(moved_atoms, "A", 10, "B", seed=2)
    assert original.status == moved.status == "complete"
    assert original.n_conformers_scored == original.n_conformers_expected == 1
    assert original.reason == ""
    assert original.placement.conformer_id == moved.placement.conformer_id == AIB_STATE_ID
    assert original.sterics.overlap_a2 > 0
    assert moved.sterics.overlap_a2 == pytest.approx(original.sterics.overlap_a2, abs=1e-12)
    with pytest.raises(ValueError, match="RANA currently supports"):
        resolve_ncaa("aib")


@pytest.mark.parametrize("damage,status,message", [
    ("missing", "failed", "Expected exactly one N atom at A:10B"),
    ("duplicate", "failed", "Expected exactly one N atom at A:10B"),
    ("nonfinite_anchor", "failed", "nonfinite coordinates for N"),
    ("nonfinite_environment", "incomplete", "nonfinite environment coordinates"),
    ("unsupported_element", "incomplete", "unsupported element 'FE'"),
])
def test_site_failure_retains_identity_and_any_constructed_geometry(damage, status, message):
    rows = [atom(name, point) for name, point in anchor_points().items()]
    if damage == "missing":
        rows.pop(0)
    elif damage == "duplicate":
        rows.append(rows[0].copy())
    elif damage == "nonfinite_anchor":
        rows[0]["x"] = np.nan
    elif damage == "nonfinite_environment":
        rows.append(atom("O", [0, 0, np.inf], code="A"))
    else:
        rows.append(atom("FE", [1, 2, 3], chain="B", element="FE"))
    result = evaluate_aib_site(pd.DataFrame(rows), "A", 10, "B")
    assert result.status == status
    assert (result.chain, result.residue_number, result.insertion_code) == ("A", 10, "B")
    assert message in result.reason
    assert result.n_conformers_expected == 1 and result.n_conformers_scored == 0
    assert (result.placement is not None) == (status == "incomplete")
    assert result.sterics is None
