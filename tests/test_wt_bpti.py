"""Controlled mapping, proper-rotation, and paired-reference checks."""
import numpy as np
import pytest

from docs.computational_cases.abu.run_wt_bpti import (
    align_backbones, compare_grid, match_canonical, shell_changes,
)


def test_maps_bpti_label_and_confirms_author_and_insertion_keys():
    canonical = {"bpti_label_chain": "Q", "observed_residues": [
        dict(label_chain="A", label_sequence=5, chain="A", residue_number=42, insertion_code="B", residue_name="CYS"),
        dict(label_chain="Q", label_sequence=5, chain="B", residue_number=42, insertion_code="B", residue_name="CYS"),
    ]}
    native = dict(label_chain="M", label_sequence=5, chain="B", residue_number=42, insertion_code="B", residue_name="ABA")
    assert match_canonical(canonical, native) == canonical["observed_residues"][1]
    with pytest.raises(ValueError, match="Unverified"):
        match_canonical(canonical, {**native, "insertion_code": ""})
    canonical["observed_residues"].append(canonical["observed_residues"][1])
    with pytest.raises(ValueError, match="Unverified"):
        match_canonical(canonical, native)


def test_proper_alignment_matches_anchors_and_transforms_sidechain():
    backbone = np.array([[0., 1., 0.], [0., 0., 0.], [2., 0., 0.]])
    turn = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    shift = np.array([2., -7., 5.])
    target = backbone @ turn + shift
    rotation, translation, rmsd = align_backbones(backbone, target)
    assert np.linalg.det(rotation) == pytest.approx(1.)
    assert rmsd == pytest.approx(0., abs=1e-12)
    sidechain = np.array([[.1, -.7, -.8], [.1, -.8, -2.2]])
    np.testing.assert_allclose(sidechain @ rotation + translation, sidechain @ turn + shift, atol=1e-12)
    with pytest.raises(ValueError, match="Degenerate"):
        align_backbones(np.array([[0., 1., 0.], [0., 0., 0.], [0., 2., 0.]]), target)


def test_reference_comparison_keeps_frame_coverage_and_score_distinct():
    canonical = [dict(conformer_id="ABA-000", chi1_deg=-180, steric_score=.3),
                 dict(conformer_id="ABA-180", chi1_deg=0, steric_score=.1)]
    native = [dict(conformer_id="ABA-000", sampled_chi1_deg=-180, steric_score_a2=.05, rmsd_a=.2),
              dict(conformer_id="ABA-180", sampled_chi1_deg=0, steric_score_a2=.5, rmsd_a=2.)]
    geometry = [dict(cb_error_a=.2, cg_error_a=.5, rmsd_a=.38), dict(cb_error_a=.2, cg_error_a=2., rmsd_a=1.42)]
    row, states = compare_grid(canonical, native, geometry, 179, 180)
    assert row["nearest_angle_id"] == row["canonical_best_geometry_id"] == "ABA-000"
    assert row["nearest_angle_error_deg"] == 1
    assert row["nearest_angle_canonical_overlap_a2"] == .3
    assert row["nearest_angle_native_overlap_a2"] == .05
    assert row["canonical_minimum_conformer_id"] == "ABA-180"
    assert row["native_minimum_conformer_id"] == "ABA-000"
    assert row["canonical_minimum_rmsd_a"] == 1.42
    assert row["minimum_overlap_delta_a2"] == pytest.approx(.05)
    assert row["mean_overlap_delta_a2"] == pytest.approx(-.075)
    assert row["median_overlap_delta_a2"] == pytest.approx(-.075)
    assert states[0]["canonical_delta_from_minimum_a2"] == pytest.approx(.2)
    with pytest.raises(ValueError, match="ordering differ"):
        compare_grid(canonical, list(reversed(native)), geometry, 179, 180)


def test_local_context_compares_complete_residue_keys():
    cys = dict(chain="B", residue_number=55, insertion_code="", residue_name="CYS", distance_a=3.5)
    abu = {**cys, "residue_name": "ABA"}
    insert = {**abu, "insertion_code": "A"}
    result = shell_changes([cys], [abu, insert])
    assert result["canonical_only"] == []
    assert result["native_only"] == [insert]
    assert result["changed_identity"] == [{"canonical": cys, "native": abu}]
