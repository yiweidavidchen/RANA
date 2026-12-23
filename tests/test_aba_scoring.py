"""Hand-checkable tests for the research-only ABA scorer."""
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem

from ncaa_site_rec.features import aba_scoring
from ncaa_site_rec.features.aba_geometry import sample_aba
from ncaa_site_rec.features.aba_scoring import scan_aba_sites, score_aba_site


def atom(name, xyz, *, chain="A", number=10, code="B", element=None):
    return dict(chain=chain, residue_number=number, insertion_code=code, residue_name="ALA",
                atom_name=name, element=element or name[0], x=xyz[0], y=xyz[1], z=xyz[2])


def backbone(*, code="B", offset=0):
    return [atom(name, (x + offset, y, z), code=code) for name, (x, y, z) in (
        ("N", (0., 1.46, 0.)), ("CA", (0., 0., 0.)), ("C", (1.52, 0., 0.)),
    )]


def test_hand_calculated_overlap_and_exclusion_mask(monkeypatch):
    def placed(*args):
        # Intentionally return CG first to check name-based row ordering.
        return {"CG": np.array([0., 0., 0.]), "CB": np.array([5., 0., 0.])}

    monkeypatch.setattr(aba_scoring, "place_aba_sidechain", placed)
    rows = [
        atom("N", (0., 0., 0.)), atom("CA", (5., 0., 0.)), atom("C", (5., 0., 0.)),
        atom("O", (5., 0., 0.)), atom("OXT", (0., 0., 0.)),
        atom("CB", (5., 0., 0.)), atom("CG", (0., 0., 0.)),
        atom("N", (5., 0., 0.), code=""), atom("C", (5., 0., 0.), chain="B"),
        atom("C", (0., 0., 0.), number=11), atom("D", (5., 0., 0.), chain="B"),
    ]
    site, states = score_aba_site(pd.DataFrame(rows), "A", 10, "B", sample_aba())
    expected = 2 * (1.70 + 1.55) ** 2 + 2 * (1.70 + 1.52) ** 2 + 2 * (1.70 + 1.70) ** 2
    assert [state["steric_score"] for state in states] == pytest.approx([expected] * 12)
    assert site["best_conformer_id"] == "ABA-000"


@pytest.mark.parametrize("anchors", [
    [[0., 1.46, 0.], [0., 0., 0.], [1.52, 0., 0.]],
    [[1.7, 3.4, -3.9], [2., 2., -4.], [3.45, 1.7, -3.7]],
])
def test_nested_scores_and_rigid_transform(anchors):
    rows = [atom(name, xyz) for name, xyz in zip(("N", "CA", "C"), anchors, strict=True)]
    rows.append(atom("O", np.array(anchors[1]) + [-1.7, -1.1, 0.2], chain="B"))
    atoms = pd.DataFrame(rows)
    results = [score_aba_site(atoms, "A", 10, "B", sample_aba(grid))
               for grid in ("coarse", "fine", "reference")]
    for (old, old_states), (new, new_states) in zip(results, results[1:]):
        assert old["status"] == new["status"] == "complete"
        assert new["min_steric_score"] <= old["min_steric_score"] + 1e-10
        lookup = {row["conformer_id"]: row["steric_score"] for row in new_states}
        assert all(row["steric_score"] == lookup[row["conformer_id"]] for row in old_states)

    moved = atoms.copy()
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    moved[["x", "y", "z"]] = atoms[["x", "y", "z"]].to_numpy() @ rotation.T + [3., 4., 8.]
    library = sample_aba()
    reordered = tuple(replace(state, molecule=Chem.RenumberAtoms(
        state.molecule, list(reversed(range(state.molecule.GetNumAtoms())))
    )) for state in library)
    _, moved_states = score_aba_site(moved, "A", 10, "B", reordered)
    assert [s["steric_score"] for s in moved_states] == pytest.approx(
        [s["steric_score"] for s in results[0][1]], rel=0, abs=1e-10
    )


def test_exact_zero_ties_and_first_minimum():
    def zero_environment(offset, code):
        rows = backbone(offset=offset, code=code)
        rows[0]["y"] = 4.
        rows[2]["x"] = offset + 4.
        return rows

    atoms = pd.DataFrame(zero_environment(0, "A") + zero_environment(30, "B"))
    sites, states, _ = scan_aba_sites(atoms, "A", "coarse")
    assert sites.status.tolist() == ["complete", "complete"]
    assert sites.classification_status.tolist() == ["not_configured", "not_configured"]
    assert (states.steric_score == 0).all()
    assert sites.steric_rank.tolist() == [1., 1.]
    assert sites.best_conformer_id.tolist() == ["ABA-000", "ABA-000"]


@pytest.mark.parametrize("bad_score", [np.nan, np.inf, -1.])
def test_invalid_score_withholds_site_aggregates_and_rank(monkeypatch, bad_score):
    scores = iter([0., bad_score] + [1.] * 10)
    monkeypatch.setattr(aba_scoring, "compute_steric_score", lambda overlaps: next(scores))
    sites, states, _ = scan_aba_sites(pd.DataFrame(backbone()), "A", "coarse")
    assert sites.status.tolist() == ["incomplete"]
    assert sites.n_conformers_expected.tolist() == [12]
    assert sites.n_conformers_scored.tolist() == [11]
    assert sites[["min_steric_score", "mean_steric_score", "median_steric_score",
                  "steric_rank", "best_conformer_id"]].isna().all().all()
    assert states.loc[1, "reason"] == "ValueError: invalid_conformer_score"


@pytest.mark.parametrize("damage", ["missing", "nonfinite_environment", "degenerate", "incompatible"])
def test_invalid_site_is_retained_without_rank(damage):
    rows = backbone()
    if damage == "missing":
        rows.pop()
    elif damage == "nonfinite_environment":
        rows.append(atom("C", (np.nan, 0., 0.), chain="B"))
    elif damage == "degenerate":
        rows[0]["y"] = 0.
    else:
        rows[0].update(x=-1., y=0.)
        rows[2].update(x=1., y=0.01)
    sites, _, _ = scan_aba_sites(pd.DataFrame(rows), "A", "coarse")
    assert sites.status.tolist() == ["failed"]
    assert sites.n_conformers_scored.tolist() == [0]
    assert sites.steric_rank.isna().all()
    assert sites.reason.iloc[0]
