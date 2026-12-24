"""Controlled geometry checks for the internal ABA conformer library."""
import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from ncaa_site_rec.features.aba import ABA_TEMPLATE, load_aba_template
from ncaa_site_rec.features.aba_geometry import place_aba_sidechain, sample_aba, set_aba_chi1
from ncaa_site_rec.features.chemistry import atom_names


def chi1(molecule):
    lookup = atom_names(molecule)
    (_, names), = ABA_TEMPLATE.torsions
    return rdMolTransforms.GetDihedralDeg(
        molecule.GetConformer(), *(lookup[name] for name in names)
    )


def periodic_error(actual, expected):
    return abs((actual - expected + 180.0) % 360.0 - 180.0)


def test_aba_grid_contract_and_determinism():
    reference = sample_aba("reference")
    assert [state.chi1_deg for state in reference] == list(range(-180, 180))
    assert [state.id for state in reference] == [f"ABA-{index:03d}" for index in range(360)]
    cg = atom_names(reference[0].molecule)["CG"]
    assert len({tuple(state.molecule.GetConformer().GetPositions()[cg]) for state in reference}) == 360
    for states, expected in (
        (sample_aba(), reference[::30]),
        (sample_aba("fine"), reference[::10]),
        (sample_aba("reference"), reference),
    ):
        assert [(s.id, s.chi1_deg) for s in states] == [(s.id, s.chi1_deg) for s in expected]
        for state, match in zip(states, expected, strict=True):
            np.testing.assert_array_equal(
                state.molecule.GetConformer().GetPositions(),
                match.molecule.GetConformer().GetPositions(),
            )
    error = max(periodic_error(chi1(s.molecule), s.chi1_deg) for s in reference)
    print(f"Maximum sampled chi1 error: {error:.3e} deg")
    assert error <= 1e-10


@pytest.mark.parametrize("angle", [-180, -70.25, 0, 179])
def test_aba_chi1_periodicity_and_named_atom_order(angle):
    template = load_aba_template()
    coords = template.GetConformer().GetPositions()
    reordered = Chem.RenumberAtoms(template, list(reversed(range(template.GetNumAtoms()))))
    state = set_aba_chi1(template, angle)
    equivalent = set_aba_chi1(reordered, angle + 360)
    by_name = atom_names(equivalent)
    permutation = [by_name[name] for name in atom_names(state)]
    np.testing.assert_allclose(
        state.GetConformer().GetPositions(),
        equivalent.GetConformer().GetPositions()[permutation],
        rtol=0,
        atol=1e-12,
    )
    assert periodic_error(chi1(state), angle) <= 1e-10
    np.testing.assert_array_equal(template.GetConformer().GetPositions(), coords)


def test_aba_states_have_independent_molecules():
    template = load_aba_template()
    xyz = template.GetConformer().GetPositions()
    states = sample_aba()
    other_xyz = states[1].molecule.GetConformer().GetPositions()
    states[0].molecule.GetConformer().SetAtomPosition(0, (500.0, 0.0, 0.0))
    states[0].molecule.GetAtomWithIdx(0).SetProp("ccd_atom_id", "CHANGED")
    np.testing.assert_array_equal(states[1].molecule.GetConformer().GetPositions(), other_xyz)
    np.testing.assert_array_equal(load_aba_template().GetConformer().GetPositions(), xyz)
    assert "N" in atom_names(sample_aba()[0].molecule)


def test_aba_placement_geometry_across_reference_grid():
    fixtures = [
        np.array([[0., 1.46, 0.], [0., 0., 0.], [1.52, 0., 0.]]),
        np.array([[1.7, 3.4, -3.9], [2., 2., -4.], [3.45, 1.7, -3.7]]),
    ]
    rotation = np.array([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    translation = np.array([5., -3., 11.])
    errors = dict(length_A=0., angle_deg=0., chi1_deg=0., rigid_A=0., atom_order_A=0.)
    length_names = [("CA", "CB"), ("CB", "CG")]
    angle_names = [("N", "CA", "CB"), ("C", "CA", "CB"), ("CA", "CB", "CG")]
    for state in sample_aba("reference"):
        molecule = state.molecule
        lookup = atom_names(molecule)
        source = molecule.GetConformer()
        original = source.GetPositions()
        reverse = Chem.RenumberAtoms(molecule, list(reversed(range(molecule.GetNumAtoms()))))
        for anchors in fixtures:
            snapshot = anchors.copy()
            placed = place_aba_sidechain(molecule, *anchors)
            assert tuple(placed) == ("CB", "CG")
            np.testing.assert_array_equal(anchors, snapshot)
            moved = place_aba_sidechain(molecule, *(anchors @ rotation.T + translation))
            reordered = place_aba_sidechain(reverse, *anchors)
            for name, coordinates in placed.items():
                errors["rigid_A"] = max(errors["rigid_A"], np.linalg.norm(
                    moved[name] - (coordinates @ rotation.T + translation)
                ))
                errors["atom_order_A"] = max(errors["atom_order_A"], np.linalg.norm(
                    reordered[name] - coordinates
                ))

            # Reconstruct HA only for assigning coordinate-derived CA stereochemistry.
            probe = Chem.Mol(molecule)
            conformer = probe.GetConformer()
            for name, point in zip(("N", "CA", "C"), anchors, strict=True):
                conformer.SetAtomPosition(lookup[name], point)
            for name, point in placed.items():
                conformer.SetAtomPosition(lookup[name], point)
            n, ca, c = anchors
            vectors = np.array([n - ca, c - ca, placed["CB"] - ca])
            ha = -np.sum(vectors / np.linalg.norm(vectors, axis=1)[:, None], axis=0)
            conformer.SetAtomPosition(lookup["HA"], ca + ha / np.linalg.norm(ha))
            Chem.AssignAtomChiralTagsFromStructure(probe, replaceExistingTags=True)
            Chem.AssignStereochemistry(probe, cleanIt=True, force=True)
            assert probe.GetAtomWithIdx(lookup["CA"]).GetProp("_CIPCode") == "S"
            assert Chem.MolToInchiKey(probe) == ABA_TEMPLATE.inchikey
            errors["chi1_deg"] = max(errors["chi1_deg"], periodic_error(chi1(probe), state.chi1_deg))
            for names in length_names:
                indices = [lookup[name] for name in names]
                errors["length_A"] = max(errors["length_A"], abs(
                    rdMolTransforms.GetBondLength(conformer, *indices)
                    - rdMolTransforms.GetBondLength(source, *indices)
                ))
            for names in angle_names:
                indices = [lookup[name] for name in names]
                errors["angle_deg"] = max(errors["angle_deg"], abs(
                    rdMolTransforms.GetAngleDeg(conformer, *indices)
                    - rdMolTransforms.GetAngleDeg(source, *indices)
                ))
        np.testing.assert_array_equal(source.GetPositions(), original)

    for metric, error in errors.items():
        tolerance = 1e-10 if metric.endswith("_deg") else 1e-12
        print(f"Maximum placement {metric}: {error:.3e} (tolerance {tolerance:.0e})")
        assert error <= tolerance


@pytest.mark.parametrize("anchors", [
    [[0., 0., 0.], [0., 0., 0.], [1., 0., 0.]],
    [[-1., 0., 0.], [0., 0., 0.], [1., 0., 0.]],
    [[-1., 0., 0.], [0., 0., 0.], [1., 0.01, 0.]],
    [[np.nan, 0., 0.], [0., 0., 0.], [1., 0., 0.]],
])
def test_aba_rejects_invalid_target_backbones(anchors):
    with pytest.raises(ValueError):
        place_aba_sidechain(load_aba_template(), *np.array(anchors))


def test_aba_rejects_invalid_sampling_inputs():
    with pytest.raises(ValueError, match="coarse, fine, or reference"):
        sample_aba("extra")
    with pytest.raises(ValueError, match="must be finite"):
        set_aba_chi1(load_aba_template(), np.inf)
