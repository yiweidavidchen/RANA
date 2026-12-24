"""Abu chi1 sampling and fixed-backbone side-chain placement."""
from dataclasses import dataclass
import math

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from .aba import ABA_TEMPLATE, load_aba_template
from .chemistry import atom_names
from .geometry import align_sidechain_to_cb, build_cb_from_angles


ABA_SAMPLING_STEPS = {"coarse": 30, "fine": 10, "reference": 1}
ABA_DEFAULT_SAMPLING = "fine"


@dataclass(frozen=True)
class AbaConformer:
    """One grid state with its own named RDKit molecule."""

    id: str
    chi1_deg: int
    molecule: Chem.Mol


def set_aba_chi1(molecule: Chem.Mol, chi1_deg: float) -> Chem.Mol:
    """Copy an ABA molecule and set its named chi1 on [-180, 180)."""
    if not math.isfinite(chi1_deg):
        raise ValueError("ABA chi1 must be finite")
    angle = chi1_deg % 360.0
    if angle >= 180.0:
        angle -= 360.0
    result = Chem.Mol(molecule)
    lookup = atom_names(result)
    (_, torsion), = ABA_TEMPLATE.torsions
    indices = [lookup[name] for name in torsion]
    rdMolTransforms.SetDihedralDeg(result.GetConformer(), *indices, angle)
    return result


def sample_aba(resolution: str = "coarse") -> tuple[AbaConformer, ...]:
    """Generate a nested, equally spaced grid from the pinned ABA template."""
    if resolution not in ABA_SAMPLING_STEPS:
        raise ValueError("ABA sampling must be coarse, fine, or reference")
    template = load_aba_template()
    return tuple(
        AbaConformer(f"ABA-{angle + 180:03d}", angle, set_aba_chi1(template, angle))
        for angle in range(-180, 180, ABA_SAMPLING_STEPS[resolution])
    )


def place_aba_sidechain(
    molecule: Chem.Mol, n: np.ndarray, ca: np.ndarray, c: np.ndarray
) -> dict[str, np.ndarray]:
    """Place named ABA side-chain heavy atoms on fixed target N, CA, and C."""
    anchors = np.asarray([n, ca, c], dtype=float)
    if anchors.shape != (3, 3) or not np.isfinite(anchors).all():
        raise ValueError("ABA placement requires three finite 3D backbone anchors")
    n, ca, c = anchors
    target_n, target_c = n - ca, c - ca
    n_length, c_length = np.linalg.norm([target_n, target_c], axis=1)
    if min(n_length, c_length) < 1e-8:
        raise ValueError("Degenerate ABA target backbone")
    target_normal = np.cross(target_n / n_length, target_c / c_length)
    if np.linalg.norm(target_normal) < 1e-8:
        raise ValueError("Degenerate ABA target backbone")

    lookup = atom_names(molecule)
    n_idx, ca_idx, c_idx, cb_idx = (lookup[name] for name in ("N", "CA", "C", "CB"))
    conformer = molecule.GetConformer()
    coordinates = conformer.GetPositions()
    old_n, old_ca, old_c, old_cb = coordinates[[n_idx, ca_idx, c_idx, cb_idx]]
    old_cb_vector = old_cb - old_ca
    chirality = np.sign(np.dot(old_cb_vector, np.cross(old_n - old_ca, old_c - old_ca)))
    new_cb = build_cb_from_angles(
        n, ca, c,
        np.linalg.norm(old_cb_vector),
        rdMolTransforms.GetAngleDeg(conformer, n_idx, ca_idx, cb_idx),
        rdMolTransforms.GetAngleDeg(conformer, c_idx, ca_idx, cb_idx),
        chirality_sign=chirality,
    )
    if chirality * np.dot(new_cb - ca, target_normal) <= 1e-8:
        raise ValueError("ABA CB placement has degenerate CA stereochemistry")
    indices = [lookup[name] for name in ABA_TEMPLATE.sidechain_heavy]
    placed = align_sidechain_to_cb(
        coordinates[indices], old_ca, old_cb, ca, new_cb, old_n, n
    )
    return dict(zip(ABA_TEMPLATE.sidechain_heavy, placed, strict=True))
