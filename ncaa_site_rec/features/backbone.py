"""Signed local peptide-backbone descriptors on normalized structure records."""

from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from math import atan2, degrees, hypot, isfinite, remainder
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike

MIN_BOND_LENGTH_A = 1e-8
MIN_PLANE_SINE = 1e-8
BACKBONE_NAMES = ("N", "CA", "C")
Boundary = Literal["unknown", "terminus", "chain_break"]
AngleStatus = Literal[
    "measured", "terminus", "chain_break", "unverified_link", "non_polymer",
    "missing_atom", "ambiguous_atom", "ambiguous_altloc", "invalid_coordinate",
    "nonfinite_coordinate", "degenerate_geometry",
]


@dataclass(frozen=True)
class ResidueKey:
    """One position in a model and a source-unique chain instance."""

    model: int
    chain: str
    number: int
    insertion_code: str = ""
    label_seq_id: int | None = None


@dataclass(frozen=True)
class BackboneAtom:
    """One position for a named atom, with a blank altloc denoting a shared atom."""

    name: str
    xyz: ArrayLike
    altloc: str = ""


@dataclass(frozen=True)
class BackboneResidue:
    """Normalized residue and any independently verified boundary decisions.

    The caller declares polymer membership and can select an altloc after
    reviewing the full residue. No link is inferred from atom proximity or
    residue numbering.
    """

    atoms: tuple[BackboneAtom, ...]
    is_polymer: bool
    selected_altloc: str | None = None
    n_boundary: Boundary = "unknown"
    c_boundary: Boundary = "unknown"


@dataclass(frozen=True)
class PeptideLink:
    """Verified directed bond from the previous residue's C to the next residue's N."""

    previous: ResidueKey
    following: ResidueKey


@dataclass(frozen=True)
class BackboneAngle:
    degrees: float | None
    status: AngleStatus
    detail: str = ""


@dataclass(frozen=True)
class BackboneDescriptors:
    phi: BackboneAngle
    psi: BackboneAngle
    omega_to_next: BackboneAngle | None
    previous: ResidueKey | None
    following: ResidueKey | None
    selected_altloc: str | None


def wrap_degrees(angle: float) -> float:
    """Wrap a finite angle to the half-open signed interval [-180, 180)."""
    if not isfinite(angle):
        raise ValueError("Cannot wrap a nonfinite angle")
    wrapped = remainder(angle, 360.0)
    return -180.0 if wrapped == 180.0 else wrapped


def signed_dihedral(
    first: ArrayLike, second: ArrayLike, third: ArrayLike, fourth: ArrayLike,
) -> BackboneAngle:
    """Calculate the signed torsion about second→third, in degrees."""
    try:
        points = np.asarray([first, second, third, fourth], dtype=float)
    except (TypeError, ValueError, OverflowError):
        return BackboneAngle(None, "invalid_coordinate", "Expected four numeric xyz coordinates")
    if points.shape != (4, 3):
        return BackboneAngle(None, "invalid_coordinate", "Expected four xyz coordinates")
    if not np.isfinite(points).all():
        return BackboneAngle(None, "nonfinite_coordinate", "Nonfinite xyz coordinate")
    p0, p1, p2, p3 = points
    with np.errstate(over="ignore", invalid="ignore"):
        first_bond, middle_bond, last_bond = p0 - p1, p2 - p1, p3 - p2
    first_size, middle_size, last_size = (hypot(*bond) for bond in (first_bond, middle_bond, last_bond))
    if not all(map(isfinite, (first_size, middle_size, last_size))):
        return BackboneAngle(None, "nonfinite_coordinate", "Nonfinite coordinate separation")
    if min(first_size, middle_size, last_size) <= MIN_BOND_LENGTH_A:
        return BackboneAngle(None, "degenerate_geometry", "Zero or numerically indistinct bond length")

    axis = middle_bond / middle_size
    left, right = first_bond / first_size, last_bond / last_size
    normal_left = np.cross(axis, left)
    normal_right = np.cross(axis, right)
    if min(hypot(*normal_left), hypot(*normal_right)) <= MIN_PLANE_SINE:
        return BackboneAngle(None, "degenerate_geometry", "Collinear or numerically degenerate plane")
    y = np.dot(np.cross(normal_left, normal_right), axis)
    x = np.dot(normal_left, normal_right)
    return BackboneAngle(wrap_degrees(degrees(atan2(y, x))), "measured")


def _resolve_atoms(
    residue: BackboneResidue,
) -> tuple[str | None, dict[str, BackboneAtom | BackboneAngle]]:
    records = [atom for atom in residue.atoms if atom.name in BACKBONE_NAMES]
    labels = {atom.altloc for atom in records if atom.altloc}
    selected = residue.selected_altloc
    if selected is None:
        if len(labels) > 1:
            detail = f"Explicit residue altloc required for {', '.join(sorted(labels))}"
            return None, {name: BackboneAngle(None, "ambiguous_altloc", detail) for name in BACKBONE_NAMES}
        selected = next(iter(labels), "")

    atoms = {}
    for name in BACKBONE_NAMES:
        named = [atom for atom in records if atom.name == name]
        chosen = [atom for atom in named if atom.altloc == selected]
        chosen = chosen or [atom for atom in named if not atom.altloc]
        if len(chosen) == 1:
            atoms[name] = chosen[0]
        elif chosen:
            atoms[name] = BackboneAngle(None, "ambiguous_atom", f"Duplicate {name} for chosen altloc")
        else:
            atoms[name] = BackboneAngle(None, "missing_atom", f"No {name} for chosen altloc")
    return selected, atoms


def _neighbors(
    residues: Mapping[ResidueKey, BackboneResidue], links: Iterable[PeptideLink],
) -> tuple[dict[ResidueKey, ResidueKey], dict[ResidueKey, ResidueKey]]:
    previous: dict[ResidueKey, ResidueKey] = {}
    following: dict[ResidueKey, ResidueKey] = {}
    for link in links:
        left, right = link.previous, link.following
        if left not in residues or right not in residues:
            raise ValueError(f"Peptide link references a missing residue: {link}")
        if not (residues[left].is_polymer and residues[right].is_polymer):
            raise ValueError(f"Peptide link includes a non-polymer residue: {link}")
        if left == right or (left.model, left.chain) != (right.model, right.chain):
            raise ValueError(f"Peptide link must connect distinct positions in one model and chain: {link}")
        if residues[left].c_boundary != "unknown" or residues[right].n_boundary != "unknown":
            raise ValueError(f"Peptide link conflicts with a declared boundary: {link}")
        if left in following or right in previous:
            raise ValueError(f"Duplicate or ambiguous peptide link: {link}")
        following[left], previous[right] = right, left
    return previous, following


def describe_backbone(
    residues: Mapping[ResidueKey, BackboneResidue],
    links: Iterable[PeptideLink],
    *,
    include_omega: bool = False,
) -> dict[ResidueKey, BackboneDescriptors]:
    """Measure local angles along independently verified peptide links.

    An absent link reports a declared terminus, a declared chain break, or
    an unverified link. The caller supplies positive link evidence and any
    known boundaries. The coordinates and author numbering cannot establish
    adjacency. Omega, when requested, is indexed by its outgoing residue.
    """
    previous, following = _neighbors(residues, links)
    resolved = {key: _resolve_atoms(residue) for key, residue in residues.items() if residue.is_polymer}

    def measure(path: tuple[tuple[ResidueKey, str], ...]) -> BackboneAngle:
        points = []
        for key, name in path:
            atom = resolved[key][1][name]
            if isinstance(atom, BackboneAngle):
                return BackboneAngle(None, atom.status, f"{key}: {atom.detail}")
            try:
                xyz = np.asarray(atom.xyz, dtype=float)
            except (TypeError, ValueError, OverflowError):
                return BackboneAngle(None, "invalid_coordinate", f"{key}: invalid {name}")
            if xyz.shape != (3,):
                return BackboneAngle(None, "invalid_coordinate", f"{key}: invalid {name} shape")
            if not np.isfinite(xyz).all():
                return BackboneAngle(None, "nonfinite_coordinate", f"{key}: nonfinite {name}")
            points.append(xyz)
        return signed_dihedral(*points)

    result = {}
    for key, residue in residues.items():
        if not residue.is_polymer:
            unavailable = BackboneAngle(None, "non_polymer", "Residue has no verified polymer membership")
            result[key] = BackboneDescriptors(unavailable, unavailable, unavailable if include_omega else None,
                                              None, None, None)
            continue

        before, after = previous.get(key), following.get(key)
        phi = (_no_link(residue.n_boundary, "incoming") if before is None else
               measure(((before, "C"), (key, "N"), (key, "CA"), (key, "C"))))
        omega = None
        if after is None:
            psi = _no_link(residue.c_boundary, "outgoing")
            if include_omega:
                omega = psi
        else:
            psi = measure(((key, "N"), (key, "CA"), (key, "C"), (after, "N")))
            if include_omega:
                omega = measure(((key, "CA"), (key, "C"), (after, "N"), (after, "CA")))
        result[key] = BackboneDescriptors(phi, psi, omega, before, after, resolved[key][0])
    return result


def _no_link(boundary: Boundary, direction: str) -> BackboneAngle:
    if boundary == "terminus":
        return BackboneAngle(None, "terminus", f"Declared {direction} polymer terminus")
    if boundary == "chain_break":
        return BackboneAngle(None, "chain_break", f"Declared {direction} chain break")
    return BackboneAngle(None, "unverified_link", f"No verified {direction} peptide link")
