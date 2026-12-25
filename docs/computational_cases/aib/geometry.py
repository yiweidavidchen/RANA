"""Fixed-frame AIB geometry for internal research."""

from collections.abc import Mapping
from dataclasses import dataclass
from math import atan2, degrees, dist, hypot, isfinite, sqrt

import numpy as np
from numpy.typing import ArrayLike
from rdkit import Chem

from ncaa_site_rec.features.chemistry import atom_names
from ncaa_site_rec.features.geometry import local_to_global

from .chemistry import AIB_CHEMISTRY

AIB_STATE_ID = "AIB-000"
ANCHOR_SEPARATION_A = 1e-8
MIN_ANCHOR_SINE = 1e-8
PLACEMENT_ROUNDOFF_A = 1e-8


@dataclass(frozen=True)
class AngleMeasurement:
    """A local angle and its deviation from the pinned ideal template."""

    ideal_deg: float
    realized_deg: float

    @property
    def delta_deg(self) -> float:
        return self.realized_deg - self.ideal_deg


@dataclass(frozen=True)
class AibPlacement:
    """The one heavy-atom state of the fixed-geometry model at this site."""

    methyl_coordinates: dict[str, np.ndarray]
    angles: dict[tuple[str, str, str], AngleMeasurement]

    @property
    def conformer_id(self) -> str:
        return AIB_STATE_ID

    @property
    def torsion_angles_deg(self) -> dict[str, float]:
        return {}


@dataclass(frozen=True)
class AibComparison:
    """Distances between two already aligned configurations of the methyls."""

    rmsd_a: float
    mapping: dict[str, str]
    residuals_a: dict[str, float]


def _named_points(
    coordinates: Mapping[str, ArrayLike], names: tuple[str, ...], label: str
) -> np.ndarray:
    points = []
    for name in names:
        if name not in coordinates:
            raise ValueError(f"{label}: missing {name}")
        try:
            point = np.asarray(coordinates[name], dtype=float)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError(f"{label}: invalid coordinates for {name}") from exc
        if point.shape != (3,):
            raise ValueError(f"{label}: expected three coordinates for {name}")
        if not np.isfinite(point).all():
            raise ValueError(f"{label}: nonfinite coordinates for {name}")
        points.append(point)
    return np.stack(points)


def _proper_frame(points: np.ndarray, label: str) -> np.ndarray:
    n, ca, c = points
    with np.errstate(over="ignore", invalid="ignore"):
        n_vector, c_vector = n - ca, c - ca
    n_length, c_length, nc_length = hypot(*n_vector), hypot(*c_vector), dist(n, c)
    if not all(isfinite(length) for length in (n_length, c_length, nc_length)):
        raise ValueError(f"{label}: nonfinite anchor separation")
    if min(n_length, c_length, nc_length) <= ANCHOR_SEPARATION_A:
        raise ValueError(f"{label}: coincident or numerically indistinct anchors")

    x_axis = c_vector / c_length
    normal = np.cross(x_axis, n_vector / n_length)
    sine = hypot(*normal)
    if sine == 0.0:
        raise ValueError(f"{label}: collinear anchors")
    if sine <= MIN_ANCHOR_SINE:
        raise ValueError(f"{label}: numerically degenerate anchor angle")
    z_axis = normal / sine
    y_axis = np.cross(z_axis, x_axis)
    return np.column_stack((x_axis, y_axis, z_axis))


def _angle(left: np.ndarray, center: np.ndarray, right: np.ndarray) -> float:
    u, v = left - center, right - center
    u, v = u / hypot(*u), v / hypot(*v)
    return degrees(atan2(hypot(*np.cross(u, v)), float(np.dot(u, v))))


def place_aib(
    template: Chem.Mol, target_anchors: Mapping[str, ArrayLike], *, seed: int | None = None
) -> AibPlacement:
    """Carry both ideal methyl vectors into a proper CA-centered target frame.

    The validated CCD template and target are read only. Seed is accepted for
    caller convenience and has no effect on this zero-torsion model.
    """
    spec = AIB_CHEMISTRY
    lookup = atom_names(template)
    coordinates = template.GetConformer().GetPositions()
    named_ideal = {name: coordinates[lookup[name]] for name in lookup}
    ideal = _named_points(named_ideal, spec.anchors, "AIB ideal anchors")
    target = _named_points(target_anchors, spec.anchors, "AIB target anchors")
    methyls = _named_points(named_ideal, spec.sidechain_heavy, "AIB ideal methyls")
    ideal_frame = _proper_frame(ideal, "AIB ideal frame")
    target_frame = _proper_frame(target, "AIB target frame")
    _, ideal_ca, _ = ideal
    _, target_ca, _ = target
    local = (methyls - ideal_ca) @ ideal_frame
    vectors = local_to_global(local, np.zeros(3), target_frame)
    with np.errstate(over="ignore", invalid="ignore"):
        placed = target_ca + vectors
        reconstructed_vectors = placed - target_ca
    if (not np.isfinite(placed).all()
            or not np.allclose(reconstructed_vectors, vectors, rtol=0, atol=PLACEMENT_ROUNDOFF_A)):
        raise ValueError("AIB target frame: coordinate precision cannot preserve methyl geometry")

    named_placed = dict(zip(spec.sidechain_heavy, placed, strict=True))
    named_target = dict(zip(spec.anchors, target, strict=True))
    named_target.update(named_placed)
    triplets = [("N", "CA", "C"), ("CB1", "CA", "CB2")]
    triplets.extend((anchor, "CA", methyl) for anchor in ("N", "C") for methyl in spec.sidechain_heavy)
    angles = {
        names: AngleMeasurement(
            _angle(*(named_ideal[name] for name in names)),
            _angle(*(named_target[name] for name in names)),
        )
        for names in triplets
    }
    return AibPlacement(named_placed, angles)


def compare_aib_methyls(
    reference: Mapping[str, ArrayLike], candidate: Mapping[str, ArrayLike]
) -> AibComparison:
    """Compare the two methyls in the supplied frame, with identity winning exact ties."""
    names = AIB_CHEMISTRY.sidechain_heavy
    left = _named_points(reference, names, "AIB reference methyls")
    right = _named_points(candidate, names, "AIB candidate methyls")
    by_name = dict(zip(names, right, strict=True))
    comparisons = []
    for permutation in AIB_CHEMISTRY.sidechain_permutations:
        residuals = {
            name: dist(point, by_name[mapped])
            for name, point, mapped in zip(names, left, permutation, strict=True)
        }
        if not all(isfinite(value) for value in residuals.values()):
            raise ValueError("AIB comparison: nonfinite residual distance")
        mapping = dict(zip(names, permutation, strict=True))
        # Scale first to avoid intermediate overflow for finite residuals.
        rmsd = hypot(*(value / sqrt(len(names)) for value in residuals.values()))
        comparisons.append(AibComparison(rmsd, mapping, residuals))
    return min(comparisons, key=lambda comparison: comparison.rmsd_a)
