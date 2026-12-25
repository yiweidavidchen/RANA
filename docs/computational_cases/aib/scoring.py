"""AIB steric overlap evaluation on a fixed target, for internal research."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import combinations
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike
import pandas as pd
from rdkit import Chem

from ncaa_site_rec.features.chemistry import atom_names
from ncaa_site_rec.features.pazf import (
    compute_atom_distance_matrix,
    compute_steric_score,
    compute_vdw_overlap_matrix,
    get_environment_atoms,
    get_target_backbone,
)

from .chemistry import AIB_CHEMISTRY, load_aib_template
from .geometry import AibPlacement, _named_points, place_aib


@dataclass(frozen=True)
class AibSterics:
    """Squared heavy-atom overlap and the evaluated topology policy."""

    overlap_a2: float
    methyl_overlap_a2: dict[str, float]
    excluded_target_pairs: tuple[tuple[str, str], ...]
    eligible_internal_pairs: int


@dataclass(frozen=True)
class AibSiteEvaluation:
    """Keep attempted geometry and failure diagnostics for a single target."""

    chain: str
    residue_number: int
    insertion_code: str
    status: Literal["complete", "failed", "incomplete"]
    reason: str = ""
    placement: AibPlacement | None = None
    sterics: AibSterics | None = None

    @property
    def n_conformers_expected(self) -> int:
        return 1

    @property
    def n_conformers_scored(self) -> int:
        return int(self.sterics is not None)


def score_aib_coordinates(
    template: Chem.Mol, methyl_coordinates: Mapping[str, ArrayLike], atoms: pd.DataFrame,
    chain: str, residue_number: int, insertion_code: str = "",
) -> AibSterics:
    """Score named methyls with the released environment and overlap kernel."""
    spec = AIB_CHEMISTRY
    names = spec.sidechain_heavy
    methyls = _named_points(methyl_coordinates, names, "AIB placed methyls")
    environment = get_environment_atoms(atoms, chain, residue_number, insertion_code)
    elements = environment.element.astype(str).str.strip().str.upper()
    keep = ~elements.isin({"H", "D"})
    environment = environment.loc[keep]
    elements = elements.loc[keep].tolist()
    xyz = environment[["x", "y", "z"]].to_numpy(dtype=float)
    if not np.isfinite(xyz).all():
        raise ValueError("AIB overlap: nonfinite environment coordinates")
    target = (
        environment.chain.eq(chain) & environment.residue_number.eq(residue_number)
        & environment.insertion_code.fillna("").eq(insertion_code)
    )

    lookup = atom_names(template)
    graph_distances = Chem.GetDistanceMatrix(Chem.Mol(template))
    retained = spec.backbone_heavy + spec.terminal_heavy
    _, ca_name, _ = spec.anchors
    attachment_names = {name for _, name in spec.attachments}
    exclusions = tuple(
        (methyl, atom) for methyl in names if methyl in attachment_names
        for atom in retained
        if atom != ca_name and graph_distances[lookup[methyl], lookup[atom]] <= 2
    )
    eligible_internal = sum(
        graph_distances[lookup[left], lookup[right]] > 2
        for left, right in combinations(names, 2)
    )

    with np.errstate(over="ignore", invalid="ignore"):
        distances = compute_atom_distance_matrix(methyls, xyz)
    if not np.isfinite(distances).all():
        raise ValueError("AIB overlap: nonfinite pair distances")
    methyl_elements = [template.GetAtomWithIdx(lookup[name]).GetSymbol() for name in names]
    try:
        overlaps = compute_vdw_overlap_matrix(distances, methyl_elements, elements)
    except KeyError as exc:
        raise ValueError(f"AIB overlap: unsupported element {exc.args[0]!r}") from exc
    for methyl, atom in exclusions:
        mask = target & environment.atom_name.eq(atom)
        overlaps[names.index(methyl), mask.to_numpy()] = 0.0

    # The two row sums exchange under relabeling, preserving the total exactly.
    methyl_totals = {
        name: compute_steric_score(row) for name, row in zip(names, overlaps, strict=True)
    }
    score = sum(methyl_totals.values())
    if not np.isfinite(score) or score < 0:
        raise ValueError("AIB overlap: invalid conformer score")
    return AibSterics(score, methyl_totals, exclusions, int(eligible_internal))


def evaluate_aib_site(
    atoms: pd.DataFrame, chain: str, residue_number: int, insertion_code: str = "",
    *, seed: int | None = None,
) -> AibSiteEvaluation:
    """Evaluate one declared fixed state and retain its success or diagnostic."""
    key = (chain, residue_number, insertion_code)
    try:
        template = load_aib_template()
        anchors = get_target_backbone(atoms, *key)
        named_anchors = dict(zip(AIB_CHEMISTRY.anchors, anchors, strict=True))
        placement = place_aib(template, named_anchors, seed=seed)
    except (ValueError, KeyError, RuntimeError, OSError) as exc:
        return AibSiteEvaluation(*key, "failed", reason=f"{type(exc).__name__}: {exc}")

    try:
        sterics = score_aib_coordinates(template, placement.methyl_coordinates, atoms, *key)
    except (ValueError, KeyError, RuntimeError) as exc:
        return AibSiteEvaluation(*key, "incomplete", reason=f"{type(exc).__name__}: {exc}",
                                 placement=placement)
    return AibSiteEvaluation(*key, "complete", placement=placement, sterics=sterics)
