"""AIB steric overlap evaluation on a fixed target."""

from collections.abc import Mapping
from dataclasses import dataclass
from itertools import combinations
import json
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

from .aib import AIB_CHEMISTRY, load_aib_template
from .aib_geometry import AIB_STATE_ID, AibPlacement, _named_points, place_aib

RESIDUE_KEYS = ["chain", "residue_number", "insertion_code", "residue_name"]
AIB_SCAN_COLUMNS = RESIDUE_KEYS + [
    "status", "reason", "n_conformers_expected", "n_conformers_scored",
    "min_steric_score", "mean_steric_score", "median_steric_score",
    "best_conformer_id", "conformer_ids", "conformer_scores", "torsion_angles_deg",
    "placed_methyls_a", "realized_angles_deg", "methyl_overlap_a2",
]


def validate_aib_options(sampling: str | None, cutoff: float | None, fraction: float | None) -> None:
    """Reject settings that have no meaning for the single-state policy."""
    if sampling is not None:
        raise ValueError("--sampling is unavailable for experimental AIB. AIB uses one fixed heavy-atom state.")
    if cutoff is not None or fraction is not None:
        raise ValueError("AIB is unclassified. Omit --low-clash-threshold and --favorable-fraction.")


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


def aib_topology_policy(template: Chem.Mol) -> tuple[tuple[tuple[str, str], ...], int]:
    """Derive excluded target bonds and the number of eligible internal pairs."""
    spec = AIB_CHEMISTRY
    names = spec.sidechain_heavy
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
    return exclusions, int(eligible_internal)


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
    exclusions, eligible_internal = aib_topology_policy(template)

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
    return AibSterics(score, methyl_totals, exclusions, eligible_internal)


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


def scan_aib_sites(
    atoms: pd.DataFrame, chain: str, seed: int = 42, candidate_residues: list[int] | None = None,
) -> pd.DataFrame:
    """Evaluate the fixed AIB state for each standard target and retain diagnostics."""
    targets = (atoms.loc[atoms.chain.eq(chain), RESIDUE_KEYS].drop_duplicates()
               .sort_values(["residue_number", "insertion_code"]))
    if candidate_residues is not None:
        targets = targets.loc[targets.residue_number.isin(candidate_residues)]
    rows = []
    for identity in targets.to_dict("records"):
        site = evaluate_aib_site(atoms, chain, identity["residue_number"], identity["insertion_code"], seed=seed)
        row = dict(identity, status="scored" if site.status == "complete" else site.status,
                   reason=site.reason, n_conformers_expected=site.n_conformers_expected,
                   n_conformers_scored=site.n_conformers_scored)
        if site.placement is not None:
            row.update(
                torsion_angles_deg=json.dumps(site.placement.torsion_angles_deg),
                placed_methyls_a=json.dumps({name: point.tolist()
                                             for name, point in site.placement.methyl_coordinates.items()}),
                realized_angles_deg=json.dumps({
                    "-".join(names): dict(ideal=angle.ideal_deg, realized=angle.realized_deg, delta=angle.delta_deg)
                    for names, angle in site.placement.angles.items()
                }),
            )
        if site.sterics is not None:
            score = site.sterics.overlap_a2
            row.update(min_steric_score=score, mean_steric_score=score, median_steric_score=score,
                       best_conformer_id=AIB_STATE_ID, conformer_ids=json.dumps([AIB_STATE_ID]),
                       conformer_scores=json.dumps([score]), methyl_overlap_a2=json.dumps(site.sterics.methyl_overlap_a2))
        rows.append(row)
    return pd.DataFrame(rows, columns=AIB_SCAN_COLUMNS)
