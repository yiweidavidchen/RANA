"""Abu steric scoring on fixed protein coordinates."""
import numpy as np
import pandas as pd

from .aba import ABA_TEMPLATE
from .aba_geometry import AbaConformer, place_aba_sidechain, sample_aba
from .pazf import (
    compute_atom_distance_matrix,
    compute_steric_score,
    compute_vdw_overlap_matrix,
    get_environment_atoms,
    get_target_backbone,
)

RESIDUE_KEYS = ["chain", "residue_number", "insertion_code", "residue_name"]
INTERNAL_FILTER = "not_applicable_no_eligible_pairs"
SCORE_ERRORS = (ValueError, KeyError, RuntimeError)


def prepare_aba_environment(atoms: pd.DataFrame, chain: str, residue_number: int, insertion_code: str):
    """Prepare the identical protein environment for modeled and observed CB/CG."""
    env = get_environment_atoms(atoms, chain, residue_number, insertion_code)
    elements = env.element.str.strip().str.upper()
    env = env.loc[~elements.isin({"H", "D"})]
    env_elements = elements.loc[~elements.isin({"H", "D"})].tolist()
    coords = env[["x", "y", "z"]].to_numpy(dtype=float)
    if not np.isfinite(coords).all():
        raise ValueError("nonfinite_environment_coordinates")
    bonded = (
        env.chain.eq(chain) & env.residue_number.eq(residue_number)
        & env.insertion_code.fillna("").eq(insertion_code)
        & env.atom_name.isin(["N", "C"])
    ).to_numpy()
    return coords, env_elements, bonded


def score_aba_coordinates(sidechain: dict[str, np.ndarray], environment) -> float:
    """Evaluate named side-chain coordinates with the shared ABA overlap policy."""
    coords, env_elements, bonded = environment
    names = ABA_TEMPLATE.sidechain_heavy
    cb_row = names.index("CB")
    distances = compute_atom_distance_matrix([sidechain[name] for name in names], coords)
    if not np.isfinite(distances).all():
        raise ValueError("nonfinite_pair_distances")
    overlaps = compute_vdw_overlap_matrix(distances, ["C", "C"], env_elements)
    overlaps[cb_row, bonded] = 0.0
    score = compute_steric_score(overlaps)
    if not np.isfinite(score) or score < 0:
        raise ValueError("invalid_conformer_score")
    return score


def score_aba_site(
    atoms: pd.DataFrame,
    chain: str,
    residue_number: int,
    insertion_code: str,
    library: tuple[AbaConformer, ...],
) -> tuple[dict, list[dict]]:
    """Score every expected state, exposing aggregates only for complete sites."""
    site = dict(
        status="failed", reason="", n_conformers_expected=len(library),
        n_conformers_scored=0, min_steric_score=None, mean_steric_score=None,
        median_steric_score=None, best_conformer_id=None, classification_status="not_scored",
    )
    if not library:
        site["reason"] = "empty_conformer_library"
        return site, []
    try:
        anchors = get_target_backbone(atoms, chain, residue_number, insertion_code)
        environment = prepare_aba_environment(atoms, chain, residue_number, insertion_code)
    except SCORE_ERRORS as exc:
        site["reason"] = f"{type(exc).__name__}: {exc}"
        return site, []

    states = []
    for conformer in library:
        state = dict(conformer_id=conformer.id, chi1_deg=conformer.chi1_deg,
                     steric_score=None, reason="")
        try:
            sidechain = place_aba_sidechain(conformer.molecule, *anchors)
            state["steric_score"] = score_aba_coordinates(sidechain, environment)
        except SCORE_ERRORS as exc:
            state["reason"] = f"{type(exc).__name__}: {exc}"
        states.append(state)

    valid = [state for state in states if state["steric_score"] is not None]
    site["n_conformers_scored"] = len(valid)
    if len(valid) != len(library):
        first_failure = next(state for state in states if state["reason"])
        site.update(
            status="incomplete" if valid else "failed",
            reason=f'{first_failure["conformer_id"]}: {first_failure["reason"]}',
        )
        return site, states

    scores = [state["steric_score"] for state in valid]
    best = min(valid, key=lambda state: state["steric_score"])
    site.update(
        status="complete", min_steric_score=best["steric_score"],
        mean_steric_score=float(np.mean(scores)), median_steric_score=float(np.median(scores)),
        best_conformer_id=best["conformer_id"], classification_status="not_configured",
    )
    return site, states


def scan_aba_sites(
    atoms: pd.DataFrame, chain: str, resolution: str,
    candidate_residues: list[int] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, tuple[AbaConformer, ...]]:
    """Score the standard residues supplied by the PDB atom table for one grid."""
    targets = (atoms.loc[atoms.chain.eq(chain), RESIDUE_KEYS].drop_duplicates()
               .sort_values(["residue_number", "insertion_code"]))
    if targets.empty:
        raise ValueError(f"No standard residues found in chain {chain!r}")
    library = sample_aba(resolution)
    if candidate_residues is not None:
        targets = targets.loc[targets.residue_number.isin(candidate_residues)]
    rows, states = [], []
    for identity in targets.to_dict("records"):
        site, conformers = score_aba_site(
            atoms, identity["chain"], identity["residue_number"], identity["insertion_code"], library
        )
        rows.append({**identity, **site})
        states.extend({**identity, **state} for state in conformers)
    site_columns = RESIDUE_KEYS + [
        "status", "reason", "n_conformers_expected", "n_conformers_scored",
        "min_steric_score", "mean_steric_score", "median_steric_score",
        "best_conformer_id", "classification_status",
    ]
    sites = pd.DataFrame(rows, columns=site_columns)
    sites["steric_rank"] = sites.min_steric_score.where(sites.status.eq("complete")).rank(method="min")
    columns = RESIDUE_KEYS + ["conformer_id", "chi1_deg", "steric_score", "reason"]
    return sites, pd.DataFrame(states, columns=columns), library
