
from pathlib import Path

import pandas as pd

from ncaa_site_rec.io.structure import (
    pdb_to_atom_table,
    pdb_to_residue_table,
)
from ncaa_site_rec.features.asa_reference import TIEN_2013_MAX_ASA
from ncaa_site_rec.features.structural import (
    compute_sasa,
    compute_relative_sasa,
    compute_local_packing,
    compute_functional_site_distances,
)
from ncaa_site_rec.features.site_scan import scan_pazf_sites
from ncaa_site_rec.features.site_ranking import rank_pazf_sites


RESIDUE_KEYS = [
    "chain",
    "residue_number",
    "insertion_code",
    "residue_name",
]


def _build_feature_table(
    pdb_path: str | Path,
    chain: str = "A",
    functional_residues: list[tuple[str, int, str]] | None = None,
    seed: int = 42,
    low_clash_threshold: float = 10.0,
    *,
    _scanner=None,
) -> pd.DataFrame:
    """Join structural features and a selected scanner by full residue identity."""

    # M1: Read the original protein structure.
    residues = pdb_to_residue_table(pdb_path)
    atoms = pdb_to_atom_table(pdb_path)

    # Calculate packing using all protein chains.
    residues = compute_local_packing(residues)

    # Return features only for the requested chain.
    residues = residues.loc[
        residues["chain"] == chain
    ].copy()

    if residues.empty:
        raise ValueError(f"No standard residues found in chain {chain!r}.")

    # M2: Compute SASA and RSA from the complete structure.
    sasa = compute_relative_sasa(
        compute_sasa(pdb_path),
        TIEN_2013_MAX_ASA,
    )

    structural = residues.merge(
        sasa,
        on=RESIDUE_KEYS,
        how="left",
        validate="one_to_one",
        indicator=True,
    )

    if not (structural["_merge"] == "both").all():
        raise ValueError("SASA merge failed: unmatched residues.")

    structural = structural.drop(columns="_merge")

    if functional_residues is not None:
        structural = compute_functional_site_distances(
            structural,
            functional_residues=functional_residues,
        )

    # M4.1: Evaluate pAzF rotamers in the complete atom environment.
    steric = (_scanner or scan_pazf_sites)(
        atoms,
        chain=chain,
        seed=seed,
        low_clash_threshold=low_clash_threshold,
    )

    # M4.2: Join structural and steric features by PDB identity.
    combined = structural.merge(
        steric,
        on=RESIDUE_KEYS,
        how="left",
        validate="one_to_one",
        indicator=True,
    )

    if not (combined["_merge"] == "both").all():
        raise ValueError("Steric merge failed: unmatched residues.")

    combined = combined.drop(columns="_merge")

    return combined.sort_values(
        ["chain", "residue_number", "insertion_code"]
    ).reset_index(drop=True)

def build_pazf_feature_table(
    pdb_path: str | Path, chain: str = "A",
    functional_residues: list[tuple[str, int, str]] | None = None,
    seed: int = 42, low_clash_threshold: float = 10.0,
) -> pd.DataFrame:
    """Legacy pAzF feature entry point, with unchanged defaults and ordering."""
    return _build_feature_table(pdb_path, chain, functional_residues, seed, low_clash_threshold)


def build_ranked_pazf_table(
    pdb_path: str | Path,
    chain: str = "A",
    functional_residues: list[tuple[str, int, str]] | None = None,
    seed: int = 42,
    low_clash_threshold: float = 10.0,
    favorable_fraction: float = 0.5,
) -> pd.DataFrame:
    """Build and rank a complete pAzF site-screening table."""

    features = build_pazf_feature_table(
        pdb_path=pdb_path,
        chain=chain,
        functional_residues=functional_residues,
        seed=seed,
        low_clash_threshold=low_clash_threshold,
    )

    return rank_pazf_sites(
        features,
        low_clash_threshold=low_clash_threshold,
        favorable_fraction=favorable_fraction,
    )


def build_ranked_table(
    pdb_path: str | Path, chain: str = "A", ncaa: str = "pazf",
    functional_residues: list[tuple[str, int, str]] | None = None, seed: int = 42,
    low_clash_threshold: float | None = None, favorable_fraction: float | None = None,
    sampling: str | None = None,
) -> pd.DataFrame:
    """Build the shared structural table with an explicit ncAA policy."""
    from .chemistry import resolve_ncaa
    from .site_scan import scan_sites
    from .site_ranking import rank_sites, validate_abu_classification

    identity = resolve_ncaa(ncaa)
    if identity.id == "pazf":
        if sampling is not None:
            raise ValueError("coarse/fine sampling applies to pBpA only")
        return build_ranked_pazf_table(pdb_path, chain, functional_residues, seed,
                                       10.0 if low_clash_threshold is None else low_clash_threshold,
                                       0.5 if favorable_fraction is None else favorable_fraction)
    if identity.id == "abu":
        validate_abu_classification(low_clash_threshold, favorable_fraction)
    elif identity.id == "aib":
        from .aib_scoring import validate_aib_options

        validate_aib_options(sampling, low_clash_threshold, favorable_fraction)

    def scanner(atoms, **kwargs):
        return scan_sites(atoms, ncaa=identity.id, sampling=sampling, **kwargs)
    features = _build_feature_table(pdb_path, chain, functional_residues, seed, low_clash_threshold, _scanner=scanner)
    return rank_sites(features, identity.id, low_clash_threshold, favorable_fraction)
