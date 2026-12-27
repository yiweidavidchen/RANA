"""Reproducibility metadata for RANA screening runs."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pandas as pd
import subprocess
import platform
from importlib.metadata import version

def sha256_file(path: str | Path) -> str:
    """Compute the SHA-256 digest of an input file."""
    digest = hashlib.sha256()

    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return digest.hexdigest()

def get_git_revision() -> dict:
    """Identify the Git revision and whether tracked files are modified."""

    def git(*args: str) -> str:
        return subprocess.check_output(
            ["git", *args],
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()

    try:
        revision = git("rev-parse", "HEAD")
        tracked_changes = git("status", "--porcelain", "--untracked-files=no")

        return {
            "git_commit": revision,
            "tracked_worktree_modified": bool(tracked_changes),
        }
    except (OSError, subprocess.CalledProcessError):
        return {
            "git_commit": None,
            "tracked_worktree_modified": None,
        }

def _add_abu_metadata(metadata: dict, result: pd.DataFrame, sampling: str | None) -> None:
    """Describe the resolved Abu grid and scoring policy using the scored template."""
    from dataclasses import asdict

    import numpy as np

    from ncaa_site_rec import __version__
    from ncaa_site_rec.features.aba import ABA_TEMPLATE, load_aba_template
    from ncaa_site_rec.features.aba_geometry import ABA_DEFAULT_SAMPLING, ABA_SAMPLING_STEPS, sample_aba
    from ncaa_site_rec.features.aba_scoring import INTERNAL_FILTER
    from ncaa_site_rec.features.chemistry import atom_names

    resolution = ABA_DEFAULT_SAMPLING if sampling is None else sampling
    template = load_aba_template()
    library = sample_aba(resolution)
    ideal = template.GetConformer().GetPositions().astype("<f8")
    coordinates = np.stack([state.molecule.GetConformer().GetPositions() for state in library]).astype("<f8")
    metadata["software"]["versions"]["rana"] = __version__
    metadata["template"] = {
        **asdict(ABA_TEMPLATE), "ccd": ABA_TEMPLATE.identity.ccd,
        "representation": "neutral free-amino-acid CCD ideal coordinates",
        "atom_name_to_index": atom_names(template),
        "coordinate_sha256": hashlib.sha256(ideal.tobytes()).hexdigest(),
    }
    metadata["sampling"].update(
        method="discrete_chi1_grid", policy_version="aba-chi1-uniform-v1",
        resolution=resolution, spacing_deg=ABA_SAMPLING_STEPS[resolution], interval_deg="[-180, 180)",
        seed_used=False, deduplication="none", expected_count=len(library),
        n_conformers_scored_observed=sorted(int(x) for x in result["n_conformers_scored"].unique()),
        coordinate_sha256=hashlib.sha256(coordinates.tobytes()).hexdigest(),
        conformer_order=[{"id": state.id, "angles_deg": {"chi1": state.chi1_deg}} for state in library],
    )
    metadata["scoring"] = {
        "policy": "aba-heavy-atom-overlap-v1", "units": "angstrom squared",
        "formula": "sum(max(0, radius_i + radius_j - distance_ij)**2)",
        "radii_angstrom": {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80},
        "scored_atoms": list(ABA_TEMPLATE.sidechain_heavy),
        "environment": "first PDB model; standard protein residues across supplied chains; exclude H and D",
        "target_environment_atoms": ["N", "C", "O", "OXT"],
        "pair_exclusions": ["CB to target N", "CB to target C"],
        "internal_filter": INTERNAL_FILTER, "eligible_internal_pairs": 0,
        "ranking": "complete sites only; ascending minimum; exact ties share minimum rank",
        "best_conformer_tie_break": "first in ascending grid order",
    }


def _add_aib_metadata(metadata: dict, result: pd.DataFrame) -> None:
    """Record the experimental fixed-state chemistry, placement and overlap policies."""
    from dataclasses import asdict

    from ncaa_site_rec.features.aib import AIB_CHEMISTRY, load_aib_template
    from ncaa_site_rec.features.aib_geometry import (
        AIB_STATE_ID, ANCHOR_SEPARATION_A, MIN_ANCHOR_SINE, PLACEMENT_ROUNDOFF_A,
    )
    from ncaa_site_rec.features.aib_scoring import aib_topology_policy
    from ncaa_site_rec.features.chemistry import atom_names

    template = load_aib_template()
    exclusions, internal = aib_topology_policy(template)
    ideal = template.GetConformer().GetPositions().astype("<f8")
    metadata["configuration"]["experimental"] = True
    metadata["template"] = {
        **asdict(AIB_CHEMISTRY), "ccd": "AIB",
        "representation": "neutral free-amino-acid CCD ideal coordinates",
        "atom_name_to_index": atom_names(template),
        "coordinate_sha256": hashlib.sha256(ideal.tobytes()).hexdigest(),
    }
    metadata["sampling"] = {
        "method": "single_fixed_heavy_atom_state", "policy_version": "aib-fixed-state-v1",
        "expected_count": 1, "seed_used": False, "torsion_definitions": [],
        "conformer_order": [{"id": AIB_STATE_ID, "angles_deg": {}}],
        "n_conformers_scored_observed": sorted(int(x) for x in result["n_conformers_scored"].unique()),
    }
    metadata["placement"] = {
        "method": "proper CA-centered rigid frame", "anchors": list(AIB_CHEMISTRY.anchors),
        "anchor_separation_tolerance_a": ANCHOR_SEPARATION_A, "minimum_anchor_sine": MIN_ANCHOR_SINE,
        "placement_roundoff_a": PLACEMENT_ROUNDOFF_A,
    }
    metadata["scoring"] = {
        "policy": "aib-heavy-atom-overlap-v1", "units": "angstrom squared",
        "formula": "sum(max(0, radius_i + radius_j - distance_ij)**2)",
        "radii_angstrom": {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80},
        "scored_atoms": list(AIB_CHEMISTRY.sidechain_heavy),
        "environment": "first PDB model; standard protein residues across supplied chains; exclude H and D",
        "target_environment_atoms": ["N", "C", "O", "OXT"],
        "pair_exclusions": exclusions, "eligible_internal_pairs": internal,
        "ranking": "complete sites only; ascending minimum; exact ties share minimum rank",
    }
    metadata["limitations"] = [
        "AIB screening is experimental and evaluates one fixed heavy-atom geometry.",
        "Geometric constructibility and overlap are model outputs under fixed coordinates.",
        "The model does not measure reconstruction accuracy or empirical backbone preferences.",
        "No inference about folding, stability, or translational incorporation.",
    ]


def build_run_metadata(
    *,
    pdb_path: str | Path,
    chain: str,
    ncaa: str,
    seed: int,
    low_clash_threshold: float | None,
    favorable_fraction: float | None,
    result: pd.DataFrame,
    sampling: str | None = None,
    cutoff_explicit: bool | None = None,
    fraction_explicit: bool | None = None,
) -> dict:
    """Describe the input and configuration of a screening run."""

    pdb_path = Path(pdb_path)
    from ncaa_site_rec.features.chemistry import resolve_ncaa, pbf_provenance, pazf_atom_names
    identity = resolve_ncaa(ncaa)

    metadata = {
        "schema_version": "1.1",
        "tool": "RANA",
        "software": get_git_revision(),
        "analysis": f"fixed_structure_{identity.id}_geometric_screening",
        "input": {
            "pdb_path": str(pdb_path),
            "pdb_sha256": sha256_file(pdb_path),
            "chain": chain,
        },
        "configuration": {
            "ncaa": ncaa.lower(),
            "ncaa_input": ncaa,
            "ncaa_canonical": identity.id,
            "ccd": identity.ccd,
            "seed": seed,
            "low_clash_threshold": low_clash_threshold,
            "favorable_fraction": favorable_fraction,
            "cutoff_explicit": cutoff_explicit,
            "favorable_fraction_explicit": fraction_explicit,
        },
        "sampling": {
            "method": "discrete_chi1_chi2_rotamer_sampling",
            "n_rotamers_observed": sorted(
                int(x)
                for x in result["n_rotamers"].dropna().unique()
            ) if identity.id != "aib" else [],
        },
        "results": {
            "n_residues": len(result),
            "status_counts": {
                str(k): int(v)
                for k, v in result["status"].value_counts().items()
            },
            "tier_counts": {
                str(k): int(v)
                for k, v in result["candidate_tier"].value_counts().items()
            },
        },
        "limitations": [
            "Fixed-structure steric screening, not a stability prediction.",
            "Rotamer sampling does not exhaust conformational space.",
            "Scores and tiers are heuristic and not experimentally calibrated.",
            "No prediction of ncAA incorporation efficiency.",
            "Chemical-handle accessibility is not explicitly evaluated.",
        ],
    }
    metadata["software"]["versions"] = {"python": platform.python_version(),
        **{name: version(name) for name in ("numpy", "pandas", "biopython", "rdkit")}}
    package_root = Path(__file__).resolve().parents[1]
    metadata["software"]["source_sha256"] = {
        str(path.relative_to(package_root)).replace("\\", "/"): sha256_file(path)
        for path in sorted(package_root.rglob("*.py"))}
    if identity.id == "abu":
        _add_abu_metadata(metadata, result, sampling)
    elif identity.id == "aib":
        _add_aib_metadata(metadata, result)
    elif identity.id == "pbpa":
        from ncaa_site_rec.features.pbpa import sample_pbpa, POLICY_VERSION
        metadata["template"] = pbf_provenance()
        try:
            metadata["sampling"].update(sample_pbpa(sampling or "coarse").metadata())
        except (ValueError, RuntimeError) as exc:
            metadata["sampling"].update(policy_version=POLICY_VERSION, error=str(exc))
        metadata["sampling"]["n_conformers_scored_observed"] = sorted(int(x) for x in result["n_conformers_scored"].dropna().unique())
    else:
        from ncaa_site_rec.features.pazf import build_pazf_molecule, generate_rotamer_grid
        metadata["template"] = {"ccd": "4II", "method": "legacy_pAzF_SMILES_ETKDGv3",
                                "atom_labels_source": "legacy role labels; not a verified official CCD atom-name mapping",
                                "atom_name_to_index": pazf_atom_names(build_pazf_molecule()),
                                "sidechain_indices": [2,3,4,5,6,7,8,9,10,11]}
        metadata["sampling"].update(policy_version="pazf-legacy-12-v1", raw=12, internal_rejected=0,
                                    duplicates=0, retained=12, seed_used=True,
                                    conformer_order=[{"id": f"P{i+1:04}", "angles_deg": {"chi1": a, "chi2": b}}
                                                     for i,(a,b) in enumerate(generate_rotamer_grid())])
    metadata["classification_policy"] = {"cutoff": low_clash_threshold, "favorable_fraction": favorable_fraction,
        "fraction_defined": low_clash_threshold is not None,
        "tiers_configured": low_clash_threshold is not None and favorable_fraction is not None}
    if identity.id in {"abu", "aib"}:
        metadata["classification_policy"]["status"] = "not_configured"
        metadata["results"]["classification_status_counts"] = result["classification_status"].value_counts().to_dict()
    return metadata


def write_run_metadata(
    metadata: dict,
    output_path: str | Path,
) -> None:
    """Write run metadata as human-readable JSON."""

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with output_path.open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
