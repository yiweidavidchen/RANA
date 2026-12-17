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
            ),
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
    if identity.id == "pbpa":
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
