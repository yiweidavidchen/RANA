import numpy as np
import pandas as pd

from ncaa_site_rec.features.pazf import score_pazf_site


STANDARD_AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS",
    "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO",
    "SER", "THR", "TRP", "TYR", "VAL",
}

SCAN_RESULT_COLUMNS = [
    "chain",
    "residue_number",
    "insertion_code",
    "residue_name",
    "status",
    "min_steric_score",
    "mean_steric_score",
    "median_steric_score",
    "low_clash_fraction",
    "best_chi1",
    "best_chi2",
    "n_rotamers",
    "rotamer_scores",
    "reason",
]


def scan_pazf_sites(
    atom_df: pd.DataFrame,
    chain: str = "A",
    seed: int = 42,
    low_clash_threshold: float = 10.0,
    candidate_residues: list[int] | None = None,
) -> pd.DataFrame:
    """
    Scan standard amino-acid residues in a protein chain
    for pAzF sidechain steric compatibility.

    Returns one row per residue, including failed/skipped sites.
    """

    if low_clash_threshold < 0:
        raise ValueError("low_clash_threshold must be nonnegative")

    chain_atoms = atom_df.loc[
        atom_df["chain"] == chain
    ]

    residue_columns = [
        "chain",
        "residue_number",
        "insertion_code",
        "residue_name",
    ]

    residues = (
        chain_atoms[residue_columns]
        .drop_duplicates()
        .sort_values(
            ["residue_number", "insertion_code"]
        )
    )

    if candidate_residues is not None:
        residues = residues.loc[
            residues["residue_number"].isin(candidate_residues)
        ]

    results = []

    for residue in residues.itertuples(index=False):
        residue_name = str(residue.residue_name).upper()
        residue_number = int(residue.residue_number)
        insertion_code = str(residue.insertion_code).strip()

        row = {
            "chain": chain,
            "residue_number": residue_number,
            "insertion_code": insertion_code,
            "residue_name": residue_name,
            "status": "skipped",
            "min_steric_score": np.nan,
            "mean_steric_score": np.nan,
            "median_steric_score": np.nan,
            "low_clash_fraction": np.nan,
            "best_chi1": np.nan,
            "best_chi2": np.nan,
            "n_rotamers": 0,
            "rotamer_scores": None,
            "reason": "",
        }

        if residue_name not in STANDARD_AMINO_ACIDS:
            row["reason"] = "nonstandard_residue"
            results.append(row)
            continue

        residue_atoms = chain_atoms.loc[
            (chain_atoms["residue_number"] == residue_number)
            & (
                chain_atoms["insertion_code"].fillna("").str.strip()
                == insertion_code
            )
        ]

        atom_names = set(residue_atoms["atom_name"])

        if not {"N", "CA", "C"}.issubset(atom_names):
            row["reason"] = "incomplete_backbone"
            results.append(row)
            continue

        try:
            site = score_pazf_site(
                atom_df,
                chain=chain,
                residue_number=residue_number,
                insertion_code=insertion_code,
                seed=seed,
            )

            scores = np.array(
                [
                    rotamer["steric_score"]
                    for rotamer in site["rotamers"]
                ],
                dtype=float,
            )

            best = site["best_rotamer"]

            row.update({
                "status": "scored",
                "min_steric_score": float(np.min(scores)),
                "mean_steric_score": float(np.mean(scores)),
                "median_steric_score": float(np.median(scores)),
                "low_clash_fraction": float(
                    np.mean(scores <= low_clash_threshold)
                ),
                "best_chi1": best["chi1"],
                "best_chi2": best["chi2"],
                "n_rotamers": len(scores),
                "rotamer_scores": scores.tolist(),
                "reason": "",
            })

        except (ValueError, KeyError, IndexError) as exc:
            row["status"] = "failed"
            row["reason"] = f"{type(exc).__name__}: {exc}"

        results.append(row)

    return pd.DataFrame(
    results,
    columns=SCAN_RESULT_COLUMNS,
)


def _scan_abu(atom_df: pd.DataFrame, chain: str, sampling: str | None,
              candidate_residues: list[int] | None) -> pd.DataFrame:
    """Project Abu results into the public scan schema without partial aggregates."""
    from .aba_geometry import ABA_DEFAULT_SAMPLING
    from .aba_scoring import scan_aba_sites

    sites, states, _ = scan_aba_sites(
        atom_df, chain, ABA_DEFAULT_SAMPLING if sampling is None else sampling, candidate_residues
    )
    keys = ["chain", "residue_number", "insertion_code", "residue_name"]
    by_site = {
        key: frame.to_dict("records")
        for key, frame in states.groupby(keys, sort=False)
    }
    rows = []
    for site in sites.to_dict("records"):
        conformers = by_site.get(tuple(site[key] for key in keys), [])
        failures = [{"id": state["conformer_id"], "reason": state["reason"]}
                    for state in conformers if state["reason"]]
        site.update(n_rotamers=site["n_conformers_expected"], conformer_failures=failures)
        if site["status"] == "complete":
            best = next(state for state in conformers if state["conformer_id"] == site["best_conformer_id"])
            site.update(
                status="scored", best_chi1=best["chi1_deg"],
                conformer_ids=[state["conformer_id"] for state in conformers],
                rotamer_scores=[state["steric_score"] for state in conformers],
            )
        rows.append(site)
    columns = SCAN_RESULT_COLUMNS + [
        "n_conformers_expected", "n_conformers_scored", "conformer_failures",
        "best_conformer_id", "conformer_ids", "classification_status",
    ]
    return pd.DataFrame(rows, columns=columns)


def scan_sites(
    atom_df: pd.DataFrame, chain: str = "A", ncaa: str = "pazf", seed: int = 42,
    low_clash_threshold: float | None = None, candidate_residues: list[int] | None = None,
    sampling: str | None = None,
) -> pd.DataFrame:
    """Dispatch the site scorer for the selected ncAA."""
    from .chemistry import resolve_ncaa
    from .pbpa import score_pbpa_site, sample_pbpa

    identity = resolve_ncaa(ncaa)
    if identity.id == "pazf":
        if sampling is not None:
            raise ValueError("coarse/fine sampling applies to pBpA only")
        return scan_pazf_sites(atom_df, chain, seed, 10.0 if low_clash_threshold is None else low_clash_threshold, candidate_residues)
    if identity.id == "abu":
        from .site_ranking import validate_abu_classification

        validate_abu_classification(low_clash_threshold, None)
        return _scan_abu(atom_df, chain, sampling, candidate_residues)
    if identity.id == "aib":
        from .aib_scoring import scan_aib_sites, validate_aib_options

        validate_aib_options(sampling, low_clash_threshold, None)
        return scan_aib_sites(atom_df, chain, seed, candidate_residues)
    if low_clash_threshold is not None and (not np.isfinite(low_clash_threshold) or low_clash_threshold < 0):
        raise ValueError("low_clash_threshold must be finite and nonnegative")
    if sampling not in {None, "coarse", "fine"}:
        raise ValueError("pBpA sampling must be coarse or fine")
    extras = ["n_conformers_expected", "n_conformers_scored", "conformer_failures", "best_conformer_id", "best_tau1", "best_tau2", "conformer_ids"]
    chain_atoms = atom_df.loc[atom_df.chain == chain]
    residues = chain_atoms[["chain", "residue_number", "insertion_code", "residue_name"]].drop_duplicates().sort_values(["residue_number", "insertion_code"])
    if candidate_residues is not None:
        residues = residues.loc[residues.residue_number.isin(candidate_residues)]
    rows = []
    for residue in residues.itertuples(index=False):
        number, code = int(residue.residue_number), str(residue.insertion_code).strip()
        row = dict.fromkeys(SCAN_RESULT_COLUMNS + extras, np.nan)
        row.update(chain=chain, residue_number=number, insertion_code=code, residue_name=residue.residue_name,
                   status="skipped", n_rotamers=0, n_conformers_expected=0, n_conformers_scored=0,
                   rotamer_scores=None, conformer_ids=None, conformer_failures=None, reason="")
        target = chain_atoms.loc[(chain_atoms.residue_number == number) & (chain_atoms.insertion_code.fillna("").str.strip() == code)]
        if str(residue.residue_name).upper() not in STANDARD_AMINO_ACIDS:
            row["reason"] = "nonstandard_residue"
        elif not {"N", "CA", "C"}.issubset(set(target.atom_name)):
            row["reason"] = "incomplete_backbone"
        else:
            try:
                expected = len(sample_pbpa(sampling or "coarse").conformers)
                row.update(n_conformers_expected=expected, n_rotamers=expected)
                site = score_pbpa_site(atom_df, chain, number, code, sampling or "coarse")
                rotamers, failures = site["rotamers"], site["failures"]
                row.update(n_conformers_expected=site["n_expected"], n_rotamers=site["n_expected"],
                           n_conformers_scored=len(rotamers), conformer_failures=failures)
                if failures or len(rotamers) != site["n_expected"] or not rotamers:
                    detail = "; ".join(f'{item["id"]}: {item["reason"]}' for item in failures[:1])
                    row.update(status="failed", reason="incomplete_conformer_scoring" + (": " + detail if detail else ""))
                else:
                    scores = np.array([r["steric_score"] for r in rotamers], dtype=float)
                    if not np.isfinite(scores).all():
                        raise ValueError("nonfinite_conformer_score")
                    best = site["best_rotamer"]
                    row.update(status="scored", min_steric_score=float(scores.min()), mean_steric_score=float(scores.mean()),
                               median_steric_score=float(np.median(scores)), rotamer_scores=scores.tolist(),
                               conformer_ids=[r["id"] for r in rotamers], best_conformer_id=best["id"],
                               best_chi1=best["chi1"], best_chi2=best["chi2"], best_tau1=best["tau1"], best_tau2=best["tau2"])
                    if low_clash_threshold is not None:
                        row["low_clash_fraction"] = float(np.mean(scores <= low_clash_threshold))
            except (ValueError, KeyError, IndexError, RuntimeError) as exc:
                row.update(status="failed", reason=f"{type(exc).__name__}: {exc}")
        rows.append(row)
    return pd.DataFrame(rows, columns=SCAN_RESULT_COLUMNS + extras)
