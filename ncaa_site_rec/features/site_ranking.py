import numpy as np
import pandas as pd


def rank_pazf_sites(
    feature_df: pd.DataFrame,
    low_clash_threshold: float = 10.0,
    favorable_fraction: float = 0.5,
) -> pd.DataFrame:
    """Add interpretable pAzF site rankings without a composite score."""

    if not np.isfinite(low_clash_threshold) or low_clash_threshold < 0:
        raise ValueError("low_clash_threshold must be finite and >= 0")

    if not np.isfinite(favorable_fraction) or not (
        0 < favorable_fraction <= 1
    ):
        raise ValueError("favorable_fraction must be in (0, 1]")

    required = [
        "residue_name",
        "status",
        "rsa",
        "min_steric_score",
        "low_clash_fraction",
    ]

    missing = [col for col in required if col not in feature_df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    result = feature_df.copy()

    result["steric_rank"] = np.nan
    result["rsa_rank"] = np.nan
    result["rotamer_robustness_rank"] = np.nan

    scored = result["status"].eq("scored")

    rank_specs = [
        ("min_steric_score", "steric_rank", True),
        ("rsa", "rsa_rank", False),
        ("low_clash_fraction", "rotamer_robustness_rank", False),
    ]

    for source, target, ascending in rank_specs:
        result.loc[scored, target] = (
            result.loc[scored, source]
            .rank(ascending=ascending, method="min")
        )

    result["special_residue_flag"] = result[
        "residue_name"
    ].map({
        "GLY": "glycine_backbone_caution",
        "PRO": "proline_backbone_caution",
    }).fillna("")

    result["candidate_tier"] = "not_evaluated"
    result["ranking_reason"] = "Site not evaluated"

    valid = (
        result["status"].eq("scored")
        & result["min_steric_score"].notna()
        & result["low_clash_fraction"].notna()
    )

    favorable = (
        valid
        & (result["min_steric_score"] <= low_clash_threshold)
        & (result["low_clash_fraction"] >= favorable_fraction)
    )

    limited = (
        valid
        & (result["min_steric_score"] <= low_clash_threshold)
        & (result["low_clash_fraction"] < favorable_fraction)
    )

    unfavorable = (
        valid
        & (result["min_steric_score"] > low_clash_threshold)
    )

    result.loc[favorable, "candidate_tier"] = "geometry_favorable"
    result.loc[limited, "candidate_tier"] = "geometry_limited"
    result.loc[unfavorable, "candidate_tier"] = "geometry_unfavorable"

    result.loc[favorable, "ranking_reason"] = (
        "Multiple low-clash pAzF rotamers"
    )
    result.loc[limited, "ranking_reason"] = (
        "Limited low-clash rotamer availability"
    )
    result.loc[unfavorable, "ranking_reason"] = (
        "No low-clash rotamer under current threshold"
    )

    return result


def validate_abu_classification(low_clash_threshold: float | None,
                                favorable_fraction: float | None) -> None:
    """Reject classification settings for the unclassified Abu policy."""
    if low_clash_threshold is not None or favorable_fraction is not None:
        raise ValueError("Abu is unclassified. Omit --low-clash-threshold and --favorable-fraction.")


def rank_sites(feature_df: pd.DataFrame, ncaa: str = "pazf", low_clash_threshold: float | None = None,
               favorable_fraction: float | None = None) -> pd.DataFrame:
    """Keep scoring completeness separate from an optional classification policy."""
    from .chemistry import resolve_ncaa
    identity = resolve_ncaa(ncaa)
    if identity.id == "pazf":
        return rank_pazf_sites(feature_df, 10.0 if low_clash_threshold is None else low_clash_threshold,
                              0.5 if favorable_fraction is None else favorable_fraction)
    if identity.id == "abu":
        validate_abu_classification(low_clash_threshold, favorable_fraction)
        result = feature_df.copy()
        scored = result.status.eq("scored")
        result["steric_rank"] = result.min_steric_score.where(scored).rank(method="min")
        result["rsa_rank"] = np.nan
        result["rotamer_robustness_rank"] = np.nan
        result["special_residue_flag"] = result.residue_name.map({
            "GLY": "glycine_backbone_caution", "PRO": "proline_backbone_caution",
        }).fillna("")
        result["classification_status"] = np.where(scored, "not_configured", "not_scored")
        result["candidate_tier"] = np.where(scored, "not_classified", "not_evaluated")
        result["ranking_reason"] = np.where(scored, "Abu classification is unavailable", "Site not evaluated")
        return result
    if identity.id == "aib":
        from .aib_scoring import validate_aib_options

        validate_aib_options(None, low_clash_threshold, favorable_fraction)
        result = feature_df.copy()
        scored = result.status.eq("scored") & result.n_conformers_scored.eq(1)
        result["steric_rank"] = result.min_steric_score.where(scored).rank(method="min")
        result["special_residue_flag"] = result.residue_name.map({
            "GLY": "glycine_backbone_caution", "PRO": "proline_backbone_caution",
        }).fillna("")
        result["classification_status"] = np.where(scored, "not_configured", "not_scored")
        result["candidate_tier"] = np.where(scored, "not_classified", "not_evaluated")
        result["ranking_reason"] = np.where(scored, "AIB classification is unavailable", "Site not evaluated")
        return result
    if low_clash_threshold is not None and (not np.isfinite(low_clash_threshold) or low_clash_threshold < 0):
        raise ValueError("low_clash_threshold must be finite and >= 0")
    if favorable_fraction is not None and (not np.isfinite(favorable_fraction) or not 0 < favorable_fraction <= 1):
        raise ValueError("favorable_fraction must be finite and in (0,1]")
    if favorable_fraction is not None and low_clash_threshold is None:
        raise ValueError("favorable_fraction requires an explicit low_clash_threshold")
    # Reuse the established rank/tier implementation, then expose only configured policies.
    features = feature_df.copy()
    if {"n_conformers_expected", "n_conformers_scored"}.issubset(features.columns):
        incomplete = features.status.eq("scored") & (
            features.n_conformers_expected.ne(features.n_conformers_scored) | features.n_conformers_expected.le(0))
        features.loc[incomplete, "status"] = "failed"
        features.loc[incomplete, "reason"] = "incomplete_conformer_scoring"
        for col in ("min_steric_score", "mean_steric_score", "median_steric_score", "low_clash_fraction"):
            if col in features:
                features.loc[incomplete, col] = np.nan
    if low_clash_threshold is None:
        features["low_clash_fraction"] = np.nan
    result = rank_pazf_sites(features, low_clash_threshold if low_clash_threshold is not None else 0.,
                             favorable_fraction if favorable_fraction is not None else 0.5)
    result.loc[result.ranking_reason == "Multiple low-clash pAzF rotamers", "ranking_reason"] = "Multiple low-clash pBpA conformers"
    scored = result.status.eq("scored")
    result["classification_status"] = "not_scored"
    if low_clash_threshold is None or favorable_fraction is None:
        result.loc[scored, "candidate_tier"] = "not_classified"
        result.loc[scored, "classification_status"] = "not_configured"
        result.loc[scored, "ranking_reason"] = ("Scored; no cutoff configured" if low_clash_threshold is None
                                                  else "Scored; no favorable fraction configured")
    else:
        result.loc[scored, "classification_status"] = "classified"
    return result
