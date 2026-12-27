
from __future__ import annotations

import argparse
from pathlib import Path

import re
import math
import sys

from ncaa_site_rec import __version__
from ncaa_site_rec.features.site_features import build_ranked_pazf_table, build_ranked_table
from ncaa_site_rec.features.chemistry import resolve_ncaa

from ncaa_site_rec.io.structure import pdb_to_residue_table
from ncaa_site_rec.features.structural import (
    compute_sasa,
    compute_relative_sasa,
    compute_local_packing,
    compute_functional_site_distances,
)
from ncaa_site_rec.features.asa_reference import TIEN_2013_MAX_ASA

from ncaa_site_rec.io.run_metadata import (
    build_run_metadata,
    write_run_metadata,
    sha256_file,
)

def parse_functional_residues(
    value: str,
) -> list[tuple[str, int, str]]:
    """Parse residue IDs such as A:11,A:20,A:10B."""
    result = []

    for item in value.split(","):
        item = item.strip()

        match = re.fullmatch(
            r"([^:\s,]):(-?\d+)([A-Za-z]?)",
            item,
        )

        if match is None:
            raise ValueError(
                f"Invalid functional residue ID: {item!r}. "
                "Expected format such as A:11 or A:10B."
            )

        chain, number, insertion_code = match.groups()

        result.append(
            (chain, int(number), insertion_code)
        )

    return result

class ExplicitValue(argparse.Action):
    """Retain legacy parser defaults while distinguishing explicitly supplied policy."""
    def __call__(self, parser, namespace, values, option_string=None):
        setattr(namespace, self.dest, values)
        setattr(namespace, self.dest + "_explicit", True)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="rana",
        description="RANA: fixed-structure ncAA geometric accommodation screening",
    )

    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    subparsers = parser.add_subparsers(
        dest="command",
        required=True,
    )

    # Existing ranking command
    rank = subparsers.add_parser(
        "rank",
        help="Screen and independently rank geometric site features",
    )
    rank.add_argument("--pdb", required=True, type=Path)
    rank.add_argument("--ncaa", required=True, help="pAzF, pBpA, Abu (ABA), or experimental AIB")
    rank.add_argument("--sampling", choices=["coarse", "fine", "reference"], default=None,
                      help="pBpA: coarse (default) or fine. Abu: coarse, fine (default), or reference.")
    rank.set_defaults(low_clash_threshold_explicit=False, favorable_fraction_explicit=False)
    rank.add_argument("--catalytic-residues", nargs="*", type=int, default=[])
    rank.add_argument("--binding-site-residues", nargs="*", type=int, default=[])
    rank.add_argument("--output", required=True, type=Path)

    rank.add_argument(
        "--chain",
        default="A",
        help="Target protein chain (default: A)",
    )
    rank.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Rotamer sampling seed (default: 42). Experimental AIB is seed-independent.",
    )
    rank.add_argument(
        "--low-clash-threshold",
        type=float,
        default=10.0,
        action=ExplicitValue,
        help="Low-clash cutoff in A^2 (pAzF: 10.0; pBpA: unset; Abu: unavailable)",
    )
    rank.add_argument(
        "--favorable-fraction",
        type=float,
        default=0.5,
        action=ExplicitValue,
        help="Favorable fraction (pAzF: 0.5; pBpA: unset; Abu: unavailable)",
    )
    rank.add_argument(
        "--functional-residues",
        type=str,
        default=None,
        help="Comma-separated residue IDs, e.g. A:11,A:20",
    )

    # New structure inspection command
    inspect = subparsers.add_parser(
        "inspect",
        help="Parse a PDB structure into a residue table",
    )
    inspect.add_argument("--pdb", required=True, type=Path)
    inspect.add_argument("--output", required=True, type=Path)

    inspect.add_argument(
        "--functional-residues",
        type=str,
        default=None,
        help=(
            "Comma-separated functional residue IDs, "
            "e.g. A:11,A:20"
        ),
    )  

    rama = subparsers.add_parser("rama", help="Plot measured peptide backbone angles")
    rama.add_argument("--pdb", required=True, type=Path, help="Uncompressed PDB input")
    rama.add_argument("--output", required=True, type=Path, help="Output prefix for CSV, SVG and metadata")
    rama.add_argument("--model", type=int, help="PDB MODEL serial (default: first model in file)")
    rama.add_argument("--zoom", nargs=4, type=float, metavar=("PHI_MIN", "PHI_MAX", "PSI_MIN", "PSI_MAX"),
                      help="Add a magnified view with the selected degree bounds")
    rama.add_argument("--png", action="store_true", help="Also write a high-resolution PNG")

    return parser


def run_rank(args: argparse.Namespace) -> int:
    try:
        identity = resolve_ncaa(args.ncaa)
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    sampling = getattr(args, "sampling", None)
    if identity.id == "pazf" and sampling is not None:
        raise SystemExit("--sampling is unavailable for pAzF.")
    if identity.id == "aib":
        from ncaa_site_rec.features.aib_scoring import validate_aib_options

        if not getattr(args, "low_clash_threshold_explicit", False):
            args.low_clash_threshold = None
        if not getattr(args, "favorable_fraction_explicit", False):
            args.favorable_fraction = None
        try:
            validate_aib_options(sampling, args.low_clash_threshold, args.favorable_fraction)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
    if identity.id == "abu":
        from ncaa_site_rec.features.site_ranking import validate_abu_classification

        if not getattr(args, "low_clash_threshold_explicit", False):
            args.low_clash_threshold = None
        if not getattr(args, "favorable_fraction_explicit", False):
            args.favorable_fraction = None
        try:
            validate_abu_classification(args.low_clash_threshold, args.favorable_fraction)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
    if identity.id == "pbpa":
        if sampling == "reference":
            raise SystemExit("--sampling reference is available only for Abu.")
        if not getattr(args, "low_clash_threshold_explicit", False):
            args.low_clash_threshold = None
        if not getattr(args, "favorable_fraction_explicit", False):
            args.favorable_fraction = None
        if args.favorable_fraction is not None and args.low_clash_threshold is None:
            raise SystemExit("--favorable-fraction requires an explicit --low-clash-threshold for pBpA.")

    if not args.pdb.is_file():
        raise SystemExit(f"PDB file not found: {args.pdb}")

    if args.low_clash_threshold is not None and (
        not math.isfinite(args.low_clash_threshold)
        or args.low_clash_threshold < 0
    ):
        raise SystemExit(
            "--low-clash-threshold must be finite and >= 0."
        )

    if args.favorable_fraction is not None and (
        not math.isfinite(args.favorable_fraction)
        or not 0 < args.favorable_fraction <= 1
    ):
        raise SystemExit(
            "--favorable-fraction must be finite and in (0, 1]."
        )

    if args.catalytic_residues or args.binding_site_residues:
        raise SystemExit(
            "--catalytic-residues and --binding-site-residues "
            "are legacy placeholders. Use --functional-residues "
            "with chain-qualified IDs instead."
        )

    functional_residues = None

    if args.functional_residues is not None:
        try:
            functional_residues = parse_functional_residues(
                args.functional_residues
            )
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc

    pipeline = build_ranked_pazf_table if identity.id == "pazf" else build_ranked_table
    extra = {}
    if identity.id != "pazf":
        resolved_sampling = (sampling or "coarse") if identity.id == "pbpa" else sampling
        extra = {"ncaa": identity.id, "sampling": resolved_sampling}
    result = pipeline(
        pdb_path=args.pdb,
        chain=args.chain,
        functional_residues=functional_residues,
        seed=args.seed,
        low_clash_threshold=args.low_clash_threshold,
        favorable_fraction=args.favorable_fraction,
        **extra,
    )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.output, index=False)

    metadata = build_run_metadata(
        pdb_path=args.pdb,
        chain=args.chain,
        ncaa=args.ncaa,
        seed=args.seed,
        low_clash_threshold=args.low_clash_threshold,
        favorable_fraction=args.favorable_fraction,
        result=result,
        sampling=sampling,
        cutoff_explicit=getattr(args, "low_clash_threshold_explicit", False),
        fraction_explicit=getattr(args, "favorable_fraction_explicit", False),
    )

    metadata["configuration"]["functional_residues"] = (
        [
            {
                "chain": chain,
                "residue_number": number,
                "insertion_code": insertion_code,
            }
            for chain, number, insertion_code in functional_residues
        ]
        if functional_residues is not None
        else None
    )

    metadata_path = args.output.with_suffix(".metadata.json")

    metadata["output"] = {
        "csv_path": str(args.output),
        "csv_sha256": sha256_file(args.output),
    }

    write_run_metadata(metadata, metadata_path)

    # Evaluate screening status after exporting diagnostic artifacts.
    status_counts = result["status"].value_counts()

    n_scored = int(status_counts.get("scored", 0))
    n_failed = int(status_counts.get("failed", 0))
    n_skipped = int(status_counts.get("skipped", 0))
    n_total = len(result)

    label = {"pazf": "pAzF", "pbpa": "pBpA", "abu": "Abu", "aib": "experimental AIB"}[identity.id]
    print(f"RANA {label} screening: {n_total} residues")
    print(f"Chain: {args.chain}")
    print(f"Scored: {n_scored}")
    print(f"Failed: {n_failed}")
    if identity.id in {"abu", "aib"}:
        print(f"Incomplete: {int(status_counts.get('incomplete', 0))}")
    print(f"Skipped: {n_skipped}")
    print(f"Output: {args.output}")
    print(f"Metadata: {metadata_path}")

    print("\nAIB evaluation status:" if identity.id == "aib" else "\nGeometric screening tiers:")
    print(result["candidate_tier"].value_counts().to_string())

    if n_scored == 0:
        print(
            "\nERROR: No residues were successfully scored. "
            "Screening results are not usable for ranking. "
            "Diagnostic CSV and metadata were saved.",
            file=sys.stderr,
        )
        return 1

    if n_failed > 0:
        print(
            f"\nWARNING: {n_failed} residues failed scoring. "
            "Review the CSV 'reason' column before interpreting "
            "the rankings.",
            file=sys.stderr,
        )
    if identity.id == "aib" and status_counts.get("incomplete", 0):
        print("WARNING: Incomplete AIB evaluations have no overlap rank. See the CSV 'reason' column.",
              file=sys.stderr)

    return 0

def run_inspect(args: argparse.Namespace) -> int:
    # M1: Parse residue identities and coordinates.
    residues = pdb_to_residue_table(args.pdb)

    # M2: Compute protein-only absolute SASA.
    sasa = compute_relative_sasa(
        compute_sasa(args.pdb),
        TIEN_2013_MAX_ASA,
    )

    # Match features using original PDB residue identities.
    keys = [
        "chain",
        "residue_number",
        "insertion_code",
        "residue_name",
    ]

    df = residues.merge(
        sasa,
        on=keys,
        how="left",
        validate="one_to_one",
        indicator=True,
    )

    # Stop if any residue failed to match.
    if not (df["_merge"] == "both").all():
        raise ValueError(
            "SASA merge failed: some residues were not matched."
        )

    df = df.drop(columns=["_merge"])
    df = compute_local_packing(df)

    # M2.4: Optional distance to functional residues.
    if args.functional_residues is not None:
        functional_residues = parse_functional_residues(
            args.functional_residues
        )

        df = compute_functional_site_distances(
            df,
            functional_residues=functional_residues,
        )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.output, index=False)

    print(f"Parsed residues: {len(df)}")
    print(f"Chains: {', '.join(df['chain'].unique())}")
    print(f"Missing CA: {(~df['has_ca']).sum()}")
    print(f"Missing SASA: {df['sasa_abs'].isna().sum()}")
    print(f"Total SASA (A^2): {df['sasa_abs'].sum():.2f}")
    print(f"Output: {args.output}")

    return 0



def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "rank":
        return run_rank(args)

    if args.command == "inspect":
        return run_inspect(args)

    if args.command == "rama":
        from ncaa_site_rec.io.ramachandran import export_ramachandran

        try:
            metadata = export_ramachandran(args.pdb, args.output, model=args.model,
                                          zoom=tuple(args.zoom) if args.zoom is not None else None, png=args.png)
        except (OSError, ValueError) as exc:
            raise SystemExit(str(exc)) from exc
        print(f"Plotted {metadata['n_plotted']} of {metadata['n_residues']} residues. Output prefix: {args.output}")
        return 0

    parser.error("Unknown command")
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
