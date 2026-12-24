"""Extract a small public summary from verified local M8 run outputs."""
from argparse import ArgumentParser
import json
from pathlib import Path

import pandas as pd

from ncaa_site_rec.io.run_metadata import sha256_file


def load_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def verified_run(directory):
    record = load_json(directory / "run.json")
    for name, expected in record["outputs_sha256"].items():
        if sha256_file(directory / name) != expected:
            raise ValueError(f"Output hash mismatch for {directory.name}/{name}")
    return record


def records(path, fields):
    return pd.read_csv(path, usecols=fields, float_precision="round_trip").loc[:, fields]


def provenance(run, inputs):
    """Keep the recorded versions, revision, and hashes without machine paths."""
    software = run["software"]
    return {
        "inputs": inputs,
        "template_sha256": run["template"]["sha256"],
        "software": {key: value for key, value in software.items()
                     if key in {"rana", "python", "platform", "numpy", "pandas", "biopython", "rdkit", "git_commit"}},
        "outputs_sha256": run["outputs_sha256"],
    }


def structure_inputs(entries):
    return [{key: item[key] for key in ("entry", "source_url", "retrieval_date_utc", "sha256", "model")}
            for item in entries]


def summarize(root):
    t4l = root / "m83_abu_1l63"
    native = root / "m84_bpti_reconstruction"
    canonical = root / "m85_wt_bpti"
    sampling_run, native_run, canonical_run = map(verified_run, (t4l, native, canonical))

    paired = read_pairs(t4l / "paired_sites.csv")
    agreement = {}
    for (coarse, fine), group in paired.groupby(["coarser", "finer"], sort=False):
        agreement[f"{coarse}_vs_{fine}"] = {
            "sites": len(group),
            "spearman_rho": float(group.min_steric_score_coarser.rank(method="average").corr(
                group.min_steric_score_finer.rank(method="average")
            )),
            **{f"top_{k}_shared": int(
                (group.steric_rank_coarser.le(k) & group.steric_rank_finer.le(k)).sum()
            ) for k in (10, 20)},
        }
    delta = paired.loc[paired.coarser.eq("coarse") & paired.finer.eq("reference")]
    p143 = delta.loc[delta.rank_delta.abs().idxmax(), [
        "chain", "residue_number", "residue_name", "min_steric_score_coarser", "min_steric_score_finer",
        "steric_rank_coarser", "steric_rank_finer",
    ]].to_dict()
    native_sites = records(native / "sites.csv", [
        "entry", "chain", "residue_number", "resolution", "observed_chi1_deg",
        "nearest_angle_chi1_error_deg", "nearest_geometry_rmsd_a",
        "minimum_overlap_chi1_error_deg", "minimum_overlap_rmsd_a",
        "observed_steric_score_a2", "minimum_overlap_steric_score_a2",
        "nearest_geometry_steric_rank", "near_minimum_count",
    ])
    pairs = records(canonical / "paired_sites.csv", [
        "native_entry", "chain", "residue_number", "resolution", "anchor_rmsd_a",
        "canonical_best_geometry_rmsd_a", "native_best_geometry_rmsd_a",
        "canonical_minimum_rmsd_a", "native_minimum_rmsd_a",
        "canonical_minimum_chi1_deg", "native_minimum_chi1_deg",
        "minimum_overlap_delta_a2", "canonical_near_minimum_count", "native_near_minimum_count",
    ])
    return {
        "sampling": {
            "provenance": provenance(sampling_run, [{
                "entry": "1L63", "source_url": "https://files.rcsb.org/download/1L63.pdb",
                "sha256": sampling_run["input"]["sha256"], "chain": sampling_run["input"]["chain"],
            }]),
            "statistics": load_json(t4l / "summary.json"),
            "rank_agreement": agreement,
            "rank_agreement_method": "Pearson correlation of average ranks of the full-precision minima",
            "top_list_method": "inclusive minimum-rank cutoff",
            "largest_coarse_to_reference_rank_change": p143,
        },
        "native": {
            "provenance": provenance(native_run, structure_inputs(load_json(native / "manifest.json"))),
            "sites": native_sites.to_dict("records"),
        },
        "canonical": {
            "provenance": provenance(canonical_run, structure_inputs(canonical_run["inputs"])),
            "paired_sites": pairs.to_dict("records"),
        },
    }


def read_pairs(path):
    paired = pd.read_csv(path, float_precision="round_trip")
    return paired.loc[paired.status_coarser.eq("complete") & paired.status_finer.eq("complete")]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=Path("data/processed"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = summarize(args.data_dir)
    with args.output.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, indent=2, ensure_ascii=False, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
