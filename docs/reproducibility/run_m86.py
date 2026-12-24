"""Exact-first legacy equivalence run against the pinned v0.1.0 release."""
from argparse import ArgumentParser
from collections import Counter
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from time import perf_counter

import numpy as np


ROOT = Path(__file__).resolve().parents[2]
WORKER = Path(__file__).with_name("m86_worker.py").resolve()
RELEASE = "f2d0b51b393e873e6954c56500bfbe3658928d52"
INPUTS = {
    "1L63": ("data/raw/1L63.pdb", "dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825"),
    "7RSA": ("data/raw/7RSA.pdb", "d8d8a22d3260fb1c72a805d9f8a6affcc496ec65c8aadcb4d7ea8dccf6c63b5f"),
    "2FG8_assembly": ("data/raw/khoshnejad2018_hftl/2FG8_assembly1_protein_A-X.pdb",
                      "b0921f426e5c6581a2f01ed66816ed4707d619a6a8b3e6f7d7debffc1e94edf3"),
    "2FG8_monomer": ("data/raw/khoshnejad2018_hftl/2FG8_monomer_A.pdb",
                     "8cbbf423c182d136091d072966bcf5555a8050925d1ef02b41f5eb7d59d6860c"),
    "2FG8_expanded": ("data/processed/m6_portable_2fg8_2026-10-24/run/sources/2FG8-assembly1.cif.gz",
                      "9bedf6e9e326d9504675eb88ffe1847b99b02850430be6ceaff11cc008f5fd66"),
}
PROTEINS = (
    ("pazf_1L63", "1L63", "pazf", None, 162, 12),
    ("pazf_7RSA", "7RSA", "pazf", None, 124, 12),
    ("pazf_2FG8_assembly", "2FG8_assembly", "pazf", None, 174, 12),
    ("pazf_2FG8_monomer", "2FG8_monomer", "pazf", None, 174, 12),
    ("pbpa_1L63_coarse", "1L63", "pbpa", "coarse", 162, 48),
    ("pbpa_1L63_fine", "1L63", "pbpa", "fine", 162, 384),
    ("pbpa_7RSA_coarse", "7RSA", "pbpa", "coarse", 124, 48),
)
FLOAT_COLUMNS = {
    "ca_x", "ca_y", "ca_z", "sasa_abs", "sasa_max", "rsa", "distance_to_functional_site_ca",
    "min_steric_score", "mean_steric_score", "median_steric_score", "low_clash_fraction",
}
RANK_COLUMNS = ("steric_rank", "rsa_rank", "rotamer_robustness_rank")
SITE_KEY = ("chain", "residue_number", "insertion_code", "residue_name")


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def git(root, *args):
    return subprocess.check_output(["git", "--no-optional-locks", *args], cwd=root, text=True).strip()


def write_json(path, value):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2, allow_nan=False)
        handle.write("\n")


def file_hashes(root):
    return {p.relative_to(root).as_posix(): digest(p) for p in sorted(root.rglob("*")) if p.is_file()}


def matrices(input_root, output):
    manifest = {}
    problems = []
    for label, (relative, expected) in INPUTS.items():
        path = input_root / relative
        if not path.is_file() or digest(path) != expected:
            problems.append(str(path))
        manifest[label] = {"path": str(path), "sha256": expected}
    if problems:
        raise ValueError(f"Missing or mismatched pinned local inputs: {problems}")
    fixtures = output / "fixtures"
    fixtures.mkdir()
    template = {"N": (0., 1.46, 0.), "CA": (0., 0., 0.), "C": (1.52, 0., 0.), "O": (2.1, -1., 0.)}
    for label, points in (
        ("backbone", template), ("missing_n", {a: p for a, p in template.items() if a != "N"}),
        ("degenerate", {**template, "N": (-1.46, 0., 0.)}),
    ):
        path = fixtures / f"{label}.pdb"
        lines = [
            f"ATOM  {i:5d} {atom:^4s} ALA A  20    {x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {atom[0]:>2s}\n"
            for i, (atom, (x, y, z)) in enumerate(points.items(), 1)
        ]
        path.write_bytes(("".join(lines) + "END\n").encode("ascii"))
        manifest[label] = {"path": str(path), "sha256": digest(path), "provenance": "synthetic legacy CLI fixture"}
    mini = ROOT / "tests/fixtures/mini_protein.pdb"
    manifest["mini"] = {"path": str(mini), "sha256": digest(mini), "provenance": "tracked formal-test fixture"}
    return manifest


def invoke(root, out, name, mode, args, expected):
    started = perf_counter()
    process = subprocess.run(
        [sys.executable, "-B", str(WORKER), json.dumps([mode, args])],
        cwd=root, env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "PYTHONUTF8": "1"},
        capture_output=True,
    )
    (out / f"{name}.stdout.txt").write_bytes(process.stdout)
    (out / f"{name}.stderr.txt").write_bytes(process.stderr)
    result = {"mode": mode, "arguments": args, "exit": process.returncode, "expected_exit": expected,
              "seconds": perf_counter() - started}
    if process.returncode != expected:
        print(f"{name}: unexpected exit {process.returncode}, expected {expected}", flush=True)
    else:
        print(f"{out.name}/{name}: completed in {result['seconds']:.1f}s", flush=True)
    return result


def run_side(root, out, manifest, *, public_abu=False):
    out.mkdir()
    paths = {k: v["path"] for k, v in manifest.items()}
    jobs = {}
    jobs["prepare_2FG8"] = invoke(root, out, "prepare_2FG8", "prepare", [
        paths["2FG8_expanded"], str(out / "prepared"), paths["2FG8_assembly"], paths["2FG8_monomer"]
    ], 0)

    def rank(name, label, ncaa, mode="cli", options=(), expected=0):
        args = ["rank", "--pdb", paths[label], "--chain", "A", "--ncaa", ncaa,
                "--seed", "42", "--output", str(out / f"{name}.csv"), *options]
        jobs[name] = invoke(root, out, name, mode, args, expected)

    for name, label, ncaa, resolution, _, _ in PROTEINS:
        options = ("--sampling", resolution) if resolution is not None else (
            "--low-clash-threshold", "10", "--favorable-fraction", "0.5")
        rank(name, label, ncaa, ncaa, options)
    for ncaa in ("pazf", "pbpa"):
        rank(f"{ncaa}_skipped", "missing_n", ncaa, expected=1)
        rank(f"{ncaa}_failed", "degenerate", ncaa, expected=1)
    rank("pbpa_incomplete", "backbone", "pbpa", "incomplete",
         ("--low-clash-threshold", "10", "--favorable-fraction", "0.5"), 1)
    rank("pbpa_cutoff_only", "backbone", "Bpa", options=("--low-clash-threshold", "10"))
    rank("pbpa_classified", "backbone", "PBF", options=("--low-clash-threshold", "10", "--favorable-fraction", "0.5"))
    rank("pbpa_fraction_without_cutoff", "backbone", "pbpa", options=("--favorable-fraction", "0.5"), expected=1)
    rank("pazf_unsupported_sampling", "backbone", "pazf", options=("--sampling", "coarse"), expected=1)
    if public_abu:
        rank("abu_selection", "backbone", "ABA")
    else:
        rank("unsupported_aba", "backbone", "ABA", expected=1)
    for name, args in (
        ("version", ["--version"]), ("help", ["--help"]), ("rank_help", ["rank", "--help"]),
        ("inspect", ["inspect", "--pdb", paths["mini"], "--functional-residues", "A:1,A:3",
                     "--output", str(out / "inspect.csv")]),
    ):
        jobs[name] = invoke(root, out, name, "cli", args, 0)
    write_json(out / "execution.json", {
        "commit": git(root, "rev-parse", "HEAD"), "worktree": str(root),
        "git_status": git(root, "status", "--porcelain", "--untracked-files=all").splitlines(),
        "source_sha256": file_hashes(root / "ncaa_site_rec"),
        "configuration_file_sha256": digest(root / "configs/2fg8_assembly1.json"),
        "jobs": jobs,
    })
    return jobs


def numeric(left, right):
    left, right = np.asarray(left, dtype=float), np.asarray(right, dtype=float)
    if left.shape != right.shape:
        return {"shape_mismatch": [left.shape, right.shape]}
    finite = np.isfinite(left) & np.isfinite(right)
    same = left == right
    missing = np.isnan(left) & np.isnan(right)
    changed = finite & ~same
    difference = np.abs(right[changed] - left[changed])
    denominator = np.abs(left[changed])
    return {
        "values": left.size, "finite_exact": int((same & finite).sum()), "both_missing": int(missing.sum()),
        "finite_differences": int(changed.sum()), "nonfinite_mismatches": int((~(missing | finite | same)).sum()),
        "max_abs": float(difference.max(initial=0.)),
        "max_relative_nonzero_baseline": float((difference[denominator > 0] / denominator[denominator > 0]).max(initial=0.)),
        "differences_from_zero_baseline": int((denominator == 0).sum()),
    }


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        return reader.fieldnames, list(reader)


def floats(values, key):
    return [float(row[key]) if row[key] else np.nan for row in values]


def scores(rows):
    return [json.loads(r["rotamer_scores"]) if r.get("rotamer_scores") else [] for r in rows]


def compare_csv(left, right):
    columns, a = read_csv(left)
    right_columns, b = read_csv(right)
    detail = {"byte_identical": digest(left) == digest(right), "rows": [len(a), len(b)],
              "same_ordered_columns": columns == right_columns}
    if columns != right_columns or len(a) != len(b):
        return detail, False
    metrics = {key: numeric(floats(a, key), floats(b, key)) for key in columns if key in FLOAT_COLUMNS}
    if "rotamer_scores" in columns:
        aa, bb = scores(a), scores(b)
        lengths_equal = all(len(x) == len(y) for x, y in zip(aa, bb, strict=True))
        detail["score_lengths_equal"] = lengths_equal
        if lengths_equal:
            metrics["per_conformer_steric_score"] = numeric(
                [score for row in aa for score in row], [score for row in bb for score in row])
    discrete = {
        key: sum(x[key] != y[key] for x, y in zip(a, b, strict=True))
        for key in columns if key not in FLOAT_COLUMNS and key != "rotamer_scores"
    }
    detail.update(
        metrics=metrics, discrete_differences=discrete,
        statuses=dict(Counter(r["status"] for r in a if "status" in r)),
        tiers=dict(Counter(r["candidate_tier"] for r in a if "candidate_tier" in r)),
        ties={key: sum(n > 1 for n in Counter(r[key] for r in a if r[key]).values())
              for key in RANK_COLUMNS if key in columns},
    )
    exact = (not any(discrete.values()) and detail.get("score_lengths_equal", True)
             and all(m["finite_differences"] == m["nonfinite_mismatches"] == 0 for m in metrics.values()))
    return detail, exact


def stripped_metadata(path):
    data = json.loads(path.read_text(encoding="utf-8"))
    for key in ("git_commit", "tracked_worktree_modified", "source_sha256"):
        data.get("software", {}).pop(key, None)
    data.pop("prepared_utc", None)
    return data


def expected_public_help(base, candidate):
    """Require only the registered Abu changes to the rank help text."""
    normalize = lambda text: " ".join(text.split())
    expected = normalize(base)
    for old, new in (
        ("{coarse,fine}", "{coarse,fine,reference}"),
        ("--ncaa NCAA --sampling", "--ncaa NCAA pAzF, pBpA, or Abu (ABA) --sampling"),
        ("pBpA grid (default: coarse); unavailable for pAzF",
         "pBpA: coarse (default) or fine. Abu: coarse, fine (default), or reference."),
        ("(pAzF default: 10.0; pBpA: unset)", "(pAzF: 10.0; pBpA: unset; Abu: unavailable)"),
        ("(pAzF default: 0.5; pBpA: unset)", "(pAzF: 0.5; pBpA: unset; Abu: unavailable)"),
    ):
        if old not in expected:
            return False
        expected = expected.replace(old, new)
    return expected == normalize(candidate)


def compare_pub_abu_selection(base, candidate, first, second):
    """Check the deliberate replacement of unsupported ABA by default-fine Abu."""
    old_error = (base / "unsupported_aba.stderr.txt").read_text(encoding="utf-8").strip()
    csv_path = candidate / "abu_selection.csv"
    meta_path = candidate / "abu_selection.metadata.json"
    checks = {
        "baseline_rejects_aba": first["unsupported_aba"]["exit"] == 1
        and old_error == "RANA currently supports pAzF / AzF / 4II and pBpA / Bpa / PBF only."
        and not (base / "unsupported_aba.csv").exists()
        and not (base / "unsupported_aba.metadata.json").exists(),
        "candidate_scores_aba": second["abu_selection"]["exit"] == 0
        and csv_path.is_file() and meta_path.is_file(),
    }
    if checks["candidate_scores_aba"]:
        _, rows = read_csv(csv_path)
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        checks["candidate_default_fine"] = (
            len(rows) == 1 and rows[0]["status"] == "scored"
            and rows[0]["n_conformers_expected"] == rows[0]["n_conformers_scored"] == "36"
            and rows[0]["candidate_tier"] == "not_classified"
            and len(scores(rows)[0]) == 36 and meta["configuration"]["ncaa_canonical"] == "abu"
            and meta["configuration"]["ccd"] == "ABA" and meta["sampling"]["resolution"] == "fine"
            and meta["output"]["csv_sha256"] == digest(csv_path)
        )
    return checks


def compare_side_outputs(a, b, first, second, *, public_abu=False):
    results = {}
    issues = []
    scope = {name: (sites, states) for name, _, _, _, sites, states in PROTEINS}
    diagnostic_status = {
        "pazf_skipped": {"skipped": 1}, "pbpa_skipped": {"skipped": 1},
        "pazf_failed": {"failed": 1}, "pbpa_failed": {"failed": 1}, "pbpa_incomplete": {"failed": 1},
        "pbpa_cutoff_only": {"scored": 1}, "pbpa_classified": {"scored": 1},
    }
    for name, job in first.items():
        if public_abu and name == "unsupported_aba":
            checks = compare_pub_abu_selection(a, b, first, second)
            results["public_aba_selection"] = {"checks": checks, "expected_interface_change": True}
            issues.extend(f"public_aba_selection: {check}" for check, ok in checks.items() if not ok)
            continue
        checks, detail = {}, {}
        checks["exit"] = job["exit"] == second[name]["exit"] == job["expected_exit"]
        for stream in ("stdout", "stderr"):
            log = f"{name}.{stream}.txt"
            checks[stream] = (a / log).read_bytes().replace(str(a).encode(), b"<run>") == (
                b / log).read_bytes().replace(str(b).encode(), b"<run>")
        if public_abu and name == "rank_help":
            checks.pop("stdout")
            checks["expected_public_help"] = expected_public_help(
                (a / "rank_help.stdout.txt").read_text(encoding="utf-8"),
                (b / "rank_help.stdout.txt").read_text(encoding="utf-8"),
            )
            detail["expected_interface_change"] = True
        if public_abu and name == "pazf_unsupported_sampling":
            checks.pop("stderr")
            checks["expected_sampling_diagnostic"] = (
                (a / "pazf_unsupported_sampling.stderr.txt").read_text(encoding="utf-8").strip()
                == "--sampling coarse/fine applies to pBpA only."
                and (b / "pazf_unsupported_sampling.stderr.txt").read_text(encoding="utf-8").strip()
                == "--sampling is unavailable for pAzF."
            )
            detail["expected_interface_change"] = True
        csv_a, csv_b = a / f"{name}.csv", b / f"{name}.csv"
        checks["csv_presence"] = csv_a.is_file() == csv_b.is_file() == (
            name in scope or name in diagnostic_status or name == "inspect")
        if csv_a.is_file() and csv_b.is_file():
            detail["csv"], checks["csv_exact"] = compare_csv(csv_a, csv_b)
        meta_a, meta_b = a / f"{name}.metadata.json", b / f"{name}.metadata.json"
        checks["metadata_presence"] = meta_a.is_file() == meta_b.is_file() == (
            name in scope or name in diagnostic_status)
        if meta_a.is_file() and meta_b.is_file():
            ma, mb = stripped_metadata(meta_a), stripped_metadata(meta_b)
            for meta, path in ((ma, csv_a), (mb, csv_b)):
                if meta["output"]["csv_sha256"] != digest(path):
                    raise ValueError(f"Metadata CSV hash mismatch: {path}")
                meta["output"].pop("csv_path")
            checks["metadata_exact"] = ma == mb
            if name in scope:
                expected_sites, expected_states = scope[name]
                _, rows = read_csv(csv_a)
                keys = {tuple(r[k] for k in SITE_KEY) for r in rows}
                checks["coverage"] = (len(rows) == len(keys) == expected_sites
                                      and detail["csv"]["statuses"] == {"scored": expected_sites}
                                      and all(len(s) == expected_states for s in scores(rows))
                                      and all(not row["reason"] for row in rows)
                                      and len(ma["sampling"]["conformer_order"]) == expected_states)
                coord_a, coord_b = a / f"{name}.coordinates.npy", b / f"{name}.coordinates.npy"
                if coord_a.is_file() and coord_b.is_file():
                    xa, xb = (np.load(p, mmap_mode="r", allow_pickle=False) for p in (coord_a, coord_b))
                    detail["placement_coordinates"] = numeric(xa, xb)
                    detail["placements"] = len(xa)
                    checks["coordinates_exact"] = (
                        len(xa) == expected_sites * expected_states and np.isfinite(xa).all()
                        and np.array_equal(xa, xb))
                else:
                    checks["coordinates_exact"] = False
            if name in diagnostic_status:
                checks["diagnostic_status"] = detail["csv"]["statuses"] == diagnostic_status[name]
                if name == "pbpa_incomplete":
                    _, rows = read_csv(csv_a)
                    checks["incomplete_policy"] = (
                        rows[0]["n_conformers_expected"] == "48" and rows[0]["n_conformers_scored"] == "47"
                        and not rows[0]["min_steric_score"] and not rows[0]["steric_rank"])
                if name in {"pbpa_cutoff_only", "pbpa_classified"}:
                    policy = ma["classification_policy"]
                    checks["threshold_policy"] = (
                        policy["fraction_defined"] and policy["tiers_configured"] == (name == "pbpa_classified"))
        if name == "prepare_2FG8" and checks["exit"]:
            mx = [json.loads((side / "prepare_2FG8.stdout.txt").read_text()) for side in (a, b)]
            detail["historical_coordinates"] = mx[0]
            checks["historical_prepared_coordinates"] = mx[0] == mx[1] and all(
                m["max_abs_coordinate_difference_a"] == 0 for m in mx[0].values())
            meta = [stripped_metadata(side / "prepared/preparation.json") for side in (a, b)]
            checks["preparation_metadata_exact"] = meta[0] == meta[1]
            checks["prepared_pdbs_exact"] = all(
                digest(a / "prepared" / n) == digest(b / "prepared" / n)
                for n in ("assembly1_protein.pdb", "target_monomer.pdb"))
        clean_checks = {k: bool(v) for k, v in checks.items()}
        results[name] = {**detail, "checks": clean_checks}
        issues.extend(f"{name}: {check}" for check, ok in clean_checks.items() if not ok)
    return results, issues


def compare_saved(output):
    """Compare completed captures without repeating either scientific run."""
    a, b = output / "baseline", output / "candidate"
    plan = json.loads((output / "preflight.json").read_text(encoding="utf-8"))
    runs = [json.loads((d / "execution.json").read_text(encoding="utf-8")) for d in (a, b)]
    if [run["commit"] for run in runs] != [plan["release"], plan["candidate"]]:
        raise ValueError("Captured commits disagree with preflight")
    results, issues = compare_side_outputs(
        a, b, runs[0]["jobs"], runs[1]["jobs"], public_abu=plan.get("public_abu", False),
    )
    write_json(output / "comparison.json", {
        "exact": not issues, "issues": issues, "cases": results,
        "baseline_sha256": file_hashes(a), "candidate_sha256": file_hashes(b),
        "comparison_driver_sha256": digest(Path(__file__)),
    })
    print(json.dumps({"exact": not issues, "issues": issues, "report": str(output / "comparison.json")}))
    return int(bool(issues))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path)
    parser.add_argument("--candidate-commit")
    parser.add_argument("--input-root", type=Path, help="Root holding the verified local legacy inputs")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compare-only", action="store_true", help="Compare existing completed captures")
    parser.add_argument("--public-abu", action="store_true",
                        help="Verify expected Abu interface changes on an uncommitted integration candidate")
    opts = parser.parse_args()
    if opts.compare_only:
        return compare_saved(opts.output.resolve())
    if not (opts.baseline and opts.candidate_commit and opts.input_root):
        parser.error("Fresh capture requires --baseline, --candidate-commit, and --input-root")
    baseline, output = opts.baseline.resolve(), opts.output.resolve()
    if baseline == ROOT or git(baseline, "rev-parse", "HEAD") != RELEASE:
        raise ValueError("Baseline must be an isolated v0.1.0 release worktree")
    if git(ROOT, "rev-parse", "HEAD") != opts.candidate_commit:
        raise ValueError("Candidate commit mismatch")
    if git(baseline, "status", "--porcelain", "--untracked-files=no"):
        raise ValueError("The frozen baseline worktree must be clean")
    if not opts.public_abu and git(ROOT, "status", "--porcelain", "--untracked-files=no"):
        raise ValueError("Tracked changes must be checkpointed before comparison")
    if digest(baseline / "configs/2fg8_assembly1.json") != digest(ROOT / "configs/2fg8_assembly1.json"):
        raise ValueError("Ferritin preparation profile differs between worktrees")
    output.mkdir(parents=True)
    manifest = matrices(opts.input_root.resolve(), output)
    plan = {
        "release": RELEASE, "candidate": opts.candidate_commit, "inputs": manifest, "protein_jobs": PROTEINS,
        "public_abu": opts.public_abu,
        "comparison": "exact; relative differences use nonzero baseline magnitude",
        "software": {"python": platform.python_version(), "platform": platform.platform(), "executable": sys.executable,
                     **{name: version(name) for name in ("numpy", "pandas", "biopython", "rdkit", "pytest")}},
        "driver_sha256": digest(Path(__file__)), "worker_sha256": digest(WORKER),
    }
    write_json(output / "preflight.json", plan)
    a, b = output / "baseline", output / "candidate"
    run_side(baseline, a, manifest)
    run_side(ROOT, b, manifest, public_abu=opts.public_abu)
    return compare_saved(output)


if __name__ == "__main__":
    sys.exit(main())
