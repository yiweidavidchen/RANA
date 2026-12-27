"""Compare sealed M9.6 captures exactly and report original-precision differences."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import sys

import numpy as np

from m96_capture import atomic_json, digest, hashes

WANTED = {
    "software.git_commit", "software.tracked_worktree_modified", "software.source_sha256",
    "output.csv_path", "prepared_utc",
}
NUMERIC = {
    "residue_number", "ca_x", "ca_y", "ca_z", "ca_neighbors_8a", "sasa_abs", "sasa_max", "rsa",
    "min_steric_score", "mean_steric_score", "median_steric_score", "low_clash_fraction",
    "best_chi1", "best_chi2", "best_tau1", "best_tau2", "n_rotamers", "n_conformers_expected",
    "n_conformers_scored", "steric_rank", "rsa_rank", "rotamer_robustness_rank",
    "distance_to_functional_site_ca",
}
SCORE_FIELDS = {"rotamer_scores", "conformer_scores"}
MISSING = {"", "nan", "NaN", "None", "NA"}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def metric(a, b):
    left, right = np.asarray(a), np.asarray(b)
    if left.shape != right.shape or left.dtype != right.dtype:
        return dict(baseline_shape=left.shape, candidate_shape=right.shape, mismatch_count=1,
                    baseline_dtype=str(left.dtype), candidate_dtype=str(right.dtype))
    missing_a, missing_b = np.isnan(left), np.isnan(right)
    invalid = np.isinf(left) | np.isinf(right)
    both_finite = ~(missing_a | missing_b | invalid)
    missing_diff = missing_a != missing_b
    changes = both_finite & (left != right)
    zero_sign = both_finite & (left == 0) & (right == 0) & (np.signbit(left) != np.signbit(right))
    mismatched = changes | missing_diff | invalid | zero_sign
    first = np.flatnonzero(mismatched)
    coupled = left[changes].astype(np.float64), right[changes].astype(np.float64)
    change = np.abs(coupled[0] - coupled[1])
    nonzero = coupled[0] != 0
    first_index = np.unravel_index(first[0], left.shape) if first.size else None
    return dict(values=left.size, compared_finite=int(both_finite.sum()), missing_baseline=int(missing_a.sum()),
                missing_candidate=int(missing_b.sum()), missingness_mismatches=int(missing_diff.sum()),
                invalid_nonfinite=int(invalid.sum()), signed_zero_mismatches=int(zero_sign.sum()),
                finite_mismatches=int(changes.sum()), mismatch_count=int(mismatched.sum()),
                maximum_absolute=float(change.max(initial=0.0)),
                maximum_relative_nonzero_baseline=float((change[nonzero] / np.abs(coupled[0][nonzero])).max(initial=0.0)),
                changed_with_zero_baseline=int((~nonzero).sum()),
                earliest_index=[int(i) for i in first_index] if first_index is not None else None,
                earliest_values=[repr(float(v[first_index])) for v in (left, right)] if first_index is not None else None)


def discrete(left, right):
    left, right = list(left), list(right)
    first = next(((i, a, b) for i, (a, b) in enumerate(zip(left, right)) if a != b), None)
    if first is None and len(left) != len(right):
        i = min(len(left), len(right))
        first = (i, left[i:i+1], right[i:i+1])
    return dict(values=max(len(left), len(right)), mismatch_count=(abs(len(left)-len(right)) +
        sum(a != b for a, b in zip(left, right))), earliest_difference=first)


def records(path):
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        return tuple(reader.fieldnames or ()), list(reader)


def scores(row, key):
    raw = row[key]
    if raw in MISSING:
        return []
    return json.loads(raw.replace("nan", "NaN"), parse_constant=lambda value: float(value))


def breakdown(path_a, path_b):
    columns_a, rows_a = records(path_a)
    columns_b, rows_b = records(path_b)
    metrics = {"csv.schema": discrete(columns_a, columns_b)}
    for key in columns_a:
        if key not in columns_b:
            continue
        left, right = ([row[key] for row in rows] for rows in (rows_a, rows_b))
        if key in SCORE_FIELDS:
            a, b = ([scores(row, key) for row in rows] for rows in (rows_a, rows_b))
            metrics[f"csv.{key}.states_per_site"] = discrete(map(len, a), map(len, b))
            metrics[f"csv.{key}"] = metric([x for site in a for x in site], [x for site in b for x in site])
        elif key in NUMERIC or key.startswith("dist_") or key.endswith("_distance"):
            def numeric(values):
                return [np.nan if v in MISSING else float(v) for v in values]
            metrics[f"csv.{key}"] = metric(numeric(left), numeric(right))
        else:
            metrics[f"csv.{key}"] = discrete(left, right)
    metrics["csv.raw_bytes"] = discrete((digest(path_a),), (digest(path_b),))
    key_fields = [key for key in ("chain", "residue_number", "insertion_code", "residue_name") if key in columns_a]
    coverage = []
    for rows in (rows_a, rows_b):
        counts = [len(scores(row, "rotamer_scores")) for row in rows] if "rotamer_scores" in columns_a else []
        coverage.append(dict(sites=len(rows), scores=sum(counts), state_count_histogram=dict(Counter(counts)),
                             statuses=dict(Counter(row.get("status", "no_status_field") for row in rows)),
                             unique_site_keys=len({tuple(row[k] for k in key_fields) for row in rows})))
    return metrics, coverage


def differences(left, right, prefix=()):
    if left == right and type(left) is type(right):
        return
    if isinstance(left, dict) and isinstance(right, dict):
        for key in sorted(left.keys() | right.keys()):
            if ".".join((*prefix, key)) in WANTED:
                if left.get(key) != right.get(key):
                    yield ".".join((*prefix, key)), left.get(key), right.get(key), True
            elif key not in left or key not in right:
                yield ".".join((*prefix, key)), left.get(key), right.get(key), False
            else:
                yield from differences(left[key], right[key], (*prefix, key))
    elif isinstance(left, list) and isinstance(right, list) and len(left) == len(right):
        for i, (a, b) in enumerate(zip(left, right)):
            yield from differences(a, b, (*prefix, str(i)))
    else:
        yield ".".join(prefix), left, right, False


def mask_case_path(body, root):
    for path in {str(root), root.as_posix(), str(root).replace(chr(92), chr(92) * 2)}:
        body = body.replace(path, "<case-output>")
    return body


def append_check(checks, name, baseline, candidate, documented):
    checks[name] = dict(baseline=baseline, candidate=candidate, expectation=documented,
                        passed=bool(baseline and candidate))


def pair(root, name, spec, plan):
    paths = [root / side / name for side in ("baseline", "candidate")]
    seals = [read_json(path / "execution.json") for path in paths]
    artifacts = [hashes(path, ("execution.json",)) for path in paths]
    for path, seal, actual, side in zip(paths, seals, artifacts, ("baseline", "candidate")):
        if actual != seal["hashes"] or seal["commit"] != plan["sides"][side]["commit"] or (
                seal["worker_sha256"] != plan["worker_sha256"]):
            raise ValueError(f"Seal mismatch: {path}")
    metrics = {"exit": discrete([seals[0]["exit"]], [seals[1]["exit"]]),
               "inventory": discrete(sorted(artifacts[0]), sorted(artifacts[1]))}
    allowlisted = {}
    unexpected = {}
    checks = {}
    coverage = None
    append_check(checks, "expected_exit", *(seal["exit"] == spec["expected"] for seal in seals), spec["expected"])
    for rel in sorted(artifacts[0].keys() & artifacts[1].keys()):
        a, b = [path / rel for path in paths]
        if rel == "result.csv":
            sub, coverage = breakdown(a, b)
            metrics.update(sub)
        elif a.suffix == ".npy":
            arrays = [np.load(path, mmap_mode="r", allow_pickle=False) for path in (a, b)]
            metrics[rel] = metric(*arrays)
        elif b.name.endswith(".metadata.json") or b.name == "preparation.json":
            objects = [read_json(path) for path in (a, b)]
            differences_found = list(differences(*objects))
            for key, before, after, allowed in differences_found:
                target = allowlisted if allowed else unexpected
                target[f"{rel}:{key}"] = [before, after]
            metrics[rel] = dict(values=1, mismatch_count=sum(not row[3] for row in differences_found))
            if rel.endswith(".metadata.json"):
                outputs = [x["output"] for x in objects]
                append_check(checks, f"{rel}.recorded_csv", *(o["csv_sha256"] == f["result.csv"] and
                    Path(o["csv_path"]) == p / "result.csv" for o, p, f in zip(outputs, paths, artifacts)),
                    "sidecar matches actual output path and digest")
                append_check(checks, f"{rel}.source_identity", *(obj["software"]["git_commit"] == seal["commit"]
                    and obj["software"]["tracked_worktree_modified"] is False
                    and all(plan["sides"][s]["source_sha256"].get(k) == v
                            for k, v in obj["software"]["source_sha256"].items())
                    for obj, seal, s in zip(objects, seals, ("baseline", "candidate"))),
                    "actual revision, clean tracked tree and source inventory")
        elif rel in {"stdout.txt", "stderr.txt"}:
            values = [mask_case_path(mask_case_path(file.read_text(encoding="utf-8"),path),
                      Path(plan["sides"][side]["root"])).replace("<case-output>", "<local-path>")
                      for file,path,side in zip((a,b),paths,("baseline","candidate"))]
            if values[0] == values[1] and artifacts[0][rel] != artifacts[1][rel]:
                allowlisted[f"{rel}:case_output_or_checkout_path"] = [
                    [str(path),plan["sides"][side]["root"]] for path,side in zip(paths,("baseline","candidate"))]
            metrics[rel] = discrete([values[0]], [values[1]])
        else:
            metrics[rel] = discrete([artifacts[0][rel]], [artifacts[1][rel]])
    if spec.get("count"):
        target_sites, states, complete = spec["count"]
        append_check(checks, "matrix_coverage", *(c["sites"] == c["unique_site_keys"] == target_sites
                     and c["scores"] == states * complete and c["statuses"].get("scored", 0) == complete
                     for c in coverage), {"sites":target_sites,"states_per_complete_site":states,
                                          "complete_sites":complete})
        for field in ("library.full.npy", "placed.scored_atoms.npy"):
            target = states if field.startswith("library") else states * complete
            append_check(checks, f"{field}.shape", *(np.load(path / field, mmap_mode="r").shape[0] == target
                         for path in paths), target)
    if name == "prepare_2FG8":
        for side, path in zip(("baseline", "candidate"), paths):
            prepared = path / "prepared"
            manifest = read_json(prepared / "preparation.json")
            for file, info in manifest["outputs"].items():
                metrics[f"{side}.preparation_output.{file}.seal"] = discrete(
                    [(info["sha256"], info["bytes"])], [(digest(prepared / file), (prepared / file).stat().st_size)])
        for group in ("assembly", "monomer"):
            for side, path in zip(("baseline", "candidate"), paths):
                atom_file = read_json(path / f"{group}.atoms.json")
                metrics[f"{side}.vs_archive.{group}.order"] = discrete(
                    atom_file["archive_ordered_atoms"], atom_file["prepared_ordered_atoms"])
                metrics[f"{side}.vs_archive.{group}.coords"] = metric(
                    np.load(path / f"{group}.archive.npy"), np.load(path / f"{group}.prepared.npy"))
    return dict(metrics=metrics, checks=checks, coverage=coverage, expected_provenance_differences=allowlisted,
                unexpected_metadata=unexpected,
                artifacts_sha256={s: {**files, "execution.json":digest(path/"execution.json")}
                    for s, path, files in zip(("baseline","candidate"), paths, artifacts)},
                seconds={k: s["seconds"] for k, s in zip(("baseline","candidate"), seals)})


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("matrix", type=Path)
    cli.add_argument("--partial", action="store_true", help="Produce a progress report without certifying complete coverage")
    args = cli.parse_args()
    plan = read_json(args.matrix / "preflight.json")
    cases, pending = {}, []
    for name, spec in plan["jobs"].items():
        ready = all((args.matrix / side / name / "execution.json").exists() for side in ("baseline", "candidate"))
        if not ready:
            pending.append(name)
            continue
        cases[name] = pair(args.matrix, name, spec, plan)
    totals = dict(cases=len(cases), missing_cases=pending, metrics=sum(len(c["metrics"]) for c in cases.values()),
                  mismatch_count=sum(m["mismatch_count"] for c in cases.values() for m in c["metrics"].values()),
                  failed_checks=[f"{name}:{key}" for name, c in cases.items() for key, v in c["checks"].items()
                                 if not v["passed"]])
    outputs = dict(totals=totals, preflight_sha256=digest(args.matrix / "preflight.json"), cases=cases)
    base = args.matrix.parent / ("comparison-progress" if args.partial else "comparison")
    atomic_json(base.with_suffix(".json"), outputs)
    columns = ("case", "metric", "values", "compared_finite", "missing_baseline", "missing_candidate",
               "missingness_mismatches", "invalid_nonfinite", "finite_mismatches", "mismatch_count",
               "maximum_absolute", "maximum_relative_nonzero_baseline", "changed_with_zero_baseline",
               "signed_zero_mismatches", "earliest_index", "earliest_values", "earliest_difference")
    with base.with_suffix(".csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns, extrasaction="ignore")
        writer.writeheader()
        for name, case in cases.items():
            for key, item in case["metrics"].items():
                writer.writerow(dict(item, case=name, metric=key))
    print(json.dumps(totals, indent=2))
    return int(bool(totals["mismatch_count"] or totals["failed_checks"] or (pending and not args.partial)))


if __name__ == "__main__":
    sys.exit(main())

