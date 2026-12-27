"""Export the supplemental M9.6 metrics from sealed results without new captures."""

import csv
import hashlib
import json
from pathlib import Path
import sys


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(root: Path, out: Path):
    original = json.loads((root / "output-index.json").read_bytes())
    for name, expected in original["sha256"].items():
        if sha(root / name) != expected:
            raise ValueError(f"Sealed M9.6 evidence changed: {name}")
    controls = json.loads((root / "control-verification.json").read_bytes())
    if controls["failed_cases"] or any(controls["failed_assertions"].values()):
        raise ValueError("The sealed supplemental controls include failures")
    out.mkdir(exist_ok=True)
    frozen = root / "comparison.csv"
    with frozen.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream)
        columns = next(reader)
        frozen_count = sum(1 for _ in reader)
    supplemental = out / "comparison-supplemental.csv"
    with supplemental.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, columns, extrasaction="ignore")
        writer.writeheader()
        count = 0
        for case, result in controls["additional_cases"].items():
            for metric, fields in result["metrics"].items():
                writer.writerow(dict(fields, case=case, metric=metric))
                count += 1
    if (frozen_count, count, frozen_count + count) != (1741, 281, original["checks"]["metrics"]):
        raise ValueError(f"Unexpected ledger counts: {frozen_count}, {count}")
    index = {
        "source_index_sha256": sha(root / "output-index.json"),
        "frozen": {"file": str(frozen), "metrics": frozen_count, "sha256": sha(frozen)},
        "supplemental": {"file": supplemental.name, "metrics": count, "sha256": sha(supplemental)},
        "metrics_total": frozen_count + count,
    }
    (out / "metric-index.json").write_text(json.dumps(index, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(index, indent=2))


if __name__ == "__main__":
    main(*(Path(arg).resolve() for arg in sys.argv[1:]))

