"""Capture and compare M9.2 ABA controls on a synthetic fixture only."""

import argparse
from dataclasses import asdict
from filecmp import cmp
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys
from unittest.mock import patch


def write_fixture(path):
    """Use three valid sites, one missing N, and one collinear site."""
    lines = []
    for number, code, offset, height in (
        (10, "A", 0, 4), (10, "B", 30, 4), (11, " ", 60, 4),
        (12, " ", 90, None), (13, " ", 120, 0),
    ):
        points = {"N": (offset - (height == 0), height, 0),
                  "CA": (offset, 0, 0), "C": (offset + 4, 0, 0)}
        if number == 11:
            points["O"] = (offset - 2, -2, 0)
        for name, (x, y, z) in points.items():
            if y is None:
                continue
            lines.append(f"ATOM  {len(lines) + 1:5d} {name:^4s} ALA A{number:4d}{code}   "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {name[0]:>2s}\n")
    path.write_bytes(("".join(lines) + "END\n").encode("ascii"))


def capture(output):
    # Resolve the package from the requested source tree, even if this script lives elsewhere.
    root = Path.cwd()
    sys.path.insert(0, str(root))
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    import ncaa_site_rec
    from ncaa_site_rec.cli import main
    from ncaa_site_rec.features import aba_scoring
    from ncaa_site_rec.features.aba import ABA_TEMPLATE, load_aba_template
    from ncaa_site_rec.features.aba_geometry import place_aba_sidechain, sample_aba
    from ncaa_site_rec.features.chemistry import atom_names
    from ncaa_site_rec.features.pazf import get_target_backbone
    from ncaa_site_rec.io.structure import pdb_to_atom_table

    import_path = Path(ncaa_site_rec.__file__).resolve()
    if import_path.parent != root / "ncaa_site_rec":
        raise ValueError(f"Unexpected package origin: {import_path}")
    output.mkdir()
    fixture = output / "control.pdb"
    write_fixture(fixture)
    def run(label, options):
        csv = output / f"{label}.csv"
        status = main(["rank", "--pdb", str(fixture), "--ncaa", "ABA", "--output", str(csv), *options])
        return status

    template = load_aba_template()
    atom_table = pdb_to_atom_table(fixture)
    valid_keys = [(10, "A"), (10, "B"), (11, "")]
    named_positions = [template.GetConformer().GetPositions()]
    states = {}
    exits = {}
    for grid in ("coarse", "fine", "reference"):
        library = sample_aba(grid)
        states[grid] = [(state.id, state.chi1_deg) for state in library]
        named_positions.extend(state.molecule.GetConformer().GetPositions() for state in library)
        placements = []
        for number, code in valid_keys:
            anchors = get_target_backbone(atom_table, "A", number, code)
            for state in library:
                placed = place_aba_sidechain(state.molecule, *anchors)
                placements.extend(placed[name] for name in ABA_TEMPLATE.sidechain_heavy)
        (output / f"{grid}.placed.f64").write_bytes(np.asarray(placements, dtype="<f8").tobytes())
        exits[grid] = run(grid, ["--sampling", grid])
    exits["default"] = run("default", [])

    calculate = aba_scoring.compute_steric_score
    calls = 0
    def fail_one_state(overlaps):
        nonlocal calls
        calls += 1
        return np.nan if calls == 2 else calculate(overlaps)

    with patch.object(aba_scoring, "compute_steric_score", fail_one_state):
        exits["incomplete"] = run("incomplete", ["--sampling", "coarse"])

    (output / "template_and_grids.f64").write_bytes(np.asarray(named_positions, dtype="<f8").tobytes())
    chemistry = {
        "spec": asdict(ABA_TEMPLATE), "names": list(atom_names(template)),
        "atoms": [(atom.GetSymbol(), atom.GetFormalCharge(), atom.GetChiralTag().name)
                  for atom in template.GetAtoms()],
        "bonds": [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), str(b.GetBondType())) for b in template.GetBonds()],
        "formula": rdMolDescriptors.CalcMolFormula(template), "inchikey": Chem.MolToInchiKey(template),
        "placed_keys": valid_keys, "states": states, "exit_codes": exits,
    }
    (output / "chemistry.json").write_text(json.dumps(chemistry, indent=2), encoding="utf-8")
    versions = {name: version(name) for name in ("numpy", "pandas", "biopython", "rdkit", "pytest")}
    origin = {"package": str(import_path), "executable": sys.executable, "python": sys.version, "versions": versions}
    (output / "origin.json").write_text(json.dumps(origin, indent=2), encoding="utf-8")


def compare(reference, candidate):
    names = {path.name for path in reference.iterdir()}
    if names != {path.name for path in candidate.iterdir()}:
        raise ValueError("Different capture file inventories")

    def normalized(directory, name):
        metadata = json.loads((directory / name).read_text(encoding="utf-8"))
        csv = Path(metadata["output"]["csv_path"])
        expected = sha256((directory / csv.name).read_bytes()).hexdigest()
        if metadata["output"]["csv_sha256"] != expected:
            raise ValueError(f"Invalid output digest in {directory / name}")
        for key in ("git_commit", "tracked_worktree_modified", "source_sha256"):
            del metadata["software"][key]
        del metadata["output"]["csv_path"]
        del metadata["input"]["pdb_path"]
        return metadata

    for name in sorted(names):
        if name == "origin.json":
            old, new = [json.loads((d / name).read_text(encoding="utf-8")) for d in (reference, candidate)]
            if old.pop("package") == new.pop("package") or old != new:
                raise ValueError("Expected separate source roots and identical interpreter/dependencies")
        elif name.endswith(".metadata.json"):
            if normalized(reference, name) != normalized(candidate, name):
                raise ValueError(f"Metadata mismatch: {name}")
        elif not cmp(reference / name, candidate / name, shallow=False):
            raise ValueError(f"Byte mismatch: {name}")
    print(f"Compared {len(names)} capture files including raw CSVs, coordinate arrays and normalized metadata.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)
    subcommands.add_parser("capture").add_argument("output", type=Path)
    pair = subcommands.add_parser("compare")
    pair.add_argument("reference", type=Path)
    pair.add_argument("candidate", type=Path)
    args = parser.parse_args()
    if args.command == "capture":
        capture(args.output.resolve())
    else:
        compare(args.reference.resolve(), args.candidate.resolve())
