"""Execute one fresh regression job from the selected package worktree."""
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np
from Bio.PDB import PDBParser


def main():
    root = Path.cwd().resolve()
    sys.path.insert(0, str(root))
    import ncaa_site_rec
    from ncaa_site_rec.cli import main as cli
    from ncaa_site_rec.features import pazf, pbpa
    from ncaa_site_rec.io.prepare_structure import atom_records, coordinate_difference, prepare_expanded_assembly

    if Path(ncaa_site_rec.__file__).resolve().parent != root / "ncaa_site_rec":
        raise RuntimeError("Imported RANA outside the selected worktree")
    mode, args = json.loads(sys.argv[1])
    if mode == "prepare":
        source, out, assembly, monomer = map(Path, args)
        prepare_expanded_assembly(source, out, root / "configs/2fg8_assembly1.json")
        parser = PDBParser(QUIET=True)
        comparisons = {}
        for name, original in (("assembly1_protein.pdb", assembly), ("target_monomer.pdb", monomer)):
            before = atom_records(next(parser.get_structure("old", original).get_models()))
            after = atom_records(next(parser.get_structure("new", out / name).get_models()))
            difference = coordinate_difference(before, after)
            comparisons[name] = {"atoms": len(before), "max_abs_coordinate_difference_a": difference}
        print(json.dumps(comparisons, sort_keys=True))
        return 0
    if mode == "incomplete":
        original = pbpa.compute_steric_score
        calls = 0

        def nonfinite_once(overlaps):
            nonlocal calls
            calls += 1
            return float("nan") if calls == 2 else original(overlaps)

        with patch.object(pbpa, "compute_steric_score", nonfinite_once):
            return cli(args)
    if mode in {"pazf", "pbpa"}:
        module, name = (pazf, "place_pazf_sidechain_on_backbone") if mode == "pazf" else (pbpa, "place_pbpa")
        captured = []
        original = getattr(module, name)

        def observe(*args, **kwargs):
            coords = original(*args, **kwargs)
            captured.append(coords.copy())
            return coords

        with patch.object(module, name, observe):
            code = cli(args)
        if captured:
            output = Path(args[args.index("--output") + 1])
            np.save(output.with_suffix(".coordinates.npy"), np.stack(captured), allow_pickle=False)
        return code
    if mode != "cli":
        raise ValueError(f"Unrecognized regression mode: {mode}")
    return cli(args)


if __name__ == "__main__":
    sys.exit(main())
