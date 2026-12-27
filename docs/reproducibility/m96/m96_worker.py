"""Run one M9.6 capture through the selected checkout's production code."""

from contextlib import ExitStack
import json
from pathlib import Path
import sys
from unittest.mock import patch

import numpy as np


def write(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def prepare(args, out):
    from Bio.PDB import PDBParser
    from ncaa_site_rec.io.prepare_structure import atom_records, coordinate_difference, prepare_expanded_assembly

    source, profile, assembly, monomer = map(Path, args)
    prepared = out / "prepared"
    prepare_expanded_assembly(source, prepared, profile)
    parser = PDBParser(QUIET=True)
    for label, produced, frozen in (
        ("assembly", prepared / "assembly1_protein.pdb", assembly),
        ("monomer", prepared / "target_monomer.pdb", monomer),
    ):
        old = atom_records(next(parser.get_structure("archive", frozen).get_models()))
        new = atom_records(next(parser.get_structure("prepared", produced).get_models()))
        write(out / f"{label}.atoms.json", {
            "archive_ordered_atoms": list(old), "prepared_ordered_atoms": list(new),
            "same_archive_order": list(old) == list(new),
            "archive_max_abs_a": coordinate_difference(old, new),
        })
        for role, records in (("archive", old), ("prepared", new)):
            np.save(out / f"{label}.{role}.npy",
                    np.stack([atom.coord for atom in records.values()]), allow_pickle=False)
    return 0


def rank(args, out, chemistry, resolution, injection):
    from ncaa_site_rec.cli import main
    from ncaa_site_rec.features import aba_geometry, aba_scoring, pazf, pbpa
    from ncaa_site_rec.features.chemistry import PBPA_SIDECHAIN, atom_names, load_pbf_template, pazf_atom_names

    if not chemistry and not injection:
        return main(args)

    placed, scoring_coordinates = [], []
    arrays, library_records = {}, {}
    atom_order, side_order = [], []
    library_calls = 0

    def capture_pazf_grid(wrapped):
        def observe(molecule):
            nonlocal library_calls
            states = wrapped(molecule)
            library_calls += 1
            xyz = np.stack([mol.GetConformer().GetPositions() for _, _, mol in states])
            if "library.full" in arrays:
                if not np.array_equal(xyz, arrays["library.full"]):
                    raise ValueError("pAzF library differs among sites with the same released seed")
            else:
                indices = pazf_atom_names(states[0][2])
                by_index = {i: name for name, i in indices.items()}
                atom_order.extend(by_index.get(i, f"legacy_H{i}") for i in range(xyz.shape[1]))
                side_order.extend(atom_order[i] for i in range(2, 12))
                arrays["library.full"] = xyz
                arrays["library.scored_atoms"] = xyz[:, 2:12]
                library_records.update(
                    naming="released legacy pAzF role mapping; unscored hydrogen indices use legacy_H",
                    states=[{"ordinal": i, "angles_deg": {"chi1": a, "chi2": b}} for i, (a, b, _) in enumerate(states)],
                )
            return states
        return observe

    def observe_placement(wrapped):
        def observe(*args, **kwargs):
            result = wrapped(*args, **kwargs)
            if chemistry == "abu":
                scoring_coordinates.append(np.stack([result[n] for n in side_order]))
            else:
                placed.append(result.copy())
            return result
        return observe

    module, name = {
        "pazf": (pazf, "place_pazf_sidechain_on_backbone"),
        "pbpa": (pbpa, "place_pbpa"),
        "abu": (aba_scoring, "place_aba_sidechain"),
    }.get(chemistry, (None, None))
    if chemistry == "abu":
        side_order.extend(aba_scoring.ABA_TEMPLATE.sidechain_heavy)

    trace = []
    with ExitStack() as stack:
        if chemistry:
            stack.enter_context(patch.object(module, name, observe_placement(getattr(module, name))))
        if chemistry == "pazf":
            stack.enter_context(patch.object(pazf, "generate_pazf_rotamers",
                                             capture_pazf_grid(pazf.generate_pazf_rotamers)))
        if injection:
            target = {"pbpa": pbpa, "abu": aba_scoring}[injection]
            real_score = target.compute_steric_score
            def inject(overlaps):
                score = None if len(trace) == 1 else float(real_score(overlaps))
                trace.append({"ordinal": len(trace), "score": score, "injected_nonfinite": score is None})
                return float("nan") if score is None else score
            stack.enter_context(patch.object(target, "compute_steric_score", inject))
        exit_code = main(args)

    if chemistry == "pbpa":
        template = load_pbf_template()
        library = pbpa.sample_pbpa(resolution)
        atom_order.extend(atom_names(template))
        side_order.extend(PBPA_SIDECHAIN)
        arrays["library.full"] = np.stack([state.coordinates for state in library.conformers])
        library_records = library.metadata()
    elif chemistry == "abu":
        library = aba_geometry.sample_aba(resolution)
        atom_order.extend(atom_names(library[0].molecule))
        arrays["library.full"] = np.stack([state.molecule.GetConformer().GetPositions() for state in library])
        library_records.update(states=[{"id": state.id, "angles_deg": {"chi1": state.chi1_deg}} for state in library])

    if chemistry:
        indices = [atom_order.index(atom) for atom in side_order]
        arrays["library.scored_atoms"] = arrays["library.full"][:, indices]
        if placed:
            arrays["placed.full"] = np.stack(placed)
            arrays["placed.scored_atoms"] = arrays["placed.full"][:, indices]
        elif scoring_coordinates:
            arrays["placed.scored_atoms"] = np.stack(scoring_coordinates)
        else:
            arrays["placed.scored_atoms"] = np.empty((0, len(side_order), 3))
        write(out / "library.json", {"full_atom_order": atom_order, "scored_atom_order": side_order,
                                     "same_seed_pazf_library_calls": library_calls,
                                     "library": library_records})
        for field, xyz in arrays.items():
            np.save(out / f"{field}.npy", xyz, allow_pickle=False)
    if injection:
        write(out / "score_trace.json", trace)
    return exit_code


def main():
    checkout = Path.cwd().resolve()
    sys.path.insert(0, str(checkout))
    import ncaa_site_rec
    if Path(ncaa_site_rec.__file__).resolve().parent != checkout / "ncaa_site_rec":
        raise RuntimeError("Wrong RANA import origin")
    job, output = json.loads(sys.argv[1]), Path(sys.argv[2])
    if job["mode"] == "prepare":
        return prepare(job["args"], output)
    return rank(job["args"], output, job.get("chemistry"), job.get("resolution"), job.get("injection"))


if __name__ == "__main__":
    sys.exit(main())
