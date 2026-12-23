"""Reconstruct deposited BPTI ABA sites on their observed native backbones."""
from argparse import ArgumentParser
from dataclasses import asdict
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from ncaa_site_rec import __version__
from ncaa_site_rec.features.aba import ABA_TEMPLATE, load_aba_template
from ncaa_site_rec.features.aba_geometry import place_aba_sidechain, sample_aba
from ncaa_site_rec.features.aba_scoring import prepare_aba_environment, score_aba_coordinates
from ncaa_site_rec.features.chemistry import atom_names
from ncaa_site_rec.io.run_metadata import sha256_file

from .bpti_structure import read_bpti
from .run_1l63 import MINIMUM_TOLERANCE_A2, ROOT, STEPS


INPUTS = {
    "1YKT": ("7b1ad178e9b72ec2efd8797c78d53bbef2a4986312f4836271da837e87accfd7", ()),
    "1YLC": ("7c487e95e3bd7e8719fa883a1afc1fc74ea0056f87884e676091538f7f01b984", (5, 30, 51, 55)),
    "1YLD": ("17dcc883228cbac46c64c9238766014c2e815f31d20f37d6b55f8bb429c7b01f", (5, 30, 51, 55)),
}
RETRIEVED_UTC = "2026-12-23"
NEAR_MINIMUM_A2 = 0.01
IDENTITY_FIELDS = ("label_chain", "label_sequence", "chain", "residue_number", "insertion_code")


def circular_error(actual, expected):
    return abs((actual - expected + 180.0) % 360.0 - 180.0)


def position_errors(modeled, observed):
    """Fixed-frame, name-matched heavy-atom errors without fitting or atom swaps."""
    cb, cg = (float(np.linalg.norm(modeled[n] - observed[n])) for n in ("CB", "CG"))
    return dict(cb_error_a=cb, cg_error_a=cg, rmsd_a=float(np.hypot(cb, cg) / np.sqrt(2)))


def observed_chi1(positions):
    conf = Chem.Conformer(4)
    for i, name in enumerate(("N", "CA", "CB", "CG")):
        conf.SetAtomPosition(i, positions[name])
    angle = rdMolTransforms.GetDihedralDeg(conf, 0, 1, 2, 3)
    if not np.isfinite(angle):
        raise ValueError("Observed chi1 is nonfinite")
    return angle


def ca_handedness(positions):
    n, c, cb = (positions[name] - positions["CA"] for name in ("N", "C", "CB"))
    return float(np.dot(np.cross(n, c), cb))


def longest_periodic_run(mask):
    """Count the longest consecutive grid run, including through the periodic seam."""
    if all(mask):
        return len(mask)
    longest = run = 0
    for included in mask + mask:
        run = run + 1 if included else 0
        longest = max(longest, run)
    return longest


def reconstruct(atoms, target, library, resolution, template_handedness):
    """Compare geometry coverage and steric selection on one native backbone."""
    site = {key: target[key] for key in IDENTITY_FIELDS}
    site.update(resolution=resolution, n_conformers_expected=len(library),
                n_conformers_scored=0, status="failed", reason="")
    if target["missing_atoms"]:
        site["reason"] = "missing_atoms: " + ", ".join(target["missing_atoms"])
        return site, []
    observed = {name: np.array(atom["xyz"]) for name, atom in target["atoms"].items()}
    site["observed_ca_signed_volume_a3"] = ca_handedness(observed)
    if site["observed_ca_signed_volume_a3"] * template_handedness <= 0:
        site["reason"] = "observed CA geometry is inconsistent with CCD L stereochemistry"
        return site, []
    anchors = [observed[n] for n in ("N", "CA", "C")]
    errors = (ValueError, KeyError, RuntimeError)
    try:
        chi = observed_chi1(observed)
        environment = prepare_aba_environment(atoms, site["chain"], site["residue_number"], site["insertion_code"])
        observed_score = score_aba_coordinates(observed, environment)
    except errors as exc:
        site["reason"] = f"{type(exc).__name__}: {exc}"
        return site, []
    site.update(observed_chi1_deg=chi, observed_steric_score_a2=observed_score)
    conformers = []
    for model in library:
        record = dict(conformer_id=model.id, sampled_chi1_deg=model.chi1_deg,
                      chi1_error_deg=circular_error(model.chi1_deg, chi), reason="")
        try:
            positions = place_aba_sidechain(model.molecule, *anchors)
            record.update(position_errors(positions, observed))
            record["steric_score_a2"] = score_aba_coordinates(positions, environment)
        except errors as exc:
            record["reason"] = f"{type(exc).__name__}: {exc}"
        conformers.append(record)

    n_scored = sum("steric_score_a2" in r for r in conformers)
    site["n_conformers_scored"] = n_scored
    if n_scored != len(library):
        site.update(status="incomplete" if n_scored else "failed",
                    reason=next(r["reason"] for r in conformers if r["reason"]))
        return site, conformers

    angle_best = min(conformers, key=lambda r: r["chi1_error_deg"])
    geom_best = min(conformers, key=lambda r: r["rmsd_a"])
    steric_best = min(conformers, key=lambda r: r["steric_score_a2"])
    minimum = steric_best["steric_score_a2"]
    ranks = pd.Series([r["steric_score_a2"] for r in conformers]).rank(method="min")
    for record, rank in zip(conformers, ranks, strict=True):
        record["steric_rank"] = int(rank)
        record["delta_from_minimum_a2"] = record["steric_score_a2"] - minimum
    numerical = [r["delta_from_minimum_a2"] <= MINIMUM_TOLERANCE_A2 for r in conformers]
    plateau = [r["delta_from_minimum_a2"] <= NEAR_MINIMUM_A2 for r in conformers]
    site.update(status="complete", exact_minimum_count=sum(r["delta_from_minimum_a2"] == 0 for r in conformers),
                numerical_minimum_count=sum(numerical), near_minimum_count=sum(plateau),
                longest_periodic_near_minimum_run=longest_periodic_run(plateau))
    for prefix, best in (("nearest_angle", angle_best), ("nearest_geometry", geom_best),
                         ("minimum_overlap", steric_best)):
        site.update({f"{prefix}_{k}": v for k, v in best.items() if k != "reason"})
    return site, conformers


def verified_inputs(input_dir):
    """Check all pinned inputs and deposited target sets before reconstruction."""
    for entry, (digest, expected_targets) in INPUTS.items():
        path = input_dir / f"{entry}.cif"
        if sha256_file(path) != digest:
            raise ValueError(f"Unexpected input bytes: {path}")
        atoms, manifest = read_bpti(path)
        targets = manifest["aba_targets"]
        if manifest["entry"] != entry or manifest["method"] != "X-RAY DIFFRACTION":
            raise ValueError(f"Unexpected deposit identity or method: {entry}")
        if tuple(target["residue_number"] for target in targets) != expected_targets:
            raise ValueError(f"Unexpected BPTI ABA positions: {entry}")
        if manifest["citation_doi"] != "10.1016/j.jmb.2007.10.084":
            raise ValueError(f"Unexpected primary publication: {entry}")
        sg = atoms.loc[atoms.label_chain.eq(manifest["bpti_label_chain"]) & atoms.atom_name.eq("SG")]
        points = sg.set_index("label_sequence")[["x", "y", "z"]]
        manifest["bpti_sg14_sg38_distance_angstrom"] = float(np.linalg.norm(points.loc[14] - points.loc[38]))
        manifest.update(
            source_url=f"https://files.rcsb.org/download/{entry}.cif", input_path=str(path),
            retrieval_date_utc=RETRIEVED_UTC, sha256=digest,
            role="canonical control, provenance only" if not expected_targets else "native ABA reconstruction",
        )
        yield atoms, manifest


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=ROOT / "data/raw/m84_bpti")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    inputs = list(verified_inputs(args.input_dir.resolve()))
    output = args.output.resolve()
    output.mkdir(parents=True)
    start = perf_counter()
    molecule = load_aba_template()
    xyz = molecule.GetConformer().GetPositions()
    handedness = ca_handedness({n: xyz[i] for n, i in atom_names(molecule).items()})
    libraries = {name: sample_aba(name) for name in STEPS}
    sites, states = [], []
    for atoms, manifest in inputs:
        for target in manifest["aba_targets"]:
            previous = {}
            for resolution, library in libraries.items():
                site, per_state = reconstruct(atoms, target, library, resolution, handedness)
                current = {r["conformer_id"]: (r.get("steric_score_a2"), r.get("rmsd_a")) for r in per_state}
                if any(current.get(key) != value for key, value in previous.items()):
                    raise ValueError(f'Shared conformers changed for {manifest["entry"]}:{target["label_sequence"]}')
                previous = current
                sites.append(dict(entry=manifest["entry"], **site))
                key = {f: site[f] for f in IDENTITY_FIELDS}
                states.extend(dict(entry=manifest["entry"], resolution=resolution, **key, **r) for r in per_state)
    pd.DataFrame(sites).to_csv(output / "sites.csv", index=False)
    pd.DataFrame(states).to_csv(output / "conformers.csv", index=False)
    (output / "manifest.json").write_text(
        json.dumps([m for _, m in inputs], indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    sources = sorted((ROOT / "ncaa_site_rec").rglob("*.py")) + sorted(Path(__file__).resolve().parent.glob("*.py"))
    metadata = {
        "analysis": "native ABA fixed-backbone reconstruction",
        "software": {
            "rana": __version__, "python": platform.python_version(), "platform": platform.platform(),
            **{name: version(name) for name in ("numpy", "pandas", "biopython", "rdkit")},
            "git_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
            "git_status": subprocess.check_output(
                ["git", "--no-optional-locks", "status", "--porcelain", "--untracked-files=all"],
                cwd=ROOT, text=True,
            ).splitlines(),
            "source_sha256": {p.relative_to(ROOT).as_posix(): sha256_file(p) for p in sources},
        },
        "template": {**asdict(ABA_TEMPLATE), "coordinates": "CCD ideal free-amino-acid geometry"},
        "sampling": {"interval_deg": "[-180,180)", "seed": None, "deduplication": "none",
                     "grids": {grid: [{"id": c.id, "chi1_deg": c.chi1_deg} for c in library]
                               for grid, library in libraries.items()}},
        "environment": "Deposited polypeptide heavy atoms of BPTI and S195A trypsin",
        "altloc": "Highest mean occupancy of residue-specific alternate atoms, lexical ID on ties, compatible blank atoms retained",
        "scoring": {"formula": "sum(max(0, radius_i + radius_j - distance_ij)**2)",
                    "radii_angstrom": {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80},
                    "target_environment_atoms": ["N", "C", "O", "OXT"],
                    "pair_exclusions": ["CB to target N", "CB to target C"],
                    "eligible_internal_pairs": 0, "classification": "unconfigured",
                    "rank": "Within site and grid; exact ties share minimum rank",
                    "tie_selection": "First state in ascending grid order"},
        "geometry": {"rmsd": "Fixed frame, equally weighted named CB and CG, no fitting",
                     "chi1": "N-CA-CB-CG, circular absolute difference"},
        "numerical_minimum_tolerance_a2": MINIMUM_TOLERANCE_A2,
        "descriptive_near_minimum_tolerance_a2": NEAR_MINIMUM_A2,
        "elapsed_seconds": perf_counter() - start,
        "outputs_sha256": {p.name: sha256_file(p) for p in sorted(output.iterdir())},
    }
    (output / "run.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(output / "sites.csv")


if __name__ == "__main__":
    main()
