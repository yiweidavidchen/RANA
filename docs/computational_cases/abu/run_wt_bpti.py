"""Compare pinned canonical BPTI Abu placements with archived native ABA results."""
from argparse import ArgumentParser
from importlib.metadata import version
import json
from pathlib import Path
import platform
import subprocess
from time import perf_counter

import numpy as np
import pandas as pd

from ncaa_site_rec import __version__
from ncaa_site_rec.features.aba_geometry import place_aba_sidechain, sample_aba
from ncaa_site_rec.features.aba_scoring import score_aba_site
from ncaa_site_rec.features.pazf import get_target_backbone
from ncaa_site_rec.io.run_metadata import sha256_file

from .run_1l63 import MINIMUM_TOLERANCE_A2, ROOT, STEPS
from .run_bpti import (
    INPUTS, NEAR_MINIMUM_A2, circular_error, longest_periodic_run, position_errors, verified_inputs,
)


AUTH_KEY = ["chain", "residue_number", "insertion_code"]
BACKBONE = ("N", "CA", "C")
LOCAL_RADIUS_A = 5.0
POSITIONS = {5, 30, 51, 55}


def auth_key(residue):
    return tuple(residue[key] for key in AUTH_KEY)


def match_canonical(canonical, native_site):
    """Match the verified BPTI label position, confirming the author crosswalk."""
    matches = [r for r in canonical["observed_residues"]
               if r["label_chain"] == canonical["bpti_label_chain"]
               and r["label_sequence"] == native_site["label_sequence"]]
    if (len(matches) != 1 or matches[0]["residue_name"] != "CYS"
            or auth_key(matches[0]) != auth_key(native_site) or native_site["residue_name"] != "ABA"):
        raise ValueError(f"Unverified BPTI CYS-to-ABA crosswalk at {auth_key(native_site)}")
    return matches[0]


def align_backbones(source, target):
    """Fit a proper rotation and translation to exactly three N/CA/C pairs."""
    source, target = np.asarray(source, dtype=float), np.asarray(target, dtype=float)
    if source.shape != (3, 3) or target.shape != (3, 3):
        raise ValueError("Alignment requires exactly N, CA, C coordinate pairs")
    if not np.isfinite([source, target]).all():
        raise ValueError("Nonfinite backbone alignment coordinates")
    a, b = source - source.mean(axis=0), target - target.mean(axis=0)
    u, values, vt = np.linalg.svd(a.T @ b)
    if values[1] <= 1e-8:
        raise ValueError("Degenerate backbone alignment")
    correction = np.diag([1., 1., np.linalg.det(u @ vt)])
    rotation = u @ correction @ vt
    translation = target.mean(axis=0) - source.mean(axis=0) @ rotation
    residual = source @ rotation + translation - target
    return rotation, translation, float(np.sqrt(np.mean(np.sum(residual**2, axis=1))))


def backbone_geometry(anchors):
    n, ca, c = anchors
    u, v = n - ca, c - ca
    left, right = np.linalg.norm(u), np.linalg.norm(v)
    return {
        "n_ca_a": float(left), "ca_c_a": float(right),
        "n_ca_c_deg": float(np.degrees(np.arccos(np.clip(np.dot(u, v) / (left * right), -1., 1.)))),
    }


def local_shell(atoms, residue, ca):
    """Record other polymer residues with any heavy atom within 5 Å of target CA."""
    mask = (atoms.chain.eq(residue["chain"]) & atoms.residue_number.eq(residue["residue_number"])
            & atoms.insertion_code.eq(residue["insertion_code"]))
    neighbors = atoms.loc[~mask].copy()
    neighbors["distance_a"] = np.linalg.norm(neighbors[["x", "y", "z"]].to_numpy() - ca, axis=1)
    return (neighbors.loc[neighbors.distance_a.le(LOCAL_RADIUS_A)]
            .groupby(AUTH_KEY + ["residue_name"], as_index=False).distance_a.min()
            .to_dict("records"))


def shell_changes(wt_shell, native_shell):
    wt = {auth_key(row): row for row in wt_shell}
    native = {auth_key(row): row for row in native_shell}
    return {
        "canonical_only": [wt[k] for k in sorted(wt.keys() - native.keys())],
        "native_only": [native[k] for k in sorted(native.keys() - wt.keys())],
        "changed_identity": [{"canonical": wt[k], "native": native[k]} for k in sorted(wt.keys() & native.keys())
                             if wt[k]["residue_name"] != native[k]["residue_name"]],
    }


def check_construct(canonical, native):
    def sequence(entry):
        return {r["label_sequence"]: r["residue_name"] for r in entry["observed_residues"]
                if r["label_chain"] == entry["bpti_label_chain"]}

    wt, mutant = sequence(canonical), sequence(native)
    expected = {i: ("CYS", "ABA") for i in POSITIONS}
    if native["entry"] == "1YLD":
        expected.update({26: ("LYS", "PRO"), 27: ("ALA", "ASP")})
    if wt.keys() != mutant.keys() or {i: (wt[i], mutant[i]) for i in wt if wt[i] != mutant[i]} != expected:
        raise ValueError(f"Unexpected BPTI construct sequence difference: {native['entry']}")
    return [{"label_sequence": i, "canonical": a, "native": b} for i, (a, b) in sorted(expected.items())]


def compare_grid(canonical_states, native_states, aligned, observed_chi, step):
    """Pair by exact state identity, retaining separate geometry and overlap measures."""
    if [r["conformer_id"] for r in canonical_states] != [r["conformer_id"] for r in native_states]:
        raise ValueError("Canonical and archived native grid IDs or ordering differ")
    if len(canonical_states) != 360 // step or len(aligned) != len(canonical_states):
        raise ValueError("Incomplete paired grid")
    pairs = []
    for wt, nt, geometry in zip(canonical_states, native_states, aligned, strict=True):
        chi = wt["chi1_deg"]
        if chi != nt["sampled_chi1_deg"]:
            raise ValueError("Canonical and archived native grid angles differ")
        a, b = wt["steric_score"], nt["steric_score_a2"]
        if a is None or not np.isfinite([a, b]).all():
            raise ValueError("Invalid paired conformer score")
        pairs.append(dict(
            conformer_id=wt["conformer_id"], chi1_deg=chi, chi1_error_deg=circular_error(chi, observed_chi),
            canonical_overlap_a2=a, native_overlap_a2=b, overlap_delta_a2=a-b,
            canonical_aligned_cb_error_a=geometry["cb_error_a"],
            canonical_aligned_cg_error_a=geometry["cg_error_a"],
            canonical_aligned_rmsd_a=geometry["rmsd_a"], native_rmsd_a=nt["rmsd_a"],
        ))
    nearest = min(pairs, key=lambda r: r["chi1_error_deg"])
    covered = min(pairs, key=lambda r: r["canonical_aligned_rmsd_a"])
    result = dict(observed_chi1_deg=observed_chi, nearest_angle_id=nearest["conformer_id"],
                  nearest_angle_chi1_deg=nearest["chi1_deg"], nearest_angle_error_deg=nearest["chi1_error_deg"],
                  nearest_angle_canonical_overlap_a2=nearest["canonical_overlap_a2"],
                  nearest_angle_native_overlap_a2=nearest["native_overlap_a2"],
                  canonical_best_geometry_id=covered["conformer_id"],
                  canonical_best_geometry_rmsd_a=covered["canonical_aligned_rmsd_a"],
                  native_best_geometry_rmsd_a=min(r["native_rmsd_a"] for r in pairs))
    for context, rmsd_key in (("canonical", "canonical_aligned_rmsd_a"), ("native", "native_rmsd_a")):
        score_key = f"{context}_overlap_a2"
        best = min(pairs, key=lambda r: r[score_key])
        scores = np.array([r[score_key] for r in pairs])
        minimum = best[score_key]
        near = (scores - minimum <= NEAR_MINIMUM_A2).tolist()
        fields = dict(
            minimum_overlap_a2=minimum, mean_overlap_a2=float(scores.mean()),
            median_overlap_a2=float(np.median(scores)), minimum_conformer_id=best["conformer_id"],
            minimum_chi1_deg=best["chi1_deg"], minimum_chi1_error_deg=best["chi1_error_deg"],
            minimum_rmsd_a=best[rmsd_key], near_minimum_count=sum(near),
            exact_minimum_count=int(np.count_nonzero(scores == minimum)),
            longest_periodic_near_minimum_run=longest_periodic_run(near),
        )
        result.update({f"{context}_{key}": value for key, value in fields.items()})
        for pair in pairs:
            pair[f"{context}_delta_from_minimum_a2"] = pair[score_key] - minimum
    for statistic in ("minimum", "mean", "median"):
        key = f"{statistic}_overlap_a2"
        result[f"{statistic}_overlap_delta_a2"] = result[f"canonical_{key}"] - result[f"native_{key}"]
    return result, pairs


def archived_native(path, inputs):
    run = json.loads((path / "run.json").read_text(encoding="utf-8"))
    for name, expected in run["outputs_sha256"].items():
        if sha256_file(path / name) != expected:
            raise ValueError(f"Archived M8.4 output hash mismatch: {name}")
    manifest = json.loads((path / "manifest.json").read_text(encoding="utf-8"))
    if [m["entry"] for m in manifest] != list(INPUTS):
        raise ValueError("Unexpected archived structure set or order")
    for old, (_, current) in zip(manifest, inputs, strict=True):
        for key in ("sha256", "model", "bpti_label_chain", "aba_targets", "observed_residues"):
            if old[key] != current[key]:
                raise ValueError(f"Deposited selection differs from M8.4 for {old['entry']}: {key}")
    tables = [pd.read_csv(path / name, keep_default_na=False, float_precision="round_trip")
              for name in ("sites.csv", "conformers.csv")]
    return run, tables


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=ROOT / "data/raw/m84_bpti")
    parser.add_argument("--native-run", type=Path, default=ROOT / "data/processed/m84_bpti_reconstruction")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    started = perf_counter()
    inputs = list(verified_inputs(args.input_dir.resolve()))
    native_path = args.native_run.resolve()
    old_run, (native_sites, native_states) = archived_native(native_path, inputs)
    canonical_atoms, canonical = inputs[0]
    libraries = {grid: sample_aba(grid) for grid in STEPS}
    for grid, library in libraries.items():
        recorded = old_run["sampling"]["grids"][grid]
        if recorded != [{"id": c.id, "chi1_deg": c.chi1_deg} for c in library]:
            raise ValueError(f"Active grid differs from archived M8.4: {grid}")

    canonical_sites, canonical_states, by_position = [], [], {}
    paired_sites, paired_states, mappings, constructs = [], [], [], {}
    for native_atoms, native in inputs[1:]:
        constructs[native["entry"]] = check_construct(canonical, native)
        for target in native["aba_targets"]:
            wt = match_canonical(canonical, target)
            position = wt["label_sequence"]
            if position not in by_position:
                disulf = [next(i for i in pair if i != position)
                          for pair in canonical["bpti_annotated_disulfides"] if position in pair]
                if len(disulf) != 1:
                    raise ValueError(f"Expected one deposited disulfide partner at B{position}")
                sg = canonical_atoms.loc[
                    canonical_atoms.label_chain.eq(wt["label_chain"]) & canonical_atoms.atom_name.eq("SG")
                    & canonical_atoms.label_sequence.isin([position, disulf[0]])
                ].set_index("label_sequence")[["x", "y", "z"]]
                if len(sg) != 2 or not sg.index.is_unique:
                    raise ValueError(f"Missing or ambiguous canonical disulfide SG at B{position}")
                partner = next(r for r in canonical["observed_residues"]
                               if r["label_chain"] == wt["label_chain"] and r["label_sequence"] == disulf[0])
                partner_record = {
                    "label_sequence": disulf[0], **{key: partner[key] for key in AUTH_KEY},
                    "retained_sg_xyz": sg.loc[disulf[0]].tolist(),
                    "deposited_sg_distance_a": float(np.linalg.norm(sg.loc[position] - sg.loc[disulf[0]])),
                }
                if auth_key(wt) == auth_key(partner):
                    raise ValueError("Disulfide partner shares the target exclusion key")
                anchors = np.array(get_target_backbone(canonical_atoms, *auth_key(wt)))
                results = {}
                for grid, library in libraries.items():
                    site, states = score_aba_site(canonical_atoms, *auth_key(wt), library)
                    if site["status"] != "complete":
                        raise ValueError(f"Canonical B{position}/{grid}: {site['reason']}")
                    best = next(r for r in states if r["conformer_id"] == site["best_conformer_id"])
                    near = [r["steric_score"] - site["min_steric_score"] <= NEAR_MINIMUM_A2 for r in states]
                    keys = dict(entry="1YKT", label_sequence=position, label_chain=wt["label_chain"], resolution=grid,
                                **{k: wt[k] for k in AUTH_KEY})
                    canonical_sites.append(dict(
                        **keys, **site, minimum_chi1_deg=best["chi1_deg"], near_minimum_count=sum(near),
                        longest_periodic_near_minimum_run=longest_periodic_run(near)))
                    canonical_states.extend(dict(**keys, **r) for r in states)
                    results[grid] = states
                by_position[position] = (anchors, partner_record, results)

            anchors, partner, results = by_position[position]
            observed = {name: np.array(r["xyz"]) for name, r in target["atoms"].items()}
            native_anchors = np.array([observed[name] for name in BACKBONE])
            rotation, translation, backbone_rmsd = align_backbones(anchors, native_anchors)
            wt_shell = local_shell(canonical_atoms, wt, anchors[1])
            native_shell = local_shell(native_atoms, target, native_anchors[1])
            changes = shell_changes(wt_shell, native_shell)
            keys = dict(native_entry=native["entry"], canonical_label_sequence=position,
                        native_label_sequence=target["label_sequence"], **{k: wt[k] for k in AUTH_KEY})
            mappings.append(dict(**keys, canonical_residue="CYS", native_residue="ABA",
                                 canonical_label_chain=wt["label_chain"], native_label_chain=target["label_chain"],
                                 retained_disulfide_partner=partner, anchor_rmsd_a=backbone_rmsd,
                                 rotation=rotation.tolist(), translation=translation.tolist(),
                                 canonical_local_shell=wt_shell, native_local_shell=native_shell,
                                 local_shell_changes=changes))
            geometry_a, geometry_b = backbone_geometry(anchors), backbone_geometry(native_anchors)
            entry_site = native_sites.entry.eq(native["entry"]) & native_sites.label_sequence.eq(position)
            entry_states = native_states.entry.eq(native["entry"]) & native_states.label_sequence.eq(position)
            for grid, step in STEPS.items():
                row = native_sites.loc[entry_site & native_sites.resolution.eq(grid)]
                if len(row) != 1 or row.iloc[0].status != "complete":
                    raise ValueError(f"Missing complete native match: {native['entry']} B{position}/{grid}")
                archived_states = native_states.loc[entry_states & native_states.resolution.eq(grid)].to_dict("records")
                aligned = []
                for conformer in libraries[grid]:
                    placed = place_aba_sidechain(conformer.molecule, *anchors)
                    aligned.append(position_errors(
                        {name: point @ rotation + translation for name, point in placed.items()}, observed
                    ))
                comparison, conformers = compare_grid(results[grid], archived_states, aligned,
                                                      float(row.iloc[0].observed_chi1_deg), step)
                if (comparison["native_minimum_conformer_id"] != row.iloc[0].minimum_overlap_conformer_id
                        or abs(comparison["native_minimum_overlap_a2"]
                               - row.iloc[0].minimum_overlap_steric_score_a2) > MINIMUM_TOLERANCE_A2):
                    raise ValueError("Archived native site and conformer results disagree")
                paired_sites.append(dict(
                    **keys, resolution=grid, **comparison, anchor_rmsd_a=backbone_rmsd,
                    disulfide_partner=partner["residue_number"],
                    canonical_neighbor_count=len(wt_shell), native_neighbor_count=len(native_shell),
                    **{f"canonical_{k}": v for k, v in geometry_a.items()},
                    **{f"native_{k}": v for k, v in geometry_b.items()},
                    **{f"canonical_minus_native_{k}": geometry_a[k] - geometry_b[k] for k in geometry_a},
                ))
                paired_states.extend(dict(**keys, resolution=grid, **c) for c in conformers)

    output = args.output.resolve()
    output.mkdir(parents=True)
    for name, records in (("canonical_sites", canonical_sites), ("canonical_conformers", canonical_states),
                          ("paired_sites", paired_sites), ("paired_conformers", paired_states)):
        pd.DataFrame(records).to_csv(output / f"{name}.csv", index=False)
    manifest = dict(
        inputs=[{k: m[k] for k in ("entry", "input_path", "sha256", "model", "source_url",
                                  "retrieval_date_utc", "bpti_label_chain", "polymer_chains")} for _, m in inputs],
        construct_differences=constructs, mappings=mappings, local_shell_radius_a=LOCAL_RADIUS_A,
        local_shell_rule="other polymer residues with at least one retained heavy atom within radius of target CA",
        alignment="row-vector proper rotation and translation fitted to N/CA/C only; canonical to native",
        disulfide_policy="remove target side chain only; retain canonical disulfide partner in its deposited geometry",
    )
    (output / "mapping_manifest.json").write_text(json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    sources = sorted((ROOT / "ncaa_site_rec").rglob("*.py")) + sorted(Path(__file__).resolve().parent.glob("*.py"))
    metadata = {
        "analysis": "single-site Abu placement on the canonical BPTI backbone",
        "archived_native_run": str(native_path), "archived_run_json_sha256": sha256_file(native_path / "run.json"),
        "verified_archived_outputs_sha256": old_run["outputs_sha256"],
        "inputs": manifest["inputs"], "template": old_run["template"], "sampling": old_run["sampling"],
        "scoring": old_run["scoring"], "classification": "unconfigured",
        "near_minimum_tolerance_a2": NEAR_MINIMUM_A2, "policy_check_tolerance_a2": MINIMUM_TOLERANCE_A2,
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
        "elapsed_seconds": perf_counter() - started,
        "outputs_sha256": {p.name: sha256_file(p) for p in sorted(output.iterdir())},
    }
    (output / "run.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(output / "paired_sites.csv")


if __name__ == "__main__":
    main()
