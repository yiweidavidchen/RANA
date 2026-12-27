"""Two-phase preregistered M9.5 archive validation and reconstruction."""

import argparse
from dataclasses import asdict
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
import json
from math import atan2, degrees, dist, hypot, sqrt
from pathlib import Path
import platform
import sys

import numpy as np

from ncaa_site_rec.features.backbone import describe_backbone, wrap_degrees
from ncaa_site_rec.features.chemistry import atom_names

from .chemistry import AIB_CHEMISTRY, load_aib_template
from .geometry import compare_aib_methyls, place_aib
from .scoring import score_aib_coordinates
from .validation_reader import CN_WINDOW, read_structure

NATIVE = ("1FEV", "1JOH")
CANONICAL = ("1RNV", "1RNU", "2RNS")
ANCHORS = AIB_CHEMISTRY.anchors
METHYLS = AIB_CHEMISTRY.sidechain_heavy
BOND_TOL, ANGLE_TOL = 2e-8, 5e-6
LOCAL_SHELL_A = 5.0  # descriptive, outside the scoring selection
ROOT = Path(__file__).resolve().parents[3]


def now():
    return datetime.now(timezone.utc).isoformat()


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def json_text(value):
    return json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True, allow_nan=False) + "\n"


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def write_json(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as handle:
        handle.write(json_text(value))


def maps_to_dict(position, names):
    return {name: position.selected[name].xyz for name in names}


def _raw_inputs(root, fetch):
    if [item["entry"] for item in fetch] != list(NATIVE + CANONICAL):
        raise ValueError("Unexpected retrieval list")
    archives = {}
    for item in fetch:
        entry = item["entry"]
        if item["filename"] != f"{entry}.cif" or item["url"] != f"https://files.rcsb.org/download/{entry}.cif":
            raise ValueError(f"{entry}: unexpected coordinate filename or URL")
        path = root / "raw" / item["filename"]
        if path.stat().st_size != item["bytes"] or digest(path) != item["sha256"]:
            raise ValueError(f"{entry}: coordinate hash or size changed")
        archives[entry] = read_structure(path)
    return archives


def _identity(pos, model):
    return {**pos.identity(), "model": model, "altloc": pos.altloc,
            "scorer_key": pos.scorer_key()}


def _locate(archive, author_chain, number, insertion=""):
    return [
        pos for pos in archive.positions.values()
        if (pos.author_chain, pos.author_number, pos.insertion) == (author_chain, number, insertion)
    ]


def _missing(position, required):
    return {name: position.issues.get(name, "missing_selected_atom")
            for name in required if name not in position.selected}


def _site_eligibility(archive, position, native=True):
    geometry = _missing(position, ANCHORS + METHYLS if native else ANCHORS)
    steric = {**geometry, **_missing(position, ("O",))}
    env_problems = archive.overlap_issues(position.slot)
    related = [bond for bond in archive.bonds if position.slot in
               (tuple(bond["previous"]), tuple(bond["following"]))]
    return dict(identity=_identity(position, archive.model), geometry_missing=geometry,
                overlap_missing=steric, overlap_environment_issues=env_problems,
                links=related)


def audit_cases(archives):
    """Decide eligibility and crosswalk from archive identity and atom availability."""
    native, independent = (archives[i] for i in NATIVE)
    native_targets = _locate(native, "A", 4)
    if len(native_targets) != 1 or native_targets[0].comp != "AIB":
        raise ValueError("1FEV A:4 is not uniquely mapped as polymer AIB")
    native_target = native_targets[0]
    native_cases = [{"entry": "1FEV", "role": "primary_native",
                     **_site_eligibility(native, native_target)}]
    native_cases.extend({"entry": "1JOH", "role": "independent_context_native",
                         **_site_eligibility(independent, position)}
                        for position in independent.positions.values() if position.comp == "AIB")
    candidates = []
    for entry in CANONICAL:
        archive = archives[entry]
        # Compare the full deposited S-peptide fragment and deposited S-protein span separately.
        # The old RNase S archives use one label chain, with an explicit 16–23 coordinate gap.
        canonical_chains = sorted({p.author_chain for p in archive.positions.values()})
        matches = [(chain, _locate(archive, chain, 4)) for chain in canonical_chains]
        matches = [(chain, ps[0]) for chain, ps in matches if len(ps) == 1 and ps[0].comp == "ALA"]
        if len(matches) != 1:
            candidates.append(dict(entry=entry, selection="unavailable", reasons=["Ala4 mapping ambiguous"]))
            continue
        chain, target = matches[0]
        pairs, missing, sequence_differences = [], [], []
        for np_ in native.positions.values():
            other = _locate(archive, chain, np_.author_number, np_.insertion)
            if len(other) != 1:
                missing.append(np_.identity())
                continue
            cp = other[0]
            part = "S_peptide" if np_.entity == native_target.entity else "S_protein"
            pairs.append(dict(native=np_.identity(), canonical=cp.identity(), part=part))
            if np_.comp != cp.comp and np_.slot != native_target.slot:
                sequence_differences.append(dict(part=part, number=np_.author_number,
                                                 native=np_.comp, canonical=cp.comp))
        joined_flanks = [row for row in pairs if row["part"] == "S_peptide"
                         and row["native"]["author_number"] in (3, 4, 5)]
        core_matches = (len(joined_flanks) == 3
                        and all(row["native"]["comp"] == row["canonical"]["comp"]
                                for row in joined_flanks if row["native"]["author_number"] != 4))
        s_peptide = [p for p in native.positions.values() if p.entity == native_target.entity]
        seq_end = max((p for p in archive.positions.values()
                       if p.author_chain == chain and p.author_number <= 20), key=lambda p: p.author_number)
        terminal = {}
        for label, part in (("native", s_peptide), ("canonical", [p for p in archive.positions.values()
                                        if p.author_chain == chain and 1 <= p.author_number <= 20])):
            start, end = min(part, key=lambda p: p.author_number), max(part, key=lambda p: p.author_number)
            terminal[label] = dict(sequence_start=start.author_number, sequence_end=end.author_number,
                                   observed_numbers=[p.author_number for p in part if p.selected],
                                   end_OXT="OXT" in end.selected, peptide_caps=[p.comp for p in part if p.comp in {"ACE", "PHL"}])
        site = _site_eligibility(archive, target, native=False)
        reasons = []
        if sequence_differences:
            reasons.append("construct sequence differs beyond AIB/Ala4")
        if seq_end.author_number != max(p.author_number for p in s_peptide):
            reasons.append("deposited sequence extends past the native S-peptide terminus; missing coordinates do not establish truncation")
        if terminal["native"]["end_OXT"] != terminal["canonical"]["end_OXT"] or (
            terminal["native"]["peptide_caps"] != terminal["canonical"]["peptide_caps"]
        ):
            reasons.append("matching terminal chemistry not established")
        if missing:
            reasons.append("incomplete author-to-label construct crosswalk")
        if not core_matches:
            reasons.append("Ala4 and both matching flanks required")
        if site["geometry_missing"]:
            reasons.append("canonical anchors incomplete")
        candidates.append(dict(entry=entry, selection="eligible" if not reasons else (
            "exploratory" if core_matches and not site["geometry_missing"] else "unavailable"),
            reasons=reasons, sequence_differences=sequence_differences, terminal_evidence=terminal,
            conditions=archive.conditions, mapped_positions=pairs, unmapped_positions=missing, **site))
    primary = next((case["entry"] for case in candidates if case["selection"] == "eligible"), None)
    for case in candidates:
        if case["selection"] == "eligible":
            case["selection"] = "matched" if case["entry"] == primary else "eligible_not_selected"
    return native_cases, dict(primary_canonical=primary, candidates=candidates)


def _load_inputs(root):
    freeze_path, protocol_path = root / "freeze.json", root / "approved-protocol.md"
    frozen = read_json(freeze_path)
    if digest(protocol_path) != frozen["protocol_sha256"]:
        raise ValueError("Frozen approved protocol was modified")
    repo_protocol = ROOT / frozen["protocol"]
    # A Git recheckout may materialize CRLF. The independent frozen copy is byte-exact.
    if repo_protocol.read_text(encoding="utf-8") != protocol_path.read_text(encoding="utf-8"):
        raise ValueError("Workspace protocol content differs from approved snapshot")
    if frozen["tolerances"] != dict(peptide_cn_angstrom=list(CN_WINDOW),
                                   methyl_bond_error_angstrom=BOND_TOL, methyl_angle_error_deg=ANGLE_TOL):
        raise ValueError("Implementation tolerances differ from freeze record")
    fetch = read_json(root / "retrieval.json")
    # An approved freeze must precede every receipt. Times supplied by PowerShell are UTC ISO 8601.
    frozen_time = datetime.fromisoformat(frozen["utc"].replace("Z", "+00:00"))
    if any(datetime.fromisoformat(row["retrieved_utc"].replace("Z", "+00:00")) <= frozen_time for row in fetch):
        raise ValueError("A coordinate receipt predates the protocol freeze")
    archives = _raw_inputs(root, fetch)
    return frozen, fetch, archives


def _source_hashes():
    names = (
        "docs/computational_cases/aib/validation_reader.py",
        "docs/computational_cases/aib/reconstruction.py",
        "docs/computational_cases/aib/geometry.py",
        "docs/computational_cases/aib/scoring.py",
        "docs/computational_cases/aib/chemistry.py",
        "docs/computational_cases/aib/AIB.cif",
        "ncaa_site_rec/features/backbone.py",
        "ncaa_site_rec/features/pazf.py",
    )
    return {name: digest(ROOT / name) for name in names}


def _audit_content(root):
    frozen, fetch, archives = _load_inputs(root)
    cases, crosswalk = audit_cases(archives)
    inputs = [{**record, "deposition_revision": archives[record["entry"]].revision} for record in fetch]
    records = dict(protocol_freeze=frozen, inputs=inputs,
                   structures=[archive.manifest() for archive in archives.values()],
                   native_cases=cases)
    return records, crosswalk, archives


def audit(root):
    records, crosswalk, _ = _audit_content(root)
    write_json(root / "case_manifest.json", records)
    write_json(root / "canonical_crosswalk.json", crosswalk)
    write_json(root / "audit_seal.json", dict(sealed_utc=now(), sources=_source_hashes(),
               files={name: digest(root / name) for name in
                      ("approved-protocol.md", "freeze.json", "retrieval.json", "case_manifest.json",
                       "canonical_crosswalk.json")}))
    print("Frozen eligibility and crosswalk. Matched canonical:", crosswalk["primary_canonical"])


def _checked_audit(root):
    seal = read_json(root / "audit_seal.json")
    if seal["sources"] != _source_hashes():
        raise ValueError("Source files differ from sealed audit")
    for name, expected in seal["files"].items():
        if digest(root / name) != expected:
            raise ValueError(f"Sealed evidence differs: {name}")
    records, crosswalk, archives = _audit_content(root)
    if (json_text(records) != (root / "case_manifest.json").read_text(encoding="utf-8")
            or json_text(crosswalk) != (root / "canonical_crosswalk.json").read_text(encoding="utf-8")):
        raise ValueError("Recomputed structure audit differs from the sealed selection")
    return records, crosswalk, archives


def _angle(a, b, c):
    v, w = np.asarray(a) - b, np.asarray(c) - b
    if not np.linalg.norm(v) or not np.linalg.norm(w):
        return None
    return degrees(atan2(np.linalg.norm(np.cross(v, w)), np.dot(v, w)))


def _methyl_comparison(observed, placed):
    winner = compare_aib_methyls(observed, placed)
    candidates = []
    for permutation in AIB_CHEMISTRY.sidechain_permutations:
        mapping = dict(zip(METHYLS, permutation, strict=True))
        residuals = {name: dist(observed[name], placed[mapping[name]]) for name in METHYLS}
        candidates.append(dict(mapping=mapping, residuals_a=residuals,
                               rmsd_a=hypot(*residuals.values()) / sqrt(len(METHYLS))))
    return dict(winner=asdict(winner), permutations=candidates)


def _model(template, anchors):
    state = place_aib(template, anchors)
    position = template.GetConformer().GetPositions()
    names = atom_names(template)
    def point(name):
        return position[names[name]]
    ideal = {name: dist(point("CA"), point(name)) for name in METHYLS}
    lengths = {name: dist(anchors["CA"], state.methyl_coordinates[name]) for name in METHYLS}
    angle_delta = state.angles[METHYLS[0], "CA", METHYLS[1]].delta_deg
    if any(abs(lengths[n] - ideal[n]) > BOND_TOL for n in METHYLS) or abs(angle_delta) > ANGLE_TOL:
        raise ValueError("Rigid methyl geometry outside preregistered numerical tolerance")
    diagnostics = dict(conformer_id=state.conformer_id, torsions_deg=state.torsion_angles_deg,
                       ideal_lengths_a=ideal, modeled_lengths_a=lengths,
                       local_angles_deg={"-".join(key): dict(ideal=v.ideal_deg, realized=v.realized_deg, delta=v.delta_deg)
                                         for key, v in state.angles.items()})
    return state.methyl_coordinates, diagnostics


def _site_context(archive, position, frame, descriptors):
    angles = descriptors[position.key(archive.model)]
    local = []
    if "CA" in position.selected:
        ca = position.selected["CA"].xyz
        for other in archive.positions.values():
            if not other.selected or not any(dist(atom.xyz, ca) <= LOCAL_SHELL_A for atom in other.selected.values()):
                continue
            missing = [] if other.comp in {"ACE", "PHL"} else [name for name in ("N", "CA", "C", "O")
                                                               if name not in other.selected]
            if missing or other.issues:
                local.append(dict(identity=other.identity(), missing_backbone=missing, issues=other.issues))
    identity = _identity(position, archive.model)
    return dict(identity=identity, backbone=asdict(angles), local_incompleteness=local,
                score_atom_table_sha256=_frame_digest(frame),
                target_stripped_environment_sha256=_frame_digest(_strip_target(frame, position)))


def _frame_digest(frame):
    return sha256(frame.to_csv(index=False, float_format="%.17g", lineterminator="\n").encode()).hexdigest()


def _strip_target(frame, position):
    chain, number, _ = position.scorer_key()
    target = frame.chain.eq(chain) & frame.residue_number.eq(number) & frame.insertion_code.eq("")
    return frame.loc[~target | frame.atom_name.isin(["N", "C", "O", "OXT"])]


def native_result(case, archive, frame, descriptors, template):
    identity = case["identity"]
    target = archive.positions[identity["chain"], identity["seq"]]
    result = dict(entry=archive.entry, role=case["role"], **_site_context(archive, target, frame, descriptors))
    result["overlap"] = dict(status="unavailable")
    if case["geometry_missing"]:
        result["geometry"] = dict(status="unavailable", reasons=case["geometry_missing"])
        result["overlap"]["reasons"] = case["overlap_missing"]
        return result
    observed, anchors = maps_to_dict(target, METHYLS), maps_to_dict(target, ANCHORS)
    try:
        methyls, diagnostics = _model(template, anchors)
        comparison = _methyl_comparison(observed, methyls)
    except (ValueError, RuntimeError) as exc:
        result["geometry"] = dict(status="failed", reason=str(exc))
        result["overlap"]["reason"] = "model unavailable"
        return result
    points = {**anchors, **observed}
    result["geometry"] = dict(status="complete", **diagnostics, comparison=comparison,
                              modeled_coordinates_a={n: list(p) for n, p in methyls.items()},
                              observed_coordinates_a=observed,
                              observed_lengths_a={n: dist(anchors["CA"], observed[n]) for n in METHYLS},
                              observed_angles_deg={
                                  name: _angle(*(points[key] for key in name.split("-")))
                                  for name in diagnostics["local_angles_deg"]
                              })
    if case["overlap_missing"] or case["overlap_environment_issues"]:
        result["overlap"].update(reasons=case["overlap_missing"], environment_issues=case["overlap_environment_issues"])
        return result
    try:
        deposited_score = score_aib_coordinates(template, observed, frame, *target.scorer_key())
        modeled_score = score_aib_coordinates(template, methyls, frame, *target.scorer_key())
    except (ValueError, RuntimeError) as exc:
        result["overlap"] = dict(status="failed", reason=str(exc))
        return result
    result["overlap"] = dict(status="complete", deposited=asdict(deposited_score), modeled=asdict(modeled_score),
                             modeled_minus_deposited_a2=modeled_score.overlap_a2 - deposited_score.overlap_a2)
    return result


def proper_fit(source, target):
    """Least-squares row-coordinate transform using only mapped N/CA/C."""
    x, y = (np.array([points[n] for n in ANCHORS], dtype=float) for points in (source, target))
    xc, yc = x.mean(axis=0), y.mean(axis=0)
    u, _, vt = np.linalg.svd((x-xc).T @ (y-yc))
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1
    rotation = u @ vt
    translation = yc - xc @ rotation
    residuals = np.linalg.norm(x @ rotation + translation - y, axis=1)
    return rotation, translation, dict(determinant=float(np.linalg.det(rotation)),
                                       anchor_rmsd_a=float(np.sqrt(np.mean(residuals**2))),
                                       residuals_a=dict(zip(ANCHORS, residuals.tolist(), strict=True)),
                                       rotation=rotation.tolist(), translation=translation.tolist())


def _shell_delta(native, canonical, left_target, right_target, crosswalk, rotation, translation):
    joined = {(p["canonical"]["chain"], p["canonical"]["seq"]):
              (p["native"]["chain"], p["native"]["seq"]) for p in crosswalk}
    def shell(archive, target, mapping=None):
        ca = target.selected["CA"].xyz
        return {(slot if mapping is None else mapping.get(slot, ("unmapped:"+slot[0], slot[1])), pos.comp, atom.name):
                (pos.identity(), atom.xyz, dist(atom.xyz, ca))
                for slot, pos in archive.positions.items() if slot != target.slot
                for atom in pos.selected.values()}
    a, b = shell(native, left_target), shell(canonical, right_target, joined)
    local_ids = {key for data in (a, b) for key, (_, _, radius) in data.items() if radius <= LOCAL_SHELL_A}
    records = []
    for key in sorted(local_ids):
        left, right = a.get(key), b.get(key)
        records.append(dict(atom=key[-1], native_identity=left[0] if left else None,
                            canonical_identity=right[0] if right else None,
                            native_distance_from_ca_a=left[2] if left else None,
                            canonical_distance_from_ca_a=right[2] if right else None,
                            aligned_displacement_a=dist(left[1], np.asarray(right[1]) @ rotation + translation)
                            if left and right else None))
    return records


def canonical_result(case, archive, frame, descriptors, template, native, primary):
    if case["selection"] not in {"matched", "exploratory"}:
        return dict(entry=case["entry"], role=case["selection"], status="unavailable", reasons=case["reasons"])
    identity = case["identity"]
    target = archive.positions[identity["chain"], identity["seq"]]
    result = dict(entry=archive.entry, role=case["selection"]+"_canonical",
                  reasons=case["reasons"], **_site_context(archive, target, frame, descriptors))
    if primary["geometry"]["status"] != "complete":
        return dict(**result, status="unavailable", reason="primary native geometry unavailable")
    left = native.positions[primary["identity"]["chain"], primary["identity"]["seq"]]
    anchors = maps_to_dict(target, ANCHORS)
    try:
        placed, geometry = _model(template, anchors)
        rotation, offset, fit = proper_fit(anchors, maps_to_dict(left, ANCHORS))
        compared = _methyl_comparison(maps_to_dict(left, METHYLS),
                                     {n: coordinates @ rotation + offset for n, coordinates in placed.items()})
    except (ValueError, RuntimeError, np.linalg.LinAlgError) as exc:
        return dict(**result, status="failed", reason=str(exc))
    deltas = {}
    for angle in ("phi", "psi", "omega_to_next"):
        x, y = result["backbone"][angle]["degrees"], primary["backbone"][angle]["degrees"]
        deltas[angle] = None if x is None or y is None else wrap_degrees(x-y)
    modeled = dict(status="unavailable", reasons=case["overlap_missing"],
                   environment_issues=case["overlap_environment_issues"])
    if not case["overlap_missing"] and not case["overlap_environment_issues"]:
        try:
            score = score_aib_coordinates(template, placed, frame, *target.scorer_key())
            modeled = dict(status="complete", **asdict(score), canonical_minus_native_model_a2=(
                score.overlap_a2 - primary["overlap"]["modeled"]["overlap_a2"]
                if primary["overlap"]["status"] == "complete" else None))
        except (ValueError, RuntimeError) as exc:
            modeled = dict(status="failed", reason=str(exc))
    return dict(**result, status="complete", geometry=geometry, alignment=fit, comparison=compared,
                circular_delta_canonical_minus_native_deg=deltas, modeled_overlap=modeled,
                shell_delta=_shell_delta(native, archive, left, target, case["mapped_positions"], rotation, offset))


def run(root):
    if (root / "results.json").exists():
        raise ValueError("Use a fresh analysis directory for additional results")
    records, crosswalk, archives = _checked_audit(root)
    template = load_aib_template()
    frames = {entry: archive.atom_table() for entry, archive in archives.items()}
    descriptors = {entry: describe_backbone(*archive.backbone_records(), include_omega=True)
                   for entry, archive in archives.items()}
    results = [native_result(case, archives[case["entry"]], frames[case["entry"]],
                             descriptors[case["entry"]], template) for case in records["native_cases"]]
    canonical = [canonical_result(case, archives[case["entry"]], frames[case["entry"]],
                                  descriptors[case["entry"]], template, archives["1FEV"], results[0])
                 for case in crosswalk["candidates"]]
    write_json(root / "results.json", dict(native_sites=results, canonical_sites=canonical,
                                          primary_canonical=crosswalk["primary_canonical"],
                                          audit_seal_sha256=digest(root / "audit_seal.json")))
    write_json(root / "run_provenance.json", dict(completed_utc=now(), executable=sys.executable,
               python=sys.version, platform=platform.platform(),
               package_versions={x: version(x) for x in ("numpy", "pandas", "biopython", "rdkit")},
               sources=_source_hashes(), audit_seal_sha256=digest(root / "audit_seal.json"),
               results_sha256=digest(root / "results.json"), environment_policy="approved protocol",
               local_diagnostic_shell_a=LOCAL_SHELL_A, score_units="angstrom squared"))
    print("Wrote", len(results), "native sites and", len(canonical), "canonical audit result rows.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("audit", "run"))
    parser.add_argument("analysis_directory", type=Path)
    args = parser.parse_args()
    {"audit": audit, "run": run}[args.phase](args.analysis_directory.resolve())
