"""Versioned finite pBpA geometry; no energy model or population weights."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import hashlib
import itertools

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from .chemistry import BACKBONE, PBPA_SIDECHAIN, PBPA_TORSIONS, atom_names, load_pbf_template
from .geometry import align_sidechain_to_cb, build_cb_from_angles
from .pazf import get_environment_atoms, get_target_backbone, compute_atom_distance_matrix, compute_vdw_overlap_matrix, compute_steric_score

POLICY_VERSION = "pbpa-fixed-grid-v1"
INTERNAL_RATIO = 0.60
DEDUP_RMSD_A = 0.05
# Explicit tables: internal screening does not use the protein-overlap radii.
INTERNAL_RADII = {"C": 1.70, "N": 1.60, "O": 1.55, "S": 1.80}
OVERLAP_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80}


def named_angles(mol: Chem.Mol) -> dict[str, float]:
    lookup = atom_names(mol)
    return {key: rdMolTransforms.GetDihedralDeg(mol.GetConformer(), *(lookup[n] for n in names))
            for key, names in PBPA_TORSIONS.items()}


def set_angles(mol: Chem.Mol, targets: dict[str, float]) -> Chem.Mol:
    result = Chem.Mol(mol)
    lookup = atom_names(result)
    for key, value in targets.items():
        rdMolTransforms.SetDihedralDeg(result.GetConformer(), *(lookup[n] for n in PBPA_TORSIONS[key]), float(value))
    return result


def symmetry_name_permutations(mol: Chem.Mol) -> tuple[tuple[str, ...], ...]:
    heavy = Chem.RemoveHs(mol)
    lookup = atom_names(heavy)
    permutations = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=True, maxMatches=10000)
    return tuple(tuple(heavy.GetAtomWithIdx(p[lookup[n]]).GetProp("ccd_atom_id") for n in PBPA_SIDECHAIN)
                 for p in permutations if all(p[lookup[n]] == lookup[n] for n in BACKBONE))


def fixed_anchor_rmsd(left: Chem.Mol, right: Chem.Mol) -> float:
    """Name/graph-aware symmetry metric with fixed anchors and no rigid-body fit."""
    h1, h2 = Chem.RemoveHs(left), Chem.RemoveHs(right)
    a, b = atom_names(h1), atom_names(h2)
    if set(a) != set(b) or Chem.MolToSmiles(h1) != Chem.MolToSmiles(h2):
        raise ValueError("Incompatible chemical graphs or stereochemistry")
    for bond in h1.GetBonds():
        names = [h1.GetAtomWithIdx(i).GetProp("ccd_atom_id") for i in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())]
        other = h2.GetBondBetweenAtoms(*(b[n] for n in names))
        if other is None or other.GetBondType() != bond.GetBondType():
            raise ValueError("Incompatible named chemical graphs")
    x, y = np.array(h1.GetConformer().GetPositions()), np.array(h2.GetConformer().GetPositions())
    if not np.allclose(x[[a[n] for n in BACKBONE]], y[[b[n] for n in BACKBONE]], rtol=0, atol=1e-8):
        raise ValueError("Different backbone anchors")
    return min(float(np.sqrt(np.mean(np.sum((x[[a[n] for n in PBPA_SIDECHAIN]]-y[[b[n] for n in perm]])**2, axis=1))))
               for perm in symmetry_name_permutations(h1))


def minimum_internal_ratio(mol: Chem.Mol, coordinates: np.ndarray) -> float:
    """Sidechain-heavy graph-distance >2 pairs; free termini are excluded."""
    lookup = atom_names(mol)
    graph = Chem.GetDistanceMatrix(mol)
    pairs = [(lookup[a], lookup[b]) for a, b in itertools.combinations(PBPA_SIDECHAIN, 2)
             if graph[lookup[a], lookup[b]] > 2]
    return min(float(np.linalg.norm(coordinates[i]-coordinates[j])) /
               (INTERNAL_RADII[mol.GetAtomWithIdx(i).GetSymbol()]+INTERNAL_RADII[mol.GetAtomWithIdx(j).GetSymbol()])
               for i, j in pairs)


@dataclass(frozen=True)
class Conformer:
    id: str
    angles: tuple[float, ...]
    coordinates: np.ndarray


@dataclass(frozen=True)
class SampleSet:
    resolution: str
    conformers: tuple[Conformer, ...]
    # (raw ID, four angles, disposition, representative ID, minimum internal ratio)
    states: tuple[tuple, ...]

    def metadata(self) -> dict:
        return {"method": "explicit_named_torsion_grid", "policy_version": POLICY_VERSION,
                "resolution": self.resolution, "raw": len(self.states),
                "internal_rejected": sum(s[2] == "internal_reject" for s in self.states),
                "duplicates": sum(s[2] == "duplicate" for s in self.states), "retained": len(self.conformers),
                "internal_ratio_threshold": INTERNAL_RATIO, "internal_radii_A": INTERNAL_RADII.copy(),
                "internal_radius_source": "versioned RDKit 2026.09.1 PeriodicTable.GetRvdw values",
                "protein_overlap_radii_A": OVERLAP_RADII.copy(), "dedup_rmsd_A": DEDUP_RMSD_A,
                "internal_pairs": "sidechain-heavy, graph distance >2; strict ratio rejection",
                "deduplication": "backbone-fixed, chirality-aware graph symmetry; no fitting; first representative",
                "torsion_definitions": PBPA_TORSIONS, "angle_convention": "signed A-B-C-D about B->C; degrees; named period 360",
                "seed_used": False, "chi1_refined": False, "equal_counts_are_probabilities": False,
                "coordinate_sha256": hashlib.sha256(np.stack([c.coordinates for c in self.conformers]).astype('<f8').tobytes()).hexdigest(),
                "conformer_order": [{"id": c.id, "angles_deg": dict(zip(PBPA_TORSIONS, c.angles))} for c in self.conformers],
                "raw_states": [{"id": s[0], "angles_deg": dict(zip(PBPA_TORSIONS, s[1])), "status": s[2],
                                "representative": s[3], "minimum_internal_ratio": s[4]} for s in self.states]}


def sample_pbpa(resolution: str = "coarse") -> SampleSet:
    """Cache the fixed library across sites; fine appends to unchanged coarse states."""
    if resolution not in {"coarse", "fine"}:
        raise ValueError("pBpA sampling must be coarse or fine")
    return _sample_pbpa(resolution)


@lru_cache(maxsize=2)
def _sample_pbpa(resolution: str) -> SampleSet:
    """Canonical cache keys: omitted and explicit coarse share the same entry."""
    mol = load_pbf_template()
    lookup = atom_names(mol)
    fine = list(itertools.product((-60, 60, 180), (-135, -90, -45, 0, 45, 90, 135, 180),
                                  (-180, -135, -90, -45, 0, 45, 90, 135), (-180, -135, -90, -45, 0, 45, 90, 135)))
    coarse = set(itertools.product((-60, 60, 180), (-90, 0, 90, 180), (-135, -45, 45, 135), (-135, -45, 45, 135)))
    if resolution == "fine":
        previous = sample_pbpa("coarse")
        retained, states = list(previous.conformers), list(previous.states)
        candidates = [(i, v) for i, v in enumerate(fine) if v not in coarse]
    else:
        retained, states = [], []
        candidates = [(i, v) for i, v in enumerate(fine) if v in coarse]
    side_indices = [lookup[n] for n in PBPA_SIDECHAIN]
    permutations = [[lookup[n] for n in perm] for perm in symmetry_name_permutations(mol)]
    for i, values in candidates:
        identifier = f"G{i+1:04}"
        conf = set_angles(mol, dict(zip(PBPA_TORSIONS, values)))
        xyz = np.array(conf.GetConformer().GetPositions())
        ratio = minimum_internal_ratio(mol, xyz)
        if ratio < INTERNAL_RATIO:
            states.append((identifier, values, "internal_reject", None, ratio))
            continue
        representative = None
        if retained:
            old = np.array([c.coordinates[side_indices] for c in retained])
            distances = np.min([np.sqrt(np.mean(np.sum((old-xyz[perm])**2, axis=2), axis=1)) for perm in permutations], axis=0)
            hits = np.flatnonzero(distances <= DEDUP_RMSD_A)
            if len(hits):
                representative = retained[int(hits[0])].id
        if representative is None:
            xyz.setflags(write=False)
            retained.append(Conformer(identifier, tuple(values), xyz))
            representative, status = identifier, "retained"
        else:
            status = "duplicate"
        states.append((identifier, values, status, representative, ratio))
    if not retained:
        raise ValueError("no_valid_conformers")
    return SampleSet(resolution, tuple(retained), tuple(states))


def _angle(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    u, v = a-b, c-b
    return float(np.degrees(np.arccos(np.clip(np.dot(u,v)/(np.linalg.norm(u)*np.linalg.norm(v)), -1, 1))))


def place_pbpa(mol: Chem.Mol, coordinates: np.ndarray, n: np.ndarray, ca: np.ndarray, c: np.ndarray) -> np.ndarray:
    """Place a rigid sidechain with constructed CB; free termini are not a peptide."""
    if not np.isfinite(np.array([n, ca, c])).all() or min(np.linalg.norm(n-ca), np.linalg.norm(c-ca)) < 1e-8:
        raise ValueError("degenerate_backbone")
    if np.linalg.norm(np.cross((n-ca)/np.linalg.norm(n-ca), (c-ca)/np.linalg.norm(c-ca))) < 1e-8:
        raise ValueError("degenerate_backbone")
    lookup = atom_names(mol)
    old_n, old_ca, old_cb, old_c = (coordinates[lookup[k]] for k in ("N", "CA", "CB", "C"))
    sign = np.sign(np.dot(old_cb-old_ca, np.cross(old_n-old_ca, old_c-old_ca)))
    cb = build_cb_from_angles(n, ca, c, np.linalg.norm(old_cb-old_ca), _angle(old_n,old_ca,old_cb),
                              _angle(old_c,old_ca,old_cb), chirality_sign=sign)
    result = align_sidechain_to_cb(coordinates, old_ca, old_cb, ca, cb, old_n, n)
    for name, value in (("N", n), ("CA", ca), ("C", c)):
        result[lookup[name]] = value
    return result


def score_pbpa_site(atom_df, chain: str = "A", residue_number: int = 20, insertion_code: str = "",
                    sampling: str = "coarse") -> dict:
    """Score every fixed-library conformer; incomplete sites expose no aggregate."""
    library = sample_pbpa(sampling)
    mol = load_pbf_template()
    lookup = atom_names(mol)
    n, ca, c = get_target_backbone(atom_df, chain, residue_number, insertion_code)
    environment = get_environment_atoms(atom_df, chain, residue_number, insertion_code)
    environment = environment.loc[~environment.element.astype(str).str.strip().str.upper().isin({"H", "D"})].copy()
    elements = [mol.GetAtomWithIdx(lookup[n]).GetSymbol() for n in PBPA_SIDECHAIN]
    bonded = ((environment.chain == chain) & (environment.residue_number == residue_number)
              & (environment.insertion_code.fillna("") == insertion_code) & environment.atom_name.isin(["N", "C"])).to_numpy()
    results, failures = [], []
    for conformer in library.conformers:
        try:
            coords = place_pbpa(mol, conformer.coordinates, n, ca, c)
            distances = compute_atom_distance_matrix(coords[[lookup[n] for n in PBPA_SIDECHAIN]], environment[["x", "y", "z"]].to_numpy(dtype=float))
            if not np.isfinite(distances).all():
                raise ValueError("nonfinite_coordinates")
            overlaps = compute_vdw_overlap_matrix(distances, elements, environment.element.tolist())
            overlaps[PBPA_SIDECHAIN.index("CB"), bonded] = 0.0
            score = compute_steric_score(overlaps)
            if not np.isfinite(score):
                raise ValueError("nonfinite_conformer_score")
            results.append({"id": conformer.id, **dict(zip(PBPA_TORSIONS, conformer.angles)), "steric_score": score})
        except (ValueError, KeyError, IndexError, RuntimeError) as exc:
            failures.append({"id": conformer.id, "reason": f"{type(exc).__name__}: {exc}"})
    return {"rotamers": results, "failures": failures, "n_expected": len(library.conformers),
            "best_rotamer": min(results, key=lambda r: r["steric_score"]) if results and not failures else None}
