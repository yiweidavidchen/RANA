"""Read PDB peptide-backbone observations with explicit connectivity checks."""

from collections import defaultdict
from dataclasses import dataclass, replace
from math import dist, isfinite

from Bio.PDB.Polypeptide import is_aa

from ncaa_site_rec.features.backbone import (
    BACKBONE_NAMES, BackboneAngle, BackboneAtom, BackboneResidue,
    PeptideLink, ResidueKey, _resolve_atoms, describe_backbone,
)

PEPTIDE_CN_A = (1.10, 1.65)


@dataclass(frozen=True)
class PdbBackbone:
    model: int
    rows: tuple[dict, ...]
    verified_links: int


def _model_records(lines: list[str], model: int | None) -> tuple[int, list[str]]:
    models: dict[int, list[str]] = {}
    active = None
    explicit = any(line[:6].strip() == "MODEL" for line in lines)
    if not explicit:
        models[1] = lines
    else:
        for line in lines:
            record = line[:6].strip()
            if record == "MODEL":
                serial = int(line[10:14])
                if serial < 1 or active is not None or serial in models:
                    raise ValueError("Invalid or duplicate PDB MODEL serial")
                active = serial
                models[serial] = []
            elif record == "ENDMDL":
                active = None
            elif active is not None:
                models[active].append(line)
    selected = next(iter(models)) if model is None else model
    if selected not in models:
        raise ValueError(f"PDB model {selected} is unavailable. Available models: {', '.join(map(str, models))}")
    return selected, models[selected]


def _with_altloc(records: list[tuple[BackboneAtom, float]]) -> BackboneResidue:
    by_label = defaultdict(list)
    for atom, occupancy in records:
        if atom.altloc:
            by_label[atom.altloc].append(occupancy)
    selected = min(by_label, key=lambda label: (-sum(by_label[label]) / len(by_label[label]), label), default="")
    return BackboneResidue(tuple(atom for atom, _ in records), True, selected)


def _coordinates(line: str) -> tuple:
    values = tuple(line[start:start+8].strip() for start in (30, 38, 46))
    try:
        return tuple(float(value) for value in values)
    except ValueError:
        return values


def _check_link(left: BackboneAtom | BackboneAngle, right: BackboneAtom | BackboneAngle) -> tuple[str, float | None]:
    for atom in (left, right):
        if isinstance(atom, BackboneAngle):
            return atom.status, None
    try:
        distance = dist(left.xyz, right.xyz)
    except (ValueError, TypeError, OverflowError):
        return "invalid_coordinate", None
    if not isfinite(distance):
        return "nonfinite_coordinate", None
    if PEPTIDE_CN_A[0] <= distance <= PEPTIDE_CN_A[1]:
        return "verified", distance
    return "distance_outside_window", distance


def read_pdb_backbone(text: str, model: int | None = None) -> PdbBackbone:
    """Use record order within chain/TER segments and a selected C–N distance.

    ATOM records and explicitly MODRES-mapped peptide HETATM records qualify.
    Author numbering identifies positions but plays no role in link acceptance.
    A segment identifier distinguishes repeated author chains across TER records.
    """
    lines = text.splitlines()
    serial, records = _model_records(lines, model)
    modified = {
        (line[12:15].strip(), line[16:17].strip(), int(line[18:22]), line[22:23].strip())
        for line in lines if line[:6].strip() == "MODRES" and is_aa(line[24:27].strip(), standard=True)
    }
    segments: list[list[ResidueKey]] = []
    identities: dict[ResidueKey, tuple[str, int, str]] = {}
    atoms: dict[ResidueKey, list[tuple[BackboneAtom, float]]] = {}
    last_chain = None
    for line in records:
        record = line[:6].strip()
        if record == "TER":
            last_chain = None
            continue
        if record not in {"ATOM", "HETATM"}:
            continue
        name, chain = line[17:20].strip(), line[21:22].strip()
        if record == "HETATM" and not any(item[0] == name and item[1] == chain for item in modified):
            continue
        number, code = int(line[22:26]), line[26:27].strip()
        if record == "HETATM" and (name, chain, number, code) not in modified:
            continue
        if last_chain != chain:
            segments.append([])
            last_chain = chain
        segment = len(segments)
        key = ResidueKey(serial, f"{chain}/{segment}", number, code)
        if not segments[-1] or key != segments[-1][-1]:
            if key in identities:
                raise ValueError(f"Noncontiguous duplicate PDB residue {chain}:{number}{code} in segment {segment}")
            segments[-1].append(key)
            identities[key] = (chain, segment, name)
            atoms[key] = []
        elif name != identities[key][2]:
            raise ValueError(f"Multiple residue names at PDB position {chain}:{number}{code} in segment {segment}")

        atom_name = line[12:16].strip()
        if atom_name in BACKBONE_NAMES:
            try:
                occupancy = float(line[54:60])
            except ValueError:
                occupancy = 0.0
            if isfinite(occupancy) and occupancy > 0:
                atom = BackboneAtom(atom_name, _coordinates(line), line[16:17].strip())
                atoms[key].append((atom, occupancy))

    if not identities:
        raise ValueError(f"No admitted peptide residues in PDB model {serial}")
    residues = {key: _with_altloc(records) for key, records in atoms.items()}
    incoming: dict[ResidueKey, tuple[str, float | None]] = {}
    outgoing: dict[ResidueKey, tuple[str, float | None]] = {}
    resolved = {key: _resolve_atoms(residue)[1] for key, residue in residues.items()}
    links = []
    chain_segments = defaultdict(list)
    for segment in segments:
        chain_segments[identities[segment[0]][0]].append(segment)
    for segments_in_chain in chain_segments.values():
        for index, segment in enumerate(segments_in_chain):
            first, last = segment[0], segment[-1]
            n_boundary = "terminus" if index == 0 else "chain_break"
            c_boundary = "terminus" if index == len(segments_in_chain) - 1 else "chain_break"
            residues[first] = replace(residues[first], n_boundary=n_boundary)
            residues[last] = replace(residues[last], c_boundary=c_boundary)
            incoming[first], outgoing[last] = (n_boundary, None), (c_boundary, None)
            for left, right in zip(segment, segment[1:]):
                status, distance = _check_link(resolved[left]["C"], resolved[right]["N"])
                outgoing[left] = incoming[right] = (status, distance)
                if status == "verified":
                    links.append(PeptideLink(left, right))
                elif status == "distance_outside_window":
                    residues[left] = replace(residues[left], c_boundary="chain_break")
                    residues[right] = replace(residues[right], n_boundary="chain_break")

    descriptors = describe_backbone(residues, links)
    rows = []
    for key, (chain, segment, residue_name) in identities.items():
        angles = descriptors[key]
        rows.append(dict(
            model=serial, chain=chain, segment=segment, residue_number=key.number,
            insertion_code=key.insertion_code, residue_name=residue_name, altloc=angles.selected_altloc,
            phi_deg=angles.phi.degrees, psi_deg=angles.psi.degrees,
            phi_status=angles.phi.status, psi_status=angles.psi.status,
            phi_detail=angles.phi.detail, psi_detail=angles.psi.detail,
            incoming_link_status=incoming[key][0], incoming_cn_a=incoming[key][1],
            outgoing_link_status=outgoing[key][0], outgoing_cn_a=outgoing[key][1],
            plotted=angles.phi.degrees is not None and angles.psi.degrees is not None,
        ))
    return PdbBackbone(serial, tuple(rows), len(links))
