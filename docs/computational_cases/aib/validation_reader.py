"""Normalize the five M9.5 deposited asymmetric units without scoring them."""

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from decimal import Decimal, InvalidOperation
from math import dist, isfinite
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import pandas as pd

from ncaa_site_rec.features.backbone import BackboneAtom, BackboneResidue, PeptideLink, ResidueKey

CN_WINDOW = (1.10, 1.65)
RADII_ELEMENTS = frozenset(("C", "N", "O", "S"))
# Terminal components documented in the allowed peptide deposits.
CAPS = frozenset(("ACE", "PHL"))


def blank(value):
    return "" if value in (".", "?") else value


def rows(cif, category, fields):
    """Iterate required mmCIF loop columns, with empty optional categories."""
    names = fields.split()
    if f"_{category}.{names[0]}" not in cif:
        return iter(())
    return zip(*(cif[f"_{category}.{name}"] for name in names), strict=True)


def numeric(text):
    try:
        return float(text)
    except ValueError:
        return float("nan")


@dataclass(frozen=True)
class Atom:
    id: str
    name: str
    element: str
    altloc: str
    occupancy_text: str
    xyz: tuple[float, float, float]

    @property
    def occupancy(self):
        try:
            value = Decimal(self.occupancy_text)
        except InvalidOperation:
            return None
        return value if value.is_finite() and value > 0 else None


@dataclass
class Position:
    chain: str
    entity: str
    seq: int
    comp: str
    author_chain: str
    author_number: int
    insertion: str
    atoms: list[Atom] = field(default_factory=list)
    selected: dict[str, Atom] = field(default_factory=dict)
    issues: dict[str, str] = field(default_factory=dict)
    excluded: dict[str, str] = field(default_factory=dict)
    altloc: str = ""
    tied_altlocs: tuple[str, ...] = ()
    occupancy_means: dict[str, str] = field(default_factory=dict)

    @property
    def slot(self):
        return self.chain, self.seq

    def identity(self):
        return {name: getattr(self, name) for name in
                ("chain", "entity", "seq", "comp", "author_chain", "author_number", "insertion")}

    def key(self, model):
        return ResidueKey(model, self.chain, self.author_number, self.insertion, self.seq)

    def scorer_key(self):
        # Label seq_id supplies a unique reversible triple in the selected model.
        return self.chain, self.seq, ""


@dataclass
class Archive:
    entry: str
    model: int
    models: dict[int, int]
    revision: dict
    conditions: dict
    positions: dict[tuple[str, int], Position]
    caps: dict[tuple[str, int], dict]
    bonds: list[dict]
    exclusions: dict[str, int]
    explicit_covalent: list[dict]
    metadata: dict

    def atom_table(self):
        records = []
        for slot, residue in self.positions.items():
            if residue.comp in CAPS and slot not in self.caps:
                continue
            chain, number, insertion = residue.scorer_key()
            for atom in residue.selected.values():
                records.append(dict(chain=chain, residue_number=number, insertion_code=insertion,
                                    residue_name=residue.comp, atom_name=atom.name,
                                    element=atom.element, x=atom.xyz[0], y=atom.xyz[1], z=atom.xyz[2]))
        return pd.DataFrame(records, columns=[
            "chain", "residue_number", "insertion_code", "residue_name", "atom_name", "element", "x", "y", "z"
        ])

    def backbone_records(self):
        ends = defaultdict(dict)
        for chain in {slot[0] for slot in self.positions}:
            keys = sorted(k for k in self.positions if k[0] == chain)
            ends[keys[0]]["n_boundary"] = "terminus"
            ends[keys[-1]]["c_boundary"] = "terminus"
        links = []
        for bond in self.bonds:
            left, right = tuple(bond["previous"]), tuple(bond["following"])
            if bond["status"] == "verified":
                links.append(PeptideLink(self.positions[left].key(self.model), self.positions[right].key(self.model)))
            elif bond["status"] in {"chain_break", "cap_boundary"}:
                status = "terminus" if bond["status"] == "cap_boundary" else "chain_break"
                ends[left]["c_boundary"] = ends[right]["n_boundary"] = status
        records = {
            residue.key(self.model): BackboneResidue(
                tuple(BackboneAtom(atom.name, atom.xyz, atom.altloc)
                      for atom in residue.selected.values()),
                is_polymer=residue.comp not in CAPS, selected_altloc=residue.altloc,
                **ends[slot],
            ) for slot, residue in self.positions.items()
        }
        return records, links

    def overlap_issues(self, target=None):
        problems = []
        for slot, residue in self.positions.items():
            if residue.comp in CAPS and slot not in self.caps:
                problems.append(f"{slot}: unverified linked cap {residue.comp}")
                continue
            for name, issue in residue.issues.items():
                if slot == target and name not in {"N", "C", "O", "OXT"}:
                    continue
                problems.append(f"{slot}:{name} {issue}")
            for atom in residue.selected.values():
                if slot == target and atom.name not in {"N", "C", "O", "OXT"}:
                    continue
                if atom.element not in RADII_ELEMENTS:
                    problems.append(f"{slot}:{atom.name} unsupported element {atom.element}")
        for annotation in self.explicit_covalent:
            endpoints = annotation["endpoints"]
            if sum(endpoint["slot"] in self.positions for endpoint in endpoints) == 1:
                problems.append(f'{annotation["id"]}: unclassified covalent attachment to peptide')
        return problems

    def manifest(self):
        return dict(entry=self.entry, model=self.model, models=self.models, revision=self.revision,
                    conditions=self.conditions, excluded_atom_rows=self.exclusions,
                    covalent_annotations=self.explicit_covalent, archive_metadata=self.metadata,
                    peptide_links=self.bonds, overlap_issues=self.overlap_issues(),
                    positions=[{**position.identity(), "altloc": position.altloc,
                                "exact_altloc_ties": position.tied_altlocs,
                                "mean_occupancy_by_altloc": position.occupancy_means,
                                "atom_rows": len(position.atoms),
                                "selected_atoms": [
                                    dict(id=a.id, name=a.name, element=a.element,
                                         occupancy=a.occupancy_text, altloc=a.altloc)
                                    for a in position.selected.values()
                                ], "issues": position.issues, "excluded_atoms": position.excluded,
                                "terminal_OXT_present": "OXT" in position.selected,
                                "cap": self.caps.get(position.slot)}
                               for position in self.positions.values()])


def select_atoms(position: Position):
    """Resolve a single conformer and retain endpoint diagnostics."""
    eligible = defaultdict(list)
    for atom in position.atoms:
        if atom.element in {"H", "D"}:
            position.excluded[atom.id] = "excluded_hydrogen"
        elif atom.altloc and atom.occupancy is not None and all(map(isfinite, atom.xyz)):
            eligible[atom.altloc].append(atom.occupancy)
    means = {label: sum(values) / len(values) for label, values in eligible.items()}
    position.occupancy_means = {label: str(mean) for label, mean in sorted(means.items())}
    if means:
        leaders = tuple(sorted(label for label, mean in means.items() if mean == max(means.values())))
        position.altloc = leaders[0]
        position.tied_altlocs = leaders if len(leaders) > 1 else ()

    names = defaultdict(list)
    for atom in position.atoms:
        if atom.element not in {"H", "D"}:
            names[atom.name].append(atom)
    for name, atoms in names.items():
        chosen = [a for a in atoms if a.altloc == position.altloc] or [a for a in atoms if not a.altloc]
        if not chosen:
            for atom in atoms:
                position.excluded[atom.id] = "other_altloc"
            if not means and any(a.occupancy is None or not all(map(isfinite, a.xyz)) for a in atoms):
                position.issues[name] = "unresolved_altloc_with_invalid_records"
            continue
        for atom in atoms:
            if atom not in chosen:
                position.excluded[atom.id] = "other_altloc_or_replaced_shared"
        if len(chosen) != 1:
            position.issues[name] = "duplicate_selected_atom"
        elif chosen[0].occupancy is None:
            position.issues[name] = "missing_invalid_or_nonpositive_occupancy"
        elif not all(map(isfinite, chosen[0].xyz)):
            position.issues[name] = "nonfinite_admitted_coordinate"
        else:
            position.selected[name] = chosen[0]
        if name in position.issues:
            position.excluded.update({atom.id: position.issues[name] for atom in chosen})


def _ordered_peptide_annotations(cif, positions):
    prefix = "_struct_conn."
    annotations = []
    for i, identifier in enumerate(cif.get(prefix + "id", [])):
        def value(field):
            return blank(cif[prefix + field][i]) if prefix + field in cif else ""
        if not value("conn_type_id").startswith("covale"):
            continue
        endpoints = []
        for j in (1, 2):
            part = f"ptnr{j}_"
            chain, seq = value(part + "label_asym_id"), value(part + "label_seq_id")
            slot = (chain, int(seq)) if seq else None
            atom = value(part + "label_atom_id")
            endpoints.append(dict(slot=slot, atom=atom, comp=value(part + "label_comp_id"),
                                  altloc=value("pdbx_" + part + "label_alt_id"),
                                  author_chain=value(part + "auth_asym_id"),
                                  author_number=value(part + "auth_seq_id"),
                                  insertion=value("pdbx_" + part + "PDB_ins_code"),
                                  symmetry=value(part + "symmetry")))
        if [e["atom"] for e in endpoints] == ["N", "C"]:
            endpoints.reverse()
        reason = "candidate"
        for endpoint in endpoints:
            if endpoint["slot"] not in positions or endpoint["symmetry"] not in ("", "1_555"):
                reason = "outside_admitted_asymmetric_unit_polymer"
                break
            pos = positions[endpoint["slot"]]
            if (endpoint["comp"] != pos.comp
                    or (endpoint["author_chain"] and endpoint["author_chain"] != pos.author_chain)
                    or (endpoint["author_number"] and int(endpoint["author_number"]) != pos.author_number)
                    or (endpoint["insertion"] and endpoint["insertion"] != pos.insertion)):
                reason = "annotation_identity_conflict"
                break
        if [e["atom"] for e in endpoints] != ["C", "N"]:
            reason = "not_a_directed_peptide_C_N_link"
        annotations.append(dict(id=identifier, endpoints=endpoints, status=reason))
    return annotations


def _links(positions, annotations):
    explicit = defaultdict(list)
    for annotation in annotations:
        left, right = annotation["endpoints"]
        if (left["slot"] in positions and right["slot"] in positions
                and (left["atom"], right["atom"]) == ("C", "N")):
            explicit[left["slot"], right["slot"]].append(annotation)
    pairs = {(slot, (slot[0], slot[1]+1)) for slot in positions if (slot[0], slot[1]+1) in positions}
    pairs.update((l, r) for l, r in explicit if l[0] == r[0] and l != r)
    caps, bonds = {}, []
    for left, right in sorted(pairs):
        a, b = positions[left], positions[right]
        c, n = a.selected.get("C"), b.selected.get("N")
        annotations = explicit.get((left, right), [])
        length = dist(c.xyz, n.xyz) if c and n else None
        cap_slots = [pos.slot for pos in (a, b) if pos.comp in CAPS]
        compatible = c and n and not (c.altloc and n.altloc and c.altloc != n.altloc)
        matching = [row for row in annotations if row["status"] == "candidate" and c and n
                    and all(not end["altloc"] or end["altloc"] == atom.altloc
                            for end, atom in zip(row["endpoints"], (c, n), strict=True))]
        if length is None:
            status, reason = "unverified_link", "missing_selected_C_or_N"
        elif not compatible or (annotations and not matching):
            status, reason = "unverified_link", "incompatible_or_unresolved_alternate_or_annotation"
        elif not CN_WINDOW[0] <= length <= CN_WINDOW[1]:
            status, reason = "chain_break", "outside_preregistered_C_N_window"
        elif cap_slots:
            terminal_cap = ((a.comp == "ACE" and not any(k[0] == a.chain and k[1] < a.seq for k in positions))
                            or (b.comp == "PHL" and not any(k[0] == b.chain and k[1] > b.seq for k in positions)))
            if matching and terminal_cap:
                status, reason = "cap_boundary", "verified_terminal_covalent_cap"
                for slot in cap_slots:
                    caps[slot] = dict(component=positions[slot].comp, annotation=matching[0]["id"],
                                      linked_from=left, linked_to=right)
            else:
                status, reason = "unverified_link", "cap_covalent_identity_not_verified"
        else:
            status, reason = "verified", "struct_conn" if matching else "adjacent_label_sequence_and_selected_C_N"
        bonds.append(dict(previous=left, following=right, distance_a=length, status=status,
                          reason=reason, annotations=[a["id"] for a in annotations]))
    return caps, bonds


def read_structure(path: Path) -> Archive:
    """Read deposited metadata and select the lowest numeric model."""
    cif = MMCIF2Dict(str(path))
    entry, = cif["_entry.id"]
    if entry.upper() != path.stem.upper():
        raise ValueError(f"Entry ID mismatch for {path.name}")
    entities = {e for e, kind in rows(cif, "entity_poly", "entity_id type") if kind.lower() in
                {"polypeptide(l)", "polypeptide(d)"}}
    chain_entities = dict(rows(cif, "struct_asym", "id entity_id"))
    if not entities or not chain_entities:
        raise ValueError(f"{entry}: peptide-polymer evidence absent")
    positions = {}
    for chain, entity, seq, comp, number, author, ins in rows(
            cif, "pdbx_poly_seq_scheme", "asym_id entity_id seq_id mon_id pdb_seq_num pdb_strand_id pdb_ins_code"):
        if entity not in entities:
            continue
        if chain_entities.get(chain) != entity:
            raise ValueError(f"{entry}: label chain entity disagrees with polymer sequence")
        position = Position(chain, entity, int(seq), comp, author, int(number), blank(ins))
        if position.slot in positions:
            raise ValueError(f"{entry}: duplicate polymer sequence slot {position.slot}")
        positions[position.slot] = position

    models = Counter(map(int, cif["_atom_site.pdbx_PDB_model_num"]))
    model = min(models)
    exclusions = Counter()
    for row in rows(cif, "atom_site",
                    "id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id "
                    "label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy auth_seq_id auth_asym_id "
                    "pdbx_PDB_model_num"):
        (ident, element, name, alt, comp, chain, entity, seq, ins, x, y, z, occ, number, author, mod) = row
        if int(mod) != model:
            exclusions["different_model"] += 1
            continue
        if not blank(seq) or entity not in entities:
            exclusions[f"outside_peptide_polymer:{comp}"] += 1
            continue
        pos = positions.get((chain, int(seq)))
        if pos is None or (pos.entity, pos.comp, pos.author_chain, pos.author_number, pos.insertion) != (
            entity, comp, author, int(number), blank(ins)
        ):
            raise ValueError(f"{entry}: atom {ident} disagrees with peptide-sequence identity")
        pos.atoms.append(Atom(ident, name, element.upper(), blank(alt), occ, tuple(map(numeric, (x, y, z)))))

    if not positions:
        raise ValueError(f"{entry}: no verified peptide positions")
    for pos in positions.values():
        select_atoms(pos)
    annotations = _ordered_peptide_annotations(cif, positions)
    caps, bonds = _links(positions, annotations)
    for slot in positions:
        if positions[slot].comp in CAPS and slot not in caps:
            exclusions["unverified_polymer_cap"] += len(positions[slot].atoms)
    revisions = list(rows(cif, "pdbx_audit_revision_history", "major_revision minor_revision revision_date"))
    if not revisions:
        raise ValueError(f"{entry}: revision history absent")
    major, minor, date = revisions[-1]
    return Archive(entry.upper(), model, dict(models), dict(version=f"{major}.{minor}", date=date),
                   dict(pH=cif.get("_exptl_crystal_grow.pH", [None])[0],
                        details=cif.get("_exptl_crystal_grow.pdbx_details", [None])[0],
                        resolution_a=cif.get("_refine.ls_d_res_high", [None])[0]),
                   positions, caps, bonds, dict(exclusions), annotations,
                   dict(entities=dict(zip(cif.get("_entity.id", ()), cif.get("_entity.pdbx_description", ()), strict=True)),
                        missing_residues=list(rows(cif, "pdbx_unobs_or_zero_occ_residues",
                                                  "PDB_model_num label_asym_id label_seq_id label_comp_id"))))
