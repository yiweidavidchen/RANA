"""Verified CCD chemistry for the AIB and ABA residue templates."""

from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
from typing import Literal

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem

from .chemistry import ChemicalIdentity, atom_names

IDEAL_COORDINATE_COLUMNS = tuple(
    f"_chem_comp_atom.pdbx_model_Cartn_{axis}_ideal" for axis in "xyz"
)
StereoExpectation = Literal["R", "S", "achiral", "unspecified"]


@dataclass(frozen=True)
class CcdSource:
    """Provenance for a pinned neutral free-amino-acid CCD record."""

    identity: ChemicalIdentity
    resource: str
    source_url: str
    retrieved_date: str
    modified_date: str
    sha256: str
    inchikey: str


@dataclass(frozen=True)
class PolymerConnection:
    """One peptide linkage atom and the atoms removed at that end."""

    atom: str
    leaving_atoms: tuple[str, ...]


@dataclass(frozen=True)
class ResidueTemplate:
    """Chemical roles for a named graph with CCD ideal coordinates.

    A permutation lists the images of sidechain_heavy in order. All other
    heavy-atom labels are fixed. It describes relabeling, never a spatial fit.
    """

    source: CcdSource
    backbone_heavy: tuple[str, ...]
    terminal_heavy: tuple[str, ...]
    sidechain_heavy: tuple[str, ...]
    anchors: tuple[str, ...]
    n_connection: PolymerConnection
    c_connection: PolymerConnection
    attachments: tuple[tuple[str, str], ...]
    stereochemistry: tuple[tuple[str, StereoExpectation], ...]
    sidechain_permutations: tuple[tuple[str, ...], ...]
    torsions: tuple[tuple[str, tuple[str, str, str, str]], ...] = ()


def validate_residue_graph(spec: ResidueTemplate, molecule: Chem.Mol) -> None:
    """Check chemical roles against a sanitized, stereo-assigned named molecule."""
    code = spec.source.identity.ccd
    lookup = atom_names(molecule)
    atoms = {name: molecule.GetAtomWithIdx(index) for name, index in lookup.items()}
    roles = spec.backbone_heavy + spec.terminal_heavy + spec.sidechain_heavy
    heavy = {name for name, atom in atoms.items() if atom.GetAtomicNum() > 1}
    if len(roles) != len(heavy) or set(roles) != heavy:
        raise ValueError(f"{code} heavy-atom partition mismatch")

    bonds = {
        frozenset((bond.GetBeginAtom().GetProp("ccd_atom_id"),
                   bond.GetEndAtom().GetProp("ccd_atom_id"))): bond.GetBondType()
        for bond in molecule.GetBonds()
    }
    backbone, sidechain = set(spec.backbone_heavy), set(spec.sidechain_heavy)
    ends = (spec.n_connection, spec.c_connection)
    end_atoms = tuple(end.atom for end in ends)
    if len(set(end_atoms)) != 2 or any(
        end.atom not in backbone or atoms[end.atom].GetSymbol() != element
        for end, element in zip(ends, ("N", "C"), strict=True)
    ):
        raise ValueError(f"{code} invalid peptide connection atoms")

    leaving = spec.n_connection.leaving_atoms + spec.c_connection.leaving_atoms
    if (len(set(leaving)) != len(leaving) or not set(leaving) <= atoms.keys()
            or set(leaving) & (backbone | sidechain)
            or set(leaving) & heavy != set(spec.terminal_heavy)):
        raise ValueError(f"{code} invalid polymer leaving atoms")
    for end in ends:
        group = set(end.leaving_atoms)
        boundary = {bond for bond in bonds if len(bond & group) == 1}
        connected = {end.atom}
        leaving_bonds = [bond for bond in bonds if bond <= group | {end.atom}]
        for _ in group:
            for bond in leaving_bonds:
                if connected & bond:
                    connected.update(bond)
        if (connected != group | {end.atom}
                or any(end.atom not in bond or bonds[bond] != Chem.BondType.SINGLE for bond in boundary)):
            raise ValueError(f"{code} invalid leaving group at {end.atom}")

    if (spec.anchors[:1] + spec.anchors[-1:] != end_atoms
            or len(set(spec.anchors)) != len(spec.anchors)
            or not set(spec.anchors) <= backbone
            or any(frozenset(pair) not in bonds for pair in zip(spec.anchors, spec.anchors[1:]))):
        raise ValueError(f"{code} invalid ordered backbone anchors")

    attachment_edges = {
        (left, right) for left in backbone for right in sidechain
        if frozenset((left, right)) in bonds
    }
    if (len(spec.attachments) != len(attachment_edges)
            or set(spec.attachments) != attachment_edges
            or any(bonds[frozenset(edge)] != Chem.BondType.SINGLE for edge in spec.attachments)):
        raise ValueError(f"{code} side-chain attachment mismatch")

    if len({name for name, _ in spec.torsions}) != len(spec.torsions):
        raise ValueError(f"{code} duplicate torsion names")
    for name, path in spec.torsions:
        if (not name or len(path) != 4 or len(set(path)) != 4 or not set(path) <= heavy
                or any(frozenset(pair) not in bonds for pair in zip(path, path[1:]))):
            raise ValueError(f"{code} invalid torsion path: {name}")

    if len(dict(spec.stereochemistry)) != len(spec.stereochemistry):
        raise ValueError(f"{code} duplicate stereochemical expectations")
    centers = dict(Chem.FindMolChiralCenters(Chem.Mol(molecule), includeUnassigned=True))
    for name, expected in spec.stereochemistry:
        if name not in heavy or expected not in ("R", "S", "achiral", "unspecified"):
            raise ValueError(f"{code} invalid stereochemical expectation at {name}")
        index = lookup[name]
        if ((expected == "achiral" and index in centers)
                or (expected in ("R", "S") and centers.get(index) != expected)):
            raise ValueError(f"{code} {name} stereochemistry mismatch: expected {expected}")

    permutations = spec.sidechain_permutations
    if (spec.sidechain_heavy not in permutations or len(set(permutations)) != len(permutations)
            or any(len(p) != len(sidechain) or set(p) != sidechain for p in permutations)):
        raise ValueError(f"{code} invalid side-chain label permutations")
    heavy_molecule = Chem.RemoveHs(molecule)
    heavy_lookup = atom_names(heavy_molecule)
    valid_matches = set(heavy_molecule.GetSubstructMatches(heavy_molecule, uniquify=False, useChirality=True))
    # Match the full heavy graph. Comparing atom attributes also covers properties that
    # may be treated as wildcards by a query, such as the absence of an isotope.
    for permutation in permutations:
        mapping = dict(zip(spec.sidechain_heavy, permutation, strict=True))
        mapped = tuple(mapping.get(name, name) for name in heavy_lookup)
        if (tuple(heavy_lookup[name] for name in mapped) not in valid_matches
                or any(
                    (atoms[name].GetAtomicNum(), atoms[name].GetFormalCharge(), atoms[name].GetIsotope())
                    != (atoms[target].GetAtomicNum(), atoms[target].GetFormalCharge(), atoms[target].GetIsotope())
                    or centers.get(lookup[name]) != centers.get(lookup[target])
                    for name, target in zip(heavy_lookup, mapped, strict=True)
                )):
            raise ValueError(f"{code} label permutation does not preserve the chemical graph: {permutation}")


def load_ccd_template(spec: ResidueTemplate, content: bytes) -> Chem.Mol:
    """Parse verified CCD bytes and return an independent ideal-coordinate molecule."""
    code = spec.source.identity.ccd
    if sha256(content).hexdigest() != spec.source.sha256:
        raise ValueError(f"{code} resource hash mismatch")
    try:
        ccd = MMCIF2Dict(StringIO(content.decode("utf-8")))
        if ccd["_chem_comp.id"] != [code]:
            raise ValueError("component identifier mismatch")
        if ccd["_chem_comp.pdbx_modified_date"] != [spec.source.modified_date]:
            raise ValueError("CCD revision mismatch")

        builder = Chem.RWMol()
        names = ccd["_chem_comp_atom.atom_id"]
        for name, element, charge in zip(
            names, ccd["_chem_comp_atom.type_symbol"], ccd["_chem_comp_atom.charge"], strict=True
        ):
            atom = Chem.Atom(element)
            atom.SetFormalCharge(int(charge))
            atom.SetNoImplicit(True)
            atom.SetProp("ccd_atom_id", name)
            builder.AddAtom(atom)
        lookup = atom_names(builder)
        bond_types = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE}
        for left, right, order in zip(
            ccd["_chem_comp_bond.atom_id_1"], ccd["_chem_comp_bond.atom_id_2"],
            ccd["_chem_comp_bond.value_order"], strict=True
        ):
            builder.AddBond(lookup[left], lookup[right], bond_types[order])
        molecule = builder.GetMol()
        Chem.SanitizeMol(molecule)

        coordinates = np.array([ccd[column] for column in IDEAL_COORDINATE_COLUMNS], dtype=float).T
        if coordinates.shape != (len(names), 3) or not np.isfinite(coordinates).all():
            raise ValueError("invalid ideal coordinates")
        conformer = Chem.Conformer(len(names))
        for index, point in enumerate(coordinates):
            conformer.SetAtomPosition(index, point)
        molecule.AddConformer(conformer)
        Chem.AssignAtomChiralTagsFromStructure(molecule, replaceExistingTags=True)
        Chem.AssignStereochemistry(molecule, cleanIt=True, force=True)

        _validate_ccd_roles(spec, ccd, names)
        if Chem.MolToInchiKey(molecule) != spec.source.inchikey:
            raise ValueError("chemical identity mismatch")
    except (KeyError, OSError, RuntimeError, ValueError) as exc:
        raise ValueError(f"{code} invalid CCD template: {exc}") from exc

    validate_residue_graph(spec, molecule)
    return molecule


def _validate_ccd_roles(spec: ResidueTemplate, ccd: dict[str, list[str]], names: list[str]) -> None:
    def flagged(role: str) -> set[str]:
        flags = ccd[f"_chem_comp_atom.pdbx_{role}_atom_flag"]
        return {name for name, flag in zip(names, flags, strict=True) if flag == "Y"}

    if flagged("leaving") != set(spec.n_connection.leaving_atoms + spec.c_connection.leaving_atoms):
        raise ValueError("CCD leaving atom flags disagree with declared roles")
    heavy = set(spec.backbone_heavy + spec.terminal_heavy + spec.sidechain_heavy)
    if flagged("backbone") & heavy != set(spec.backbone_heavy + spec.terminal_heavy):
        raise ValueError("CCD backbone flags disagree with declared heavy roles")
    for end, prefix in ((spec.n_connection, "n"), (spec.c_connection, "c")):
        if not {end.atom, *end.leaving_atoms} <= flagged(f"{prefix}_terminal"):
            raise ValueError(f"CCD terminal flags disagree with declared roles at {end.atom}")

    stereo = dict(zip(names, ccd["_chem_comp_atom.pdbx_stereo_config"], strict=True))
    for name, expected in spec.stereochemistry:
        if expected != "unspecified" and stereo[name] != ("N" if expected == "achiral" else expected):
            raise ValueError(f"CCD stereochemistry disagrees with expectation at {name}")
