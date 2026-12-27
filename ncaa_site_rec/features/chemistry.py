"""Explicit identities for the supported ncAAs."""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import hashlib
from importlib.resources import files
from io import StringIO

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem


@dataclass(frozen=True)
class ChemicalIdentity:
    id: str
    name: str
    ccd: str
    aliases: tuple[str, ...]


PAZF = ChemicalIdentity("pazf", "p-azido-L-phenylalanine", "4II", ("pazf", "azf", "4ii"))
PBPA = ChemicalIdentity("pbpa", "p-benzoyl-L-phenylalanine", "PBF", ("pbpa", "bpa", "pbf"))
ABU = ChemicalIdentity("abu", "L-alpha-aminobutyric acid", "ABA", ("abu", "aba"))
AIB = ChemicalIdentity("aib", "alpha-aminoisobutyric acid", "AIB", ("aib",))
PBF_SHA256 = "e24ce736f55499833298c0afb54b91ce0f583f48f6e335892cb6b047cb8d931b"
PBF_SOURCE = "https://files.rcsb.org/ligands/view/PBF.cif"
PBF_INCHIKEY = "TVIDEEHSOPHZBR-AWEZNQCLSA-N"
BACKBONE = ("N", "CA", "C", "O", "OXT")
PBPA_SIDECHAIN = tuple(sorted(("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "CN1", "ON2",
                               "CT", "CI1", "CI2", "CK1", "CK2", "CL")))
PBPA_TORSIONS = {
    "chi1": ("N", "CA", "CB", "CG"),
    "chi2": ("CA", "CB", "CG", "CD1"),
    "tau1": ("CE1", "CZ", "CN1", "ON2"),
    "tau2": ("ON2", "CN1", "CT", "CI1"),
}


def resolve_ncaa(value: str) -> ChemicalIdentity:
    """Normalize a supported alias, retaining raw user input at the caller."""
    for identity in (PAZF, PBPA, ABU, AIB):
        if value.lower() in identity.aliases:
            return identity
    raise ValueError("RANA currently supports pAzF / AzF / 4II, pBpA / Bpa / PBF, Abu / ABA, and experimental AIB.")


def atom_names(mol: Chem.Mol) -> dict[str, int]:
    """Resolve CCD names independently for each molecule, regardless of order."""
    names = [a.GetProp("ccd_atom_id") for a in mol.GetAtoms()]
    if len(names) != len(set(names)):
        raise ValueError("Duplicate CCD atom names")
    return {name: i for i, name in enumerate(names)}


def pazf_atom_names(mol: Chem.Mol) -> dict[str, int]:
    """Describe, and verify, the legacy SMILES order without rebuilding pAzF."""
    names = ("N", "CA", "CB", "CG", "CD1", "CE1", "CZ", "NZ1", "NZ2", "NZ3", "CE2", "CD2", "C", "O", "OXT")
    elements = "NCCCCCCNNNCCCOO"
    if [a.GetSymbol() for a in list(mol.GetAtoms())[:15]] != list(elements):
        raise ValueError("Unexpected legacy pAzF atom order")
    return dict(zip(names, range(15)))


@lru_cache(maxsize=1)
def _pbf_template() -> Chem.Mol:
    """Load the pinned official free-amino-acid CCD from the installed package."""
    content = files("ncaa_site_rec").joinpath("data/ncaa/PBF.cif").read_bytes()
    if hashlib.sha256(content).hexdigest() != PBF_SHA256:
        raise ValueError("PBF resource hash mismatch")
    ccd = MMCIF2Dict(StringIO(content.decode("utf-8")))
    rw = Chem.RWMol()
    for name, element, charge in zip(ccd["_chem_comp_atom.atom_id"], ccd["_chem_comp_atom.type_symbol"], ccd["_chem_comp_atom.charge"]):
        atom = Chem.Atom(element)
        atom.SetFormalCharge(int(charge))
        atom.SetNoImplicit(True)
        atom.SetProp("ccd_atom_id", name)
        rw.AddAtom(atom)
    lookup = atom_names(rw)
    orders = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE}
    for a, b, order in zip(ccd["_chem_comp_bond.atom_id_1"], ccd["_chem_comp_bond.atom_id_2"], ccd["_chem_comp_bond.value_order"]):
        rw.AddBond(lookup[a], lookup[b], orders[order])
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    conf = Chem.Conformer(mol.GetNumAtoms())
    coordinates = np.array([ccd[f"_chem_comp_atom.pdbx_model_Cartn_{axis}_ideal"] for axis in "xyz"], dtype=float).T
    for i, point in enumerate(coordinates):
        conf.SetAtomPosition(i, point)
    mol.AddConformer(conf)
    Chem.AssignAtomChiralTagsFromStructure(mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    if mol.GetAtomWithIdx(lookup["CA"]).GetProp("_CIPCode") != "S" or Chem.MolToInchiKey(mol) != PBF_INCHIKEY:
        raise ValueError("PBF stereochemical identity mismatch")
    heavy = {a.GetProp("ccd_atom_id") for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
    if heavy != set(BACKBONE) | set(PBPA_SIDECHAIN):
        raise ValueError("PBF sidechain/backbone atom partition mismatch")
    return mol


def load_pbf_template() -> Chem.Mol:
    """Return an independent molecule; callers cannot mutate the cached template."""
    return Chem.Mol(_pbf_template())


def pbf_provenance() -> dict:
    """Describe the bundled template and its name mapping, not peptide coordinates."""
    return {"ccd": "PBF", "source": PBF_SOURCE, "modified_date": "2024-09-27",
            "retrieved_date": "2026-11-01", "sha256": PBF_SHA256, "inchikey": PBF_INCHIKEY,
            "representation": "neutral free-amino-acid CCD ideal coordinates",
            "atom_name_to_index": atom_names(load_pbf_template()),
            "backbone_heavy": list(BACKBONE), "sidechain_heavy": list(PBPA_SIDECHAIN)}
