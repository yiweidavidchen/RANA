"""Research-only template for L-alpha-aminobutyric acid (CCD ABA)."""
from dataclasses import dataclass
from functools import lru_cache
import hashlib
from importlib.resources import files
from io import StringIO

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from rdkit import Chem

from .chemistry import ChemicalIdentity, atom_names


@dataclass(frozen=True)
class CcdTemplate:
    """Pinned CCD geometry and the named roles used by a template consumer."""

    identity: ChemicalIdentity
    resource: str
    source_url: str
    retrieved_date: str
    modified_date: str
    sha256: str
    inchikey: str
    ca_cip: str
    backbone_heavy: tuple[str, ...]
    terminal_heavy: tuple[str, ...]
    sidechain_heavy: tuple[str, ...]
    torsions: tuple[tuple[str, tuple[str, str, str, str]], ...] = ()


ABA_TEMPLATE = CcdTemplate(
    identity=ChemicalIdentity("abu", "L-alpha-aminobutyric acid", "ABA", ("abu", "aba")),
    resource="data/ncaa/ABA.cif",
    source_url="https://files.rcsb.org/ligands/view/ABA.cif",
    retrieved_date="2026-12-23",
    modified_date="2024-09-27",
    sha256="fedcc4731ca5612fbfe32beaf67eda57740aedd2452885a8078fd522a7d1ccb9",
    inchikey="QWCKQJZIFLGMSD-VKHMYHEASA-N",
    ca_cip="S",
    backbone_heavy=("N", "CA", "C", "O"),
    terminal_heavy=("OXT",),
    sidechain_heavy=("CB", "CG"),
    torsions=(("chi1", ("N", "CA", "CB", "CG")),),
)


@lru_cache(maxsize=1)
def _aba_template() -> Chem.Mol:
    """Build and verify the neutral free-amino-acid molecule from CCD ideal coordinates."""
    spec = ABA_TEMPLATE
    content = files("ncaa_site_rec").joinpath(spec.resource).read_bytes()
    if hashlib.sha256(content).hexdigest() != spec.sha256:
        raise ValueError("ABA resource hash mismatch")
    ccd = MMCIF2Dict(StringIO(content.decode("utf-8")))
    if ccd["_chem_comp.id"] != [spec.identity.ccd]:
        raise ValueError("ABA component identifier mismatch")

    builder = Chem.RWMol()
    atom_rows = zip(
        ccd["_chem_comp_atom.atom_id"],
        ccd["_chem_comp_atom.type_symbol"],
        ccd["_chem_comp_atom.charge"],
        strict=True,
    )
    for name, element, charge in atom_rows:
        atom = Chem.Atom(element)
        atom.SetFormalCharge(int(charge))
        atom.SetNoImplicit(True)
        atom.SetProp("ccd_atom_id", name)
        builder.AddAtom(atom)
    lookup = atom_names(builder)
    bond_types = {"SING": Chem.BondType.SINGLE, "DOUB": Chem.BondType.DOUBLE}
    bond_rows = zip(
        ccd["_chem_comp_bond.atom_id_1"],
        ccd["_chem_comp_bond.atom_id_2"],
        ccd["_chem_comp_bond.value_order"],
        strict=True,
    )
    for left, right, order in bond_rows:
        builder.AddBond(lookup[left], lookup[right], bond_types[order])
    mol = builder.GetMol()
    Chem.SanitizeMol(mol)

    coordinates = np.array([
        ccd[f"_chem_comp_atom.pdbx_model_Cartn_{axis}_ideal"] for axis in "xyz"
    ], dtype=float).T
    if coordinates.shape != (mol.GetNumAtoms(), 3) or not np.isfinite(coordinates).all():
        raise ValueError("Invalid ABA ideal coordinates")
    conformer = Chem.Conformer(mol.GetNumAtoms())
    for index, point in enumerate(coordinates):
        conformer.SetAtomPosition(index, point)
    mol.AddConformer(conformer)
    Chem.AssignAtomChiralTagsFromStructure(mol, replaceExistingTags=True)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)

    heavy = {atom.GetProp("ccd_atom_id") for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1}
    if heavy != set(spec.backbone_heavy + spec.terminal_heavy + spec.sidechain_heavy):
        raise ValueError("ABA heavy-atom partition mismatch")
    ca = mol.GetAtomWithIdx(lookup["CA"])
    if not ca.HasProp("_CIPCode") or ca.GetProp("_CIPCode") != spec.ca_cip:
        raise ValueError("ABA CA stereochemistry mismatch")
    if Chem.MolToInchiKey(mol) != spec.inchikey:
        raise ValueError("ABA chemical identity mismatch")
    return mol


def load_aba_template() -> Chem.Mol:
    """Return an independent copy of the verified free-amino-acid template."""
    return Chem.Mol(_aba_template())
