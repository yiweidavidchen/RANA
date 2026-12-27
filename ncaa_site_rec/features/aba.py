"""Pinned template for L-alpha-aminobutyric acid (CCD ABA)."""
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from typing import Literal

from rdkit import Chem

from .ccd_template import CcdSource, PolymerConnection, ResidueTemplate, load_ccd_template
from .chemistry import ABU


@dataclass(frozen=True)
class CcdTemplate(CcdSource):
    """Released ABA template fields consumed by sampling and run metadata."""

    ca_cip: Literal["R", "S"]
    backbone_heavy: tuple[str, ...]
    terminal_heavy: tuple[str, ...]
    sidechain_heavy: tuple[str, ...]
    torsions: tuple[tuple[str, tuple[str, str, str, str]], ...] = ()


ABA_TEMPLATE = CcdTemplate(
    identity=ABU,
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

ABA_CHEMISTRY = ResidueTemplate(
    source=ABA_TEMPLATE,
    backbone_heavy=ABA_TEMPLATE.backbone_heavy,
    terminal_heavy=ABA_TEMPLATE.terminal_heavy,
    sidechain_heavy=ABA_TEMPLATE.sidechain_heavy,
    anchors=("N", "CA", "C"),
    n_connection=PolymerConnection("N", ("H2",)),
    c_connection=PolymerConnection("C", ("OXT", "HXT")),
    attachments=(("CA", "CB"),),
    stereochemistry=(("CA", ABA_TEMPLATE.ca_cip),),
    sidechain_permutations=(ABA_TEMPLATE.sidechain_heavy,),
    torsions=ABA_TEMPLATE.torsions,
)


@lru_cache(maxsize=1)
def _aba_template() -> Chem.Mol:
    """Keep the verified reference molecule private to the ABA loader."""
    resource = files("ncaa_site_rec").joinpath(ABA_TEMPLATE.resource)
    return load_ccd_template(ABA_CHEMISTRY, resource.read_bytes())


def load_aba_template() -> Chem.Mol:
    """Return an independent copy of the verified free-amino-acid template."""
    return Chem.Mol(_aba_template())
