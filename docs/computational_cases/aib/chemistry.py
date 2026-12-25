"""Research-only declaration for the AIB CCD chemical component."""

from pathlib import Path

from rdkit import Chem

from ncaa_site_rec.features.ccd_template import (
    CcdSource,
    PolymerConnection,
    ResidueTemplate,
    load_ccd_template,
)
from ncaa_site_rec.features.chemistry import ChemicalIdentity

AIB_CHEMISTRY = ResidueTemplate(
    source=CcdSource(
        identity=ChemicalIdentity("aib", "alpha-aminoisobutyric acid", "AIB", ("aib",)),
        resource="AIB.cif",
        source_url="https://files.rcsb.org/ligands/view/AIB.cif",
        retrieved_date="2026-12-24",
        modified_date="2024-09-27",
        sha256="13312008b6e9737a3e20a4a51a0089b97ab4ad9827d9569c759a7848e02400aa",
        inchikey="FUOOLUPWFVMBKG-UHFFFAOYSA-N",
    ),
    backbone_heavy=("N", "CA", "C", "O"),
    terminal_heavy=("OXT",),
    sidechain_heavy=("CB1", "CB2"),
    anchors=("N", "CA", "C"),
    n_connection=PolymerConnection("N", ("H2",)),
    c_connection=PolymerConnection("C", ("OXT", "HXT")),
    attachments=(("CA", "CB1"), ("CA", "CB2")),
    stereochemistry=(("CA", "achiral"),),
    sidechain_permutations=(("CB1", "CB2"), ("CB2", "CB1")),
)


def load_aib_template() -> Chem.Mol:
    """Load an independent molecule from the pinned research fixture."""
    resource = Path(__file__).with_name(AIB_CHEMISTRY.source.resource)
    return load_ccd_template(AIB_CHEMISTRY, resource.read_bytes())
