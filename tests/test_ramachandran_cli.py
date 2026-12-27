"""PDB connectivity and optional descriptive plot export contracts."""

import builtins
import csv
import hashlib
import json

import pytest

from ncaa_site_rec.cli import main
from ncaa_site_rec.io.peptide_pdb import read_pdb_backbone


def backbone_lines(*, missing_ca=False, break_after_center=False):
    atoms = [
        ("C", 3, " ", (0., 1.3, 0.)),
        ("N", 20, "B", (0., 0., 0.)),
        ("CA", 20, "B", (1., 0., 0.)),
        ("C", 20, "B", (1., 0., 1.5)),
        ("N", 41, " ", (1., 1.3, 1.5)),
    ]
    lines = []
    for chain in ("A","B"):
        for atom, number, code, (x,y,z) in atoms:
            if missing_ca and chain == "A" and atom == "CA":
                continue
            if break_after_center and chain == "A" and number == 41:
                lines.append("TER")
            lines.append(f"ATOM  {len(lines)+1:5d} {atom:^4} GLY {chain}{number:4d}{code}   "
                         f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {atom[0]:>2}")
        lines.append("TER")
    return lines


def test_measured_sign_identity_and_missingness():
    text = "\n".join(backbone_lines(missing_ca=True))
    result = read_pdb_backbone(text)
    assert result.model == 1 and result.verified_links == 4
    first, second = (row for row in result.rows if row["residue_number"] == 20)
    assert (first["chain"], first["insertion_code"]) == ("A","B")
    assert (first["phi_status"], first["psi_status"]) == ("missing_atom","missing_atom")
    assert not first["plotted"]
    assert (second["chain"], second["insertion_code"]) == ("B","B")
    assert (second["phi_deg"], second["psi_deg"]) == (90., -90.)
    assert second["plotted"]


def test_ter_and_model_serial_prevent_false_links():
    first = "\n".join(backbone_lines(break_after_center=True))
    second = "\n".join(backbone_lines())
    models = f"MODEL        7\n{first}\nENDMDL\nMODEL       12\n{second}\nENDMDL\n"
    model = read_pdb_backbone(models)
    row = next(row for row in model.rows if row["residue_number"] == 20)
    assert model.model == 7
    assert row["phi_deg"] == 90. and row["psi_status"] == "chain_break"
    assert read_pdb_backbone(models, 12).verified_links == 4
    with pytest.raises(ValueError, match="unavailable"):
        read_pdb_backbone(models, 1)


def test_alternate_backbone_selection_and_distance_break():
    records = backbone_lines()
    ca = records[2]
    records[2:3] = [
        ca[:16] + "B" + ca[17:30] + f"{9.:8.3f}" + ca[38:54] + "  0.50" + ca[60:],
        ca[:16] + "A" + ca[17:54] + "  0.50" + ca[60:],
    ]
    row = read_pdb_backbone("\n".join(records)).rows[1]
    assert row["altloc"] == "A" and row["phi_deg"] == 90.
    # Shift only the next N outside the bond-distance window without inserting TER.
    next_n = records[5]
    records[5] = next_n[:38] + f"{9.:8.3f}" + next_n[46:]
    row = read_pdb_backbone("\n".join(records)).rows[1]
    assert row["psi_status"] == "chain_break" and row["outgoing_link_status"] == "distance_outside_window"


def test_rama_full_export(tmp_path):
    pytest.importorskip("matplotlib")
    pdb = tmp_path/"observed.pdb"
    pdb.write_text("\n".join(backbone_lines()), encoding="ascii")
    prefix = tmp_path/"angles"
    assert main(["rama", "--pdb", str(pdb), "--output", str(prefix),
                 "--zoom", "80", "100", "-100", "-80", "--png"]) == 0
    with prefix.with_suffix(".csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    points = [row for row in rows if row["plotted"] == "True"]
    assert [(row["chain"], row["residue_number"], row["insertion_code"], row["phi_deg"], row["psi_deg"])
            for row in points] == [("A","20","B","90.0","-90.0"),("B","20","B","90.0","-90.0")]
    metadata = json.loads(prefix.with_suffix(".metadata.json").read_text(encoding="utf-8"))
    assert metadata["global_bounds"] == [-180,180,-180,180]
    assert metadata["zoom_bounds"] == [80,100,-100,-80]
    assert metadata["n_zoom"] == metadata["n_plotted"] == 2 and metadata["n_unplottable"] == 4
    for name, expected in metadata["outputs_sha256"].items():
        assert hashlib.sha256((tmp_path/name).read_bytes()).hexdigest() == expected
    assert "Magnified region" in prefix.with_suffix(".svg").read_text(encoding="utf-8")


def test_windows_and_optional_dependency_fail_cleanly(tmp_path, monkeypatch):
    pdb = tmp_path/"observed.pdb"
    pdb.write_text("\n".join(backbone_lines()), encoding="ascii")
    prefix = tmp_path/"missing"
    args = ["rama","--pdb",str(pdb),"--output",str(prefix)]
    with pytest.raises(SystemExit, match="increasing phi and psi bounds"):
        main([*args,"--zoom","181","190","-100","0"])
    real_import = builtins.__import__
    def without_plotting(name, *a, **kw):
        if name.startswith("matplotlib"):
            raise ImportError("matplotlib absent")
        return real_import(name, *a, **kw)
    monkeypatch.setattr(builtins,"__import__",without_plotting)
    with pytest.raises(SystemExit, match=r"\[case-figures\]"):
        main(args)
    assert not prefix.with_suffix(".svg").exists()
