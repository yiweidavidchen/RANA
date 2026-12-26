"""Synthetic checks for the M9.5 validation reader and report boundaries."""

import numpy as np
import pytest

from docs.computational_cases.aib import reconstruction
from docs.computational_cases.aib.chemistry import load_aib_template
from docs.computational_cases.aib.validation_reader import Archive, Atom, Position, read_structure, select_atoms
from ncaa_site_rec.features.backbone import describe_backbone


def write_cif(path, *, unsupported=False):
    out = [f"data_{path.stem}", f"_entry.id {path.stem}",
           "_entity_poly.entity_id 1", "_entity_poly.type 'polypeptide(L)'",
           "loop_", "_struct_asym.id", "_struct_asym.entity_id", "A 1", "L 2",
           "loop_", "_pdbx_audit_revision_history.major_revision",
           "_pdbx_audit_revision_history.minor_revision", "_pdbx_audit_revision_history.revision_date",
           "1 0 2000-01-01", "1 1 2024-10-16",
           "loop_", *("_pdbx_poly_seq_scheme." + key for key in
                      "asym_id entity_id seq_id mon_id pdb_seq_num pdb_strand_id pdb_ins_code".split()),
           "A 1 1 ALA 3 A .", "A 1 2 AIB 4 A B", "A 1 3 PRO 17 A .",
           "loop_", *("_atom_site." + key for key in
                      ("id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id label_entity_id "
                       "label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy auth_seq_id auth_asym_id "
                       "pdbx_PDB_model_num").split())]
    atom_rows = [
        "O O . AIB A 1 2 B 0 1 2 1 4 A 2",
        "C C . ALA A 1 1 ? 0 1.3 0 1 3 A 1",
        "N N . AIB A 1 2 B 0 0 0 1 4 A 1",
        "C CA . AIB A 1 2 B 1.5 0 0 1 4 A 1",
        "C C . AIB A 1 2 B 1.5 0 1.5 1 4 A 1",
        "O O . AIB A 1 2 B 2.5 0 2 1 4 A 1",
        "C CB1 A AIB A 1 2 B 1.5 -1.5 0 0.5 4 A 1",
        "C CB1 B AIB A 1 2 B 1.5 -1.6 0 0.5 4 A 1",
        "C CB2 . AIB A 1 2 B 1.5 1.5 0 1 4 A 1",
        "N N . PRO A 1 3 ? 1.5 1.3 1.5 1 17 A 1",
        "C CA . PRO A 1 3 ? 2.9 1.3 1.5 1 17 A 1",
        "C CB1 . AIB L 2 . B 0 0 0 1 4 A 1",
    ]
    if unsupported:
        atom_rows.append("SE SE . PRO A 1 3 ? 1 3 2 1 17 A 1")
    out.extend(f"{i} {row}" for i, row in enumerate(atom_rows, 1))
    path.write_text("\n".join(out) + "\n", encoding="ascii")
    return path


def test_reader_admits_modified_polymer_and_preserves_archive_identity(tmp_path):
    archive = read_structure(write_cif(tmp_path / "1FEV.cif"))
    target = archive.positions["A", 2]
    assert archive.model == 1 and archive.models == {1: 11, 2: 1}
    assert archive.revision == {"version": "1.1", "date": "2024-10-16"}
    assert (target.author_number, target.insertion, target.altloc) == (4, "B", "A")
    assert target.tied_altlocs == ("A", "B")
    assert target.selected["CB1"].occupancy_text == "0.5"
    assert archive.exclusions["outside_peptide_polymer:AIB"] == 1
    assert target.scorer_key() == ("A", 2, "")
    assert [b["status"] for b in archive.bonds] == ["verified", "verified"]
    angles = describe_backbone(*archive.backbone_records(), include_omega=True)[target.key(1)]
    assert (angles.phi.degrees, angles.psi.degrees) == (90, -90)


def test_invalid_selected_record_and_unresolved_links_remain_explicit(tmp_path):
    path = write_cif(tmp_path / "1FEV.cif")
    text = path.read_text().replace("1.5 1.3 1.5 1 17", "1.5 5 1.5 1 17").replace(
        "2.5 0 2 1 4", "2.5 0 2 ? 4")
    path.write_text(text)
    archive = read_structure(path)
    target = archive.positions["A", 2]
    assert "O" in target.issues and "O" not in target.selected
    assert archive.bonds[-1]["status"] == "chain_break"
    angles = describe_backbone(*archive.backbone_records())[target.key(1)]
    assert angles.psi.status == "chain_break" and angles.phi.status == "measured"


def test_selected_alternate_never_uses_another_nonblank_label():
    p = Position("A", "1", 1, "AIB", "A", 4, "")
    p.atoms = [
        Atom("1", "N", "N", "A", "0.8", (0, 0, 0)),
        Atom("2", "CA", "C", "B", "0.2", (1, 0, 0)),
        Atom("3", "C", "C", "", "1", (1, 0, 1)),
    ]
    select_atoms(p)
    assert set(p.selected) == {"N", "C"}
    assert p.excluded == {"2": "other_altloc"}


@pytest.mark.parametrize("unsupported", [False, True])
def test_geometry_and_overlap_eligibility_are_independent(tmp_path, unsupported):
    archive = read_structure(write_cif(tmp_path / "1FEV.cif", unsupported=unsupported))
    target = archive.positions["A", 2]
    case = dict(role="primary_native", **reconstruction._site_eligibility(archive, target))
    result = reconstruction.native_result(case, archive, archive.atom_table(),
                                           describe_backbone(*archive.backbone_records(), include_omega=True),
                                           load_aib_template())
    assert result["geometry"]["status"] == "complete"
    assert len(result["geometry"]["comparison"]["permutations"]) == 2
    assert result["backbone"]["phi"]["degrees"] == 90
    if unsupported:
        assert result["overlap"]["status"] == "unavailable"
        assert any("unsupported element SE" in s for s in result["overlap"]["environment_issues"])
        assert "SE" in set(archive.atom_table().element)
    else:
        assert result["overlap"]["status"] == "complete"
        assert result["overlap"]["modeled"]["eligible_internal_pairs"] == 0


def test_identity_conflict_rejected_before_scoring(tmp_path):
    path = write_cif(tmp_path / "1FEV.cif")
    path.write_text(path.read_text().replace("0 0 0 1 4 A 1", "0 0 0 1 4 Z 1"))
    with pytest.raises(ValueError, match="disagrees with peptide-sequence identity"):
        read_structure(path)


def rnase(entry, residue13):
    positions = {}
    for seq, comp in ((3, "THR"), (4, "AIB" if entry == "1FEV" else "ALA"), (5, "ALA"),
                      (13, residue13), (15, "SER"), (24, "ASN")):
        entity = "2" if seq >= 24 else "1"
        p = Position("A", entity, seq, comp, "A", seq, "")
        p.selected = {name: Atom(str(i), name, name[0], "", "1", xyz)
                      for i, (name, xyz) in enumerate(zip(("N", "CA", "C", "O", "CB1", "CB2"),
                          ((0,0,0),(1,0,0),(1,1,0),(1,1,1),(1,-1,0),(1,0,-1)), strict=True))}
        positions[p.slot] = p
    return Archive(entry, 1, {1: 1}, {}, {}, positions, {}, [], {}, [], {})


def test_canonical_priority_is_fixed_before_geometry_metrics():
    archives = {e: rnase(e, "MET") for e in reconstruction.CANONICAL}
    archives["1FEV"] = rnase("1FEV", "LEU")
    archives["1JOH"] = rnase("1JOH", "LEU")
    _, crosswalk = reconstruction.audit_cases(archives)
    assert crosswalk["primary_canonical"] is None
    assert all(c["selection"] == "exploratory" and c["sequence_differences"][0]["number"] == 13
               for c in crosswalk["candidates"])
    # Allow two eligible matches only after changing the synthetic construct evidence.
    for entry in ("1RNU", "2RNS"):
        archives[entry] = rnase(entry, "LEU")
    _, crosswalk = reconstruction.audit_cases(archives)
    assert crosswalk["primary_canonical"] == "1RNU"


def test_anchor_fit_is_proper_and_recovers_known_rigid_motion():
    x = dict(N=(0, 1, 0), CA=(0, 0, 0), C=(1, 0, 0))
    rotation = np.array([[0., 1, 0], [-1., 0, 0], [0., 0, 1]])
    y = {key: np.asarray(point) @ rotation + [3., 4., 5.] for key, point in x.items()}
    r, t, result = reconstruction.proper_fit(x, y)
    np.testing.assert_allclose(r, rotation, atol=1e-14)
    np.testing.assert_allclose(t, [3.,4.,5.], atol=1e-14)
    assert result["determinant"] == pytest.approx(1)
    assert result["anchor_rmsd_a"] < 1e-14


def test_sealed_manifest_tampering_blocks_measurement(tmp_path, monkeypatch):
    monkeypatch.setattr(reconstruction, "_source_hashes", lambda: {"foo": "sha"})
    for name in ("approved-protocol.md", "freeze.json", "retrieval.json"):
        (tmp_path / name).write_text("placeholder")
    monkeypatch.setattr(reconstruction, "_audit_content", lambda root: ({"fixtures": True}, {"primary_canonical": None}, {}))
    reconstruction.audit(tmp_path)
    reconstruction._checked_audit(tmp_path)
    (tmp_path / "canonical_crosswalk.json").write_text("{}")
    with pytest.raises(ValueError, match="Sealed evidence differs"):
        reconstruction.run(tmp_path)
    assert not (tmp_path / "results.json").exists()
