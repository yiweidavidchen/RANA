"""Public Abu integration checks against the existing fixed-structure scorer."""
import json

import numpy as np
import pandas as pd
import pytest

from ncaa_site_rec.cli import main
from ncaa_site_rec.features import aba_scoring
from ncaa_site_rec.features.aba import ABA_TEMPLATE
from ncaa_site_rec.features.site_scan import scan_sites
from ncaa_site_rec.io.run_metadata import sha256_file
from ncaa_site_rec.io.structure import pdb_to_atom_table


def write_pdb(path, residues):
    lines = []
    for number, code, offset, missing in residues:
        positions = {
            "N": (offset, 4., 0.), "CA": (offset, 0., 0.), "C": (offset + 4., 0., 0.),
        }
        for name, (x, y, z) in positions.items():
            if name != missing:
                lines.append(
                    f"ATOM  {len(lines) + 1:5d} {name:^4s} ALA A{number:4d}{code:1s}   "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 20.00          {name[0]:>2s}\n"
                )
    path.write_text("".join(lines) + "END\n", encoding="ascii")
    return path


def run_rank(pdb, output, *options, alias="ABA"):
    return main(["rank", "--pdb", str(pdb), "--ncaa", alias, "--output", str(output), *options])


@pytest.mark.parametrize("requested,resolution,count", [
    (None, "fine", 36), ("coarse", "coarse", 12), ("fine", "fine", 36), ("reference", "reference", 360),
])
def test_abu_public_grid_and_metadata_match_internal_scoring(tmp_path, requested, resolution, count):
    # Include an oxygen contact to exercise nonzero sterics as well as zero-minimum ties.
    pdb = write_pdb(tmp_path / "site.pdb", [(20, "A", 0, None)])
    text = pdb.read_text(encoding="ascii")
    pdb.write_text(text.replace("END", "ATOM      4  O   ALA A  20A     -2.000  -2.000   0.000  1.00 20.00           O\nEND"),
                   encoding="ascii")
    output = tmp_path / "result.csv"
    options = [] if requested is None else ["--sampling", requested]
    assert run_rank(pdb, output, "--seed", "123", *options) == 0
    frame = pd.read_csv(output, float_precision="round_trip")
    row = frame.iloc[0]
    internal, states, library = aba_scoring.scan_aba_sites(pdb_to_atom_table(pdb), "A", resolution)
    assert row.status == "scored" and row.classification_status == "not_configured"
    assert row.residue_number == 20 and row.insertion_code == "A"
    assert row.n_conformers_expected == row.n_conformers_scored == count
    assert row.candidate_tier == "not_classified" and pd.isna(row.low_clash_fraction)
    for column in ("min_steric_score", "mean_steric_score", "median_steric_score",
                   "best_conformer_id", "steric_rank"):
        assert row[column] == internal.iloc[0][column]
    assert json.loads(row.rotamer_scores) == states.steric_score.tolist()
    assert json.loads(row.conformer_ids.replace("'", '"')) == [state.id for state in library]
    assert row.sasa_abs > 0 and row.rsa > 0 and row.ca_neighbors_8a == 0

    meta = json.loads(output.with_suffix(".metadata.json").read_text())
    assert meta["configuration"]["ncaa_canonical"] == "abu"
    assert meta["configuration"]["ncaa_input"] == "ABA" and meta["configuration"]["ccd"] == "ABA"
    assert meta["configuration"]["seed"] == 123
    assert meta["sampling"]["resolution"] == resolution and not meta["sampling"]["seed_used"]
    assert meta["sampling"]["expected_count"] == count
    assert meta["sampling"]["n_conformers_scored_observed"] == [count]
    assert meta["sampling"]["conformer_order"] == [
        {"id": state.id, "angles_deg": {"chi1": state.chi1_deg}} for state in library
    ]
    assert meta["template"]["sha256"] == ABA_TEMPLATE.sha256
    assert len(meta["template"]["coordinate_sha256"]) == len(meta["sampling"]["coordinate_sha256"]) == 64
    assert meta["scoring"]["scored_atoms"] == ["CB", "CG"]
    assert meta["scoring"]["pair_exclusions"] == ["CB to target N", "CB to target C"]
    assert meta["scoring"]["internal_filter"] == aba_scoring.INTERNAL_FILTER
    assert meta["classification_policy"]["status"] == "not_configured"
    assert meta["input"]["pdb_sha256"] == sha256_file(pdb)
    assert meta["output"]["csv_sha256"] == sha256_file(output)


def test_abu_seed_does_not_change_public_scores_or_tie_ranks(tmp_path):
    pdb = write_pdb(tmp_path / "sites.pdb", [(20, "", 0, None), (21, "", 30, None)])
    one, two = tmp_path / "one.csv", tmp_path / "two.csv"
    assert run_rank(pdb, one, "--sampling", "coarse", "--seed", "1", alias="aBu") == 0
    assert run_rank(pdb, two, "--sampling", "coarse", "--seed", "42") == 0
    assert one.read_bytes() == two.read_bytes()
    frame = pd.read_csv(one)
    assert frame.min_steric_score.tolist() == [0., 0.]
    assert frame.steric_rank.tolist() == [1., 1.]
    assert frame.best_conformer_id.tolist() == ["ABA-000", "ABA-000"]


def test_abu_withholds_failed_and_incomplete_site_results(tmp_path, monkeypatch):
    pdb = write_pdb(tmp_path / "sites.pdb", [(20, "", 0, "N"), (21, "", 30, None)])
    output = tmp_path / "result.csv"
    original = aba_scoring.compute_steric_score
    calls = 0

    def one_invalid(overlaps):
        nonlocal calls
        calls += 1
        return np.nan if calls == 2 else original(overlaps)

    monkeypatch.setattr(aba_scoring, "compute_steric_score", one_invalid)
    assert run_rank(pdb, output, "--sampling", "coarse") == 1
    frame = pd.read_csv(output)
    assert frame.status.tolist() == ["failed", "incomplete"]
    assert frame.n_conformers_expected.tolist() == [12, 12]
    assert frame.n_conformers_scored.tolist() == [0, 11]
    assert frame.classification_status.tolist() == ["not_scored", "not_scored"]
    assert frame[["min_steric_score", "mean_steric_score", "median_steric_score",
                  "steric_rank", "best_conformer_id", "rotamer_scores"]].isna().all().all()
    meta = json.loads(output.with_suffix(".metadata.json").read_text())
    assert meta["results"]["status_counts"] == {"failed": 1, "incomplete": 1}


@pytest.mark.parametrize("option,value", [("--low-clash-threshold", "10"), ("--favorable-fraction", "0.5")])
def test_abu_rejects_explicit_classification_options(tmp_path, option, value):
    output = tmp_path / "out.csv"
    with pytest.raises(SystemExit, match="Abu is unclassified"):
        run_rank(tmp_path / "unused.pdb", output, option, value)
    assert not output.exists()


def test_public_scan_honors_candidate_residue_selection(tmp_path):
    pdb = write_pdb(tmp_path / "sites.pdb", [(20, "", 0, None), (21, "", 30, None)])
    atoms = pdb_to_atom_table(pdb)
    selected = scan_sites(atoms, ncaa="aba", candidate_residues=[21])
    assert selected.residue_number.tolist() == [21]
    assert selected.n_conformers_expected.tolist() == [36]
    assert scan_sites(atoms, ncaa="abu", candidate_residues=[]).empty
