"""Validation-only mmCIF reader for the deposited BPTI/trypsin complexes."""
from collections import Counter
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
import pandas as pd

from ncaa_site_rec.features.site_scan import STANDARD_AMINO_ACIDS


def rows(cif, category, fields):
    """Read aligned mmCIF columns without discarding unrecognized row identities."""
    return zip(*(cif[f"_{category}.{field}"] for field in fields.split()), strict=True)


def blank(value):
    return "" if value in {".", "?"} else value


def select_residue_atoms(atoms):
    """Select one altloc by mean occupancy and keep compatible shared atoms."""
    labels = atoms.loc[atoms.altloc.ne("")]
    means = labels.groupby("altloc").occupancy.mean()
    ties = sorted(means.index[means.eq(means.max())])
    selected = ties[0] if ties else ""
    specific = labels.loc[labels.altloc.eq(selected)]
    shared = atoms.loc[atoms.altloc.eq("") & ~atoms.atom_name.isin(specific.atom_name)]
    retained = pd.concat([shared, specific]).sort_index()
    if retained.atom_name.duplicated().any():
        raise ValueError("Ambiguous duplicate atom names after residue altloc selection")
    return retained, {
        "selected_altloc": selected, "mean_altloc_occupancy": means.to_dict(),
        "occupancy_tie": ties if len(ties) > 1 else [],
    }


def read_bpti(path: Path):
    """Return the protein atom table, observed ABA targets, and deposited manifest."""
    return parse_bpti(MMCIF2Dict(str(path)))


def parse_bpti(cif):
    models = sorted(set(cif["_atom_site.pdbx_PDB_model_num"]))
    if len(models) != 1 or models[0] in {"?", "."}:
        raise ValueError(f"Primary model selection requires approval. Deposited models: {models}")
    entities = dict(rows(cif, "entity", "id pdbx_description"))
    proteins = {i for i, t in rows(cif, "entity_poly", "entity_id type") if t == "polypeptide(L)"}
    chains = {chain: entity for chain, entity in rows(cif, "struct_asym", "id entity_id")
              if entity in proteins}
    bpti = [chain for chain, entity in chains.items()
            if entities[entity].casefold() == "pancreatic trypsin inhibitor"]
    if len(bpti) != 1:
        raise ValueError(f"Ambiguous BPTI polymer chain: {bpti}")
    bpti_chain = bpti[0]
    sequence = list(rows(cif, "entity_poly_seq", "entity_id num mon_id"))
    monomers = {(e, i): name for e, i, name in sequence}
    if len(monomers) != len(sequence):
        raise ValueError("Ambiguous polymer sequence positions")
    aba_positions = {i for e, i, name in sequence if e == chains[bpti_chain] and name == "ABA"}
    if aba_positions:
        types = dict(rows(cif, "chem_comp", "id type"))
        if types.get("ABA", "").casefold() != "l-peptide linking":
            raise ValueError("Polymer ABA lacks L-peptide-linking annotation")
        mod_rows = rows(cif, "pdbx_struct_mod_residue",
                        "label_asym_id label_seq_id label_comp_id auth_asym_id auth_seq_id PDB_ins_code")
        annotated = {i: (auth, int(num), blank(ins)) for chain, i, name, auth, num, ins in mod_rows
                     if chain == bpti_chain and name == "ABA"}
        if annotated.keys() != aba_positions:
            raise ValueError("Modified-residue and BPTI polymer ABA annotations disagree")
    else:
        annotated = {}

    atoms, excluded = [], Counter()
    fields = ("label_asym_id label_entity_id label_seq_id label_comp_id auth_asym_id auth_seq_id "
              "pdbx_PDB_ins_code label_atom_id label_alt_id type_symbol occupancy Cartn_x Cartn_y Cartn_z")
    for label, entity, seq, name, auth, num, ins, atom, alt, el, occ, x, y, z in rows(cif, "atom_site", fields):
        if label not in chains:
            excluded[name] += 1
            continue
        if chains[label] != entity or monomers.get((entity, seq)) != name:
            raise ValueError(f"Conflicting polymer atom identity at {label}:{seq} {name}")
        if name not in STANDARD_AMINO_ACIDS and name != "ABA":
            raise ValueError(f"Unapproved nonstandard polymer monomer at {label}:{seq} {name}")
        if el.upper() in {"H", "D"}:
            excluded[el] += 1
            continue
        numeric = np.array([occ, x, y, z], dtype=float)
        if not np.isfinite(numeric).all() or not 0 <= numeric[0] <= 1:
            raise ValueError(f"Invalid atom occupancy or coordinates at {label}:{seq} {atom}")
        if numeric[0] == 0:
            excluded["zero_occupancy"] += 1
            continue
        atoms.append(dict(label_chain=label, label_sequence=int(seq), chain=auth, residue_number=int(num),
                          insertion_code=blank(ins), residue_name=name, atom_name=atom, altloc=blank(alt),
                          element=el.upper(), occupancy=numeric[0], x=numeric[1], y=numeric[2], z=numeric[3]))
    table = pd.DataFrame(atoms)
    selected, residues, targets = [], [], []
    used = set()
    observed = set()
    for (label, seq), group in table.groupby(["label_chain", "label_sequence"]):
        keys = group[["chain", "residue_number", "insertion_code", "residue_name"]].drop_duplicates()
        if len(keys) != 1:
            raise ValueError(f"Ambiguous auth residue identities at {label}:{seq}")
        record = keys.iloc[0].to_dict()
        auth_key = (record["chain"], record["residue_number"], record["insertion_code"])
        if auth_key in used:
            raise ValueError(f"Auth identity maps to multiple polymer residues: {auth_key}")
        used.add(auth_key)
        try:
            retained, decision = select_residue_atoms(group)
        except ValueError as exc:
            raise ValueError(f"{label}:{seq}: {exc}") from exc
        record.update(label_chain=label, label_sequence=int(seq), atom_count=len(retained), **decision)
        selected.append(retained)
        residues.append(record)
        if label == bpti_chain and str(seq) in annotated:
            if auth_key != annotated[str(seq)]:
                raise ValueError(f"ABA atom and modified-residue identity disagree at {label}:{seq}")
            observed.add(str(seq))
            target_atoms = retained.set_index("atom_name")
            missing = sorted({"N", "CA", "C", "CB", "CG"} - set(target_atoms.index))
            targets.append({
                **record, "missing_atoms": missing,
                "atoms": {n: {"xyz": r[["x", "y", "z"]].tolist(),
                              "occupancy": r.occupancy, "altloc": r.altloc}
                          for n, r in target_atoms.iterrows()},
            })
    for seq in sorted(annotated.keys() - observed, key=int):
        auth, number, ins = annotated[seq]
        targets.append(dict(label_chain=bpti_chain, label_sequence=int(seq), chain=auth,
                            residue_number=number, insertion_code=ins, residue_name="ABA",
                            atoms={}, missing_atoms=["C", "CA", "CB", "CG", "N"]))

    bpti_disulfides = [
        [int(i), int(j)] for kind, c1, i, c2, j in rows(
            cif, "struct_conn", "conn_type_id ptnr1_label_asym_id ptnr1_label_seq_id ptnr2_label_asym_id ptnr2_label_seq_id"
        ) if kind == "disulf" and c1 == c2 == bpti_chain
    ] if "_struct_conn.conn_type_id" in cif else []
    manifest = {
        "entry": cif["_entry.id"][0], "model": models[0],
        "method": cif["_exptl.method"][0], "resolution_angstrom": float(cif["_refine.ls_d_res_high"][0]),
        "r_work": float(cif["_refine.ls_R_factor_R_work"][0]),
        "r_free": float(cif["_refine.ls_R_factor_R_free"][0]),
        "citation_doi": cif["_citation.pdbx_database_id_DOI"][0],
        "revision_date": cif["_pdbx_audit_revision_history.revision_date"][-1],
        "bpti_label_chain": bpti_chain, "bpti_annotated_disulfides": bpti_disulfides,
        "polymer_chains": {
            c: {"entity_id": e, "description": entities[e],
                "mutation_annotation": dict(rows(cif, "entity", "id pdbx_mutation"))[e],
                "deposited_residues": sum(entity == e for entity, _, _ in sequence),
                "observed_residues": sum(r["label_chain"] == c for r in residues)}
            for c, e in chains.items()
        },
        "excluded_atom_records": dict(excluded), "observed_residues": residues,
        "aba_targets": sorted(targets, key=lambda t: t["label_sequence"]),
    }
    return pd.concat(selected, ignore_index=True), manifest
