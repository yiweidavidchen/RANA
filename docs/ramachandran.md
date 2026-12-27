# Optional observed backbone visualization

Install the existing plotting extra and request the optional command.

```bash
python -m pip install ".[case-figures]"
rana rama --pdb input.pdb --output backbone
rana rama --pdb input.pdb --output backbone-detail --model 1 --zoom -80 -35 -65 -10 --png
```

The command accepts uncompressed PDB files with a `.pdb` or `.ent` suffix.
It uses the first MODEL block in file order unless `--model` specifies a
deposited serial. A file without MODEL records has implicit serial 1.
Recommended input is a peptide or protein with ATOM records in polymer
order and TER or chain transitions at segment boundaries. ATOM residues
are declared polymer by this input policy. HETATM residues qualify only
with a matching peptide MODRES declaration to a standard amino acid.
Other HETATM records, mmCIF and cyclic links across segment boundaries
are outside this interface.

Author chain, signed residue number, insertion code and residue name are
preserved. A file-order segment ordinal distinguishes repeated chain
identifiers across TER records. Noncontiguous repeats of a residue key
within one segment and ambiguous residue names are input errors. Only
backbone atoms with finite positive occupancy qualify. Nonblank altlocs
are selected per residue by greatest mean admitted backbone occupancy.
Exact ties choose the lexical label. Blank-altloc atoms are shared and
atoms from another nonblank altloc are never borrowed.

A peptide link requires adjacent admitted residue records in one
model and segment, and a selected C-to-next-N distance in the inclusive
1.10–1.65 Å interval. Author numbering identifies the positions. A
numbering gap or insertion code does not control adjacency. TER, chain
boundaries, missing or ambiguous endpoints and distances outside the
interval prevent bridging. Terminus labels describe ends of deposited
chain segments, without inferring undisplayed chemistry.

The CSV stores all observed residue identities and signed φ
(C(previous)–N–CA–C) and ψ (N–CA–C–N(next)) in degrees on
`[-180°, 180°)`. It includes per-angle and per-link status fields and blank
values for unavailable angles. The SVG global axes span −180° to 180°.
An optional second panel uses explicit `PHI_MIN PHI_MAX PSI_MIN PSI_MAX`
degree bounds and marks the window on the global panel. The figure
includes only observations with both angles. Points retain their exact
coordinates and may coincide. Site identifiers are in the CSV so that
annotation text stays clear of dense points and axes. Use `--png` for a
300 DPI preview. Metadata records input and output hashes, model, linkage
and altloc policies, display bounds and counts.

This visualization describes the deposited backbone of the input.
It operates independently from steric scoring and ranking. It provides
no conformational density, preference, or free-energy estimate.
