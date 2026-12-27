# Plot observed backbone angles

```bash
python -m pip install ".[case-figures]"
rana rama --pdb data/raw/1L63.pdb --output data/processed/1l63-backbone
rana rama --pdb data/raw/1L63.pdb --output data/processed/1l63-backbone-detail --model 1 --zoom -105 -35 -80 0 --png
```

Use the [verified 1L63 input](examples.md#public-inputs) for these examples.
The command plots φ and ψ in the supplied PDB, independently of substitution
placement, overlap or ranking. The figure describes observed geometry.

## How residue links are assigned

Input is an uncompressed PDB (`.pdb` or `.ent`). `--model` selects the
deposited MODEL serial. The default is the first model in file order, or 1
for a file without MODEL records. ATOM records are admitted in polymer
order. HETATM residues qualify with a matching MODRES declaration to a
standard amino acid. The reader records author chain, signed residue
number, insertion code, name and file-order segment. It rejects duplicate
noncontiguous residue keys or ambiguous residue names in a segment.

The reader considers finite positive occupancy backbone atoms. Within each
residue it chooses the nonblank alternate label with the highest mean
backbone occupancy, using lexical order for exact ties. Blank records
can supply shared atoms.

Consecutive admitted records in the same model, chain and TER segment are
linked when the selected C-to-next-N distance is 1.10–1.65 Å, inclusive.
A numbering gap or insertion code alone does not determine a link. TER,
chain changes, missing or ambiguous endpoints and distances outside the
window prevent bridging. A terminal diagnostic describes the deposited
segment boundary. mmCIF and cyclic links across segment boundaries are
outside the command's supported input.

## Read the outputs

The CSV retains every admitted residue, including those with unavailable
angles. φ is C(previous)–N–CA–C and ψ is N–CA–C–N(next), in degrees on
[−180°, 180°). The SVG global axes run from −180° to 180°. An optional zoom
uses `PHI_MIN PHI_MAX PSI_MIN PSI_MAX` and marks the region on the global
view. Only complete angle pairs are plotted, at their actual coordinates.
Site IDs are available in the CSV so dense points can share the display
without text collisions. `--png` adds a 300 DPI preview. The JSON sidecar
records the input and output hashes, model, linkage and altloc policies,
display bounds, and counts.

Observed angles on a single structure provide no estimated population,
empirical preference, or free-energy surface.
