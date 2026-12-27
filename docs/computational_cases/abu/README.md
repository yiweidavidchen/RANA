# Abu geometry studies

Abu has an ethyl side chain with one modeled torsion, χ1. The 12-, 36-,
and 360-state grids vary angular resolution while holding the template
and target geometry fixed. The public default is 36 states. The studies
below separately examine sampling resolution, agreement with deposited
atoms, and sensitivity to the input backbone.

## Sampling sensitivity in T4 lysozyme

The 1L63 chain A scan completed all 162 sites at each resolution. All three
grids shared the same ten top-ranked sites. The top-20 lists shared 19 sites
for coarse versus fine, 20 for fine versus reference, and 19 for coarse versus
reference. Spearman ρ was **0.988396**, **0.998546**, and **0.981819**,
respectively. These correlations use the full-precision site minima, assign
average ranks to exact ties, and correlate those ranks. Top lists use the
inclusive minimum-rank cutoff from the screening output.

The global agreement leaves room for large changes at individual sites. Pro143
moved from rank 110 to 22 between the coarse and reference grids as its sampled
minimum dropped from 0.064224 to 0.004165 Å². The median site minimum moved from
0.03165 to 0.03062 to 0.03041 Å² across the three grids. Two sites had exact-zero
minima at every resolution. These are resolution effects on a fixed structure.

## Reconstruction on observed BPTI backbones

The 1.70 Å deposits 1YLC and 1YLD are related synthetic BPTI analogues bound to
S195A rat trypsin. Each has polymer ABA at B5, B30, B51, and B55. The 1YLD
analogue also carries K26P and A27D. All eight ABA sites have unit occupancy,
blank alternate and insertion identifiers, and the atoms needed for
reconstruction. Each entry has one deposited model with 223 trypsin residues
(chain A) and 56 BPTI residues (chain B). The mutation annotation uses the
shorthand ABU for residues recorded in the chemical and polymer tables as
CCD ABA. The study reports a B14–B38 disulfide in both analogues. The 1YLC
connection table omits it, and the deposited sulfur atoms are 2.027 Å apart.
The reconstruction uses the coordinates as deposited.
[Primary study](https://pubmed.ncbi.nlm.nih.gov/18054043/) ·
[1YLC](https://www.rcsb.org/structure/1YLC) · [1YLD](https://www.rcsb.org/structure/1YLD)

The validation reader retains both protein chains and the other ABA residues.
It selects one alternate conformation per residue by highest mean occupancy,
breaks exact occupancy ties by lexical alternate identifier, and retains
compatible blank records. These deposits required no alternate selection.
The same protein environment and pair exclusions score the deposited and
sampled CB/CG coordinates. Reconstruction holds the observed N, CA, and C
fixed. RMSD compares the two named heavy atoms directly in the deposited frame.

| States | Median best-geometric RMSD (Å) | Median RMSD of minimum-overlap pose (Å) |
| --- | ---: | ---: |
| 12 | 0.142940 | 0.211414 |
| 36 | 0.090447 | 0.286972 |
| 360 | 0.072164 | 0.248120 |

Finer grids improved geometric coverage across the eight observations. On the
360-state grid, the closest poses were 0.052–0.110 Å from the deposited side
chains and ranked 3–58 by overlap. Each minimum was unique within 1e-10 Å²
and had 6–9 consecutive samples within 0.01 Å². At 1YLD B5 and B55, the observed
side chains had lower overlap than every sampled pose. The closest sampled
geometry and the sampled overlap minimum answer different questions.

## Canonical and native reference structures

The four corresponding positions in canonical [1YKT](https://www.rcsb.org/structure/1YKT)
are cysteines with matching author and label numbers. Each canonical placement
replaces one side chain and retains its deposited disulfide partner, including
sulfur. The partners for B5, B30, B51, and B55 are B55, B51, B30, and B5,
respectively. The model holds the backbone and environment fixed and omits
disulfide remodeling. Positional comparisons align N, CA, and C by a
least-squares proper rotation and translation. CB and CG are held out of the fit.

| States | Best geometry RMSD, canonical / native (Å) | Minimum-overlap RMSD, canonical / native (Å) | Median paired increase in minimum overlap (Å²) |
| --- | ---: | ---: | ---: |
| 12 | 0.148586 / 0.142940 | 0.419589 / 0.211414 | 0.855307 |
| 36 | 0.094779 / 0.090447 | 0.508193 / 0.286972 | 0.856348 |
| 360 | 0.073009 / 0.072164 | 0.558629 / 0.248120 | 0.856700 |

Each column summarizes eight paired observations. At 1° spacing, the canonical
B30 grid included poses within 0.062 and 0.072 Å of the two deposited side chains.
Its overlap minimum was at +54° χ1, compared with −81° and −75° on the analogue
backbones. The N/CA/C alignment residuals were 0.002–0.022 Å. Minimum overlap
increased by 0.552–1.092 Å² across the eight canonical/native pairs. Canonical
near-minimum plateaus contained 6–7 states at the same 0.01 Å² margin used
above, compared with 6–9 in the native runs.

The overlap differences reflect the complete deposited context, including
changes in neighboring residue identities and coordinates. The 5 Å local
shell recorded by the comparison is descriptive and places no cutoff on
scoring. These related, trypsin-bound constructs provide observations about
coverage and reference sensitivity. They do not constitute independent tests
of mutation success.

## Reproduce the studies

The tracked [evidence summary](evidence.json) contains input URLs and SHA-256
digests, recorded software and source revisions, output hash inventories,
sampling statistics, and selected per-site results. Get the byte-matching
1L63 PDB and the three mmCIFs linked there. Put 1L63 in `data/raw/1L63.pdb`
and name the mmCIFs `1YKT.cif`, `1YLC.cif`, and `1YLD.cif` under
`data/raw/m84_bpti/`. Run from the repository root with fresh output directories.
The runners check the input hashes before scanning. The canonical comparison
also verifies the native outputs before pairing.

```powershell
python -B -m docs.computational_cases.abu.run_1l63 --pdb data/raw/1L63.pdb --output data/processed/m83_abu_1l63
python -B -m docs.computational_cases.abu.run_bpti --output data/processed/m84_bpti_reconstruction
python -B -m docs.computational_cases.abu.run_wt_bpti --output data/processed/m85_wt_bpti
```

The full local CSVs and their manifests and provenance records live in ignored
`data/processed/`. Use a fresh path to write a summary from those outputs.

```powershell
python -B -m docs.computational_cases.abu.summarize_m8 --output data/processed/abu_evidence_review.json
```

For output contents and replay boundaries, see the
[reproducibility guide](../../reproducibility/index.md).
