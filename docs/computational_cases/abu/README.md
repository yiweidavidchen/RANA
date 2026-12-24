# Abu geometry studies

These research entry points use the pinned ABA template and the existing 12,
36, and 360 state grids. Public Abu screening uses `rana rank --ncaa abu` and defaults to the fine grid.

## M8.3 T4 lysozyme sampling sensitivity

The independent analysis of the archived 1L63 chain A results found Spearman
correlations of 0.988401 (coarse/fine), 0.998547 (fine/reference), and 0.981828
(coarse/reference). Top-10 membership matched in all three comparisons. Top-20
overlap was 19, 20, and 19 sites, respectively. Direct calculation from the
saved score columns with average ranks for exact ties gives 0.988396, 0.998546,
and 0.981819, respectively. Both summaries support the same interpretation.

Global rank correlation and top-list overlap can stay high while individual site
ranks move substantially. The largest coarse-to-reference move was Pro143,
from rank 110 to 22, with the sampled minimum decreasing from 0.064224 to
0.004165 Å². This observation describes steric sensitivity to grid spacing on
the fixed reference. It supplies no experimental evidence about mutational
tolerance and prompted no change to the grid, scoring, or ranking policy.

## M8.4 BPTI native-backbone reconstruction

The deposited 1.70 Å X-ray structures all contain a 223-residue S195A rat
trypsin chain (label and author A) and a 56-residue BPTI chain (label and author
B). Every deposited protein residue has coordinate records, and each entry has
one deposited model. 1YKT contains the canonical BPTI control and supplies
provenance only. The two related synthetic analogues contain polymer ABA at
B5, B30, B51, and B55. 1YLD also carries K26P and A27D. The mutation text uses
the shorthand ABU, while the chemical and polymer records identify CCD ABA
as L-peptide linking. The eight ABA sites have blank insertion/alternate
identifiers, unit occupancy, and the five atoms required for reconstruction.
The trypsin insertion codes are retained. [Study](https://pubmed.ncbi.nlm.nih.gov/18054043/) ·
[1YKT](https://www.rcsb.org/structure/1YKT) · [1YLC](https://www.rcsb.org/structure/1YLC) ·
[1YLD](https://www.rcsb.org/structure/1YLD)

The 1YLC connection table omits the B14–B38 disulfide described by the study.
The 1YLC deposited Sγ coordinates are 2.027 Å apart. The analysis uses the
deposited coordinates and retains the reported connection-table discrepancy.
The CB exclusion rule does not use that disulfide annotation.

The reader recognizes polymer membership through the label chain, entity,
sequence, and chemical-component records. It retains both deposited protein
chains and other ABA residues as context and removes water and nonpolymer
components. The residue-wide altloc rule selects the highest mean occupancy
among labeled atom records, breaking exact ties by lexical altloc ID and
retaining compatible blank records. No residue required altloc selection in
these deposits. The observed target CB and CG remain available for comparison.
Observed and sampled CB/CG scores use the same environment, excluding the
original target side chain and CA and masking CB contacts only with the target
N and C.

From the repository root, run with the pinned mmCIFs in `data/raw/m84_bpti/`
and a fresh output directory.

```powershell
python -B -m docs.computational_cases.abu.run_bpti --output data/processed/m84_bpti_reconstruction
```

The manifest records source files, hashes, retrieval date, author and label
identities, observed coordinates, and selection decisions. `sites.csv`
reports separate nearest-angle, nearest-geometry, and minimum-overlap results.
`conformers.csv` gives the score and geometric deviations of every sampled
state. `run.json` records grid order, software and source versions, policies,
and output hashes. RMSD uses the two named heavy atoms in the deposited frame
with no coordinate fit. Steric ranks are within a site and grid, with exact
ties sharing the minimum rank. The 0.01 Å² margin describes near-minimum
plateaus and does not enter ranking or classification.

All eight sites completed at every resolution. Reference-grid nearest-geometry
RMSD ranged from 0.052 to 0.110 Å, while minimum-overlap RMSD ranged from 0.082
to 0.369 Å. Each reference-grid minimum was unique at the 1e-10 Å² numerical
tolerance, with 6–9 consecutive states within 0.01 Å². The best geometric
matches ranked 3–58 by overlap. At 1YLD B5 and B55, the observed geometry
scored below even the best sampled conformer. These results distinguish
coverage on an observed native backbone from overlap-based conformer
selection. The structures are related multi-mutants bound to trypsin, and the
overlap score describes repulsive geometry. This analysis makes no WT-backbone
mutation prediction or experimental performance claim.

## M8.5 canonical-backbone sensitivity

The four mapped 1YKT sites are Cys B5, B30, B51, and B55, with matching label
and author numbers and blank insertion codes in both Abu analogues. The
deposited disulfide partners are B55, B51, B30, and B5, respectively. The
runner places Abu individually, removes only the target side chain, and keeps
each partner's original coordinates, including sulfur. This is a fixed
single-site environment with no disulfide remodeling or protein relaxation.

From the repository root, use the three pinned M8.4 files and the archived
native results with a fresh output directory.

```powershell
python -B -m docs.computational_cases.abu.run_wt_bpti --output data/processed/m85_wt_bpti
```

The runner verifies the deposited files and archived M8.4 output hashes before
pairing. Canonical conformer scores are evaluated in the original 1YKT frame.
Positional comparisons apply a proper-rotation least-squares fit of canonical
N, CA, and C to the same native atoms. CB and CG are held out of the fit.
The mapping manifest records both identities, the transformation, the retained
partner, and changes in the 5 Å neighborhood around target CA. The neighborhood
is descriptive and does not restrict the scoring environment.

| Grid | Best geometry RMSD, canonical / native (Å) | Minimum-overlap RMSD, canonical / native (Å) | Median paired minimum score increase (Å²) |
| --- | ---: | ---: | ---: |
| 12 states | 0.148586 / 0.142940 | 0.419589 / 0.211414 | 0.855307 |
| 36 states | 0.094779 / 0.090447 | 0.508193 / 0.286972 | 0.856348 |
| 360 states | 0.073009 / 0.072164 | 0.558629 / 0.248120 | 0.856700 |

RMSDs are medians across the eight paired observations. Canonical best-geometric
coverage improves across grids, while the overlap-selected pose can move farther
from the deposited side chain. At 1° spacing, the canonical minimum at B30 is
+54°, versus −81° and −75° on the native 1YLC and 1YLD backbones. The canonical
B30 grid still contains states within 0.062 and 0.072 Å of the respective
deposited CB/CG coordinates after backbone alignment.

The N/CA/C alignment residuals are 0.002–0.022 Å, while paired reference-grid
minimum scores increase by 0.552–1.092 Å² in the canonical environment.
Canonical near-minimum plateaus contain 6–7 states, compared with 6–9 in the
native deposits, using the same descriptive 0.01 Å² margin. The surrounding
residue identities and coordinates differ between constructs, including the
identity or neighborhood membership of each canonical disulfide partner.
These differences describe sensitivity to the complete deposited context.
They do not isolate the effect of backbone geometry or supply independent
mutation-success measurements.

`canonical_sites.csv` and `canonical_conformers.csv` retain the four single-site
runs separately from the native results. `paired_sites.csv` and
`paired_conformers.csv` link the canonical and archived native measurements
by residue, grid, and conformer ID. `mapping_manifest.json` records the
crosswalk and local environment. `run.json` records input, source, and output
hashes plus software and policy provenance.
