# RANA

**Residue Assessment for Noncanonical Amino Acids**

RANA compares how amino acid substitutions fit a supplied protein structure.
It places side-chain heavy atoms on a fixed backbone, scores geometric overlap
with the surrounding protein, and reports solvent exposure and packing at the
original site. Scores describe the supplied coordinates and sampled geometries.

| Amino acid | CCD | Heavy-atom states per complete site |
| --- | --- | --- |
| pAzF (p-azido-L-phenylalanine) | [4II](https://www.rcsb.org/ligand/4II) | 12 Phe-like proxy states |
| pBpA (p-benzoyl-L-phenylalanine) | [PBF](ncaa_site_rec/data/ncaa/PBF_NOTICE.md) | 48 coarse (default) or 384 fine |
| Abu (L-alpha-aminobutyric acid) | [ABA](ncaa_site_rec/data/ncaa/ABA_NOTICE.md) | 12 coarse, 36 fine (default) or 360 reference |
| AIB (alpha-aminoisobutyric acid), experimental | [AIB](ncaa_site_rec/data/ncaa/AIB_NOTICE.md) | One fixed placement of both methyl groups |

## Quick start

Install from a source checkout using Python 3.10 or later, preferably in a
virtual environment.

```bash
python -m pip install .
```

With a local copy of [1L63](https://www.rcsb.org/structure/1L63) at
`data/raw/1L63.pdb`, run any of these commands. The
[examples](docs/examples.md) give the download command and input hash.

```bash
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa pazf --output data/processed/1l63-pazf.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa pbpa --output data/processed/1l63-pbpa.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa abu --output data/processed/1l63-abu.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa aib --output data/processed/1l63-aib.csv
```

`rank` uses standard amino acids in the first PDB model. All supplied protein
chains contribute to the steric environment, so an isolated chain and an
assembly can give different scores for the same site. Read the CSV's `status`
and `reason` before interpreting ranks. Its JSON sidecar identifies the input,
parameters, chemistry, software and output hashes.

The steric score sums squared heavy-atom overlaps in Å². Complete sites with
the same minimum share the lower rank. pAzF supplies default geometric tiers.
pBpA requires explicit thresholds for tier assignment. Abu and experimental
AIB report overlap ranks without tiers. Optional functional-site distances
describe the supplied structure and leave ranks unchanged.
[Scoring and output conventions](docs/design.md)

## Plot observed backbone angles

```bash
python -m pip install ".[case-figures]"
rana rama --pdb data/raw/1L63.pdb --output data/processed/1l63-backbone --zoom -105 -35 -80 0 --png
```

`rama` measures φ and ψ from the input coordinates and writes an SVG, a CSV
with residue identities and unavailable-angle diagnostics, and a JSON sidecar.
The zoom and PNG are optional. Plotting is independent of screening and uses no
Matplotlib dependency during ranking. [Input and angle conventions](docs/ramachandran.md)

## Evidence and limits

- In the AIB reconstruction case, 1FEV A:4 differed from its deposited methyl
  positions by 0.799 Å RMSD after allowing methyl-label exchange. The source of
  that discrepancy is unresolved. The 12 sites in two related 1JOH chains had
  RMSDs of 0.023–0.179 Å. The RNase S comparison has no construct-matched
  canonical reference. [AIB reconstruction study](docs/computational_cases/aib/M9.5.md)
- In the 1L63 pBpA study, the coarse and fine scans each scored 162 sites.
  The fine grid changed 149 steric ranks, and the inclusive top-10 lists
  shared nine sites. The coarse 7RSA scan scored 124 sites. [pBpA study](docs/computational_cases/pbpa/README.md)
- The three Abu grids agreed on the 1L63 top ten, while Pro143 moved from rank
  110 to 22. The BPTI cases distinguish geometric coverage from selection by
  overlap on native and canonical backbones. [Abu studies](docs/computational_cases/abu/README.md)
- Earlier pAzF studies cover reference sensitivity (19 of 162 common T4
  lysozyme sites changed tier), literature comparisons at selected sites, and
  a 445-site BglB screen. [T4 lysozyme](docs/structure_sensitivity/t4l/README.md) · [Literature pilots](docs/benchmarks/reading_guide.md) · [BglB](docs/computational_cases/bglb/README.md)

<a id="roadmap"></a>

A geometry that can be placed can still disagree with a deposited structure
or overlap nearby atoms. The single AIB state, `AIB-000`, represents one
fixed placement model. Neither finite state counts nor a plot of observed
angles establishes empirical conformational preference. RANA keeps the
protein fixed and omits waters, ligands, and explicit hydrogen and deuterium
from overlap. The results provide no cross-chemistry calibration or predictions
of folding, stability, or translational incorporation. RANA's long-term scope
is chemical, conformational and structural compatibility in protein
environments, independently of the experimental route used for substitution.

[Reproducible examples](docs/examples.md) · [Reproducibility guide](docs/reproducibility/index.md) · [v0.3.0 draft release notes](docs/releases/v0.3.0.md) · [v0.2.0 release notes](docs/releases/v0.2.0.md)
