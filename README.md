# RANA

**Residue Assessment for Noncanonical Amino Acids**

Structure-based geometric screening of candidate protein sites for noncanonical amino acid substitution.

## Introduction

RANA scores sampled side-chain conformations against a fixed protein
structure. Solvent exposure and local packing describe the original site.
Together these measurements help choose which substitutions to investigate.
RANA's long-term scope is the chemical, conformational, and structural
compatibility of amino acid substitutions in protein environments, regardless
of how the substitutions are introduced experimentally.

## Supported noncanonical amino acids

| ncAA | PDB Chemical Component Dictionary (CCD) ID | Side-chain chemistry | Conformations scored per complete site |
| --- | --- | --- | --- |
| **pAzF** (p-azido-L-phenylalanine) | [`4II`](https://www.rcsb.org/ligand/4II) | Phenyl ring with a para azide | 12 |
| **pBpA** (p-benzoyl-L-phenylalanine) | [`PBF`](https://www.rcsb.org/ligand/PBF) | Benzophenone group | 48 unique states in `coarse` (default), 384 in `fine` |
| **Abu** (L-alpha-aminobutyric acid) | [`ABA`](ncaa_site_rec/data/ncaa/ABA_NOTICE.md) | Ethyl side chain | 12 in `coarse`, 36 in `fine` (default), 360 in `reference` |
| **Experimental AIB** (alpha-aminoisobutyric acid) | [`AIB`](ncaa_site_rec/data/ncaa/AIB_NOTICE.md) | Two methyl groups on Cα | One fixed heavy-atom state |

pBpA uses a bundled, pinned PBF template. Its versioned grid retains the coarse
conformations unchanged in the fine set, and both sets use the same χ1 sampling.
See the [template source and attribution](ncaa_site_rec/data/ncaa/PBF_NOTICE.md).

## How RANA works

```mermaid
flowchart TD
    PDB["Protein PDB and target chain"] --> Features["Structural features: SASA, RSA and Cα packing"]
    PDB --> Sterics["Conformation screening against the fixed protein"]
    NCAA["Selected ncAA and conformer library"] --> Sterics
    Features --> Ranks["Steric rank and additional ranks when defined"]
    Sterics --> Ranks
    Ranks --> Output["Residue CSV and run metadata"]
```

RANA uses the first PDB model and screens standard residues in the target chain.
The protein chains retained in the input define the surrounding environment.
An isolated chain and an assembly can therefore give different results for the
same site. Supply the assembly you want to screen and include the neighboring
chains that matter to the question.

For each site, RANA calculates solvent-accessible surface area (SASA), relative
solvent accessibility (RSA), and the number of other Cα atoms within 8 Å. RSA
normalizes SASA by a reference area for the input residue type. To evaluate a
substitution, RANA places one sampled side chain at a time on the target
backbone. The backbone and surrounding protein stay fixed. Each conformation
gets a steric overlap score in Å².

```math
S = \sum_{(i,j)\in\mathcal{P}} \left[\max\left(0, r_i + r_j - d_{ij}\right)\right]^2
```

Here $r_i$ and $r_j$ are the element-specific van der Waals radii, and $d_{ij}$
is the distance between the two atoms. The set $\mathcal{P}$ contains only the
scored pairs of sampled side-chain and protein-environment heavy atoms. Pairs
excluded by the scoring rules contribute nothing.

## Installation

RANA requires Python 3.10 or later. Install from the repository root,
preferably in an activated virtual environment.

```bash
git clone https://github.com/yiweidavidchen/RANA.git
cd RANA
python -m pip install .
```

The package declares NumPy, pandas, Biopython and RDKit as dependencies.
For editable installation and tests, see the [developer setup](docs/examples.md#environment).

## Quick start

Download the [1L63 T4 lysozyme structure](https://www.rcsb.org/structure/1L63)
from the RCSB Protein Data Bank.

```bash
mkdir -p data/raw
curl -fL https://files.rcsb.org/download/1L63.pdb -o data/raw/1L63.pdb
```

Screen chain A using the same input.

```bash
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa pazf --seed 42 --output data/processed/t4l_pazf_ranked.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa pbpa --sampling coarse --output data/processed/t4l_pbpa_coarse.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa abu --output data/processed/t4l_abu_fine.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa aib --output data/processed/t4l_aib.csv
```

For pBpA, set `--sampling fine` to use the larger grid. Abu accepts the
aliases `abu` and `ABA` case-insensitively. Its deterministic χ1 grid uses
30°, 10°, or 1° spacing for `coarse`, `fine`, or `reference`, respectively.
The seed leaves the grid unchanged. Reference provides higher-resolution
geometric sampling.

Experimental AIB uses one CA-centered rigid placement of both methyl groups.
It is seed-independent and rejects sampling grids and classification options.
Its CSV reports complete-site overlap ranks and diagnostic rows for failed
or incomplete evaluations. [AIB screening and its limitations](docs/experimental_aib.md)

The optional `rana rama` command exports observed peptide backbone angles
from a PDB in a separate CSV and SVG, with a zoom panel and PNG available
on request. [Backbone visualization input and output](docs/ramachandran.md)

To add functional-distance annotations, pass chain-qualified IDs such as
`--functional-residues A:11,A:20` to add minimum Cα distances. The IDs are
syntax examples, and the annotated residues must have Cα coordinates in
the target chain. Those distances provide context and leave ranks and tiers
unchanged.

## Understanding the output

`rana rank` writes a CSV and a corresponding `.metadata.json` file. Rows in the
CSV stay in chain, author residue-number and insertion-code order. The JSON
records input and output hashes, the ncAA identity, sampling settings and
software provenance.

| Output | How to read it |
| --- | --- |
| `min_steric_score` and `steric_rank` | The minimum is the overlap penalty of the best-fitting sampled conformation. Smaller penalties rank ahead of larger ones. The CSV also reports mean and median overlap. |
| `rsa` and `rsa_rank` | Higher RSA indicates greater relative solvent exposure in the input structure and ranks ahead of lower RSA. |
| `low_clash_fraction` and `rotamer_robustness_rank` | When a cutoff is set, the fraction counts scored conformations at or below it, divided by the size of the complete sampled set. A larger fraction ranks ahead of a smaller one. |

RANA reports independent ranks without combining them into a single score.
Ties share the minimum rank. Geometric tiers use
the steric minimum and low-clash fraction. Check `status` and `reason` before
interpreting ranks.

**pAzF** defaults to a low-clash cutoff of **10.0 Å²** and a favorable fraction
of **0.5**. **pBpA** requires explicit classification settings:

| pBpA settings | Fraction and fraction rank | Geometric tier |
| --- | --- | --- |
| No cutoff or favorable fraction | Undefined; fields are blank | None |
| `--low-clash-threshold` only | Reported for complete scores | None |
| `--low-clash-threshold` and `--favorable-fraction` | Reported for complete scores | Reported |

The CLI rejects a pBpA favorable fraction supplied without a cutoff. Where
both criteria are defined, a site is `geometry_favorable` if its minimum is at
or below the cutoff and its fraction meets the favorable threshold. It is
`geometry_limited` if its minimum meets the cutoff but its fraction falls short,
and `geometry_unfavorable` if even the minimum exceeds the cutoff.

A fully scored pBpA site can have `status=scored` and
`candidate_tier=not_classified` because no complete tier policy was supplied.
Rows with `status=skipped` or `status=failed` carry a diagnostic and
`candidate_tier=not_evaluated`. If scoring stops short of the full pBpA
conformer set, the output retains the expected and actual counts and failure
details, without ranking the scored subset.

Abu remains unclassified and rejects `--low-clash-threshold` and
`--favorable-fraction`. Its site rank uses minimum overlap alone. Exact site
ties share the minimum rank, and the first minimum in the sampling order
determines the best conformer ID. SASA, RSA, and packing still describe the
input structure. Abu leaves the low-clash fraction and additional rank fields blank and
reports complete sites as `not_classified`. Failed and incomplete sites retain
conformer counts and diagnostics while leaving score summaries and ranks blank.

## Evaluation and computational examples

The literature pilots compare geometry with reported experimental endpoints.
Sampling and reference studies show which results depend on the grid or
structure. The rows below describe the scope of each case.

| Protein and reference | Use | What the record shows |
| --- | --- | --- |
| T4 lysozyme (1L63) | Literature retrospective pilot | Compared pAzF geometry with published changes in melting temperature at selected sites. [Pilot reading guide](docs/benchmarks/reading_guide.md) |
| T4 lysozyme (1L63, 1LW9, 219L) | Structure sensitivity | In the pAzF comparison across three references with the same sequence, 19 of 162 common sites changed geometric tier. [Structure sensitivity study](docs/structure_sensitivity/t4l/README.md) |
| T4 lysozyme (1L63) | Computational application and sampling sensitivity | pBpA coarse and fine each scored 162 sites. The fine grid changed 149 steric ranks, and the inclusive top-10 lists shared nine sites. [pBpA case](docs/computational_cases/pbpa/README.md) |
| T4 lysozyme and BPTI (1L63, 1YKT, 1YLC, 1YLD) | Abu sampling, reconstruction, and reference sensitivity | The 1L63 top-10 sets agreed across grids while Pro143 moved from rank 110 to 22. The BPTI studies distinguish geometric coverage from overlap-based selection on native and canonical backbones. [Abu studies](docs/computational_cases/abu/README.md) |
| Human ferritin light chain (2FG8) | Literature retrospective pilot and structural-environment comparison | Compared pAzF geometry with published fluorophore conjugation measurements at selected sites. A separate workflow reproduces the assembly and monomer scans from public coordinates. [Pilot reading guide](docs/benchmarks/reading_guide.md) · [2FG8 reproduction](docs/reproducibility/README.md) |
| β-Glucosidase B (BglB, 2O9P chain A) | Computational application | Screened 445 modeled sites for pAzF in an engineered apo reference, with functional annotations reported separately. [BglB case](docs/computational_cases/bglb/README.md) |
| Bovine pancreatic RNase A (7RSA) | Cross-protein smoke test | The pAzF run and the pBpA coarse run each scored all 124 sites. [pAzF examples](docs/examples.md) · [pBpA smoke test](docs/computational_cases/pbpa/README.md) |

![Coarse and fine pBpA conformations with the lowest sampled steric scores at 1L63 sites Y25 and K162](docs/computational_cases/pbpa/evidence/2026-11-01/local_environment.png)

*Coarse (left) and fine (right) sampled minima for pBpA at Y25 and K162 in
chain A of 1L63. Gray atoms show the local part of the fixed protein environment.
Red dashed lines mark selected scored overlaps. The panels show the lowest
scores found in each grid, not experimentally determined conformations.*

After Abu integration, all 83,544 conformer scores and 8,543,880 placement
coordinate values matched the frozen v0.1.0 release across seven legacy
scans. Those checks establish software equivalence for the tested inputs.
[Reproducibility and regression](docs/reproducibility/index.md)

## Limitations

- The calculation uses fixed coordinates. It does not relax the protein, rebuild
  missing residues, or reconstruct a biological assembly. Ligands and waters
  are excluded, and steric scoring omits explicit hydrogen and deuterium.
- A steric score is a geometric overlap penalty. It does not estimate a
  substitution free energy, and the finite conformer sets do not exhaust
  conformational space. A low-clash fraction counts sampled states and carries
  no physical probability weighting.
- Scores, fractions and tiers have no cross-ncAA calibration. RANA does not
  predict incorporation, expression, stability, function, labeling or
  photocrosslinking success. It does not score reactive-group accessibility
  independently, and functional distance annotations do not establish tolerance.

## Roadmap

The Abu template separates chemical identity, atom roles, and named torsions
from sampling and scoring. This provides a starting point for additional
residues. Future work will examine how local backbone geometry and different
substituent arrangements affect placement.

## Documentation

- [Design and implementation](docs/design.md) for the scoring policy, input
  handling, and interpretation of results.
- [Reproducible examples](docs/examples.md) for installation, public inputs and
  developer tests.
- [Retrospective evidence index](docs/benchmarks/README.md) for curated literature
  data and the scope of the pAzF pilots.
- [Reproducibility guide](docs/reproducibility/index.md) for public evidence,
  fresh runs, and historical replay requirements.
- [v0.2.0 release notes](docs/releases/v0.2.0.md).
- [M6 summary](docs/m6_summary.md) for the insertion-code fix, structure
  preparation and earlier computational studies.
