# RANA

RANA helps protein engineers and chemical biologists shortlist protein positions
for non-canonical amino acid (ncAA) substitution experiments. It screens how
well a proposed side chain fits a supplied protein structure and reports the
geometric evidence for each site.

RANA `0.1.0.dev0` supports **p-azido-L-phenylalanine (pAzF / AzF; CCD `4II`)**
and **p-benzoyl-L-phenylalanine (pBpA / Bpa; CCD `PBF`)**. pAzF carries an
azide handle; pBpA carries a benzophenone group.
The results describe accommodation in a fixed structure. They do not predict
incorporation efficiency, expression, stability, retained activity, labeling
or crosslinking efficiency.

## Input and screening

Provide a protein PDB file and the chain to screen. Residue identities retain
the input chain, author residue number and insertion code. The retained protein
chains define the surrounding structural environment, so an isolated chain and
a complete assembly can give different results. Input preparation must make that
choice explicit; the ranking command does not reconstruct missing residues or
a biological assembly automatically.

For each site, RANA:

- Computes solvent-accessible surface area (SASA), the area exposed to solvent,
  and relative SASA (RSA), normalized by a reference area for that residue type.
- Counts nearby Cα atoms as a measure of local packing.
- Samples 12 legacy states for pAzF, or 48 coarse / 384 fine unique pBpA
  conformations under a versioned finite geometric policy, and scores
  heavy-atom van der Waals overlaps with the retained protein environment.
- Reports minimum/mean/median overlap scores. A low-clash fraction counts
  sampled conformations meeting a configured cutoff; pBpA has no implicit cutoff.
- Provides separate steric, accessibility and rotamer-robustness ranks, together
  with heuristic geometric tiers when their policy is configured. Optional functional-residue annotations add
  distance features.

The protein backbone and surrounding coordinates remain fixed. The calculation
does not model structural relaxation or the energetic consequences of substitution.

## Examples and evidence

The M5 literature retrospective pilot and M6 are complete.
The [M6 summary](docs/m6_summary.md) connects the four deliveries and explains
their results, verification levels and remaining limits.
The M7 minimal pBpA implementation and finite computational cases are ready
for review; see the [1L63 application and 7RSA smoke test](docs/computational_cases/pbpa/README.md).

- [Quick start](#quick-start) and [reproducible examples](docs/examples.md):
  installation, public T4 lysozyme/RNase A inputs and example commands.
- [M5 reading guide](docs/benchmarks/reading_guide.md) and
  [benchmark evidence](docs/benchmarks/README.md): curated T4 lysozyme stability
  and ferritin conjugation observations, human image review and exploratory analysis.
- [2FG8 ferritin reproduction](docs/reproducibility/README.md): the verified
  profile for rebuilding assembly and monomer inputs from public coordinates.
- [T4 lysozyme structure sensitivity](docs/structure_sensitivity/t4l/README.md):
  how scores, tiers and rankings change across three references with the same sequence.
- [BglB pAzF computational case](docs/computational_cases/bglb/README.md):
  a single-reference application with functional annotations shown separately.

## Installation

RANA requires Python 3.10 or later.

```bash
git clone https://github.com/yiweidavidchen/RANA.git
cd RANA
python -m pip install -e .
```

The declared runtime dependencies are NumPy, pandas, Biopython, and RDKit;
the installation command installs them. See [reproducible examples](docs/examples.md)
for an isolated environment, both public structures, and recorded run results.

For development and testing:

```bash
python -m pip install -e ".[dev]"
# Download data/raw/1L63.pdb as shown below before running the full suite.
python -m pytest tests/ -q
```

## Quick start

Download a test protein structure from the RCSB Protein Data Bank:

```bash
mkdir -p data/raw
curl -L https://files.rcsb.org/download/1L63.pdb -o data/raw/1L63.pdb
```

Run the pAzF geometric screening:

```bash
rana rank \
  --pdb data/raw/1L63.pdb \
  --chain A \
  --ncaa pazf \
  --seed 42 \
  --output data/processed/t4l_pazf_ranked.csv
```

Optionally provide functional residues:

```bash
rana rank \
  --pdb data/raw/1L63.pdb \
  --chain A \
  --ncaa pazf \
  --functional-residues A:11,A:20 \
  --output data/processed/t4l_pazf_ranked.csv
```

The functional-residue IDs above are syntax examples, not validated catalytic-site annotations for this structure. These optional annotations must occur in the selected chain and have Cα coordinates. The legacy `--catalytic-residues` and `--binding-site-residues` options reject nonempty lists.

**Important:** Functional-residue annotations provide minimum Cα distance features only. They do not exclude residues or affect ranks or tiers.

## Output

### pBpA usage and optional classification

The installed package includes a pinned official PBF CCD template; no runtime
network access or exploratory output files are needed. For example:

```bash
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa pbpa --sampling coarse --output data/processed/t4l_pbpa_coarse.csv
```

`--ncaa Bpa` and `--ncaa PBF` are aliases. `--sampling fine` selects the nested
384-state set; the default is coarse (48 states). The
[finite case](docs/computational_cases/pbpa/README.md) records full-chain 1L63
coarse/fine runs and a 7RSA coarse smoke test, without classification thresholds.

For pBpA, omitting `--low-clash-threshold` leaves fraction and its rank empty;
minimum/mean/median, steric rank and RSA rank remain available after complete
scoring. Supplying only a cutoff additionally enables fraction and its rank.
Only an explicitly supplied cutoff **and** `--favorable-fraction` enable tiers.
Supplying a favorable fraction alone is rejected. No pBpA cutoff is recommended
or experimentally calibrated here; 10 A^2 / 0.5 remain legacy pAzF defaults only.

A completely scored pBpA site without a tier policy has `status=scored`,
`candidate_tier=not_classified`, and `classification_status=not_configured`.
Skipped/failed sites instead retain `not_evaluated`, `not_scored` and diagnostic
reasons. Incomplete conformer scoring exposes expected/actual counts and failure
IDs but no successful-subset aggregate, ordinary ranks or tiers. Environment-
clashing states remain in the fixed denominator. `best_conformer_id` and
`best_chi1/2`, `best_tau1/2` identify the first minimum in stable library order.

Policy `pbpa-fixed-grid-v1` enumerates 192/1,536 raw coarse/fine states, uses a
0.60 severe internal-overlap ratio and 0.05 A fixed-anchor symmetry RMSD tolerance,
and retains 48/384 states. Fine preserves coarse coordinates as its prefix.
Chi1 is not refined. This is a first geometric policy, not an optimal, energetic,
exhaustive or experimentally calibrated library; equal counts are not physical
probabilities. Internal and protein-overlap radii are recorded separately in
metadata. Raw scores, fractions and tiers are not calibrated across ncAAs.

### CSV and metadata

A successful ranking run produces two files:

```text
data/processed/t4l_pazf_ranked.csv
data/processed/t4l_pazf_ranked.metadata.json
```

The CSV retains each attempted residue, its structural features, steric scores,
rotamer statistics, ranks, tier and diagnostic status. Rows follow chain,
author residue number and insertion-code order. Failed or skipped rows retain
their diagnostic reason.

Lower minimum steric scores indicate less overlap among the sampled conformations.
Higher RSA indicates greater relative solvent exposure; a higher low-clash fraction
means more of the sampled conformations meet the cutoff. The three independent
ranks use minimum steric score in ascending order and RSA and low-clash fraction
in descending order. Tied sites share the minimum rank. There is no composite
score, and SASA, packing and functional distances do not determine the tiers.

The JSON sidecar records the input structure identity and SHA-256 hash, parameters,
output hash, available Git revision, source/dependency versions and run summary.
It also records raw ncAA input and canonical identity, template provenance,
sampling policy/counts, conformer order and named angles. Run from the repository
root for meaningful Git provenance. pAzF numerical behavior and CSV fields remain
compatible; the metadata schema is now 1.1.

### Screening tiers

| Tier | Interpretation |
|---|---|
| `geometry_favorable` | Low minimum steric overlap and sufficiently many low-clash rotamers |
| `geometry_limited` | At least one low-clash rotamer, but limited rotamer robustness |
| `geometry_unfavorable` | No rotamer meets the minimum-overlap threshold |
| `not_evaluated` | Geometric screening was skipped or failed |

Legacy pAzF default thresholds (pBpA requires explicit configuration):

- Low-clash steric score: ≤ 10.0 Å²
- Favorable low-clash rotamer fraction: ≥ 0.5

These thresholds are engineering heuristics, **not experimentally calibrated success probabilities**.

## Retrospective benchmark pilot (M5)

The M5 first delivery is complete; see the [benchmark evidence and pilot
index](docs/benchmarks/README.md) for curated T4 lysozyme stability and ferritin
conjugation records, human image review, exploratory comparisons and reproduction
instructions. These are small retrospective pilots. They do not establish
predictive accuracy or generalization. The M5 delivery reproduces analysis from
curated tables. The later [2FG8 workflow](docs/reproducibility/README.md) separately
verifies a specific structure-preparation-to-scan path; it does not make the
entire M5 literature workflow reproducible from raw sources.

## Computational smoke validation

The historical smoke runs exercised two experimental protein structures:

| Protein | PDB | Residues scored | Rotamers per site |
|---|---|---:|---:|
| T4 lysozyme | 1L63 | 162/162 | 12 |
| Bovine pancreatic RNase A | 7RSA | 124/124 | 12 |
| **Total** | | **286/286** | |

The earlier smoke-validation phase reported 85 passing tests. See
[Validation](docs/validation.md) for the independently rerun M4.6 results and
[examples](docs/examples.md) for reproducible commands and environment details.

These results demonstrate successful execution on two different protein structures. They do not establish predictive accuracy for ncAA incorporation or experimental protein function.

This section describes the historical computational smoke tests only. The
current literature-based retrospective pilot is documented in the
[M5 benchmark index](docs/benchmarks/README.md). Current insertion-code repair
checks are recorded separately in the [M6 validation summary](docs/m6_insertion_code_validation.md).

## Important limitations

- Protein structures are treated as fixed during site scoring.
- Steric overlap is a geometric heuristic, not a substitution free energy.
- Explicit hydrogen and deuterium atoms are excluded from steric scoring.
- Neither finite library exhausts possible side-chain conformations.
- The azide handle's chemical accessibility is not independently evaluated.
- Functional-site distances do not establish functional tolerance.
- Disulfide bonds and other structural constraints are not automatically incorporated into the recommendation tiers.
- Incorporation efficiency depends on the expression system, orthogonal translation machinery, and experimental conditions.
- The current thresholds have not been calibrated against experimental outcomes.

## Roadmap

| Stage | Scope |
|---|---|
| v0.1 development | pAzF structural features, geometric scanning, interpretable ranking, CLI, metadata |
| M4.4 | Cross-protein computational smoke validation |
| M4.6 | Repository documentation and reproducibility cleanup |
| M5 | First delivery complete: small retrospective literature pilots and exploratory baseline comparisons |
| M6 | Complete: insertion-code repair, pinned 2FG8 preparation/reproduction, same-background T4L sensitivity and the BglB computational case; see the [summary](docs/m6_summary.md) |
| M7 (ready for review) | Minimal pBpA production support, full-chain 1L63 coarse/fine case and 7RSA coarse smoke test complete; no experimental-performance validation |
| Later release planning | Future release criteria remain to be defined: validation evidence, independent datasets and packaging |
| Future research | Functional-group accessibility and stronger structural or energetic models |

## Status

**Research software under active development.**

RANA currently prioritizes sites based on geometric accommodation, not experimentally validated incorporation success. Interfaces, ranking heuristics, and scientific scope may evolve as additional evidence becomes available.

See [Design and implementation status](docs/design.md) for active code paths,
historical proposals, input handling, and future research boundaries.
