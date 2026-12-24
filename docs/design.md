# RANA design and implementation status

RANA screens fixed-structure geometric accommodation of pAzF, pBpA, and Abu.
The public CLI and tests specify the current implementation. Historical design
proposals are identified below. Experimental prediction of incorporation,
expression, retained function, stability, and labeling efficiency remains
unvalidated.

## Scientific scope

RANA's core scope is the chemical, conformational, and structural compatibility
of amino acid substitutions within protein environments, independently of the
experimental route used to introduce them. Cellular uptake, membrane transport,
metabolic availability, aminoacylation, translational incorporation efficiency,
and ncAA manufacturing are outside that scope.

Future work within this scope could examine additional structural constraints,
molecular interactions, energetics, and stability. v0.2.0 provides
fixed-structure geometric screening and site descriptors. It does not implement
those broader analyses.

## Implemented pipeline

For pAzF, `rana rank` retains `build_ranked_pazf_table` in
[`site_features.py`](../ncaa_site_rec/features/site_features.py):

```text
PDB first model, standard amino acids, all supplied protein chains
    -> residue identities and C-alpha packing
    -> selected-chain structural features and optional functional distances
    -> 12 pAzF rotamers per selected-chain site in the protein environment
    -> three independent ranks, geometric tiers, and diagnostics
    -> residue-ordered CSV and JSON run metadata
```

The pBpA and Abu branches use `build_ranked_table`, the shared structural-feature
builder, `scan_sites` and `rank_sites`. Their sampling and classification policies are
described below. There is no composite score, functional exclusion gate, structural veto, or
objective-specific scoring in this path. Rows are sorted in ascending order by
chain ID, residue number, and insertion code, matching `build_pazf_feature_table`.

### Inputs and structure handling

- Required CLI arguments: `--pdb`, `--ncaa`, and `--output`.
- Supported aliases are `pazf`/`azf`/`4ii`, `pbpa`/`bpa`/`pbf`, and `abu`/`aba` (case insensitive).
- The defaults are chain `A` and seed `42`. pAzF uses cutoff `10.0` and favorable fraction
  `0.5`. pBpA defaults to coarse and has neither classification parameter implicitly
  configured. Abu defaults to fine and remains unclassified.
  The pBpA and Abu grids are deterministic and ignore the seed.
- `--functional-residues A:11,A:20,A:10B` optionally supplies chain-qualified
  residue numbers with insertion codes. In `rank`, these must occur in the
  selected chain and have C-alpha coordinates; other-chain annotations are
  rejected because the distance table has already been filtered to that chain.
- Nonempty `--catalytic-residues` and `--binding-site-residues` lists are legacy
  placeholders rejected by the CLI. There is no user exclusion-list option.
- The parser uses the first PDB model and Biopython's selected alternate
  locations. Only standard amino-acid residues are retained. Waters, ligands,
  nonstandard residues, and their atoms do not contribute to the calculations.
  Supplied protein chains contribute to the environment; biological assemblies
  and crystal symmetry mates are not generated automatically.
- Sites missing N, CA, or C are retained as `skipped` with
  `incomplete_backbone`; handled site-scoring errors are retained as `failed`.
  Nonstandard residues are filtered upstream of the CLI scan, even though the
  lower-level scanner can mark them as skipped.

`rana inspect --pdb ... --output ...` exports structural features for all
retained chains, optionally with functional distances, without pAzF screening
or a metadata sidecar.

### Structural features

[`structural.py`](../ncaa_site_rec/features/structural.py) computes:

- WT residue SASA with Biopython Shrake-Rupley, 500 sampling points per atom.
  Only standard protein residues remain, but explicit H/D atoms are not removed
  by this SASA function. The heavy-atom-only policy below applies to sterics.
- RSA as observed SASA divided by the residue-specific Tien 2013 maximum ASA
  constants in `asa_reference.py`; it is not clipped to [0, 1].
- `ca_neighbors_8a`: other C-alpha atoms at distance strictly less than 8 Å,
  across all supplied protein chains. This is a count, not a normalized packing
  tolerance score.
- Optional `distance_to_functional_site_ca`: minimum C-alpha distance to the
  supplied annotations, including zero at an annotated residue. This feature
  does not alter ranks or tiers and does not establish functional tolerance.

### pAzF geometry and steric score

[`pazf.py`](../ncaa_site_rec/features/pazf.py) builds L-pAzF from its hard-coded
SMILES using RDKit ETKDGv3 and the supplied seed. The rotamer grid is the
Cartesian product:

```text
chi1 = -60, 60, 180 degrees
chi2 = -90, 0, 90, 180 degrees
3 x 4 = 12 equally counted conformers per successfully scored site
```

These are discrete Phe-like proxy states, not a validated pAzF energetic
rotamer library or a probability-weighted conformational ensemble. The seed
controls initial embedding, not random selection of the 12 angle pairs.
The side chain is placed using the target N/CA/C geometry and a constructed
CB, with rigid side-chain alignment and no protein relaxation.

The environment removes the target side chain and target CA, retains its
N/C/O/OXT, and includes other retained protein residues across chains.
Hydrogen and deuterium are removed from the steric environment. pAzF scoring
uses side-chain heavy atoms. The radius lookup supports C/N/O/S with radii
1.70/1.55/1.52/1.80 Å. Unsupported environment elements can cause site failures.
CB-to-target-N/C contacts are excluded from the overlap penalty using chain,
residue number and insertion code. M6 repaired the earlier omission of
`insertion_code` in the call from `score_pazf_site` to
`exclude_bonded_neighbor_overlaps`; the fix and identity-collision regressions
are current behavior. See the [repair evidence](m6_insertion_code_validation.md).
The M4.6 description of this defect as unresolved is historical.

```text
overlap(i,j) = max(0, radius(i) + radius(j) - distance(i,j))
steric_score = sum(overlap(i,j)^2) over included atom pairs
low_clash_fraction = count(rotamer score <= threshold) / 12
```

The score is a squared-distance overlap penalty (Å²), not an energy or a
substitution free energy. The scan reports all rotamer scores, their minimum,
mean and median, best sampled chi1/chi2, and low-clash fraction.

### Ranks and tiers

[`site_ranking.py`](../ncaa_site_rec/features/site_ranking.py) ranks scored
pAzF and pBpA sites by minimum steric score and RSA, with a separate low-clash
fraction rank when defined. Abu ranks sites by minimum steric score alone. Ties receive the minimum shared rank
(`1, 1, 3`, for example). Missing values remain unranked.

With threshold `T = 10.0` and favorable fraction `F = 0.5`:

- `geometry_favorable`: minimum score <= T and low-clash fraction >= F
  (at least 6 of 12 at defaults).
- `geometry_limited`: minimum score <= T and low-clash fraction < F.
- `geometry_unfavorable`: minimum score > T.
- `not_evaluated`: unscored or missing tier-defining values.

RSA, packing, and functional distances do not enter the tier rules. Glycine
and proline receive backbone caution flags without changing the tier. The
`reason` column describes scan diagnostics; `ranking_reason` explains tier
assignment. None of these tiers establishes experimental suitability.

### Output and reproducibility

The CSV preserves residue identity, features, ranks, tiers, and diagnostics.
The `.metadata.json` sidecar records input/output SHA-256 hashes, parameters
(including optional functional IDs), observed rotamer counts, status/tier
counts, and available Git revision and tracked-change status. Git lookup uses
the working directory; run from the repository root. The sidecar does not
record timestamps or every scientific constant. Schema 1.1 adds dependency and
source versions, normalized identity, template and sampling-policy provenance.
See [reproducible examples](examples.md) for a separate environment record.

After producing artifacts, `rank` exits 1 if no site was scored; it exits 0
with a warning if some sites failed and at least one scored. Earlier input or
feature-building errors may stop before artifacts are produced.

## Historical proposals and inactive scaffolding

Earlier design notes described a broader safe-incorporation recommender.
Those proposals are retained here as historical context, not current behavior:

- Catalytic/binding annotations as required inputs, a 6 Å functional exclusion
  zone, structural vetoes, and user-defined exclusions.
- A weighted geometric-mean compatibility score using accessibility, rotamer
  compatibility, packing tolerance, and load-bearing risk. Proposed weights
  0.30/0.35/0.25/0.10 were hypotheses; they were never implemented in the active
  pipeline or fitted to experimental evidence.
- `recommended`, `conditional`, and `avoid` tiers, confidence downgrades,
  minimum heavy-atom functional distances, and energetic refinement.
- Rich `NCAA`/`Structure`/`CandidateSite` schemas as the main pipeline interface.

`models.py` and `scoring/rank.py` retain dataclass scaffolding and a separate
functional-gate function with unit tests. They are not called by `rana rank`.
The latter's `score_site` returns a placeholder 0.0 for ungated sites.
`features/ddg.py` returns a not-run stability record; `load_bearing.py` returns
None; `structural.compute_pazf_steric_proxy` raises `NotImplementedError`.
The pAzF YAML contains pending identity/geometry fields and is not loaded by
the active conformer generator. It is not a runtime parameter file.
Presence of these modules does not mean these features are implemented.

## M7 production policy: pBpA

pBpA is p-benzoyl-L-phenylalanine, CCD PBF. The
[official CCD](https://files.rcsb.org/ligands/view/PBF.cif) defines a neutral
free-amino-acid template with CA stereochemistry S and InChIKey
`TVIDEEHSOPHZBR-AWEZNQCLSA-N`. `chemistry.py` loads the pinned official CIF
from package resources and verifies its hash and identity. Atom IDs survive
sanitization; each molecule resolves its own name-to-index mapping. No runtime
network or probe output is used. `pbpa.py` caches the fixed geometry sets across
sites. The earlier exploratory probe built the atom/bond
graph while retaining CCD atom IDs. Independent reordering of either comparator
input preserves the fixed-anchor symmetry metric. The subsequent finite probe
enumerated 1,536 states and checked six structurally preselected 1L63 sites. This is
limited software/geometry feasibility evidence, not a conformational library,
energy validation or experimental performance result. The probe is outside
production modules and the formal test suite.

Active named torsions (ordered A-B-C-D, signed around B to C) are:

- chi1: N-CA-CB-CG; chi2: CA-CB-CG-CD1.
- tau1: CE1-CZ-CN1-ON2; tau2: ON2-CN1-CT-CI1.

Named angles have a 360-degree period. The proximal-ring symmetry can couple
chi2 and tau1; a 180-degree tau1 change alone is not a geometric duplicate.
Deduplication compares sidechain-heavy coordinates under chirality-aware
graph automorphisms that fix backbone anchors, without a separate rigid-body
alignment of each conformer. Free-template N/CA/C/O/OXT and terminal hydrogens
are not additional protein sidechain scoring atoms. Protein placement uses
target N/CA/C and a constructed CB with template bond length/angles and chirality;
template terminal contacts do not determine sidechain validity. Gly/Pro retain
backbone caution flags, not functional safety judgments. Missing or degenerate
backbones retain diagnostic rows.

Policy `pbpa-fixed-grid-v1` uses chi1 = {-60, 60, 180}, chi2 = {-90, 0, 90, 180},
and each tau = {-135, -45, 45, 135} degrees: 192 raw combinations. A nested
comparison adds chi2 = {-135, -45, 45, 135} and each tau = {-180, -90, 0, 90},
giving 1,536 raw combinations. These are raw counts before internal
filtering and symmetry deduplication, not counts of accepted unique states.
The installed generator enumerates either grid. The coarse grid
spans both signs and half-turn sectors without imposing coplanarity on both
aryl-carbonyl bonds; the refinement explicitly checks planar and perpendicular
settings. No energetic preference or population is assigned to these states.
Refinement retains coarse representatives first and appends new unique
states in a stable order, preserving an actually nested coordinate set.

All nine combinations of internal ratio {0.55, 0.60, 0.65} and deduplication
tolerance {0.02, 0.05, 0.10 A} produced identical state classifications and
representative mappings: 192/0/144/48 coarse and 1,536/0/1,152/384 fine
(raw/internal-rejected/duplicate/retained). The coarse coordinate set is an
exact unchanged prefix of the fine set. The minimum internal ratio was 0.766962
for CE2-CI1 (2.607672 A, graph distance 4). Internal screening uses RDKit
PeriodicTable.GetRvdw-derived fixed values: C/N/O/S = 1.70/1.60/1.55/1.80 A, whereas production
RANA overlap scoring uses 1.70/1.55/1.52/1.80 A. These are separate recorded
policies, not interchangeable radius tables. The adopted first-version values
are 0.60 and 0.05 A; they are not claimed optimal or experimentally calibrated.
No broader parameter search was performed.

Before pBpA scoring, WT RSA strata and packing extrema selected A:Y161, Y25,
M1, Y24, K162 and Q122 from fixed-hash 1L63. All 384 retained fine states at
each site preserved target N/CA/C, S chirality, template CA-CB length/angles,
and requested chi1/chi2. Proper rotation/translation preserved placement and
overlap scores numerically. Only 15 sidechain-heavy atoms were added for
scoring; target backbone contacts were handled by the existing full-identity
CB-N/C exclusion boundary. No cutoff, fraction, ranks or tiers were produced.
Five site minima decreased with refinement; one was unchanged. Chi1 was not
refined, so neither this result nor the unchanged internal-filter sensitivity
establishes conformational convergence, coverage or energetic plausibility.

Before protein scoring, the cached ordered unique set is fixed; raw, rejected,
duplicate and retained candidates are recorded separately in metadata. Internal
sidechain-heavy pairs with graph distance >2 are rejected strictly below 0.60.
Fixed-anchor symmetry deduplication retains the first representative within
0.05 A. There is no runtime arbitrary-grid or algorithm configuration. Environment-clashing
states remain in the denominator. Scoring failures are distinct from internal
invalidity and must not silently reduce the denominator; an incomplete site
must not acquire an ordinary fraction/rank/tier. Increasing the sample set can
lower the minimum score even without adequate conformational coverage.

pBpA does not inherit pAzF's 10 A^2 / 0.5 policy implicitly. Without an explicit
cutoff, low-clash fraction and its rank are undefined; no automatic tiers are
assigned. Complete sites still receive minimum/mean/median, steric rank and RSA
rank. A cutoff alone enables fraction and its independent rank; tiers require
both cutoff and favorable fraction. A favorable fraction alone is rejected.
Scored but unclassified rows use `candidate_tier=not_classified` and
`classification_status=not_configured`; failed/skipped rows retain
`not_evaluated` and `not_scored`. Partial scoring reports expected/actual counts
and conformer failure IDs, with no successful-subset aggregates or normal ranks.
`best_conformer_id`, chi1/chi2 and tau1/tau2 track the first minimum in stable
library order. Schema 1.1 records raw input and canonical ncAA, source hashes,
template mapping, policy, raw-state dispositions and ordered conformer angles.
Cross-ncAA raw scores, fractions and tiers are not calibrated comparisons.

Preserve pAzF's existing 12 states, order, denominator, seed behavior, numerical
scores, diagnostics, residue identities, structural features, ranks, tiers and
compatibility interfaces, including the M6 insertion-code fix. pBpA filtering
or deduplication must not be applied retrospectively to pAzF. Provenance/schema
extensions may identify ncAA, template, sampling policy, dependency versions
and thresholds without changing legacy numerical semantics. Historical frozen
evidence remains read-only; new regression outputs require separate locations.
The minimal chemistry/sampling module and compatible scan/feature/ranking/CLI
integration are implemented. The legacy pAzF generator and scorer are unchanged.
The 1L63 full-chain coarse/fine application and 7RSA coarse smoke test are complete;
see the [finite case and reproduction](computational_cases/pbpa/README.md).
The published v0.1.0 release included this pBpA support. The literature pilot
was outside that release. Earlier probe records
describe feasibility-stage execution, not additional production applications.
Exploratory probe scripts remain local review material, not runtime or case
reproduction dependencies. The packaged CCD attribution is in
[PBF_NOTICE.md](../ncaa_site_rec/data/ncaa/PBF_NOTICE.md).

## M8 Abu template and public screening

`ncaa_site_rec.features.aba.ABA_TEMPLATE` describes the pinned CCD template for
L-alpha-aminobutyric acid (Abu, CCD ABA). It composes `ChemicalIdentity` with
resource provenance, expected CA stereochemistry, named heavy-atom roles, and
ordered torsion definitions. RDKit stores the atom and bond graph. Call
`load_aba_template()` for an independent molecule and use
`chemistry.atom_names(mol)` to map the CCD atom IDs to that molecule's current
indices, including after atom reordering.

The loader verifies the source file hash and uses its ideal coordinates. The
template is a neutral free amino acid. Its internal backbone heavy-atom roles
are N, CA, C, and O. The free template also contains OXT and explicit hydrogens,
including the terminal leaving atoms H2 and HXT. The modeled side-chain
heavy-atom set is CB and CG. The only named torsion is chi1 (N–CA–CB–CG).

Public Abu screening defaults to `fine` (36 states) and accepts `coarse`
(12) and `reference` (360) over the half-open χ1 interval [−180°, 180°).
The deterministic grid ignores the seed and applies no deduplication. The
reference grid increases geometric sampling resolution. The verified CB/CG
overlap scorer masks CB contacts with the target N and C. Internal clash
filtering is inapplicable because there are zero eligible internal pairs.

Abu uses minimum-overlap steric ranking alone, with exact ties sharing rank.
Incomplete and failed sites retain conformer counts and diagnostics. Score
summaries and ranks are withheld. Classification options are rejected, and
complete sites are unclassified. Public screening uses the standard-residue
PDB parser. The BPTI validation reader remains separate.

The sidecar records the pinned ABA hash, ideal and ordered grid coordinate
hashes (little-endian float64 in template atom order), conformer IDs,
sampling resolution, scoring exclusions, and classification status. Named
atom roles and torsions give future residue implementations a defined place
to describe geometry while keeping sampling and scoring separate. See the
[ABA data notice](../ncaa_site_rec/data/ncaa/ABA_NOTICE.md) for attribution.

## Future research and release decisions

- M1–M4.5 cover the initial pipeline and computational smoke validation.
- M4.6 was documentation and reproducibility cleanup, with no scoring changes.
- M5 delivered small literature retrospective pilots and exploratory baseline
  comparisons, not independent predictive validation; see the
  [reading guide](benchmarks/reading_guide.md).
- M6 completed residue-identity repair, pinned 2FG8 preparation/reproduction,
  T4L reference sensitivity and a BglB computational case; see the
  [M6 summary](m6_summary.md). Historical plans do not supersede these results.
- M7 shipped initial pBpA support in [v0.1.0](https://github.com/yiweidavidchen/RANA/releases/tag/v0.1.0),
  with a versioned geometric policy, the 1L63 coarse/fine case, and a 7RSA coarse
  smoke run. These checks addressed software and geometric behavior.
- Later work may address functional/disulfide constraints, reactive-handle
  accessibility, additional ncAAs, energetic/ensemble methods, experimental
  validation, and potentially ML. These are research directions, not release
  commitments or available CLI modes.

The former instruction to tag `v0.1.0` after a T4L scan, functional gates, and
literature overlay was a historical proposal. The M4.6 completion criteria
required documentation to
agree with code, recorded example/check results and their limits, and disclosure
of unresolved issues. Completion does not authorize a release
tag or establish experimental predictive validity. A stable release's scope,
evidence requirements, and packaging checks require a separate maintainer
decision.

### Mandatory M8 public-release review

The v0.2.0 candidate includes the required editorial pass on the README,
design, case reports, and release notes. The maintainer reviews the candidate
before any public release. [Release notes](releases/v0.2.0.md)
