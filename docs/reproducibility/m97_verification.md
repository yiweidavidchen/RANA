# M9.7 verification

M9.6 was checkpointed on `codex/m9-aib` at
`45bb05d9ae4cfefb4b948dd5f8c1748f6c577860`. Its annotated v0.2.0
baseline is `580fa9c7a266236e748b1060fc0d3587b0ccaa43`.
The M9.6 frozen CSV contains 1,741 metrics. The supplemental export
contains 281 additional metrics from the sealed identity controls.
Its index records both CSV hashes and the total of 2,022. The export
used the existing captures.

## Public experimental AIB

`rana rank --ncaa aib` opts into experimental screening. The CCD
resource matches the research pin and its attribution accompanies the
distribution. The packaged placement and overlap kernels preserve the
M9.3 rules. The historic case code and sealed M9.5 results remain
available as independent evidence.

AIB uses one deterministic state, `AIB-000`, with no heavy-atom
side-chain torsions, seed effect, sampling option or classification
threshold. The result records both named methyl positions, realized
angle deviations, overlap contributions, state coverage and
diagnostics. Only fully scored sites receive an overlap rank. Exact
ties share the minimum rank. Topology excludes both methyl-to-target-N
and methyl-to-target-C pairs. The environment retains target O and
OXT and eligible neighboring heavy atoms.

| Verified original fixture | Sites scored | Compared methyl coordinate scalars | Compared angle values |
|---|---:|---:|---:|
| 1L63, chain A | 162 | 972 | 2,916 |
| 7RSA, chain A | 124 | 744 | 2,232 |

Every public AIB site matched the preserved internal research computation
exactly, including identity, state, coordinate and angle fields, methyl
and total overlaps, and rank. The controlled tests additionally check
symmetry, seed independence, exact ties, failed and incomplete rows,
option rejection and attribution.

Geometric constructibility describes whether the fixed model can be
placed. Experimental reconstruction accuracy compares it with observed
methyl coordinates. Steric compatibility measures overlap under the
specified coordinates. Observed backbone angles describe measured PDB
geometry. Empirical preference needs an independent data or energetic
basis. The unresolved 1FEV discrepancy, 1JOH chain dependence and
absence of a construct-matched canonical RNase S reference remain as
documented. The model provides no predictions of folding, stability, or
translational incorporation. [M9.5 report](../computational_cases/aib/M9.5.md)

## Optional observed backbone visualization

`rana rama` is an independent, opt-in command for PDB backbone observations.
No new dependency is needed for ranking. Matplotlib is supplied by the
optional `case-figures` extra. See the [plot input and output policy](../ramachandran.md)
for model, altloc, polymer membership, chain identity, TER and
insertion-code handling.

Synthetic checks cover signed angles, breaks, missing atoms, author
identity, occupancy and altloc selection, default and explicit model
selection, global and zoom bounds and behavior if the plotting dependency
cannot be imported. The 1L63 public example used the same verified local
fixture as the AIB smoke. It exports 162 identities, 160 measured pairs,
114 points in the selected zoom, and two unplottable termini. Figure
labels and axes were visually checked. The exact plotting table carries
site identifiers, preserving readability for coincident observations.

## Direct legacy regression and formal verification

Fresh paired captures covered all 52 frozen cases and all 10
supplemental identity controls. The 58 unchanged cases agreed across
2,006 metrics. All mismatch counts and maximum absolute and relative
numerical differences were zero. Coverage included 83,544 legacy
conformer scores, 66,096 Abu scores, all frozen grids, and both
independent 2FG8 preparation replays against archived atom order and
coordinates. The four intended interface cases passed their own checks.

For the cross-chain rejection cases, the diagnostic and stack-frame code
matched after accounting for the common frozen worker path and edited
source line offsets in `cli.py` and `site_features.py`. Raw stderr,
both original captures, and the original capture-script hash were
preserved. The comparator reverified the seals before comparing these
provenance fields, without repeating the scans.

The focused checks passed all 82 tests in 52.59 seconds. The complete
M9.7 formal suite passed all 458 tests in 1,481.76 seconds. It ran from
the authorized worktree with the verified 1L63 fixture and per-test JUnit
timing. The slowest calls were manual ranking equivalence (72.06 s)
and the historical BglB curator hash-mismatch check (71.86 s).
These wall-clock timings include contention from the concurrent
matrix and installation checks.

The unchanged frozen protocol was used for both isolated worktrees.
The candidate identity is its M9.6 checkpoint plus SHA-256 hashes of the
full M9.7 work-in-progress file inventory. The matched environment, input
hashes, CLI arguments, import origins and exact numeric outputs are in the
external capture. No discrepancy tolerance was applied. The intended public
changes are the AIB selection replacing its previous rejection, the added
AIB text in unsupported-residue diagnostics and rank help, and the
`rama` command in top-level help.

## Packaging

Source, wheel and sdist passed in three separate offline installation
targets. The probes verified import origins, version, pinned PBF, ABA and
AIB resource bytes and their notices. The installed legacy defaults
matched the frozen CSVs and policy metadata. AIB selected `AIB-000` in
each target. All installations could rank with Matplotlib unavailable and
reported how to enable it when `rama` was requested. The plotting probe
also passed with the optional dependency available.

The coherent distribution policy is to ship runtime source and its
pinned CCDs and notices in both built archives. A complete Git checkout
is the test and research replay distribution. The sdist explicitly prunes
the `tests/` directory, preserving every formal test in the repository
and avoiding a partial research suite that depends on omitted case files.
Research readers, experimental inputs and case outputs remain outside
the public runtime and archives.

## Evidence and review

The preservation audit verified 2,672 archived hash entries, including
raw M9.6 captures, the original output index, prior package artifacts and
the M9.5 evidence. The protected Git snapshot matched after accounting
for the authorized M9.6 checkpoint.

The original and M8 worktrees, pre-existing untracked file hashes,
frozen M9.5 results and M7/M8 replay guards remain protected. No additional
experimental structures or external computational datasets were
retrieved. This run used package version 0.2.0. The approved M9.7
implementation was later checkpointed at `ffc4b1e`.
[M9.8 release-candidate review](m98_verification.md)

The verification scripts and report are review files. Generated results
and fixtures stay outside tracked source under the local artifact root.

`m97_matrix.py <baseline> <candidate> <M9.6-artifacts> <M9.7-artifacts>`
uses the M9.7 candidate fingerprint. The `--compare-only` option
reverifies the original capture seals with the frozen capture script
saved in the artifact root. `m97_formal.py <M9.7-artifacts> <candidate> <local-1L63.pdb>` runs the
formal suite with the approved local fixture. `m97_smoke.py <candidate>
<local-PDB-directory> <new-output>` verifies the public AIB scans.
`m97_package.py <candidate> <M9.7-artifacts> <M9.6-artifacts>` builds from
the checkpoint archive with the hashed candidate file overlay and pinned
local build-tool wheels. `m97_audit.py` rechecks the output seals.

The sealed artifact index records the historical run location outside Git.

| External artifact | Contents |
|---|---|
| `m96-metrics/metric-index.json` | Frozen and supplemental metric CSV locations, row counts and hashes |
| `smoke/verification.json` | AIB public and research comparison and output hashes |
| `visual/1L63-observed.*` | Observed angles, diagnostics, SVG, PNG and visualization metadata |
| `matrix/preflight.json`, `direct-comparison.json`, `direct-metrics.csv` | Frozen case plan, raw artifact hashes, exact metrics and intended changes |
| `formal/`, `formal-durations.csv`, `focused.xml` | Formal and focused test records and timing |
| `packaging/verification.json` | Archive member listings, resource hashes and installed-entry-point verification |
| `output-index.json` | Verification and preservation inventory |
