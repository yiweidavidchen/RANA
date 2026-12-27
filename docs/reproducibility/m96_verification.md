# M9.6 direct numerical verification

The comparison uses the published v0.2.0 commit
`580fa9c7a266236e748b1060fc0d3587b0ccaa43` and the approved M9.5 checkpoint
`7b66f0a9f2fee6e8f21fde041f25aa58377a42ca`. The local release tag was
verified as an annotated tag and resolved to the frozen commit. The
comparison follows [the frozen M9 baseline protocol](m9_baseline_protocol.md).
No tolerance was applied.

## Scientific and public behavior

The 52 frozen matrix cases and 10 additional residue-identity controls
agreed exactly across 2,022 comparison metrics. All 40 explicit policy and
behavior assertions passed in each
checkout. The original-precision numerical comparisons reported zero
mismatches, zero missingness or unexpected nonfinite differences, and
maximum absolute and relative discrepancies of zero. Relative discrepancies
are defined where the baseline is nonzero, with changes from zero counted
separately. The CLI CSVs were byte-identical. Outputs include ordered metrics
for all columns and arrays, the two sites in each exact synthetic tie, and
first-state selection among equal conformers.

| Chemistry | Input and resolution | Site rows | Ordered conformer scores | Placed coordinate scalars |
|---|---|---:|---:|---:|
| pAzF | 1L63 | 162 | 1,944 | 145,800 |
| pAzF | 7RSA | 124 | 1,488 | 111,600 |
| pAzF | 2FG8 assembly | 174 | 2,088 | 156,600 |
| pAzF | 2FG8 monomer | 174 | 2,088 | 156,600 |
| pBpA | 1L63 coarse | 162 | 7,776 | 816,480 |
| pBpA | 1L63 fine | 162 | 62,208 | 6,531,840 |
| pBpA | 7RSA coarse | 124 | 5,952 | 624,960 |
| **Legacy subtotal** | | **1,082** | **83,544** | **8,543,880** |
| Abu | 1L63 coarse | 162 | 1,944 | 11,664 |
| Abu | 1L63 fine | 162 | 5,832 | 34,992 |
| Abu | 1L63 reference | 162 | 58,320 | 349,920 |
| Abu | Tracked mini, each of the three grids | 4 each | 0 | 0 |
| **Abu 1L63 subtotal** | | **486** | **66,096** | **396,576** |

Legacy placement counts use the full returned arrays. The scored-atom
subsets, atom names, unplaced libraries, conformer order and policy metadata
also matched. Abu placement counts are for its named CB and CG. The mini
fixture has only CA atoms. Each Abu grid returned four retained failure
rows with zero scored states and the released missing-N diagnostic. The
unplaced mini-run capture still includes all 12, 36 or 360 states. Complete
controls on synthetic backbones separately tested scoring and policies.

The synthetic controls covered default and explicit options, aliases,
unsupported identities including AIB, help, version, missing and degenerate
backbones, Gly and Pro flags, and scored, mixed and zero-scored workflows.
The pBpA and Abu injected-failure cases retained 47/48 and 11/12 attempted
scores respectively, with usable counts and failure diagnostics. Both
withheld public aggregates, best states and ranks. Their released row statuses
were respectively `failed` and `incomplete`. The control preserves the
internal per-state score trace alongside the public row.

Additional controls differentiate chain A residue 20A, chain A residue 20B,
and chain B residue 20A. The released `rank` command scopes functional
annotations to the selected chain and rejected an annotation outside it in
all three chemistries. `inspect` resolved the cross-chain annotation and
returned exact distances of 90, 60 and 0 Å for the three ordered identities.
An initial supplemental probe expected cross-chain rank annotations to
succeed. Its logs were retained separately and the final supplemental plan
checks the actual released contract with explicit successful and rejected cases.

Each checkout independently replayed 2FG8 preparation from the pinned
expanded mmCIF gzip. The archives matched 33,648 assembly and 1,402
monomer atoms in identity and order, with all 105,150 coordinate scalars
exact per checkout. Both newly produced PDBs also matched between checkouts
byte for byte, and their emitted digest and byte counts verified. The
historical and newly emitted PDB serializations have distinct SHA-256 values.
The archive-equivalence check uses the frozen atom identity, ordering and
coordinate criteria.

## Provenance and environment

The baseline and candidate ran in the separate `rana-m96-v020` detached
worktree and `rana-m9-aib` branch worktree. The run used Windows x64,
Python 3.13.12, NumPy 2.5.4, pandas 3.0.6, Biopython 1.88,
RDKit distribution 2026.9.1 with runtime 2026.09.1, and pytest 9.1.1.
The source package, scoring modules and preparer imports resolved under
their respective worktrees. Locale, hash seed and numerical library threads
were controlled. Local input files, the preparation profile and synthetic
controls were checked against pinned SHA-256 values. No new experimental
structure or literature retrieval occurred.

The recorded provenance differences are source inventories and Git
identities, CSV output paths and the preparation timestamp. Captured
stdout and stderr normalize only the paired output or checkout directory
where it occurs as a path. For source execution the comparator independently
checked the sidecar revision, clean tracked status, source digests and CSV
digest. Policy strings, input digests, input provenance and scientific
configuration fields remained exact. The packaging probes separately
compare installed public outputs and resolve installed provenance by
installation path. There were no unexpected differences.

## Formal verification

| Checkout | Passed | Failed, skipped or errored | Pytest wall time |
|---|---:|---:|---:|
| v0.2.0 baseline | 367 | 0 | 613.43 s |
| M9.5 checkpoint | 447 | 0 | 613.53 s |

These are new runs. Each received the same hash-verified local 1L63 formal
fixture, copied to its ignored test path during the run and removed
afterward. The baseline release previously reported 367 passing tests.
The slowest calls were manual ranking equivalence (36.53 and 35.98 s),
functional-distance integration (20.61 and 20.49 s), and other-chain packing
(20.32 and 20.65 s). Feature-table setup took 19.33 and 19.21 s. BglB
provenance/replay tests and the 2FG8 guard checks were also major contributors.
The per-test timings include setup and teardown. The suites ran concurrently
with matrix captures, so the timings describe this run rather than performance
in isolation.

## Packaging

Both revisions were built offline with setuptools 84.2.0 and wheel 0.48.0.
Each verified source, wheel and sdist installation used its own target and a
neutral working directory. The probes verified the installed module origins
and dependency versions, invoked the installed `rana` entry point, compared
the omitted-option pAzF, pBpA and Abu CSVs and resolved policies to their
source captures, and checked help, version and the AIB rejection.

The wheel, sdist and installed resource hashes match the pinned ABA and PBF
CCDs and their wwPDB notices. AIB is absent from the installed resources and
registry. The candidate sdist includes the AIB research test sources through
the existing setuptools test-file discovery. It omits the research fixture
and case modules. Installation smoke tests exercised the installed entry
point, and the full formal suite ran from the corresponding source checkout.
The package version remains 0.2.0. Build logs record the Windows temporary
path recovery and the existing setuptools license-table deprecation.

## Evidence preservation

M9.5 retains the 1FEV A:4 mismatch of 0.79872 Å methyl RMSD and the
unresolved interpretation documented in the [case report](../computational_cases/aib/M9.5.md).
The 12 1JOH AIB sites remain a separate context with 0.02266–0.17895 Å
reconstruction RMSDs and two related chain copies. None of the canonical
references met construct matching. 1RNV, 1RNU and 2RNS remain exploratory.
These cases distinguish geometric constructibility, reconstruction accuracy,
steric compatibility and measured backbone geometry. They do not establish
empirical conformational preference, thermodynamic free-energy landscapes
or protein stability.

The M9.5 checkpoint adds a 350 DPI PNG and vector SVG with full and zoomed
Ramachandran panels. The global panel retains all 16 measured points and
1JOH B:2. Fifteen points lie within the displayed zoom bounds of
φ −80° to −35° and ψ −65° to −10°. The figure adds leader-line labels at
the measured points, with the window indicated on the global panel. All
five sealed inputs to the visualization, the original global figure, the
plotting table and the scientific results verified byte-for-byte. See the
[figure hash record](../computational_cases/aib/m95_evidence/figure-refinement.json).

Historical verification checked 11 M7 evidence entries, 12 M8.3–M8.5
study outputs, 338 M8.6 and M8.7 legacy capture entries, 2 M8.7 smoke
outputs, and 34 M9.5 entries including previously downloaded local inputs
and the figure refinement. All matched their original recorded hashes.
The current M9 results are a direct v0.2.0 comparison. The M7/M8 replay
guards and cross-version evidence were verified in place.

The original and M8 checkout commits, trees and worktree statuses matched
preflight. The eight pre-existing untracked files all retained their
SHA-256 hashes. The only Git snapshot differences were the authorized
M9.5 branch advance and the new detached baseline worktree. Both formal
fixture copies were removed after the suites completed.

## Reproduction and review inventory

This worktree contains the report, the [M9.7 proposal](m97_public_aib_proposal.md),
and the drivers under [m96](m96). The generated results live outside tracked
source. The artifact root for this execution is:

```text
C:\Users\David\.codex\visualizations\2026\12\24\01a2a6fa-3049-71d0-89ac-b4979b278c3a\m96
```

| Artifact | Contents |
|---|---|
| `matrix/preflight.json` | Frozen case plan, source identities and digests, controlled environment, inputs, expected exit codes and import origins |
| `matrix/{baseline,candidate}/<case>/` | Raw CSVs/sidecars, logs, per-state and coordinate arrays where applicable, and resumable capture seals |
| `comparison.json`, `comparison.csv`, `case-summary.csv` | Per-metric values, mismatch counts, maximum errors, ordered differences, expected provenance, coverage and output inventory |
| `identity-verified/`, `control-verification.json` | Sealed supplemental plan, additional captures and explicit expected-behavior checks |
| `formal/`, `formal-durations.csv` | Formal logs, JUnit XML, execution provenance and per-test times |
| `packaging/` | Build logs, wheel and sdist archives, installation logs, CLI captures and digest manifests |
| `verification.json`, `protected-preflight.txt`, `protected-postflight.txt`, `output-index.json` | Preservation records and top-level digest inventory |

Use the pinned interpreter and isolated clean revisions from the preflight.
Run `m96_capture.py` with the paths for the baseline, candidate, original
fixture store and external matrix directory, plus `--candidate-commit`
set to the full checkpoint SHA. Restart with the same arguments to verify
and reuse sealed captures. `m96_compare.py <matrix>` and
`m96_controls.py <matrix>` verify captured science and controls separately.
`m96_package.py <matrix> <packaging>` uses the recorded locally cached build
wheels. `m96_formal.py <formal> <baseline> <candidate>` requires the approved
local 1L63 fixture and fresh output path. Finally, `m96_evidence.py` verifies
formal, archived and M9.5 outputs against their seals and `m96_index.py`
generates the case summary and top-level output index. Review-only files can
stay separate from clean numerical captures.

Review files under `docs/reproducibility/` are `m96_verification.md`,
`m97_public_aib_proposal.md`, and the eight scripts in `m96/` named
`m96_capture.py`, `m96_worker.py`, `m96_compare.py`, `m96_controls.py`,
`m96_formal.py`, `m96_package.py`, `m96_evidence.py` and `m96_index.py`.

The M9.6 review changes are left uncommitted. The public AIB integration
and optional visualization interface remain proposed for separate review.

## Per-metric export index

The frozen CSV contains 1,741 metrics. The 281 supplemental identity metrics are exported separately from the sealed control results with the same columns. Run m96_export_supplemental.py with the original M9.6 artifact root and a new output directory. It verifies the original output index and writes comparison-supplemental.csv and metric-index.json without recapturing the matrix.
