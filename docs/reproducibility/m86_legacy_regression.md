# M8.6 legacy numerical regression

The detached reference was v0.1.0 at
`f2d0b51b393e873e6954c56500bfbe3658928d52`. The candidate was the standalone
M8.5 checkpoint `e422d1e78b6b5e9c2f94fffe976994b422b7f8b8` on `codex/m8-abu`.
Both used the same Windows x64 interpreter and packages: Python 3.13.12,
NumPy 2.5.4, pandas 3.0.6, Biopython 1.88, RDKit 2026.9.1, and pytest 9.1.1.
Imports were checked against the worktree for each execution. The frozen
release suite passed 317 tests. The candidate suite passed 357 tests.

## Input and execution matrix

| Case | Chain | Grid | Sites per run | Conformer scores per run |
|---|---|---|---:|---:|
| pAzF 1L63 | A | Legacy 12 | 162 | 1,944 |
| pAzF 7RSA | A | Legacy 12 | 124 | 1,488 |
| pAzF 2FG8 assembly | A | Legacy 12 | 174 | 2,088 |
| pAzF 2FG8 monomer | A | Legacy 12 | 174 | 2,088 |
| pBpA 1L63 | A | Coarse | 162 | 7,776 |
| pBpA 1L63 | A | Fine | 162 | 62,208 |
| pBpA 7RSA | A | Coarse | 124 | 5,952 |
| **Total** | | | **1,082** | **83,544** |

The pAzF subset covers the 634 sites and 7,608 conformer scores described in the
[M6 insertion-code regression](../m6_insertion_code_validation.md). Each
scan used seed 42, overlap cutoff 10 Å² and favorable fraction 0.5. The three
[pBpA cases](../computational_cases/pbpa/README.md) used their documented
coarse or fine grid with no classification cutoff. Neither set used functional
annotations. The inspect smoke case separately checked functional-distance
descriptors with the tracked mini-protein fixture.

The pinned local 1L63 and 7RSA PDBs, both historical 2FG8 scan PDBs, and the
local expanded 2FG8 mmCIF all matched their recorded hashes. No required fixture
was missing. The archived PDB bytes were shared across the two sets of scans.
Both worktrees also ran the production 2FG8 preparation step from the same
local mmCIF and profile. Both prepared outputs were byte-identical across
versions and matched the historical PDB atom identities and coordinates exactly
(33,648 assembly atoms and 1,402 monomer atoms). The seven protein scans
calculated structural features and steric scores from their PDBs.

## Results and verification boundaries

All 22 jobs matched. The seven protein CSVs were byte-identical. Across those
CSVs, all 83,544 per-conformer scores, all 1,082 site values for each of minimum,
mean, and median steric scores, and all 1,082 each of SASA, RSA, maximum ASA,
packing, and Cα components matched exactly. All 634 defined protein-case
low-clash fractions matched, and the 448 pBpA rows retained unset fractions and
unclassified status. All 8,543,880 recorded coordinate components from
production placement calls matched exactly. For every compared finite numeric
metric the maximum absolute and relative differences were zero. No equivalence
tolerance was applied.

Ordered residue keys, conformer IDs and ordering, best-conformer selections,
statuses, diagnostic reasons, ranks, exact ties and tiers matched. Controls
covered missing and degenerate anchors for both ncAAs, an injected one-state
nonfinite pBpA score, pBpA cutoff-only and full classification, rejected
sampling and classification options, unsupported ABA, help, version, and
inspect. The incomplete pBpA control reported 47/48 scores and withheld site
aggregates and ranks. CLI exit codes and diagnostics matched after normalizing
only the fresh output directory prefix. For scientific metadata comparison the
driver excludes the expected provenance differences (source inventories, Git
identity, output path and preparation time). Raw sidecars are retained.

This is fresh release-to-checkpoint equivalence. The distinct M7 replay
continues to require its recorded active source hashes. All 13 archived source
entries match its documented replay commit
`04b441cde4b2d4fc61512d270cfb2b9c4b2e3ebe`. The release matches 11, with
`__init__.py` and `cli.py` differing for release version handling. No historical
guard or archive was changed. Recorded output hashes for M8.3, M8.4 and M8.5
were reverified. The separate BglB and alternate-T4L studies retain their
historical protocols and were outside this seven-case matrix.

## Reproduce the fresh comparison

Run from the candidate worktree, with the original local coordinate files and a
separate checkout at the frozen release. Supply a fresh output directory.

```powershell
python -B -m docs.reproducibility.run_m86 --baseline BASELINE_WORKTREE --candidate-commit CANDIDATE_SHA --input-root LOCAL_FIXTURE_ROOT --output NEW_OUTPUT_DIRECTORY
```

`preflight.json` records the input digests and planned coverage. Each side's
`execution.json` preserves the revision, source hashes and arguments.
`comparison.json` records metric-level counts, maxima and both output hash
inventories. A comparison-only run can inspect completed captures without
repeating the scans. The initial capture driver assumed the preparation
sidecar used the CLI software key. This was corrected in comparison-only mode
after both captures had finished. The original capture sources are retained
with their preflight hashes. No numerical outputs were regenerated for the
correction.

Repeat the relevant matrix after public Abu integration before approving the
M8 release.
