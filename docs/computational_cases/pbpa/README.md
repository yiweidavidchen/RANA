# M7 pBpA: 1L63 application and 7RSA smoke test

Three production CLI runs completed on 2026-11-01, without a cutoff or
favorable fraction. 1L63 coarse/fine each scored all 162 chain-A sites; 7RSA
coarse scored all 124. All had zero failed/skipped sites, empty diagnostics,
and 48/384/48 actually scored conformers per site, respectively. Continuous
statistics, steric rank and RSA rank are available; fraction and its rank are
empty. `not_classified` / `not_configured` mean complete scoring without a
classification policy, not a geometric tier.

## Results and geometry

Of 162 paired 1L63 sites, 135 fine minima decreased and 27 were unchanged within
absolute tolerance **1e-10 A^2**, relative tolerance zero. No site violated
fine minimum <= coarse minimum + tolerance; the largest observed increase was
exactly zero. Median change was -0.245093 A^2; largest decrease 33.227768 A^2.
Adding samples can lower a minimum; this is not convergence or performance improvement.

Steric ranks changed at 149 sites; descriptive score Spearman correlation
with average tie ranks was 0.987671. RSA ranks were unchanged. Inclusive top-10
uses the tenth score boundary and retains every exact tie. Both sets contained
10 sites, with 9 shared: T21 was coarse-only and P86 fine-only. P86 retains the
proline caution; membership is not a functional-safety judgment.
[All paired site statistics/ranks](evidence/2026-11-01/site_comparison.csv) and
[inclusive lists](evidence/2026-11-01/inclusive_top10.csv) are preserved.
7RSA was an execution smoke test only, with no fine run or endpoint analysis.

![Minimum sampled conformers and actual local environment](evidence/2026-11-01/local_environment.png)

Y25 and K162 come from the six sites fixed before the earlier pBpA scores and
contrast exposure/packing. Gray atoms are actual scoring-environment coordinates
within 4.5 A of either shown sidechain; scores use the full environment. The old
target sidechain is removed; backbone contacts remain, except CB-N/C exclusions.
CA is an unscored anchor; gray bonds are inferred only for display. Red segments
show included overlaps, measured in 3D. Y25 coarse ON2 approaches A37 O at
1.185 A; the fine minimum still overlaps A37. The K162 examples overlap their
own retained backbone C. Every shown geometry reproduces its recorded minimum
within 1e-10 A^2. These are **sampled minima, not predicted real conformations**.
[IDs, angles, contacts and figure hashes](evidence/2026-11-01/geometry.json) are
recorded. No pAzF score comparison or M5 experimental overlay was performed.

## Inputs and reproduction

Reuse/download unmodified public [1L63](https://files.rcsb.org/download/1L63.pdb)
and [7RSA](https://files.rcsb.org/download/7RSA.pdb) into `data/raw/`. Required SHA-256:

```text
1L63  dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825
7RSA  d8d8a22d3260fb1c72a805d9f8a6affcc496ec65c8aadcb4d7ea8dccf6c63b5f
```

Existing public inputs were reused, not reselected to fit results. 1L63 is the
C54T/C97A crystallographic reference, not an exact experimental-construct claim.
Production uses the first model and retained standard protein residues, without
relaxation, assembly generation or nonprotein sterics. All three runs recalculated
structural features as well as sterics.

`pbpa-fixed-grid-v1`: coarse raw/rejected/duplicate/retained = 192/0/144/48;
fine = 1,536/0/1,152/384. Fine preserves the coarse coordinate prefix. Internal
ratio 0.60 and fixed-anchor symmetry RMSD 0.05 A are first-version policy values,
not optimized/calibrated thresholds. Internal C/N/O/S radii are
1.70/1.60/1.55/1.80 A; protein-overlap radii 1.70/1.55/1.52/1.80 A. Chi1 was
not refined; equal counts are not physical probabilities.

Actual environment: RANA 0.1.0.dev0, Python 3.13.12, NumPy 2.5.4, pandas 3.0.6,
Biopython 1.88, RDKit distribution 2026.9.1 (runtime 2026.09.1), Windows.
The optional `case-figures` extra declares Matplotlib for regenerating figures.
The recorded figure used Matplotlib 3.11.2.

For a strict replay of the frozen M7 record, check out the original M7 merge
commit `04b441cde4b2d4fc61512d270cfb2b9c4b2e3ebe` in a separate worktree.
Run the following from that worktree's root with the recorded environment.
The source guard includes `ncaa_site_rec/__init__.py`; the version bump in
RANA 0.1.0 changes its hash and prevents strict replay with the release source.

```bash
python -B docs/computational_cases/pbpa/run_case.py --input-dir data/raw --output data/processed/pbpa_replay --verify-against docs/computational_cases/pbpa/evidence/2026-11-01/run.json
# Optional: install the figure dependency and regenerate the illustration.
python -m pip install ".[case-figures]"
python -B docs/computational_cases/pbpa/render_geometry.py --pdb data/raw/1L63.pdb --run-dir data/processed/pbpa_replay --output data/processed/pbpa_replay_figures
```

To make a new calculation with the release source, run its maintained runner
without `--verify-against` and use a fresh output directory. This produces a new
execution record with its own environment and source provenance.

The runner invokes `python -B -m ncaa_site_rec.cli rank --pdb INPUT --chain A
--ncaa pbpa --sampling coarse|fine --output CSV` for exactly the three jobs.
[Frozen execution record](evidence/2026-11-01/run.json) preserves exact argument
lists, versions, hashes and results. Existing output directories and changed
input hashes are rejected. The optional historical guard checks normalized
active execution source, not HEAD or prose. Original raw CSVs, metadata, logs
and executed-source snapshots remain under the ignored
`data/processed/m7_pbpa_case_2026-11-01/`; replays create their own copies.
No absolute original-worktree path or untracked probe is required. Compare
new site values/ranks with the preserved CSV; path/Git metadata may differ.
This is not fresh-install or cross-platform validation. Keep dated evidence
unchanged; maintain instructions here rather than editing execution records.

The maintained runner requires every fixed-case site to be `scored`. Otherwise
it saves `status=coverage_failed`, per-job coverage counts and full unscored-site
diagnostics, exits nonzero and stops before comparison/completion; raw diagnostic
CSVs remain unchanged. CLI exit 1 with diagnostic artifacts is checked the same
way. The dated run used the original runner, whose hash and successful execution
record remain frozen. New runs record their own runner hash and a neutral source
provenance note. The active-production-source guard is unchanged; it does not
require the maintained runner to equal the historical runner byte-for-byte.

## Verification boundary

The preceding round passed the full **306-test suite** and recomputed **634
pAzF sites / 7,608 scores**, with zero score differences and exact diagnostics,
ranks and tiers; archived structural fields were reused in that regression.
Neither was repeated for this case-only change. The closeout rechecked CCD/notice
packaging and ran the affected case tests with synthetic coverage failures. Production Python
and scientific constants were unchanged. These are separate verification scopes.

The present runs establish computational execution and finite sampling sensitivity,
not experimental performance, energetic plausibility or complete coverage.
No cutoff, tiers, literature correlation or additional parameter search was introduced.
