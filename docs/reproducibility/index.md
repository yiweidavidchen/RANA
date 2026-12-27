# Reproducing RANA results

Start with the [CLI examples](../examples.md). Keep the input PDB, the CSV and
its JSON sidecar together. The sidecar identifies the input and output by
SHA-256 and records the selected sites, chemistry, placement or sampling
policy, dependency versions and source hashes where applicable. Git fields
depend on where the command runs.

| Question | Evidence |
| --- | --- |
| What does experimental AIB reconstruct on observed backbones? | [AIB case](../computational_cases/aib/M9.5.md), including deposited observations, source revisions, plotted angles and limitations |
| What changes with sampling resolution or reference structure? | [Abu studies](../computational_cases/abu/README.md), [pBpA coarse/fine study](../computational_cases/pbpa/README.md) and [T4 lysozyme structure sensitivity](../structure_sensitivity/t4l/README.md) |
| How was the ferritin assembly prepared and screened? | [2FG8 protocol](README.md), pinned assembly profile, preparation and comparison scripts |
| How were released numerical results checked? | [M9 direct v0.2.0 protocol](m9_baseline_protocol.md), [pre-integration results](m96_verification.md) and [public integration results](m97_verification.md) |
| How was the v0.3.0 candidate checked? | [Release-candidate review](m98_verification.md), including Python 3.10/3.13 installs and archive hashes |
| How do the older v0.1.0 comparisons differ? | [M8.6 pre-integration result](m86_legacy_regression.md) and the M8.7 post-integration check below |
| What can the literature comparisons establish? | [Retrospective reading guide](../benchmarks/reading_guide.md) |

Use a new output directory for a fresh run. Check input hashes before comparing
results and match the dependency versions for exact numerical regression.
Compare residue identities, conformer order, coordinates, scores, ranks and
diagnostics independently of paths, source hashes, Git state and other
recorded provenance. Keep machine-specific run records, full generated scans,
raw coordinates and environments outside the release tree.

Historical replay uses the source and environment identified by the archived
run. The M8.7 checkpoint `693e92b4047a88f4024f82a27a715c6c45a61732` used
`--public-abu` against v0.1.0 with package version 0.1.0 on both sides.
The later v0.2.0 version was checked in separate installations. The M9
regressions use the published v0.2.0 commit as their direct baseline. These
comparisons verify software equivalence for the recorded inputs.
