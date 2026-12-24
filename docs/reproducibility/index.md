# Reproducing RANA results

Use the [public CLI examples](../examples.md) to check an installation and the
[design guide](../design.md) to interpret the output. A scan produces a
residue-ordered CSV and a JSON sidecar with input and output hashes, package
versions, source hashes, and the selected chemistry and sampling policy.
An installed wheel outside a Git checkout still records its source hashes.
Git identity is available when run from a checkout.

| Study | Start with | Tracked evidence |
| --- | --- | --- |
| Abu sampling, native reconstruction, and reference sensitivity | [Abu studies](../computational_cases/abu/README.md) | [Input and output digests, summary statistics, and selected per-site results](../computational_cases/abu/evidence.json) |
| pBpA coarse/fine screening and cross-protein smoke test | [pBpA case](../computational_cases/pbpa/README.md) | Dated execution record, paired sites and figures linked from that case |
| Ferritin assembly preparation and pAzF screening | [2FG8 protocol](README.md) | Pinned expanded-assembly profile, preparation and comparator, and separate dated verification records |
| Matched legacy equivalence | [M8.6 pre-integration result](m86_legacy_regression.md) | Matrix and driver covering 634 pAzF sites plus the three pBpA cases |
| Retrospective literature comparisons | [Reading guide](../benchmarks/reading_guide.md) | Curated tables, source locators, and frozen analysis records |

Raw coordinates, full scan outputs, and local environments are ignored.
Use the recorded input hashes to check your structures. The current code can
generate fresh outputs in new directories. Exact replay of a dated result
uses that result's source and software versions, including any source guards.
Historical output inventories identify the captured files. Fresh run sidecars
can legitimately differ in absolute paths, version and source hashes, Git
status, or elapsed time. Scientific comparisons should preserve ordered
identities and compare the numerical results separately from those fields.

The M8.7 checkpoint `693e92b4047a88f4024f82a27a715c6c45a61732` used the
legacy regression driver's `--public-abu` mode to check expected interface
changes against v0.1.0. Both sides still reported version 0.1.0 during that
comparison. The later 0.2.0 version output was checked on clean installations.
The seven legacy protein cases compare coordinates, scores, descriptors, ranks,
and tiers exactly. The historical M8.6 report describes the pre-integration run.
