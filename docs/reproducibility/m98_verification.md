# RANA v0.3.0 release-candidate verification

The approved M9.7 implementation was checkpointed on `codex/m9-aib`
as `ffc4b1e1b40dd9d923d7aa7cffd87295f3fde9d2`. The annotated v0.2.0 tag
resolves to `580fa9c7a266236e748b1060fc0d3587b0ccaa43`. M9.8 is the
uncommitted candidate review.

## Scientific and editorial review

The README and guides now separate what each output measures.
Constructibility describes whether a placement can be made on the supplied
backbone. Reconstruction accuracy measures agreement with deposited atoms.
Overlap measures steric compatibility under fixed coordinates. A φ/ψ plot
shows observed conformations. Empirical conformational preference needs
separate evidence. The examples cover all four chemistries and the
independent `rana rama` command.
[Design](../design.md) · [Examples](../examples.md)

AIB remains experimental. `AIB-000` is one fixed, seed-independent
heavy-atom geometry. The 1FEV A:4 methyl RMSD is 0.79872 Å after the
allowed label exchange, and its cause remains unresolved. The 12 sites
in 1JOH's two related chain copies have 0.02266–0.17895 Å RMSDs. No
canonical RNase S reference met the construct-matching criteria. The
case provides no prediction of folding, stability, or translational
incorporation. The Ding et al. note and the M9-L1 proposal remain
independent of release readiness.
[AIB documentation](../experimental_aib.md) · [Reconstruction case](../computational_cases/aib/M9.5.md)

## Figure review and evidence preservation

The original M9.5 global view has crowded labels, and the archived two-panel
legend sits too close to the horizontal axis titles. The publication SVG
puts the legend above the panels and labels the dense observations in
the zoom. The global panel retains all 16 observations and identifies
1JOH B:2. The zoom retains its 15 observations. The artist coordinates
were checked against the sealed plotting CSV at original precision.
Only observed groups appear in the legend. Both historical figures and
their input data retain their SHA-256 values. The 1L63 figure was also
reviewed, and its layout was retained.
[Publication SVG](../computational_cases/aib/ramachandran-observations.svg) · [Original figures and data](../computational_cases/aib/M9.5.md#descriptive-ramachandran-figure)

The M9.5 public index replaces the local interpreter path with a
portable description. The sealed original remains at the M9.7 checkpoint
and in the local archive, with SHA-256
`555189e5a52c75409f12d6a164be79d8ee9d9c33686e32a318e77c3edb12725a`.
All input and output fingerprints and other fields compare exactly.
Local fixture arguments replaced machine-specific paths in two
formal-run helpers. The frozen numerical and historical replay
guards retain their logic and inputs.

## Numerical and formal verification

The full diff against published v0.2.0 was reviewed. Relative to
the verified M9.7 checkpoint, the only change under the runtime
package is `__version__` from 0.2.0 to 0.3.0. M9.8 changes no
scientific implementation, dependencies, or tests. The sealed
M9.7 direct comparison verified 58 unchanged cases, zero mismatches
across 2,006 metrics, and four intended interface changes. Its
coverage included 83,544 legacy conformer scores and 66,096 Abu
scores. The public AIB comparison already matched the research
path at all 286 verified 1L63 and 7RSA sites. These archived
captures were verified in place.
[M9.7 verification](m97_verification.md)

The candidate formal suite passed **458 tests in 560.94 seconds**
on Python 3.13.12 using the pinned local 1L63 fixture. The fixture
copy was removed after the run. The test log and JUnit record
retain per-test timing.

## Clean package installations

The candidate sdist was built from the reviewed export. The wheel
was built from the unpacked sdist, following the M8 release procedure.
Both artifacts contain the three pinned CCDs and their notices.
Formal tests, case readers, research coordinates and generated runs
are outside the distributions. The clean installations verified
installed import origins, `pip check`, version and help for all
commands, all four default scans and the missing-Matplotlib diagnostic.

| Python | Wheel | sdist | Optional plotting |
| --- | --- | --- | --- |
| 3.10.11 | Passed | Passed | Matplotlib 3.10.8, SVG/PNG/CSV and metadata verified |
| 3.13.12 | Passed | Passed | Matplotlib 3.11.2, SVG/PNG/CSV and metadata verified |

Each chemistry scored all 162 chain-A sites of the verified 1L63
fixture in all four installs. The Python 3.13 scans matched the
pinned captures byte-for-byte, including a separate 124-site 7RSA
pAzF check. On Python 3.10, pAzF and pBpA CSVs differ from the
Python 3.13 comparison environment. Both Python 3.10 artifact
installs produced identical CSVs, and their pAzF, pBpA and Abu CSVs
matched the archived v0.2.0 runs under the same Python 3.10
dependencies. The 3.13 plotting CSV also matched the M9.7 1L63
visualization data exactly. Optional test wheels affected the
test environments only.

| Distribution | SHA-256 |
| --- | --- |
| `rana_ncaa_site_recommender-0.3.0-py3-none-any.whl` | `33ea582a00faae20e738af8f944c01849e0c5c43a8db165cc3bc7eefde790a1e` |
| `rana_ncaa_site_recommender-0.3.0.tar.gz` | `141e39ff3e11e6fe05c7a91bab9c03af4273bdb0176d5d7c6248c5b8e6ad8774` |

## Integrity and review gate

The evidence audit verified 4,761 recorded hash entries, including the original M9.5 coordinates and analysis outputs, both M9.6 and M9.7 raw comparison sets, previous package checks and the candidate outputs.

The original checkout, M8 worktree, detached baseline, and all
pre-existing untracked files were verified against preflight. The
only branch advance was the approved M9.7 checkpoint. The final
release diff was checked for local links, machine-specific paths and
unexpected generated files. Public coordinate record and attribution
links were checked without retrieving new research coordinates.
Generated archives, logs and hash inventories remain outside Git.

The unresolved scientific findings are those of the AIB case.
Setuptools also warns about the existing TOML license table. The
current builds pass, and changing that declaration warrants a
separate review of the minimum build-tool version. Version 0.3.0
remains a candidate for maintainer review.
[Draft release notes](../releases/v0.3.0.md) · [Proposed PR description](../releases/v0.3.0-pr.md)
