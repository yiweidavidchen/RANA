# Proposed M9.8 release review

Review the experimental AIB integration and optional backbone plotting
interface as separate decisions. The M9.7 package version stays at 0.2.0.

1. Review the AIB option name, experimental label, seed independence,
   preserved fixed-state model, unclassified output and failure semantics.
   Check that user-facing interpretation stays within fixed-coordinate
   geometry. Carry the 1FEV discrepancy, 1JOH chain dependence and
   canonical-reference eligibility decision forward unchanged.
2. Review the separate `rama` command. Confirm the supported PDB subset,
   connectivity evidence, signed-angle conventions, unavailable-angle
   diagnostics, fixed global axes, zoom bounds and optional plotting
   dependency. Assess figure readability using the output CSV for site
   identities. Any additional structure format is a separate design choice.
3. Review the distribution policy and attribution. Wheel and sdist carry
   the pinned runtime templates and notices. A complete Git checkout is
   the supported source for formal tests, research fixtures and historical
   replays. Verify the manifest, runtime import origins and optional
   dependency boundary from a fresh candidate checkout.
4. Recheck the exact numerical comparison against v0.2.0 and the intended
   interface allowlist. Confirm that supported legacy defaults, scoring,
   schemas and replay guards still pass. Review hashes of intended
   candidate artifacts and preserve all historical manifests.
5. Decide the version and release notes after review. Obtain explicit
   maintainer authorization for version changes, a release tag and
   publication. Ding et al. and M9-L1 remain independent research.

New scoring policies, empirical backbone preferences, and M10 are outside
this release review.
