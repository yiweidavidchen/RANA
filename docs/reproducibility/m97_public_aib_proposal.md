# M9.7 public AIB integration proposal

Maintainer review is required before implementation. The proposal keeps the
AIB screening decision and the visualization decision independently reviewable.

## Public AIB screening

1. Review what the frozen fixed-backbone model reports. Preserve CA-centered
   proper rigid placement, one seed-independent zero-torsion state,
   symmetry-aware evaluation diagnostics and the existing overlap radii
   and exclusion policy. The results describe geometry under fixed coordinates.
   Resolve whether to expose AIB as explicitly experimental or keep it internal
   pending a broader reconstruction benchmark. Treat the 1FEV discrepancy
   and absence of a matched RNase S reference as evidence limitations.
2. Agree on the minimum supported public entry point, accepted residue
   aliases, option eligibility, and CSV and sidecar semantics. Require explicit
   AIB selection and retain all existing defaults. Describe the single state
   as coverage of this placement model. Preserve failure rows and explain
   missing descriptors. Define how unclassified steric output may be compared
   within a run. Cross-chemistry score normalization and classification
   thresholds would need separate scientific justification.
3. If public opt-in is approved, review AIB CCD attribution and byte pins,
   package resources, normalized chemistry identity, and schema
   compatibility. Keep the validation-only coordinate reader and archived
   experimental files outside the public runtime. Require focused tests
   for options, identity, geometry, failure handling, and package
   installs, followed by the formal suites and exact legacy regression.
4. Review user documentation and release readiness separately. State the
   constraints of fixed-coordinate constructibility, deposited reconstruction
   accuracy and steric overlap. The limited M9.5 observations support
   neither population-level backbone preferences nor inference about
   folding, incorporation, or protein stability.

## Optional Ramachandran visualization

Review an opt-in inspection or report output independently of the public AIB
screening decision. A small interface could take measured phi/psi descriptors
with full model, chain and residue identities and emit a point-data CSV and
an SVG. A global panel could be the default view when requested, with an
explicit zoom setting and an optional PNG preview. Fix the global axes at
±180°, preserve exact point coordinates and signed-angle conventions, and
export the unplottable sites and reasons alongside the plotted data. Record
the display bounds, descriptor conventions and source in metadata.

Require verified peptide connectivity and explicit altloc and model handling
for any descriptor source. The approval should specify supported input
formats, connectivity semantics, and whether the plotting dependency remains
optional. Keep plotting separate from scoring, ranking and classifications.
Test with synthetic angles, duplicate residue numbers across chains,
overlapping labels, missing angles, and fixed axes. Review this interface
and its dependency footprint separately from the AIB release gate.

The Ding et al. literature context and prospective M9-L1 review remain
independent of these decisions.

