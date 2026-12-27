# RANA design guide

RANA measures the geometric accommodation of pAzF, pBpA, Abu, and
experimental AIB in supplied protein structures. Its long-term scope is the
chemical, conformational, and structural compatibility of substitutions
within protein environments, independently of how the substitutions are
introduced. Cellular uptake, membrane transport, metabolic availability,
aminoacylation, incorporation efficiency, and manufacturing are outside
that scope.

## What a screen measures

Placement asks whether the substitution geometry can be constructed on
the fixed target backbone. Reconstruction asks how closely that geometry
matches atoms in a deposited structure. The steric score measures overlap
under the supplied coordinates. Observed backbone angles describe the
deposited model. Empirical conformational preference requires separate
evidence. None of these outputs estimates folding, stability or translational
incorporation.

### Input and site descriptors

`rana rank` takes `--pdb`, `--ncaa` and `--output`. Defaults are chain
`A` and seed `42`. Aliases are case-insensitive.

| Chemistry | Accepted names | Geometry |
| --- | --- | --- |
| pAzF | `pazf`, `azf`, `4ii` | RDKit ETKDGv3 initial geometry and 12 fixed Phe-like torsion combinations |
| pBpA | `pbpa`, `bpa`, `pbf` | Pinned PBF CCD and a nested deterministic coarse/fine grid |
| Abu | `abu`, `aba` | Pinned ABA CCD and a deterministic χ1 grid |
| AIB, experimental | `aib` | Pinned AIB CCD and one fixed, seed-independent state |

The PDB parser uses the first model and Biopython's alternate-location
selection. It retains standard amino acids. All supplied protein chains
contribute to the environment. Supply an assembly directly if those contacts
matter. Residue identity includes chain, author number and insertion code.
`--functional-residues A:11,A:10B` records distances to positions with Cα in
the target chain. `rana inspect` provides the structural descriptors for all
retained chains without placing a substitution.

| Descriptor | Interpretation |
| --- | --- |
| SASA | Observed residue solvent-accessible surface area from Shrake–Rupley, 500 points per atom. Explicit H/D may contribute to SASA. |
| RSA | SASA divided by the Tien 2013 residue reference area. Values can exceed one. |
| `ca_neighbors_8a` | Count of other Cα atoms at distance strictly less than 8 Å across supplied chains. |
| `distance_to_functional_site_ca` | Minimum Cα distance to supplied positions, including zero at an annotated position. |

Descriptors describe the input structure. Functional distances, RSA and
packing do not enter the geometric tier rules.

### Overlap, ranks and diagnostics

RANA scores each retained placement by summing
`max(0, radius_i + radius_j − distance_ij)²` over included side-chain to
environment heavy-atom pairs. Radii in Å are C 1.70, N 1.55, O 1.52 and
S 1.80. The target side chain and Cα are omitted, target N/C/O/OXT remain
where present, and the bonded contacts excluded by each chemistry are
identified by full residue identity. The score has units of Å² and carries
no energetic calibration.

pAzF and pBpA rank complete sites independently by minimum overlap and RSA.
The low-clash fraction counts complete sampled states at or below a cutoff
and can also be ranked. It has no probability weighting. For pAzF, cutoff
10.0 Å² and favorable fraction 0.5 are the defaults. A site at or below the
cutoff is favorable when its fraction reaches the threshold and limited
otherwise. A minimum above the cutoff is unfavorable. For pBpA a cutoff
alone enables the fraction, and both options are required for a tier.
Abu and AIB remain unclassified and rank complete sites by minimum overlap
only. Exact ties share the minimum rank (for example, 1, 1, 3). Glycine
and proline flags describe backbone context.

Rows retain `status` and diagnostics (see `reason`). pAzF and pBpA can mark
a site with missing anchors as skipped. For Abu and AIB the corresponding
row records a placement or scoring failure. An incomplete evaluation keeps
diagnostics and leaves the partial aggregate unranked. Inspect counts in
the CSV or sidecar. A run may exit successfully with some failed sites.
A run that scored zero sites exits with status 1 after writing diagnostics,
unless an earlier input error prevents the scan.

The residue-ordered CSV and JSON sidecar identify policy, inputs, results,
dependency versions and source hashes. For a dated replay use the recorded
source and environment. [Examples](examples.md) · [Reproducibility guide](reproducibility/index.md)

### pAzF and pBpA

pAzF counts the Cartesian product of χ1 = {−60°, 60°, 180°} and χ2 =
{−90°, 0°, 90°, 180°}. The seed affects the initial embedding. The 12 states
are a Phe-like proxy. Both aromatic paths place a constructed Cβ from the
target backbone and exclude its bonded N/C contacts. The pAzF implementation
retains the full-identity exclusion introduced in M6.
[Insertion-code repair](m6_insertion_code_validation.md)

pBpA uses the pinned PBF ideal geometry and named torsions χ1 (N–CA–CB–CG),
χ2 (CA–CB–CG–CD1), τ1 (CE1–CZ–CN1–ON2) and τ2 (ON2–CN1–CT–CI1).
The coarse grid uses the pAzF χ values and τ1/τ2 values of −135°, −45°, 45°
and 135°. Fine adds χ2 at ±135° and τ1/τ2 at −180°, −90°, 0° and 90°.
The coarse conformer order and coordinates form an unchanged prefix of
fine. Graph-valid atom-label equivalence and fixed-anchor RMSD determine
duplicates. Internal pairs separated by more than two bonds are screened
at a distance-to-radii ratio of 0.60 using C/N/O/S radii
1.70/1.60/1.55/1.80 Å. This uses a separate radius table from the environment
score. The deduplication tolerance is 0.05 Å. [Case, template and replay](computational_cases/pbpa/README.md)

In the historical feasibility checks, all nine combinations of ratio
{0.55, 0.60, 0.65} and RMSD tolerance {0.02, 0.05, 0.10 Å} gave the same
dispositions. Coarse yielded 192 raw, 0 rejected, 144 duplicate and 48
retained states. Fine yielded 1,536 raw, 0 rejected, 1,152 duplicate and
384 retained states. The smallest internal ratio was 0.766962 for CE2–CI1
(2.607672 Å, graph distance 4). Six structurally preselected 1L63 sites
were checked in the feasibility probe. Five minima decreased and one was
unchanged. Those observations concern finite geometric coverage.

### Abu and experimental AIB

The extended CCD representation records chemical identity, resource
provenance, named atoms and bonds, polymer connection atoms and leaving
atoms, attachment edges, stereochemistry, atom-label symmetry and an
ordered torsion list. The runtime validates the pinned bytes and uses the
CCD ideal coordinates. Molecular graph roles are distinct from placement
and scoring policy.

Abu keeps an S stereocenter at CA, the named CB/CG side chain, and χ1
(N–CA–CB–CG). Its 12/36/360 positions use the half-open interval
[−180°, 180°). Scores omit CB-to-target N/C contacts. There are zero
eligible internal pairs. The sidecar identifies the template and grid
coordinate hashes (little-endian float64 in template atom order).
[ABA notice](../ncaa_site_rec/data/ncaa/ABA_NOTICE.md) · [Abu studies](computational_cases/abu/README.md)

AIB is achiral at CA with two methyl substituents and zero side-chain
heavy-atom torsions. Both methyls move together through a proper
CA-centered frame derived from N/CA/C. The model preserves methyl lengths
and their mutual angle and scores just `AIB-000`. Both methyls exclude
contacts with target N/C. A graph-valid methyl-label exchange can be used
to compare named placements in a fixed frame. The two spatial positions
can interact differently. [Experimental AIB geometry and limits](experimental_aib.md)

## Independent backbone measurements

`rana rama` measures signed φ and ψ along PDB peptide links verified from
record order, chain and segment boundaries, and selected C-to-next-N
distance. It records unavailable angles and exports a descriptive plot.
Coordinates and display settings never enter the substitution scoring.
[Connectivity and visualization conventions](ramachandran.md)

## Historical proposals

Earlier plans proposed a functional exclusion zone, composite weighting
(0.30/0.35/0.25/0.10), stability or load-bearing metrics, and broader
recommendation tiers. Those proposals and their scaffolding are separate
from `rana rank`. The current tool provides fixed-coordinate geometry.
Additional constraints, energetics and independent experimental validation
remain research directions.
