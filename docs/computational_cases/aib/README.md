# AIB chemical component pin

This case fixture preserves the wwPDB CCD record for neutral free α-aminoisobutyric acid (2-amino-2-methylpropanoic acid), `AIB`. The v0.3.0 candidate bundles the same bytes for [experimental AIB screening](../../experimental_aib.md). The measurements and representation proposals below record the earlier milestone.

| Provenance | Value |
|---|---|
| Source and distribution | [Official wwPDB CCD entry via RCSB PDB](https://files.rcsb.org/ligands/view/AIB.cif) |
| Retrieved | 2026-12-24 08:41:50 UTC |
| CCD revision | 2024-09-27, last audit action “Modify PCM” |
| File | [AIB.cif](AIB.cif), 6,432 bytes |
| SHA-256 | `13312008b6e9737a3e20a4a51a0089b97ab4ad9827d9569c759a7848e02400aa` |

The adjacent Git attributes disable text normalization for the CIF. The [wwPDB usage policy](https://www.wwpdb.org/about/usage-policies) releases archive data under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/) and encourages attribution where possible. Credit the Worldwide Protein Data Bank Chemical Component Dictionary and RCSB PDB distribution. Cite the deposit authors when using the deposited structure data. [CCD documentation](https://www.wwpdb.org/data/ccd) · [RCSB AIB record](https://www.rcsb.org/ligand/AIB)

## Checks executed on the downloaded bytes

Biopython 1.88 parsed the CIF. A one-off RDKit 2026.09.1 check rebuilt and sanitized the explicit-hydrogen graph from named atom, element, formal-charge and bond rows. The check compared all 15 bonds and their orders to the expected named edge set, computed formula/charge/InChIKey, assigned and cleaned stereochemistry from the ideal conformer, and enumerated automorphisms after removing H atoms. Both coordinate sets were confirmed finite and distinct. All assertions passed.

- **Identity.** 16 uniquely named atoms, 15 bonds, formula C₄H₉NO₂, net and per-atom formal charges zero, InChIKey `FUOOLUPWFVMBKG-UHFFFAOYSA-N`. CCD lists ALA as parent and L-PEPTIDE LINKING as component type. The sanitized graph has zero chiral centers, including unassigned centers, and CA has no attached hydrogen.
- **Named graph.** N–CA, N–H, N–H2, CA–C, CA–CB1, CA–CB2, C–OXT and OXT–HXT are single bonds. C=O is the sole double bond. CB1 bonds to HB11/HB12/HB13 and CB2 to HB21/HB22/HB23, all single.
- **Backbone and leaving roles.** The CCD marks N, CA, C, O, OXT, H, H2 and HXT as backbone atoms. The internal heavy backbone is N/CA/C/O. OXT is a terminal heavy atom. N/H/H2 are N-terminal flagged and C/O/OXT/HXT are C-terminal flagged. H2, OXT and HXT are the leaving atoms. In the internal peptide linkage, incoming C(previous) bonds to N with H2 omitted, and C bonds to N(next) with OXT/HXT omitted.
- **Symmetry and torsions.** The heavy graph has exactly two automorphisms, identity and CB1↔CB2 with the backbone fixed. Both branches terminate at their methyl carbon in the heavy graph, so neither can define a conventional side-chain χ angle. Methyl H rotation is outside a heavy-atom model. The two spatial positions can have different contacts in a protein environment.
- **Coordinate provenance.** The neutral-free-component ideal geometry is in `_chem_comp_atom.pdbx_model_Cartn_{x,y,z}_ideal`. The separate `model_Cartn_{x,y,z}` columns list 1AMT as their source via `_chem_comp.pdbx_model_coordinates_db_code`. The ideal columns have an unspecified generation description in this CIF. 1AMT is excluded from an independent reconstruction set.

### Measurements from the CCD ideal columns

| Length | Å | Angle | Degrees |
|---|---:|---|---:|
| N–CA | 1.468685 | N–CA–C | 109.417171 |
| CA–C | 1.505981 | N–CA–CB1 | 109.432175 |
| CA–CB1 | 1.529913 | C–CA–CB1 | 109.482250 |
| CA–CB2 | 1.528752 | N–CA–CB2 | 109.491107 |
| CB1···CB2 | 2.497528 | C–CA–CB2 | 109.524420 |
| | | CB1–CA–CB2 | 109.480148 |

Lengths use Euclidean distances. Angles use the dot product of CA-centered bond vectors. Additional printed digits make the arithmetic reproducible from the CIF's three-decimal Cartesian fields. They carry no experimental precision claim.

## Historical M9.2 representation proposal

Keep the existing `CcdTemplate` approach. Validate it first with AIB and ABA, carrying chemical identity, source and checksum, the named graph with elements/charges/bond orders, ideal coordinates, backbone roles and ordered anchors, connection atoms and per-end leaving atoms, attachment edges, named stereochemical expectations, allowed label permutations and an ordered torsion tuple. ABA's expected CA assignment is S and AIB's explicitly verified CA state is achiral. Keep “unspecified” available separately. Make the empty torsion tuple valid. Name resolution should survive atom reordering and callers should receive independent molecules.

Decide in M9.2 whether graph roles are derived once from verified CCD rows or declared and cross-checked against those rows. Decide whether to store the allowed permutations explicitly or derive and validate them against fixed backbone roles. Keep any shared-loader work narrow and retain the released ABA consumer and metadata behaviors through the baseline protocol. The single-state sampler, dual-substituent placement, exclusion mask, overlap, backbone descriptors, and rank/classification policies are separate consumers for later milestones. Public registration and distribution remain later decisions.
