# M9 direct numerical regression protocol

## Comparator and preflight

Use RANA v0.2.0 at `580fa9c7a266236e748b1060fc0d3587b0ccaa43` as the direct baseline for M9. Freeze the candidate at an explicit revision with its own checkout and output directory. Confirm both resolved revisions, the annotated release tag, worktree state, and package and study module import paths before each run. In a source run the imported package must resolve under the corresponding checkout. In a distribution run it must resolve under the intended isolated installation. Fail preflight for missing fixtures, hash mismatches, mismatched environments, or an import from the other checkout.

Use a matched reference environment of Windows x64, Python 3.13.12, NumPy 2.5.4, pandas 3.0.6, Biopython 1.88, RDKit distribution 2026.9.1 (runtime 2026.09.1), and pytest 9.1.1. Capture actual platform, executable, versions, import paths, CLI arguments, environment controls, source hashes, resource hashes, and preprocessing profile. Set and report controlled locale and thread/numerical-library settings consistently where applicable. A new platform or environment needs separate evidence and a matched reference run.

| Input | SHA-256 of required bytes |
|---|---|
| `data/raw/1L63.pdb` | `dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825` |
| `data/raw/7RSA.pdb` | `d8d8a22d3260fb1c72a805d9f8a6affcc496ec65c8aadcb4d7ea8dccf6c63b5f` |
| Archived 2FG8 assembly PDB, chain set A–X | `b0921f426e5c6581a2f01ed66816ed4707d619a6a8b3e6f7d7debffc1e94edf3` |
| Archived 2FG8 monomer PDB, chain A | `8cbbf423c182d136091d072966bcf5555a8050925d1ef02b41f5eb7d59d6860c` |
| Expanded 2FG8 assembly mmCIF gzip | `9bedf6e9e326d9504675eb88ffe1847b99b02850430be6ceaff11cc008f5fd66` |
| `configs/2fg8_assembly1.json` | `ac3af2a389cff3e0ea77daa3f64d4709cb8df17f53d579915d240aba0d594ccb` |
| `tests/fixtures/mini_protein.pdb` | `df296caf4888112faf62c431fb5e558b36502a94eafb0f359c50a0b19e225b71` |

The profile and mini fixture hashes above identify the M9.1 Windows checkout bytes (CRLF for both). Use byte-matched copies across both runs. The exact local 2FG8 paths are in the [M8 input inventory](run_m86.py). Record file hashes and exact fixture bytes for synthetic controls before either execution. A future M9 comparator can use the published M8 inputs and controls as references. Its baseline check and outputs must be separate from the existing v0.1.0 replay.

## Protein and interface matrix

All protein cases use target chain A and seed 42 with the full input environment. Run legacy protein cases through the release-equivalent public rank path and instrument production calls for coordinate capture. The seven historical cases have 1,082 site rows and 83,544 conformer scores per side. These counts define coverage checks, with the actual baseline capture defining expected values.

| Chemistry | Cases | Grid and classification |
|---|---|---|
| pAzF | 1L63 (162), 7RSA (124), archived 2FG8 assembly (174) and monomer (174) | 12 per site. Default cutoff 10.0 Å² and favorable fraction 0.5. |
| pBpA | 1L63 coarse and fine (162 each), 7RSA coarse (124) | 48/384 retained for coarse/fine. Cutoff and favorable fraction omitted. |
| Abu | 1L63 coarse, fine and reference (162 each), and mini fixture at all three grids | 12/36/360 per complete site. Fine is the public default. Seed-independent and unclassified. Capture named CB/CG both before and after placement. |

For the interface and failure controls, exercise the mini fixture and frozen synthetic fixtures on both sides.

- Test default and explicit options, registered aliases and unsupported identities, help, version, inspect with a chain-qualified functional annotation, schema, and exit codes. Check pAzF rejects `--sampling`. Check pBpA omitted versus explicit coarse, fine, rejected reference, cutoff-only, fully configured classification, and fraction without cutoff. Check Abu omitted versus explicit fine, all grid selectors, seeds 42 and 7, and rejection of explicit classification options.
- Check marked Gly/Pro sites, exact score ties and first-state tie breaks, same-number sites across chains and insertion codes, missing and degenerate anchors, and injected nonfinite per-conformer scoring. Include pBpA 47/48 and Abu one-state-missing controls, and all-scored, mixed and zero-scored workflows. Confirm incomplete rows preserve diagnostics and coverage while withholding partial aggregates and rank. Preserve each chemistry's released status and terminology.
- Replay 2FG8 preparation into fresh output and compare ordered atom identities and coordinates. Validate both prepared outputs against the matching archived inputs before using them as interchangeable. Run the formal suite in each checkout and inspect the actual CSVs and sidecars as well as exit status.
- Build and inspect wheel and sdist resources and notices. Verify legacy CCD bytes against the package pins. Test source, wheel and sdist installations in isolation and verify their import origins and public defaults. Any new research or package resource needs a recorded scope decision.

## Capture and acceptance

1. Key each site by chain, signed residue number, insertion code and residue name. Preserve row order, missing values and text diagnostics. Record every state in actual execution order with ID or the released pAzF grid ordinal and angle labels, named angles, raw disposition when available, and score or reason. Store unplaced/library and placed coordinates at original precision with corresponding atom labels and their order. Use the released pAzF role mapping and label it as legacy. Save both full arrays returned by legacy placement and the selected scoring atoms. Preserve each library's attached metadata and deterministic coordinate digest.
2. Compare shape, key inventory, status, order, names and every finite numerical value exactly in the matched environment. Compare pose coordinates and state scores individually, complete-site min/mean/median, best-state choice, counts and low-clash fractions, SASA/RSA/packing and any functional distances, ranks, ties, tier and classification flags. Compare missingness masks separately and fail on unexpected nonfinite output. Report mismatch counts, earliest ordered mismatch and maximum absolute and relative finite error per metric. Zero differences are required unless explicitly approved as a change in scientific or public behavior.
3. Preserve raw CSVs, raw sidecars, logs, capture arrays, and input/output manifests. Verify every recorded output digest against actual bytes. For normalized comparison, allow only checkout-specific paths and digests of normalized provenance-dependent artifacts, Git/source inventories and tracked-worktree flags, capture timestamps/durations, and an explicitly approved package version field or help change. Version/help changes need their own assertions. Record exact allowlisted fields. Compare policy versions, template and coordinate hashes, resolved options, IDs, arguments of scientific significance and diagnostic content independently. Keep the comparison artifacts outside tracked evidence.
4. Preserve the [M7 strict replay](../computational_cases/pbpa/README.md), [M8.6 legacy replay](m86_legacy_regression.md), and [M8 Abu evidence](../computational_cases/abu/evidence.json). When archived local outputs are available verify their original manifests in place by reading only. Record missing archives as unavailable. Any new execution gets a fresh destination, input manifest and provenance. A v0.1.0 historical replay and an M9 direct v0.2.0 comparison establish different baselines.

M9.1 freezes these requirements. The numerical matrix is for later authorized execution. The M9.1 formal run is recorded in [the closeout](../computational_cases/aib/M9.1.md).
