# Experimental AIB screening

```bash
rana rank --pdb input.pdb --chain A --ncaa aib --output aib-sites.csv
```

`aib` is case-insensitive and must be selected explicitly. RANA uses the
first PDB model and the standard protein residues from all supplied chains
under the existing screening environment policy. The target chain assigns
site identities by chain, author residue number and insertion code.

The bundled wwPDB CCD pin represents neutral free AIB. Cα is achiral,
carries no hydrogen and has two methyl attachments. AIB has no
conventional heavy-atom side-chain torsion. RANA evaluates one fixed
heavy-atom state, `AIB-000`, with an empty torsion mapping. The seed has no
effect. Supply neither `--sampling` nor classification thresholds.
[AIB CCD provenance and attribution](../ncaa_site_rec/data/ncaa/AIB_NOTICE.md)

The proper rigid frame is centered on target CA and built from N, CA and C.
It moves both methyls together, preserves their distances to CA and their
mutual angle, and leaves target backbone coordinates fixed. The source is
the CCD ideal geometry. The CSV reports realized angles and deviations
from that geometry. The two chemically equivalent methyl labels can be
exchanged for fixed-frame comparisons. Each spatial position can have
different interactions in an asymmetric environment.

RANA applies the existing heavy-atom radii and squared-overlap kernel.
Each methyl excludes its target N and C contacts. Target CA is omitted,
and target O, OXT and eligible neighboring heavy atoms remain. The one
state has no eligible internal clash pair. Exact overlap ties share
minimum rank. Only complete sites receive a steric rank. The AIB CSV
keeps all attempted rows, with `failed` for invalid placement and
`incomplete` when a placed state cannot be scored. Constructed geometry may
still be present on an incomplete row. Unavailable scores, aggregates and
ranks are blank. Completed sites are unclassified. The metadata records
the fixed placement, overlap policy, graph, symmetry, and resource pin.

Geometric constructibility, reconstruction accuracy, overlap under
frozen coordinates, and observed backbone conformation answer separate
questions. One model state gives coverage of that geometry. It cannot
establish empirical backbone preference or exhaustive physical
conformational coverage. The 1FEV methyl discrepancy remains unresolved,
the two 1JOH chains are related copies, and no canonical RNase S
reference met construct matching. The AIB screening model provides no
predictions of folding, stability, or translational incorporation.
[Preregistered experimental case and limits](computational_cases/aib/M9.5.md)
