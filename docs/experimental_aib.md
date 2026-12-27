# Experimental AIB screening

```bash
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa aib --output data/processed/1l63-aib.csv
```

Select `aib` explicitly (case-insensitive). The screen uses the first PDB
model and standard amino acids in the supplied protein chains. Use the
[verified example input](examples.md#public-inputs) to reproduce this command.

AIB has an achiral Cα with two methyl substituents and no Cα hydrogen. The
model moves both methyls together from the pinned CCD's ideal coordinates
into a proper rigid frame defined by target N, Cα and C. It preserves both
methyl bond lengths and their mutual angle while keeping the input backbone
fixed. The CSV records named coordinates and realized angle deviations.
The methyl labels are chemically interchangeable for geometric comparison.
Their spatial positions may have different contacts in a protein.
[AIB CCD provenance and attribution](../ncaa_site_rec/data/ncaa/AIB_NOTICE.md)

`AIB-000` is the single fixed heavy-atom placement. It has an empty torsion
mapping and ignores the seed. Leave out sampling and classification
options. Each methyl excludes its target N and C contacts. Target Cα is
omitted, while target O/OXT and eligible surrounding heavy atoms can
contribute to overlap. There are no eligible internal methyl pairs.

Complete sites receive an overlap rank, with the same minimum rank for
exact ties. Failed placements and incomplete scores remain in the CSV
with diagnostics. An incomplete row can retain constructed geometry, with
blank overlaps and ranks. All AIB sites are unclassified.

The model can place AIB on a backbone even when its methyl coordinates
differ from those in the deposit. After exchanging labels, the 1FEV site
differed by 0.799 Å RMSD and the cause remains unresolved. The two 1JOH
chains are related copies of one construct. No canonical RNase S reference
qualified as a construct match. These comparisons address reconstruction
on observed backbones. One fixed state does not establish conformational
coverage or empirical preference. Overlap does not predict folding,
stability, or translational incorporation. [AIB reconstruction case](computational_cases/aib/M9.5.md)
