# Reproducible CLI examples

Install from the repository root using Python 3.10 or later. Create and
activate an isolated environment if needed.

## Environment

```bash
python -m venv .venv
# POSIX: source .venv/bin/activate
# PowerShell: .\.venv\Scripts\Activate.ps1
python -m pip install .
```

The installed `rana` command and `python -m ncaa_site_rec.cli` use the
same interface. Install `".[case-figures]"` for plotting or
`-e ".[dev,case-figures]"` to develop and run the complete checkout suite.

## Public inputs

```bash
python -c "from pathlib import Path; Path('data/raw').mkdir(parents=True, exist_ok=True)"
curl -fL https://files.rcsb.org/download/1L63.pdb -o data/raw/1L63.pdb
```

Use `curl.exe` if PowerShell maps `curl` to a different command. The
examples use the unmodified public PDB file, first model and chain A.
Releases from the PDB can change, so verify the local bytes for a matched run.
The historical [7RSA file](https://files.rcsb.org/download/7RSA.pdb) can be
used in place of 1L63 for the RNase A example.

| File | SHA-256 of verified bytes |
| --- | --- |
| `1L63.pdb` | `dbc42255d5f5670725b4f93c00bc58b9996d32437172949081aa0a493caf0825` |
| `7RSA.pdb` | `d8d8a22d3260fb1c72a805d9f8a6affcc496ec65c8aadcb4d7ea8dccf6c63b5f` |

```bash
python -c "from ncaa_site_rec.io.run_metadata import sha256_file; print(sha256_file('data/raw/1L63.pdb'))"
```

## Screen four amino acids

```bash
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa pazf --output data/processed/1l63-pazf.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa pbpa --output data/processed/1l63-pbpa.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa abu --output data/processed/1l63-abu.csv
rana rank --pdb data/raw/1L63.pdb --chain A --ncaa aib --output data/processed/1l63-aib.csv
```

These commands use the public defaults. The verified 1L63 runs scored all
162 sites with 12, 48, 36 and 1 state per site, respectively. pAzF assigns
geometric tiers by default. pBpA, Abu and experimental AIB are unclassified
in these commands. Assess each row's `status` and `reason`. Some failed
rows can coexist with a successful process exit.

## Plot the input backbone

```bash
python -m pip install ".[case-figures]"
rana rama --pdb data/raw/1L63.pdb --output data/processed/1l63-backbone --zoom -105 -35 -80 0 --png
```

In the verified example 160 of 162 residues had both angles and the two
terminal diagnostics remained in the CSV. The zoom and PNG are optional.
The plot observes the input backbone and can be generated before or without
a substitution scan. [Angle and input conventions](ramachandran.md)

## Verify a run

```bash
python -c "import json; from pathlib import Path; from ncaa_site_rec.io.run_metadata import sha256_file; m=json.loads(Path('data/processed/1l63-aib.metadata.json').read_text(encoding='utf-8')); assert sha256_file(m['input']['pdb_path'])==m['input']['pdb_sha256']; assert sha256_file(m['output']['csv_path'])==m['output']['csv_sha256']; print(m['results'])"
python -m pip freeze --exclude-editable > data/processed/environment.txt
```

Run formal tests from a complete Git checkout with the verified
`data/raw/1L63.pdb` and the development extra.

```bash
python -m pytest tests/ -q
```

The [reproducibility guide](reproducibility/index.md) distinguishes fresh
runs from exact historical replay. Keep local structures and generated
results under the ignored input and output directories.

## Historical pAzF reference

The M4.6 run on 2026-10-20 used implementation
`0f938eca19a8f5dd0eed06986b2d7cda29d1f78f`, Python 3.12.14,
NumPy 2.5.4, pandas 3.0.6, Biopython 1.88, RDKit 2026.9.1 and pytest 9.1.1
on Windows AMD64. Both chain A scans used seed 42, cutoff 10.0 Å² and
favorable fraction 0.5. Both succeeded, with 12 states per site and zero
failed or skipped sites.

| Input | Scored | Favorable | Limited | Unfavorable |
| --- | ---: | ---: | ---: | ---: |
| 1L63 | 162 | 60 | 63 | 39 |
| 7RSA | 124 | 54 | 40 | 30 |

The historical suite passed 85 tests in 185.00 seconds. The input and output
hashes, configuration, counts and provenance are in the
[reference record](examples/reference-results.json) and the
[historical dependency snapshot](examples/requirements-m46.txt). These are
execution checks, separate from the later retrospective studies.
