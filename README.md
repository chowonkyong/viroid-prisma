# PRISMA Guided Curation and Metadata Recovery of Global Viroid Sequence Records

Code and supplementary data for the manuscript:

> Kim, J.; Shin, C.; Min, D.; Choi, H.; Lee, B. C.; Hong, J.-S.; Cho, W. K.
> PRISMA Guided Curation and Metadata Recovery of Global Viroid Sequence Records.
> *Plants* (submitted / in preparation). Manuscript DOI will be added after publication.

## Overview

Public viroid sequence records in NCBI nuccore were curated and audited
following the PRISMA 2020 framework, adapted for sequence records.
Missing host, sample country, and collection year values were recovered
from record text and linked records. Every recovered value keeps a source
tag that shows whether it came from a structured field, free text, or a
linked record. Records from natural hosts and from the model host
*Nicotiana benthamiana* were analysed separately throughout.

## Data source

- Database: NCBI nuccore
- Query: `Viroids[Organism]`
- Retrieval date: 14 December 2026
- Search cap: 100,000 records, so that no records were cut off by the cap

## Key numbers

| Item | Records |
|---|---:|
| Retrieved | 17,285 |
| Excluded | 131 (0.76%) |
| Included | 17,154 (99.24%) |
| Natural hosts | 14,828 (86.44%) |
| Model host *Nicotiana benthamiana* | 2,326 (13.56%) |
| Known host after recovery | 17,132 (99.87%) |
| Known sample country after recovery | 6,067 (35.37%) |
| Known collection year after recovery | 4,215 (24.57%) |

Exclusions comprised 103 nonviroid, vector, satellite, or phage entries
and 28 records outside the length range of 100 to 2,000 nt.
Submitter country was derived independently for 16,460 records (95.95%).
A further 86 records (0.50%) held only a fallback copy of the collection
country. These copies were flagged and were not counted as independent
submitter data. Submitter country remained undetermined for 608 records
(3.54%).

## Requirements

- Python 3
- NumPy
- matplotlib

Install the Python packages with `pip install -r requirements.txt`.

The pipeline uses the Python standard library to call NCBI E-utilities
directly. No Biopython, pandas, or SciPy is required.

## How to run

Set an email address for NCBI Entrez before downloading:

```bash
export NCBI_EMAIL="your_email@example.com"
```

Run the full pipeline from an existing download:

```bash
python3 prisma_viroid.py --base-dir . all
```

Include a fresh download:

```bash
python3 prisma_viroid.py --base-dir . all --include-download
```

Run single steps:

```bash
python3 prisma_viroid.py --base-dir . download
python3 prisma_viroid.py --base-dir . filter
python3 prisma_viroid.py --base-dir . recover
python3 prisma_viroid.py --base-dir . analyze
python3 prisma_viroid.py --base-dir . fig01
python3 prisma_viroid.py --base-dir . tables
python3 prisma_viroid.py --base-dir . check
```

Figure commands `fig01` to `fig11` match the manuscript figure numbers.
Note that `fig09` needs the diversity table produced by `fig08`, so run
`fig08` first. The `check` command runs `scripts/audit_numbers.py` and
needs `results_summary.json` in the base directory. To audit the released
numbers without rerunning the pipeline:

```bash
python3 scripts/audit_numbers.py \
  --summary supplementary/results_summary.json \
  --metadata supplementary/03_metadata_recovered.tsv
```

## Files

- `prisma_viroid.py` — the full pipeline: download, screening, metadata
  recovery, analysis, figures 1 to 6, manuscript tables, and the numeric
  audit entry point.
- `scripts/audit_numbers.py` — numeric audit. It checks cohort arithmetic,
  stated percentages, and percentage sums against `results_summary.json`.
- `supplementary/` — curated dataset and summary tables: the 17,154
  included records before and after metadata recovery, the 131-record
  exclusion log, manuscript tables as a combined Excel workbook, and the
  download, screening, and recovery logs. See `supplementary/README.md`
  for the file list and row counts.
- `figures/` — Consolidated main Figures 1 to 6 and the graphical abstract are in figures/. Figure 1A is the PRISMA 2020 flow diagram (17,285 retrieved, 131 excluded, 17,154 included). See
  `figures/README.md` for the file list.

## Citation

If you use this code or the curated dataset, please cite the manuscript
above and the archived release:

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25468777.svg)](https://doi.org/10.5281/zenodo.25468777)

Archived release v1.0.0: https://doi.org/10.5281/zenodo.25468779

## License

The source code is licensed under the MIT License. See `LICENSE`.

The supplementary data and figures are licensed under the Creative Commons
Attribution 4.0 International License (CC BY 4.0). See `LICENSE-DATA.md`.
