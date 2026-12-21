# Supplementary files

Curated data and summary tables for the manuscript "PRISMA Guided Curation
and Metadata Recovery of Global Viroid Sequence Records". Records were
retrieved from NCBI nuccore with the query `Viroids[Organism]` on
14 December 2026: 17,285 retrieved and 17,154 included
(14,828 natural hosts and 2,326 *Nicotiana benthamiana*).

The raw GenBank and FASTA downloads are not included. The accession lists
in the tables below are sufficient to retrieve the same records from NCBI.

## Curated dataset

- `02_prisma_filtered.tsv` — 17,154 records that passed screening, with
  raw GenBank fields (24 columns).
- `02_exclusion_log.tsv` — 131 excluded records with stage and reason.
- `02_prisma_counts.json` — screening counts: 17,285 identified, 131
  excluded (103 nonviroid, vector, satellite, or phage entries and 28
  outside the 100 to 2,000 nt length range), 17,154 included.
- `03_metadata_recovered.tsv` — 17,154 included records after metadata
  recovery (35 columns). Effective values are in `eff_host`, `eff_country`,
  and `eff_year`, each with a source tag (`host_source`, `country_source`,
  `year_source`). Known after recovery: host 17,132 (99.87%), sample
  country 6,067 (35.37%), collection year 4,215 (24.57%).
- `03_recovery_summary.json` — recovery coverage before and after each
  step, with source breakdowns.
- `03_remaining_unknown_sample.tsv` — 200-record sample of records with
  unresolved values.

## Manuscript and summary tables

- `13_manuscript_tables.xlsx` — combined manuscript tables in six sheets:
  T1_PRISMA_Flow, T2_Metadata_Recovery, T3_Taxa_Summary,
  T4_Top_Distributions, T5_PRISMA_Completeness, and
  T6_Country_Host_Diversity.
- `13_manuscript_tables_summary.md` — summary of the combined tables and
  headline numbers.
- `04_table_prisma_flow.tsv` — 9 rows. Selection flow counts.
- `04_table_metadata_recovery.tsv` — 3 rows. Recovery performance for
  host, country, and year.
- `04_table_taxa_summary.tsv` — 89 rows. Per-taxon record counts by host
  group and length range.
- `04_table_top_distributions.tsv` — 75 rows. Top 25 hosts, sample
  countries, and collection years.
- `05_table_prisma_completeness.tsv` — 20 rows. Field completeness across
  analytical strata.
- `10_table_country_host_diversity.tsv` — 203 rows. Unique viroid taxa per
  country, host, and region.

## Logs and audit input

- `01_download_log.json` — query, retrieval counts, and download log.
- `results_summary.json` — headline numbers in the schema read by
  `scripts/audit_numbers.py`. Audit the release with:

```bash
python3 scripts/audit_numbers.py \
  --summary supplementary/results_summary.json \
  --metadata supplementary/03_metadata_recovered.tsv
```

## License

The supplementary data in this folder are licensed under the Creative
Commons Attribution 4.0 International License (CC BY 4.0).
See `../LICENSE-DATA.md`.
