# Data for pgx-prescription-checker

## pgx_live_snapshot.json

The CPIC API (`pair_view` and `recommendation_view`, https://api.cpicpgx.org/v1) and DGIdb GraphQL (https://dgidb.org/api/graphql) results for the 17 knowledge-base drugs and atorvastatin, saved by the skill's own `fetch_evidence()` on the date in its `captured` field. Used only for `--demo`, `--no-fetch` and the tests; every other run queries CPIC and DGIdb live. Regenerate it with `fetch_evidence()` when CPIC updates a guideline.

CPIC terms of use: https://cpicpgx.org/license/ (now redirects to the ClinPGx data usage policy). DGIdb: cite Cannon M, et al. DGIdb 5.0. Nucleic Acids Res. 2024;52(D1):D1227-D1235. https://doi.org/10.1093/nar/gkad1040

## ddinter_pgx_subset.csv

A subset of the [DDInter](https://ddinter.scbdd.com/) download, licensed CC BY-NC-SA 4.0 (not MIT).

- Built from all 14 ATC files of the DDInter download, captured 2026-12-05.
- Keeps every row where both drugs are among the skill's 17 knowledge-base drugs or atorvastatin (the demo patient's other medicine). 126 rows. Columns unchanged.

Used for `--demo`, the tests and `--no-fetch`. Otherwise the skill downloads the full tables into `~/.cache/clawbio/ddinter` (or `CLAWBIO_DDINTER_DIR`).

Cite: Xiong G, et al. DDInter. Nucleic Acids Res. 2022;50(D1):D1200-D1207. https://doi.org/10.1093/nar/gkab880
