# Data for pgx-prescription-checker

## ddinter_pgx_subset.csv

A subset of the [DDInter](https://ddinter.scbdd.com/) download, licensed CC BY-NC-SA 4.0 (not MIT).

- Built from all 14 ATC files of the DDInter download, captured 2026-12-05.
- Keeps every row where both drugs are among the skill's 17 knowledge-base drugs or atorvastatin (the demo patient's other medicine). 126 rows. Columns unchanged.

Used for `--demo`, the tests and `--no-fetch`. Otherwise the skill downloads the full tables into `~/.cache/clawbio/ddinter` (or `CLAWBIO_DDINTER_DIR`).

Cite: Xiong G, et al. DDInter. Nucleic Acids Res. 2022;50(D1):D1200-D1207. https://doi.org/10.1093/nar/gkab880
