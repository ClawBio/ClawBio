# Data for pgx-prescription-checker

## pgx_live_snapshot.json

The CPIC API (`pair_view` and `recommendation_view`, https://api.cpicpgx.org/v1) and DGIdb GraphQL (https://dgidb.org/api/graphql) results for the 17 knowledge-base drugs and atorvastatin, saved by the skill's own `fetch_evidence()` on the date in its `captured` field. Used only for `--demo`, `--no-fetch` and the tests; every other run queries CPIC and DGIdb live. Regenerate it with `fetch_evidence()` when CPIC updates a guideline.

CPIC terms of use: https://cpicpgx.org/license/ (now redirects to the ClinPGx data usage policy). DGIdb: cite Cannon M, et al. DGIdb 5.0. Nucleic Acids Res. 2024;52(D1):D1227-D1235. https://doi.org/10.1093/nar/gkad1040

Genotype calls come from `skills/pharmgx-reporter` at run time; no genotype data is bundled here. Drug-drug interaction data (DDInter) is not used by this skill; see `prescription-checker`.
