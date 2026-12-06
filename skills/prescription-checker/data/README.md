# Data for prescription-checker

## ddinter_interactions.csv.gz

The full [DDInter](https://ddinter.scbdd.com/) download, merged into one file. Licensed CC BY-NC-SA 4.0: credit DDInter (see Cite below), non-commercial use only, and share changes under the same licence. This licence covers the DDInter files in this folder, not the skill code.

- Built from all 14 ATC files (`code_A.csv` through `code_V.csv`) downloaded from https://ddinter.scbdd.com/download/ on 2026-12-06: 507,655 rows.
- The same pair appears in several files (once per ATC code of each drug). Merged to one row per unordered drug pair, with the two drugs in alphabetical order: 234,981 rows. No pair had two different levels.
- Columns unchanged: `DDInterID_A, Drug_A, DDInterID_B, Drug_B, Level`. Gzipped (1.6 MB); the skill reads it as is.
- To use a newer release, download the 14 files and pass the folder with `--ddinter-dir`.

## ddinter_demo_subset.csv

A subset of the [DDInter](https://ddinter.scbdd.com/) download, licensed CC BY-NC-SA 4.0.

- Built from all 14 ATC files (`code_A.csv` through `code_V.csv`) of the DDInter download, captured 2026-12-05.
- Keeps every row where `Drug_A` or `Drug_B` is one of the demo patient's six medicines: apixaban, furosemide, lisinopril, digoxin, metoprolol, alendronic acid.
- 3,734 unique rows, sorted by drug name. Columns unchanged: `DDInterID_A, Drug_A, DDInterID_B, Drug_B, Level`.

`--demo` uses it so the demo output stays fixed. Every other run uses `ddinter_interactions.csv.gz`.

## ddinter_drug_names.csv

The names of every drug in [DDInter](https://ddinter.scbdd.com/), licensed CC BY-NC-SA 4.0 like the subset above.

- Built on 2026-12-06 from all 14 ATC files of the DDInter download: every distinct value of `Drug_A` and `Drug_B`, stripped, lowercased and sorted. One column, `name`; 1,971 names.
- It lets the skill tell a real DDInter drug from a misspelling when only part of DDInter is loaded (`--demo`, or an incomplete `--ddinter-dir`). A name in this file with no rows in the loaded DDInter data is reported as `NOT CHECKED (full DDInter not loaded)`, never as unknown or safe.

Cite:

- Xiong G, et al. DDInter: an online drug-drug interaction database towards improving clinical decision-making and patient safety. Nucleic Acids Res. 2022;50(D1):D1200-D1207. https://doi.org/10.1093/nar/gkab880
- DDInter 2.0. Nucleic Acids Res. 2025. https://doi.org/10.1093/nar/gkae726

## Rule tables

Written for this skill. Each row cites its source in `source_name` and `source_url`. Sources were checked on 2026-12-06.

| File | Rows | What it holds |
|---|---|---|
| `synonyms.csv` | brand and alias names | Brand or other name to DDInter generic name; combinations joined with ` + ` |
| `brand_names_rxnorm.csv` | 89 | Common brand names to DDInter generic names, each with its RxNorm concept ID (`rxcui`); see below |
| `class_interaction_rules.csv` | 5 | Drug-drug warnings for whole drug classes, used where DDInter has no graded record or a milder one |
| `drug_condition_rules.csv` | 30 | Drug-condition rules with a condition pattern, age limits, level and source |
| `allergy_groups.csv` | 4 | Allergy text pattern to the drugs it rules out |

### brand_names_rxnorm.csv

Built on 2026-12-06 from the RxNorm API (RxNav, U.S. National Library of Medicine, https://lhncbc.nlm.nih.gov/RxNav/). For each brand name, `rxcui.json?name=<brand>` gave the concept ID and `rxcui/<id>/related.json?tty=IN` gave its ingredients. A brand was kept only when RxNorm returned ingredients and every ingredient is a drug name in the full DDInter download. Skipped: Microzide, Amaryl, Zofran, Desyrel, Vicodin, Imdur, Cordarone and Toradol (no current RxNorm concept), and Valtrex (valacyclovir is not in DDInter). Names already in `synonyms.csv` take precedence.

Drug lists are separated by `;`. Condition and allergy patterns are Python regular expressions matched against lowercased text with brackets removed.
