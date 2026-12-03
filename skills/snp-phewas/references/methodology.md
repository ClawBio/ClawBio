# SNP PheWAS methodology

How the skill reads, orients, accounts for and harmonizes each biobank's outcomes.

**Datasets** (`datasets.yaml`, `--list-datasets`):

| dataset_id | outcomes | build | access |
|---|---|---|---|
| `pan_ukbb_eur` (default) | 7,160 | GRCh37 | per-outcome tabix files on AWS Open Data |
| `pan_ukbb_afr` / `_amr` / `_csa` / `_eas` / `_mid` | 2,445 / 982 / 2,739 / 1,533 / 1,248 | GRCh37 | same files |
| `finngen_r12` (default) | 2,469 | GRCh38 | PheWeb variant API + per-endpoint tabix files |
| `mvp_eur` (default) | 2,070 (1,221 readable) | GRCh38, autosomes | the GWAS Catalog's harmonized per-study tabix files |
| `mvp_afr` / `_amr` / `_eas` / `_meta` | 1,757 / 1,479 / 500 / 1,731 | same | same |

Pan-UK Biobank counts are the 2024-06-26 manifest, FinnGen's the R12 manifest (md5 pinned).
**Million Veteran Program** (Verma A et al. Science 2024;385:eadj1182) is served by the GWAS
Catalog as one study per (trait, population): 7,537 studies on the 2026-10-19 snapshot. The
catalog (`snp_phewas_mvp_catalog.py`, `catalogs/mvp_outcomes.tsv.gz`) is built offline from
three md5-pinned snapshots in `catalogs/mvp_source/` and lists EVERY study with its access
status: 4,442 harmonized (sorted, indexed, readable), 1,580 held only as an unsorted file
the Catalog has not harmonized, 1,515 deposited without summary statistics. A study with no
readable file is a row with status `source_file_not_readable`, never read and never a null.
BioBank Japan is listed as not included, with the reason.

**Status** (every catalog outcome is exactly one row): `ok`, `low_confidence` (tested;
flagged by Pan-UK Biobank for too few carriers), `not_tested_in_outcome`,
`absent_in_dataset`, `allele_mismatch`, `build_unmappable` (permanent for this variant);
`dataset_unreachable` (an outage, never an absence), `source_file_missing`,
`record_unparsable`, `above_api_reporting_threshold` (FinnGen API: tested, p >= 0.05),
`not_queried` (outside this lookup), `source_file_not_readable` (an MVP study the GWAS
Catalog holds with no position-indexed file; outside every significance denominator) (not
yet: a re-run or a later release can change them); and `outcome_not_in_catalog`, kept apart
(the FinnGen API returns one endpoint its R12 manifest lacks, `K11_GINGIVITIS_PERIODONTAL`).

**Effect allele**: all sources report reference / alternative alleles on the forward strand
of their build, so allele ORDER decides orientation. Same order: kept. Swapped: beta
negated, EAF 1 - EAF, `allele_flip_applied`. Swapped and strand-ambiguous: direction
withheld (`direction_withheld_reason`), p and SE kept. Other alleles: `allele_mismatch`.
EAF is `af_<ancestry>` (Pan-UK Biobank continuous), the controls' `af_controls_<ancestry>`
(Pan-UK Biobank case/control), `af_alt` (FinnGen) or `effect_allele_frequency` (MVP).

**Reading the GWAS Catalog harmonized files** (MVP): lines end in CRLF (stripped from the
header and each record). The file is reference-anchored with ref = `other_allele`, alt =
`effect_allele`. Case/control files carry an odds ratio with `standard_error = NA`: beta =
ln OR, and SE is the one that reproduces the file's own p, because the odds ratio and its
interval are rounded to about three significant digits (on the bundled ischemic heart
disease slice, an interval-width SE missed the file's p on 85 of 150 records by more than
1e-3 in p or 0.05 in log10 p); the interval is used only where p cannot give an SE (p = 0 or
1, a null effect). `p_value` underflows to 0 at strong hits: -log10 p is then derived from
beta / SE in log space (within 2e-11 of scipy over |z| 0.1 to 300) and `status_detail`
says so. A record the Catalog's harmonizer could not orient (`hm_code` 9 or 14-18) keeps
its p and SE; beta and EAF are withheld (`source_not_orientated`). In the two MVP files the
demo slices come from (GCST90475416 and GCST90475929, both harmonized with palindromic mode
`forward`), every record carries code 5, 6 or 10 to 13 (all 19,681,119 and 19,669,670
records read, 2026-10-24); the 38,609 and 38,598 sites their own logs, bundled beside the
demo slices, count as failed (codes 15 and 16) are not in the files. The withhold rule
covers the codes these files do not exercise, such as 9 (palindromic mode `drop`); a code
outside the Catalog's code table
(https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics), or a harmonized file with no
`hm_code` column, is a `record_unparsable` row.

**Harmonization** (`catalogs/biobank_outcome_crosswalk.tsv.gz`, one row per outcome of each
biobank, mapped or not; 2,469 + 7,223 + 7,537 rows): join key `ICD10:<block>` for a Pan-UK
Biobank ICD-10 outcome, `PHECODE:<code>` for a Pan-UK Biobank both-sexes phecode outcome and
the MVP studies on the same code, `PANUKBB:<outcome_id>` for another Pan-UK Biobank outcome
FinnGen or an MVP measurement matched; a FinnGen endpoint takes its match's key. Bases:
`finngen_published_match` (FinnGen's R12 mapping files), `icd10_exact` (an ICD-10-only
definition naming one block whole), `icd10_code`, `phecode_code`, `phecode_same_code`,
`curated_name_match` (the reviewed MVP measurement table,
`catalogs/mvp_measurement_matches.tsv`), `summary_statistic_variant` (an MVP maximum /
minimum: keeps the id, never compared), `icd10_broad_only` (only a broader or narrower
counterpart: NOT compared), `measurement_near_equivalent`, `sex_stratum_only`, `unmapped`.
When several outcomes of one dataset share a key (25 of the 589 Pan-UK Biobank x FinnGen
keys), one representative is compared (one the source tested first, then strongest basis,
then most cases); the others keep their rows.

**Exit status**: when no source answered for any outcome (every read failed), the run is
still written, `result.json` has status `error`, and the script exits 3. A null FinnGen API
answer or a variant absent from a dataset is an answer and exits 0.

**Two views**: by default every biobank is read over its outcomes with a READABLE
counterpart in another biobank of the same lookup, the ones the replication view compares,
one rule for all three (never more of one because its data is quicker to get: FinnGen's
one API request returns every endpoint, and the ones outside the set are not kept). With
the default three that is 1,156 Pan-UK Biobank, 622 FinnGen and 727 MVP outcomes; with
Pan-UK Biobank and FinnGen alone, 589 and 622. The others are `not_queried` rows, and the
report states this first, per biobank, counted from the rows. `--all-outcomes` reads every
outcome in every biobank. A lookup of one biobank alone reads its whole catalog.

**Ancestry**: `--ancestry AFR` reads Pan-UK Biobank AFR and MVP AFR and says that FinnGen
(one population) has no such group; `--ancestry META` reads MVP's multi-population
meta-analysis beside the other biobanks' default groups and says so. A default lookup ends
its report with the other groups and an example command.

**Cost and cache**: each outcome file needs its tabix index, downloaded once into
`--index-cache` (default `~/.clawbio/snp_phewas/index`, or `SNP_PHEWAS_INDEX_CACHE`), keyed
by release. Index sizes, summed from the sources' Content-Length (2026-10-18 for Pan-UK
Biobank and FinnGen in full, 2026-10-19 for the rest): 4.53 GB for the default matched
files (2.15 GB Pan-UK Biobank, 1.10 GB FinnGen, 1.27 GB MVP), 20.0 GB for `--all-outcomes`
(13.54 + 4.37 + 2.12 GB). The CLI says what it will read and download on stderr before it
starts. The `--all-outcomes` wall time is not measured.
