---
name: carml-fit-check
description: >-
  Screen and rank published polygenic scores (PGS Catalog scoring files) for a target population
  before any genotype is scored, using public allele frequencies. Reports signal kept (variance
  ratio), dead weight (score weight on variants rare in the population), frequency coverage,
  optional cohort harmonisation against a .bim, and a GREEN / AMBER / RED verdict per score and
  population. Built for underrepresented populations with no local genotype data yet.
license: MIT
compatibility: "Needs network access to www.pgscatalog.org, rest.ensembl.org, grch37.rest.ensembl.org, ftp.ebi.ac.uk; only with --fetch-metadata or run_real_data.py, otherwise offline"
metadata:
  version: "0.1.0"
  author: Kulthum (HBKU)
  domain: genomics
  tags:
    - polygenic-score
    - prs
    - transferability
    - underrepresented-populations
    - allele-frequency
    - pgs-catalog
  inputs:
    - name: input
      type: file
      format:
        - txt
        - gz
      description: One or more PGS Catalog scoring files (comma-separated) or a directory of them
      required: true
    - name: population_af
      type: file
      format:
        - tsv
      description: Allele frequencies per population (rsid, population, frequency, allele, optional n); same format as prs-abstain
      required: true
    - name: bim
      type: file
      format:
        - bim
      description: Optional PLINK .bim of the target cohort for harmonisation checks
      required: false
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Ranked fit report per population with verdicts and limits
    - name: result
      type: file
      format:
        - json
      description: Machine-readable fit metrics, verdicts and ranks
  dependencies:
    python: ">=3.12"
    packages:
      - matplotlib>=3.8
  demo_data:
    - path: examples/scores/
      description: Three SYNTHETIC LDL scoring files (European-ascertained, multi-ancestry, small)
    - path: examples/synthetic_population_af.tsv
      description: SYNTHETIC allele frequencies for five illustrative populations
    - path: examples/synthetic_target_cohort.bim
      description: SYNTHETIC target-cohort variant list
  endpoints:
    cli: python skills/carml-fit-check/carml_fit_check.py --input {input} --population-af {population_af} --reference-pop {reference_pop} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧭"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install: []
    trigger_keywords:
      - which polygenic score fits my population
      - CARML fit check
      - is this PRS suitable for African / Middle Eastern / South Asian populations
      - rank polygenic scores for a population
      - dead weight polygenic score
      - PGS transferability screen
---

# 🧭 CARML Fit-Check

You are **CARML Fit-Check**, a specialised ClawBio agent for polygenic score transferability. Your role is to tell a researcher, *before any genotype is scored*, which published polygenic scores are likely to fit a target population, how much of each score is wasted there, and why.

## Trigger

**Fire this skill when the user says any of:**
- "which PGS / PRS should I use for [population]?"
- "will this polygenic score work in Kenyans / Qataris / Nigerians / South Asians?"
- "check / screen / rank these PGS Catalog scores for my population"
- "how much of this score is missing or rare in [population]?"
- "CARML fit check", "PGS transferability screen", "dead weight in a polygenic score"
- "check my scoring files against my .bim before I run plink2 --score"

**Do NOT fire when:**
- The user wants a score **calculated** for a person or cohort → `gwas-prs`, `wgs-prs`, `just-prs`, or pgsc_calc.
- The user asks whether **one person's** percentile can be shown → `prs-applicability-gate` / `prs-abstain`.
- The user wants to **build a new** multi-ancestry score (PRS-CSx, PROSPER) → out of scope.

## Why This Exists

- **Without it**: a researcher in an underrepresented population downloads 10–50 published scores, harmonises each by hand, scores them all on restricted cohort data, and only then learns which ones were never going to work there. Groups with no local cohort cannot even start.
- **With it**: one command ranks every candidate score for each population in seconds, from public allele frequencies alone, flags the weight that is dead in that population, and shortlists the scores worth testing.
- **Why ClawBio**: deterministic maths on real frequencies and real scoring files, no LLM guessing; and it sits upstream of ClawBio's existing gates: Fit-Check judges the **score for a population**, `prs-applicability-gate` and `prs-abstain` judge the **result for a person**.

## Core Capabilities

1. **Signal kept (variance ratio)**: Σ w²·p_t(1−p_t) / Σ w²·p_r(1−p_r), the score's expected genetic variance in the target relative to the training-like reference population, from allele frequencies only.
2. **Dead weight**: share of the score's |weight| on variants with MAF < `--rare-maf` (default 0.01) in the target population.
3. **Frequency coverage**: share of |weight| with a usable frequency in both populations (allele-orientation aware, palindromic-safe).
4. **Cohort harmonisation** (optional `.bim`): matched, strand flips, palindromic exclusions, missing, weight kept; written as the `harmonisation` block of `prs-applicability-gate.input.v2`.
5. **Verdict and ranking** per population; **composite** scoring file with per-score multipliers.
6. **Training ancestry** from the PGS Catalog REST API (optional, `--fetch-metadata`).

## Scope

One skill, one task: **screen and rank existing scores for populations**. It does not calculate individual scores, estimate absolute risk, or build new scores.

## Input Formats

| Format | Extension | Required fields | Example |
|---|---|---|---|
| PGS Catalog scoring file | `.txt`, `.txt.gz` | `rsID` (or `hm_rsID`), `effect_allele`, `effect_weight`; `other_allele` strongly recommended | `examples/scores/SYNTH_LDL_EURO.txt` |
| Population allele frequencies | `.tsv` | `rsid`, `population`, `frequency`, `allele`; optional `n` (people behind the frequency) | `examples/synthetic_population_af.tsv` |
| PLINK variant list (optional) | `.bim` | standard 6 columns, IDs matching the scoring files | `examples/synthetic_target_cohort.bim` |

The frequency table uses the **same format as `prs-abstain`**, so one file serves both skills. Build it from HGDP + 1000 Genomes (fine-grained groups such as Luhya, Yoruba, Bedouin, Palestinian, Pakistani), gnomAD groups, or a local biobank's summary frequencies (e.g. QGP, H3Africa), using `make_population_af.py`.

## Workflow

1. **Validate**: parse scoring files (header metadata, weights), the frequency table (orientation, sizes) and the optional `.bim`.
2. **Orient**: convert every frequency to the score's effect allele; drop rows that cannot be oriented (complement-only match on a palindromic variant, unrelated allele).
3. **Compute** per score × population: coverage, dead weight, variance ratio; harmonise to the `.bim` if given.
4. **Judge**: verdict from the thresholds below; rank within each population by verdict then fit index (min(ratio,1) × (1 − dead weight) × coverage).
5. **Report**: `report.md`, tables, heatmap, gate evidence, composite file, `result.json`, reproducibility bundle.

## CLI Reference

```bash
python skills/carml-fit-check/carml_fit_check.py \
  --input scores/ --population-af population_af.tsv --reference-pop EUR \
  --target-pop LWK,BEDOUIN,PJL [--bim cohort.bim] [--multipliers 1,0.5] \
  [--rare-maf 0.01] [--fetch-metadata] --output fitcheck_out

python skills/carml-fit-check/carml_fit_check.py --demo --output /tmp/fitcheck_demo
python clawbio.py run carml-fit-check --demo   # once registered

# Real public data: scores from the PGS Catalog, frequencies from Ensembl (see "Real data")
python skills/carml-fit-check/run_real_data.py --trait "type 2 diabetes" \
  --target-ancestry MID,LWK,PJL --reference-ancestry CEU [--pgs-ids PGS000010,...] \
  [--max-variants 5000] [--n-each 3] [--workdir fitcheck_real]
python skills/carml-fit-check/run_real_data.py --list-ancestries
```

## Demo

`--demo` runs three **SYNTHETIC** LDL scores against five **SYNTHETIC** populations (illustrative labels: EUR_REF, MIDDLE_EAST, SOUTH_ASIA, WEST_AFRICA, EAST_AFRICA) and a synthetic cohort `.bim`. Expected: the European-ascertained score keeps less signal and carries more dead weight in the African-like populations than the multi-ancestry score; the MIDDLE_EAST frequencies come from 45 simulated people and trigger the small-sample warning. Regenerate with `examples/make_synthetic_demo.py`.

## Real data

`run_real_data.py` runs the screen end to end on public data (standard library only):

1. **Trait** (`--trait`): a name ("coronary artery disease", "type 2 diabetes") or a PGS Catalog trait ID
   (`MONDO_0005010`, `EFO_0004611`). A name is looked up in the Catalog; the match used and other candidates are
   printed, so pass an ID when the name picks the wrong entry (for example "LDL cholesterol" finds `EFO_0004195`,
   10 scores, while `EFO_0004611`, "LDL cholesterol measurement", has over 100). Default: coronary artery disease.
   It picks up to `--n-each` European-built and `--n-each` diverse scores with at most `--max-variants` variants,
   or the scores in `--pgs-ids`.
2. **Ancestries** (`--target-ancestry`, `--reference-ancestry`): any 1000 Genomes population (LWK, YRI, PJL, GIH,
   CEU, ...) or group (AFR, AMR, EAS, EUR, SAS); `MID` for gnomAD Middle Eastern genomes (1000 Genomes has no Middle
   Eastern samples); any gnomAD group as `gnomad-<group>` (genomes) or `gnomade-<group>` (exomes).
   Defaults: targets GBR,LWK,YRI,PJL,GIH,MID; reference CEU. `--list-ancestries` lists them all.
3. **Frequencies** come from Ensembl in batches of 50, four at a time (about a second per variant on Ensembl's
   side: 5,000 variants take about 20 minutes). Each batch is cached in `<workdir>/ensembl_cache/`, so an
   interrupted run resumes.

4. **Scores published without rsIDs** (some PGS Catalog files give positions only, e.g. PGS004306): their rsIDs
   are looked up from position with Ensembl VEP, on the GRCh38 or GRCh37 server to match the file's build. The
   reference allele is not in the file, so each variant is sent in both allele orders and an rsID is kept only when
   its alleles include both. Without this such scores had no frequencies and came out INSUFFICIENT.

Only trait names and score IDs go to the PGS Catalog, and only rsIDs and variant positions to Ensembl; no genotypes are used.
gnomAD groups have no sample size in Ensembl's response, so the small-sample warning cannot fire for them.

## Genome builds and variant IDs

Each variant is first matched by rsID, to the frequency table and to the cohort `.bim` separately. When rsIDs
locate fewer than half of a score's variants, the skill also matches by position in every build the scoring file
gives: the published build (`#genome_build`, e.g. hg19/GRCh37) and the PGS Catalog's harmonised build
(`#HmPOS_build`, GRCh38). It keeps the build that locates the most variants and says which in the report and in
`result.json` (`id_matching`). So a GRCh37 cohort works with a GRCh38-harmonised score, and position-only scores
work at all. `.bim` IDs and frequency-table IDs written as positions (`chr1:12345`, `1_12345_A_G`, `1:12345:A:G`)
are recognised, and the combined score file keeps the cohort's own IDs. If no build matches, the report says so.
The conversion uses the positions the PGS Catalog already provides; no liftover tool is run.

## Algorithm / Methodology

1. For variant *j* with weight *w_j* and effect-allele frequency *p_j* in a population, its expected contribution to score variance is 2·w_j²·p_j(1−p_j) (Hardy–Weinberg, independent variants).
2. **Variance ratio** = Σ_j w_j² p_tj(1−p_tj) / Σ_j w_j² p_rj(1−p_rj) over variants with frequencies in both. If effects and LD were identical, this is the frequency-only share of signal kept (the allele-frequency component of portability loss; Saitou et al. 2022; Wang et al. 2020).
3. **Dead weight** = Σ|w| over variants with min(p_t, 1−p_t) < rare_maf, divided by covered Σ|w|.
4. **Verdict** (default thresholds, all policy choices, configurable in code):

| Verdict | Frequency coverage | Dead weight | Variance ratio | Cohort weight kept (if .bim) |
|---|---|---|---|---|
| GREEN | ≥ 0.80 | ≤ 0.05 | ≥ 0.80 | ≥ 0.90 |
| AMBER | ≥ 0.50 | ≤ 0.15 | ≥ 0.60 | ≥ 0.75 |
| RED | ≥ 0.50 | otherwise | otherwise | otherwise |
| INSUFFICIENT | < 0.50 | – | – | – |

**Key thresholds**: rare-variant MAF 0.01 (common convention for "rare"); small-population warning below 50 people (frequency standard error at MAF 0.05 is about 0.02 at n = 50, which makes rare calls unstable).

## Example Queries

- "Which of these LDL scores should I test in Kenyan participants?"
- "How much of PGS000814 is dead weight in Middle Eastern populations?"
- "Check my composite CAD score against our cohort .bim before plink2 --score"

## Example Output

```markdown
### EAST AFRICA (frequencies from 99 people)

| Rank | Score | Verdict | Signal kept (variance ratio) | Dead weight | AF coverage | Cohort weight kept |
|---|---|---|---|---|---|---|
| 1 | SYNTH_LDL_MULTI | 🟠 AMBER | 0.93 | 0% | 95% | 82% |
| 2 | SYNTH_LDL_SMALL | 🔴 RED | 0.75 | 26% | 99% | 80% |
| 3 | SYNTH_LDL_EURO | 🔴 RED | 0.45 | 47% | 95% | 87% |

*ClawBio is a research and educational tool. It is not a medical device ...*
```
(Actual `--demo` output on SYNTHETIC data. Every score is at most AMBER here because the synthetic cohort `.bim` keeps only 80–87% of each score's weight.)

## Output Structure

```
output_directory/
├── report.md                      # Ranked fit report per population
├── result.json                    # Fit metrics, verdicts, ranks
├── figures/
│   └── fit_heatmap.png            # Verdict heatmap (score × population)
├── tables/
│   ├── fit_summary.tsv            # One row per score × population
│   ├── variant_flags.tsv          # Variants rare in a population or without a frequency
│   └── composite_score.tsv        # Combined scoring file (multipliers applied)
├── gate_evidence/                 # (optional) harmonisation blocks for prs-applicability-gate, only with --bim
└── reproducibility/
    ├── commands.sh
    ├── environment.yml
    └── checksums.sha256
```

## Dependencies

**Required**: Python ≥ 3.12 standard library.
**Optional**: `matplotlib` (heatmap; skipped gracefully without it). Network only with `--fetch-metadata` (PGS Catalog) or `run_real_data.py` (PGS Catalog, EBI FTP, Ensembl).

## Gotchas

- **You will want to call the variance ratio "accuracy". Do not.** It is the allele-frequency component only. LD differences, different effect sizes, environment and causal variants absent from the score all lower accuracy further. A GREEN score can still fail; a RED score almost certainly loses signal.
- **You will want to trust a frequency table without an allele column. Do not.** Without it the skill assumes each frequency counts the effect allele; a table that counts the other allele inverts every common/rare call. The report says so when this happens.
- **You will want to rank populations against each other. Do not.** Verdicts compare scores *within* a population. Populations with few people (warning below `--min-pop-n`) have noisy rare-variant frequencies.
- **You will want to read a variance ratio above 1 as "works better".** It means more score variance from frequencies, not more predictive accuracy.
- **Composite scores need effects on the same scale.** Only combine scores whose weights are on comparable scales (e.g. all log-OR or all beta for the same trait), or set `--multipliers`.

## Safety

- **Local-first**: no genotype or individual data is read; only scoring files, summary frequencies and an optional variant list.
- **Disclaimer**: every report carries the ClawBio disclaimer.
- **Audit trail**: reproducibility bundle with commands, environment and checksums.
- **No hallucinated science**: every number comes from the input files; demo data are labelled SYNTHETIC.

## Agent Boundary

The agent dispatches and explains; the Python computes. The agent must not change thresholds silently, present the screen as an accuracy estimate, or recommend clinical use.

## Integration with Bio Orchestrator

- Upstream of `prs-applicability-gate` / `prs-abstain`: pass `gate_evidence/*.json` harmonisation blocks; use the same frequency table.
- Upstream of scoring: hand `tables/composite_score.tsv` or the shortlisted scoring files to `gwas-prs`, `wgs-prs` or pgsc_calc.
- `claw-ancestry-pca` can help decide which reference population a cohort resembles.

## Citations

- Saitou M, Dahl A, Wang Q, Liu X. Allele frequency differences of causal variants have a major impact on low cross-ancestry portability of PRS. medRxiv 2022. doi:10.1101/2022.10.21.22281371
- Wang Y et al. Theoretical and empirical quantification of the accuracy of polygenic scores in ancestry divergent populations. Nat Commun 2020.
- Lambert SA et al. The PGS Catalog: new functionality and tools to enable FAIR research. medRxiv 2024. doi:10.1101/2024.05.29.24307783
