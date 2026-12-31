---
name: gwas-gene-prioritizer
description: >-
  Rank protein-coding genes within 1 Mb of a GWAS lead variant by
  colocalisation with tissue eQTLs (computed by coloc-abf-region-run), an LD
  check between GWAS and eQTL leads, and optional differential-expression
  direction, using tier rules fixed in advance; always reports the nearest gene
  as a baseline. Reads the region-fetch skills' outputs; ships type 2 diabetes
  islet case studies on public data.
license: MIT
compatibility: "Needs network access to ftp.ebi.ac.uk, rest.ensembl.org; only prioritizer_fetch.py uses the network, the analysis and --demo run offline"
metadata:
  version: "0.3.0"
  author: Neha Nadeem
  domain: genomics
  tags:
    - gwas
    - gene-prioritisation
    - eqtl
    - colocalisation
    - type-2-diabetes
    - pancreatic-islet
  data_license: >-
    Downloaded at run time, not bundled: GWAS Catalog GCST90018926 summary
    statistics (CC0-1.0); eQTL Catalogue r7 datasets QTD000574, QTD000554,
    QTD000296 (CC-BY-4.0, cite Kerimov 2021 and the original studies);
    Ensembl REST gene annotation and 1000 Genomes LD (EMBL-EBI terms of use).
    Bundled demo data is synthetic (no licence restrictions).
  inputs:
    - name: case_config
      type: file
      format:
        - json
      description: >-
        Locus definition (chromosome, lead position, window, GWAS trait type,
        eQTL datasets with a relevant-tissue flag and sample size n, LD
        population), passed as --input; see case_studies/
      required: true
    - name: data_dir
      type: directory
      format:
        - tsv
        - json
      description: >-
        Directory of region-skill outputs, passed as --data-dir:
        gwas/variants.tsv (gwas-catalog-region-fetch),
        eqtl/<dataset_id>/variants.tsv (eqtl-catalogue-region-fetch),
        ld/ld_pairs.tsv (ld-1000g-region-compute), genes.tsv
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Locus summary, ranked genes with tiers, flags and plain-language reasons, lookups, data sources, disclaimer
    - name: result
      type: file
      format:
        - json
      description: ClawBio result envelope with ranking, locus, parameters and dataset lineage
    - name: tables
      type: file
      format:
        - tsv
      description: gene_ranking, coloc_results, de_support, loci
    - name: figure
      type: file
      format:
        - png
      description: Gene x tissue PP.H4 heatmap
  dependencies:
    python: ">=3.12"
    packages:
      - numpy>=1.26
      - pandas>=2.0
      - matplotlib>=3.8
      - pyyaml>=6.0
    skills:
      - coloc-abf-region-run
  demo_data:
    - path: examples/synthetic_locus/config.json
      description: Demo run config (tissues, relevance flags, eQTL n)
    - path: examples/synthetic_locus/gwas/variants.tsv
      description: SYNTHETIC GWAS slice, 400 variants, planted causal variant syn1_1100000, gwas-catalog-region-fetch format
    - path: examples/synthetic_locus/eqtl/syn_islet/variants.tsv
      description: SYNTHETIC eQTL for six genes in a "relevant" tissue, eqtl-catalogue-region-fetch format
    - path: examples/synthetic_locus/eqtl/syn_other/variants.tsv
      description: SYNTHETIC eQTL for six genes in a "non-relevant" tissue, eqtl-catalogue-region-fetch format
    - path: examples/synthetic_locus/ld/ld_pairs.tsv
      description: SYNTHETIC lead-vs-partner r2 from the simulation's AR(1) LD, ld-1000g-region-compute format
    - path: examples/synthetic_locus/genes.tsv
      description: Six synthetic genes SYNG0001-SYNG0006 with planted roles
    - path: examples/synthetic_locus/de.tsv
      description: SYNTHETIC differential-expression table built from the planted truth
  endpoints:
    cli: python skills/gwas-gene-prioritizer/gwas_gene_prioritizer.py --input {input_file} --data-dir {data_dir} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🎯"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
    install:
      - kind: pip
        package: numpy
      - kind: pip
        package: pandas
      - kind: pip
        package: matplotlib
      - kind: pip
        package: pyyaml
    trigger_keywords:
      - which gene is causal at this GWAS locus
      - gene prioritisation
      - effector gene
      - candidate gene ranking
      - nearest gene versus eQTL colocalisation
      - islet eQTL type 2 diabetes locus
---

# 🎯 GWAS gene prioritiser

You are **GWAS gene prioritiser**, a specialised ClawBio agent for post-GWAS interpretation. Your role is to rank the candidate genes at one GWAS locus by genetic evidence that links the association to each gene's expression, using rules fixed before any data are seen.

## Trigger

**Fire this skill when the user says any of:**
- "which gene is causal / the effector gene at this GWAS locus"
- "prioritise / rank candidate genes near rsXXXX"
- "is the nearest gene the right gene"
- "does the T2D signal act through islet expression of a nearby gene"
- "gene prioritisation", "effector gene prediction", "V2G for this locus"

**Do NOT fire when:**
- The user only wants colocalisation for one gene and one tissue: use `coloc-abf-region-run`
- The user wants variant-level fine-mapping: use `fine-mapping`
- The user wants a variant looked up across databases: use `gwas-lookup`
- The user asks about a gene on another chromosome (trans effects): this skill is cis-only (±1 Mb)
- The user wants clinical risk interpretation for a person: out of scope

## Why This Exists

- **Without it**: the gene nearest the lead SNP is often reported as "the" gene, or a favourite candidate is chosen and evidence is gathered for it alone.
- **With it**: every protein-coding gene in the window is scored by the same pre-specified rules, the nearest gene is reported only as a baseline, and non-significant results are labelled "not detected", never "absent".
- **Why ClawBio**: tiers come from colocalisation posteriors and LD computed on public data, not from literature recall. It adds the gene-level layer to a chain the catalog already has: the region-fetch skills fetch, `coloc-abf-region-run` colocalises one pair, this skill runs that pair test for every gene × tissue and ranks the genes.

## Core Capabilities

1. **Read the region skills' outputs**: GWAS and per-tissue eQTL `variants.tsv`, and lead-vs-partner `ld_pairs.tsv`. `prioritizer_fetch.py` writes the same files where pysam cannot be installed.
2. **Colocalise every gene × tissue** with `coloc-abf-region-run`'s variant pairing and coloc.abf engine (R coloc 5.2.3 parity, large-region prior adjustment, p12 sweep); nothing is recomputed here.
3. **Check LD**: r² between GWAS lead and eQTL lead from `ld_pairs.tsv`, plus a second-signal check; a pair absent from the file is "not tested", never r² = 0.
4. **Assign tiers**: six pre-specified levels with flags; the nearest gene is reported as a baseline.
5. **Look up a variant of interest** and categorise each result: significant, evidence against an effect of a stated size, inconclusive (including underpowered), or not tested, with multiple-testing correction.

## Scope

**One skill, one task.** This skill ranks candidate genes at **one** GWAS locus. It does not discover loci genome-wide, fine-map variants, or test trans effects.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Case config | `.json` | name, gwas {trait_type, source}, eqtl [{dataset_id (unique), tissue, relevant, n}] | `case_studies/case_b_adcy5.json` |
| GWAS slice | `gwas/variants.tsv` | variant_id, chromosome, position_bp, allele_a, allele_b, beta, se, p | `gwas-catalog-region-fetch` output |
| eQTL slice per tissue | `eqtl/<dataset_id>/variants.tsv` | as above plus maf, molecular_trait_id (all genes, not filtered) | `eqtl-catalogue-region-fetch` output |
| LD | `ld/ld_pairs.tsv` | lead_variant_id, partner_variant_id, r2 | `ld-1000g-region-compute` output |
| Genes | `genes.tsv` | gene_id, symbol, chrom (`chr1` = `1`), tss | written by `prioritizer_fetch.py` (Ensembl REST) |

Fetch-only config keys (used by `prioritizer_fetch.py`): chrom, lead_pos, window, URLs, ld_population. Optional: `variant_of_interest` ({rsid, chrom, pos, ref, alt}; without ref/alt, a position with records that differ is reported as ambiguous), `effect_of_interest` (published effect size to test against), `de_path` (DE table with gene_id, log2fc, padj), `params` (override defaults), per-dataset `sdY` instead of `n`.

## Workflow

1. **Fetch** (prescriptive): run `gwas-catalog-region-fetch`, `eqtl-catalogue-region-fetch` (no gene filter) and `ld-1000g-region-compute` into the data-directory layout above, or `prioritizer_fetch.py --case <config> --output <data_dir>`, which writes the same files and `manifest.json`.
2. **Define the locus** (prescriptive): lead = smallest GWAS P in the window. If P ≥ 5e-8, stop at Tier 0: no ranking, colocalisation "not tested".
3. **List candidates** (prescriptive): protein-coding genes on the lead's chromosome with TSS within ±1 Mb of the lead; record the nearest gene (ties reported together).
4. **Colocalise** (prescriptive): for every gene × eQTL dataset (kept apart by `dataset_id`, even when two share a tissue), `coloc-abf-region-run` pairs the variants and computes PP.H0-H4 and the p12 sweep; < 50 shared variants → "not tested" for that pair.
5. **Check LD** (prescriptive): for PP.H4 ≥ 0.8, compute r² between GWAS and eQTL leads; r² < 0.5 → LD_DISCORDANT. Check other genome-wide significant peaks for r² < 0.1 with the lead → POSSIBLE_MULTI_SIGNAL.
6. **Classify DE** (prescriptive, if a DE table is given): concordant, discordant, not_significant or not_tested relative to the direction predicted from the eQTL. If relevant datasets predict opposite directions, the direction is unresolved (DIRECTION_CONFLICT) and DE is not used.
7. **Assign tiers** (prescriptive): apply the table under Algorithm; order within a tier by PP.H4, then number of colocalising tissues, then distance.
8. **Report** (interpretive): explain the top genes and every caveat flag in plain language; keep synthetic and real results separate.

## CLI Reference

```bash
# 1. Fetch public data for a locus (network; ~4-5 min per locus). With pysam and plink installed,
#    the region-fetch skills can write the same files instead (layout under Input Formats).
uv run python skills/gwas-gene-prioritizer/prioritizer_fetch.py \
  --case skills/gwas-gene-prioritizer/case_studies/case_b_adcy5.json --output data/case_b_adcy5

# 2. Prioritise (offline)
uv run python skills/gwas-gene-prioritizer/gwas_gene_prioritizer.py \
  --input skills/gwas-gene-prioritizer/case_studies/case_b_adcy5.json --data-dir data/case_b_adcy5 --output out/case_b_adcy5

# 3. Compare the known-locus positive controls with answers fixed before any run
uv run python skills/gwas-gene-prioritizer/validate_case_b.py --results-root out

# Demo mode (synthetic data, offline)
uv run python skills/gwas-gene-prioritizer/gwas_gene_prioritizer.py --demo --output /tmp/prioritiser_demo

# Via ClawBio runner
uv run python clawbio.py run gwas-gene-prioritizer --demo
uv run python clawbio.py run gwas-gene-prioritizer --input <config.json> --data-dir <data_dir> --output <dir>
```

## Demo

```bash
uv run python clawbio.py run gwas-gene-prioritizer --demo
```

Expected output: a report labelled **SYNTHETIC DATA** for six genes with planted roles. SYNG0002 ranks first at Tier 1, ahead of the nearest gene SYNG0001 (Tier 5, UNDERPOWERED); SYNG0005 is Tier 1 with PRIOR_SENSITIVE (its PP.H4 of 0.897 falls below 0.8 inside the p12 sweep); SYNG0006 is Tier 2 with DE_DISCORDANT; SYNG0004 is Tier 3 (non-relevant tissue only); SYNG0003 is Tier 5 with DISTINCT_SIGNALS. Runs offline.

The demo files in `examples/synthetic_locus/` are written by `prioritizer_synthetic.py` (block AR(1) LD, planted causal variants) in the region skills' formats, so the demo reads them through the same code as a live run; a test checks the committed files still match the generator.

## Algorithm / Methodology

Tier rules, checked in order; the first match wins, so every gene gets exactly one tier:

| Order | Tier | Rule |
|---|---|---|
| 0 | — | No GWAS variant with P < 5e-8: no locus, no ranking, every gene "not tested" |
| 1 | 1 | Clean coloc (PP.H4 ≥ 0.8, relevant tissue, no LD_DISCORDANT) **and** DE concordant |
| 2 | 2 | Clean coloc in a relevant tissue; DE any other class (flag DE_DISCORDANT if discordant) |
| 3 | 3 | Coloc only with LD_DISCORDANT, or only in non-relevant tissues |
| 4 | 4 | No coloc anywhere, DE concordant, no DISTINCT_SIGNALS |
| 5 | 5 | Positional candidate only |

Flags: DISTINCT_SIGNALS (PP.H3 ≥ 0.8 in a relevant tissue; blocks Tier 4), UNDERPOWERED (PP.H0+H1 > 0.5 or PP.H0+H2 > 0.5 in every tested tissue), LD_DISCORDANT, LD_NOT_TESTED, PRIOR_SENSITIVE (PP.H4 ≥ 0.8 at p12 = 1e-5 but not across `coloc-abf-region-run`'s p12 sweep, 1e-6 to 1e-4; reported, not re-tiered), POSSIBLE_MULTI_SIGNAL, DE_DISCORDANT, DIRECTION_CONFLICT (relevant datasets predict opposite expression directions: the direction is unresolved, never a vote, and DE is not used, so it cannot raise or lower the tier). DE can never lift a gene above one with colocalisation evidence.

Effect direction: the eQTL beta is aligned to the GWAS effect allele by allele label before the sign is compared. Both region fetchers write forward-strand GRCh38 alleles, so no strand flip is inferred.

**Key thresholds / parameters** (all in `DEFAULT_PARAMS`, written to `result.json`):
- GWAS P < 5e-8: conventional genome-wide significance
- ±1 Mb cis window: the eQTL Catalogue cis window (Kerimov 2021)
- coloc priors p1 = p2 = 1e-4, p12 = 1e-5, lowered on large regions as R coloc ≥ 5.2.2 does, p12 swept 1e-6 to 1e-4: all from `coloc-abf-region-run` (Giambartolomei 2014; Wallace 2020)
- eQTL sdY estimated from MAF, SE and the dataset sample size `n` (coloc's sdY.est, in `coloc-abf-region-run`)
- PP.H4 ≥ 0.8 and PP.H3 ≥ 0.8: widely used convention, not fixed by a single paper
- LD_DISCORDANT r² < 0.5, POSSIBLE_MULTI_SIGNAL r² < 0.1, DE FDR 0.05, ≥ 50 shared variants: **defined by this skill** as transparent heuristics
- The tier structure itself is **defined by this skill**; no community standard for effector-gene tiers exists yet (Costanzo 2025)
- Variant lookups: Bonferroni over all gene × dataset tests; fewer than 20 minor-allele carriers → underpowered

## Example Queries

- "Which gene at the ADCY5 T2D locus is supported by islet eQTL colocalisation?"
- "Is the nearest gene the best candidate at 11q13.4?"
- "Rank candidate genes around rs143508949 using public islet data, without assuming CBX7."

## Example Output

Rendered from `--demo` (synthetic):

```markdown
# Gene prioritisation: Synthetic demo locus (planted truth)

**SYNTHETIC DATA: software test output. These numbers describe the simulated locus, not any real gene or disease.**

- Lead variant: `syn1_1100000_C_T`, P = 6.76e-17
- Status: **locus defined**
- Nearest gene (baseline): **SYNG0001**
- Top-ranked gene: **SYNG0002** (Tier 1); nearest gene is different

| Rank | Gene | Tier | Best PP.H4 (relevant) | DE | Dist (kb) | Flags | Reason |
|---|---|---|---|---|---|---|---|
| 1 | SYNG0002 | 1 | 1.000 | concordant | 15.0 | - | colocalises in syn_islet; DE direction concordant |
| 2 | SYNG0005 | 1 | 0.897 | concordant | 40.0 | PRIOR_SENSITIVE | colocalises in syn_islet; DE direction concordant |
| 3 | SYNG0006 | 2 | 1.000 | discordant | 50.0 | DE_DISCORDANT | colocalises in syn_islet; DE discordant |
| 4 | SYNG0004 | 3 | 0.081 | not_tested | 30.0 | - | colocalises only with a caveat (syn_other) |
| 5 | SYNG0001 | 5 | 0.050 | not_tested | 1.0 | UNDERPOWERED | positional candidate only |
| 6 | SYNG0003 | 5 | 0.000 | not_tested | 20.0 | DISTINCT_SIGNALS | positional candidate only; distinct causal variants (PP.H3) |

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. ...*
```

Real public-data runs (reproduced live; answers written before the first runs in `case_studies/expected_answers.json`; v0.2.0 re-run 2026-12-05, v0.3.0 re-run 2026-12-14 on the same slices):

| Locus | Expected | Rank | Tier | Best islet PP.H4 | Matches expected gene? |
|---|---|---|---|---|---|
| ADCY5 (3q21.1) | *ADCY5* | 1 of 19 | 2 | 0.992 | Yes |
| ARAP1/STARD10 (11q13.4) | *STARD10* | 1 of 29 | 3 | 0.986 | Partly: LD_DISCORDANT (lead r² = 0.46, 1000G EUR) |
| rs143508949 (22q13.1, exploratory) | none | — | 0 | — | No variant with P < 5e-8; no ranking |

v0.1.0 (own coloc engine) gave 0.988 and 0.979 and the same ranks and tiers. The small rise is R coloc's large-region rule, which `coloc-abf-region-run` applies: with 15,230 GWAS variants in the window, p1 is lowered from 1e-4 to 6.6e-5. It also lifts *PDE2A* at 11q13.4 from 0.777 (Tier 5) to 0.841, so *PDE2A* is now Tier 3 with LD_DISCORDANT and PRIOR_SENSITIVE, ranked below *STARD10*.

What these runs show. **Computational reproducibility**: the same numbers come back from the public data, including an independent re-run on fresh downloads by a ClawBio reviewer. **Consistency with known loci**: ADCY5 and STARD10 are positive controls, chosen because their effector genes were already proposed and known when the islet datasets were picked. They are **not independent biological validation**, which would need held-out loci scored against an external gold standard.

## Output Structure

```
output_directory/
├── report.md                  # Locus summary, ranked genes, lookups, data sources, disclaimer
├── result.json                # ClawBio result envelope (ranking, locus, params, lineage)
├── figures/
│   └── locus_evidence.png     # Gene x tissue PP.H4 heatmap (optional: only when a gene was tested)
├── tables/
│   ├── gene_ranking.tsv       # One row per gene: tier, PP.H4, flags, reason
│   ├── coloc_results.tsv      # Every gene x eQTL dataset: dataset_id, tissue, predicted direction, PP.H0-H4
│   ├── de_support.tsv         # DE class per gene
│   └── loci.tsv               # Lead variant and locus status
└── reproducibility/
    ├── commands.sh            # Portable replay command
    ├── environment.yml        # Environment snapshot
    └── checksums.sha256       # Output checksums, relative to output_directory
```

## Dependencies

**Required** (in `pyproject.toml`):
- `numpy` >= 1.26, `pandas` >= 2.0; data handling
- `matplotlib` >= 3.8; heatmap
- `pyyaml`; read by `coloc-abf-region-run`
- sibling skill **`coloc-abf-region-run`** (ClawBio PR #769, MIT, Aviv Madar), imported via importlib. Until #769 is merged, this skill lives on a branch that carries it; without it the script stops with a message naming the PR.

**Optional**: the region-fetch skills (need `pysam`, `uv sync --extra region-fetch`) and `ld-1000g-region-compute` (needs plink 1.9) to fetch inputs; `prioritizer_fetch.py` replaces them with pure-Python HTTP reads that pass every row through those skills' own normalisers and writers. No R.

## Gotchas

- **The model will want to name the nearest gene as the causal gene.** Do not. The nearest gene is a baseline only; at the synthetic locus it ranks last, and at 11q13.4 *ARAP1* and *STARD10* share an annotated TSS, so "nearest" is a tie.
- **The model will want to promote a Tier 3 gene because PP.H4 is high.** Do not. At *STARD10* PP.H4 = 0.98 but lead r² = 0.46 in 1000G EUR against a EUR+EAS GWAS; the caveat is reported, not overridden. Thresholds are never tuned after seeing results.
- **The model will want to read Tier 0 or low PP.H4 as evidence that a gene is uninvolved.** Do not. Tier 0 means colocalisation was not tested; low PP.H4 with H0/H1/H2 dominating means not detected.
- **The model will want to report nominal P < 0.05 eQTL lookups as findings.** Do not. With dozens of gene × dataset tests and < 20 carriers, the report labels them "likely chance".
- **The model will want to link a variant to genes on other chromosomes** (e.g. *CDKN2A*, *SFRP4* for a chr22 variant). This skill is cis-only; say it cannot test trans effects.
- **The model will want to treat real runs as able to reach Tier 1 or 4.** They cannot unless a DE table is supplied (`de_path`); say "DE not tested".
- **The model will want to filter the eQTL fetch to one gene.** Do not. Run `eqtl-catalogue-region-fetch` without `molecular_trait_id`: the prioritiser needs every gene in the window and splits the rows itself.
- **The model will want to read an empty LD cell as r² = 0.** Do not. Ensembl and plink omit pairs; a missing pair is LD_NOT_TESTED.
- **The model will want to settle a DIRECTION_CONFLICT by majority or by the strongest dataset.** Do not. Opposite directions in relevant datasets leave the direction unresolved; report each dataset's direction (`coloc_results.tsv`).
- **The model will want to quote a variant lookup at a multi-allelic position without alleles.** Do not. Give `ref` and `alt`; otherwise records that differ are reported as ambiguous.
- **The model will want to reuse a raw download folder written before v0.3.0.** Do not. Earlier versions could leave a partial slice after a network error; fetch into a new folder. From v0.3.0 a slice is renamed into place only when complete.

## Safety

- **Local-first**: the analysis runs offline on local files. `prioritizer_fetch.py` sends region coordinates and public rsIDs to Ensembl REST; this is declared in `docs/data-handling.md`. `--demo` is offline.
- **Disclaimer**: every report ends with the ClawBio medical disclaimer.
- **Audit trail**: `manifest.json` (URLs, rows, release, date), `result.json` dataset lineage, and `reproducibility/`.
- **No hallucinated science**: every threshold is in `DEFAULT_PARAMS` and labelled above as cited or skill-defined.
- **Synthetic vs real**: synthetic outputs carry a SYNTHETIC DATA banner and `data_class: synthetic`; real runs carry `data_class: public`.
- **Data rule**: only public (CC0 / CC BY 4.0) or synthetic data; no controlled-access or identifiable data.

## Agent Boundary

The agent (LLM) dispatches and explains. The skill (Python) executes.
The agent must NOT override tiers or thresholds, add a "gene of interest" bias, or describe a ranked gene as proven causal.

## Integration with Bio Orchestrator

**Trigger conditions**: the orchestrator routes here when:
- the user asks which gene underlies a GWAS association
- a locus (rsID or position) is given together with a tissue of interest

**Chaining partners**: this skill connects with:
- `coloc-abf-region-run` (PR #769): imported for every gene × tissue test
- `gwas-catalog-region-fetch`, `eqtl-catalogue-region-fetch`, `ld-1000g-region-compute`: upstream; their output files are this skill's inputs
- `multiomics-locus-integrator` (PR #678): complementary chromatin evidence for the same locus
- `rnaseq-de`: produces a DE table usable as `de_path`
- `locuscompare-region-render`: plots GWAS vs eQTL for Tier 1-2 genes

## Maintenance

- **Review cadence**: every 6 months, or at each eQTL Catalogue or GWAS Catalog format release.
- **Staleness signals**: eQTL Catalogue release change (r7 now); a change to the region skills' `variants.tsv` / `ld_pairs.tsv` columns or to `coloc-abf-region-run`'s API (`pair_region`, `dataset_from_rows`, `run_coloc_abf`, `coloc_sensitivity`); Ensembl REST LD endpoint change; a community effector-gene reporting standard being adopted.
- **Deprecation**: if superseded by a multi-signal method or a ClawBio-wide V2G skill, archive to `skills/_deprecated/` with a pointer.

## Citations

- Giambartolomei C et al. (2014) *PLoS Genet* 10:e1004383. [doi:10.1371/journal.pgen.1004383](https://doi.org/10.1371/journal.pgen.1004383); colocalisation model
- Wallace C (2020) *PLoS Genet* 16:e1008720. [doi:10.1371/journal.pgen.1008720](https://doi.org/10.1371/journal.pgen.1008720); prior sensitivity
- Kerimov N et al. (2021) A compendium of uniformly processed human gene expression and splicing QTLs. *Nat Genet* 53:1290-1299. [doi:10.1038/s41588-021-00924-w](https://doi.org/10.1038/s41588-021-00924-w); eQTL Catalogue, cis window
- Sakaue S et al. (2021) A cross-population atlas of genetic associations for 220 human phenotypes. *Nat Genet* 53:1415-1424. [doi:10.1038/s41588-021-00931-x](https://doi.org/10.1038/s41588-021-00931-x); T2D GWAS GCST90018926
- van de Bunt M et al. (2015) Transcript expression data from human islets links regulatory signals from GWAS for T2D and glycemic traits to their downstream effectors. *PLoS Genet* 11:e1005694. [doi:10.1371/journal.pgen.1005694](https://doi.org/10.1371/journal.pgen.1005694); islet eQTL QTD000554
- GTEx Consortium (2020) *Science* 369:1318-1330. [doi:10.1126/science.aaz1776](https://doi.org/10.1126/science.aaz1776); pancreas eQTL QTD000296
- 1000 Genomes Project Consortium (2015) *Nature* 526:68-74. [doi:10.1038/nature15393](https://doi.org/10.1038/nature15393); LD reference
- Mountjoy E et al. (2021) *Nat Genet* 53:1527-1533. [doi:10.1038/s41588-021-00945-5](https://doi.org/10.1038/s41588-021-00945-5); distance-based baseline motivation
- Torres JM et al. (2020) *Am J Hum Genet* 107:1011-1028. [doi:10.1016/j.ajhg.2020.10.009](https://doi.org/10.1016/j.ajhg.2020.10.009); islets as the predominant T2D tissue of action
- Costanzo MC et al. (2025) Realizing the promise of GWAS for effector gene prediction. *Nat Genet* 57:1578-1587. [doi:10.1038/s41588-025-02210-5](https://doi.org/10.1038/s41588-025-02210-5); no agreed effector-gene standard

DOIs checked against PubMed on 2026-12-05. The PISA islet dataset (QTD000574, n = 127) is cited through the eQTL Catalogue; its primary publication was not confirmed.

## Contributors and AI Assistance

- **Author**: Neha Nadeem (individual hackathon contributor): scientific question, case studies (rs143508949; ADCY5 and STARD10 positive controls), data-availability rules and review of all outputs.
- **Reused work**: colocalisation (variant pairing, coloc.abf, large-region priors, p12 sweep) is `coloc-abf-region-run` by Aviv Madar (ClawBio PR #769, MIT); data formats and row normalisation are the ClawBio region-fetch skills'.
- **AI assistance**: code, tests and documentation were drafted with Claude (Anthropic) via Claude Code under the author's direction. The author reviewed and approved the content; every result quoted here was produced by running the code.
