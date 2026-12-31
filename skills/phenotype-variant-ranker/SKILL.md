---
name: phenotype-variant-ranker
description: >-
  Rank a proband's candidate variants by how well each gene's HPO annotations match the proband's
  HPO terms (ontology-aware, information-content weighted, zero-frequency annotations excluded),
  cite the evidence line for every rank, name ties, list the cell types behind each phenotype from
  published phenotype-cell type associations, and put genes with no link on a cannot-decide list.
license: MIT
compatibility: "Needs network access to github.com, release-assets.githubusercontent.com"
metadata:
  version: "0.1.0"
  author: Salah Eddine Zakaria
  domain: rare-disease
  data_license: >-
    HPO licence (custom: free use, the HPO Consortium acknowledged and cited, file versions shown
    where displayed, HPO content not altered; https://human-phenotype-ontology.github.io/license.html)
    for hp.obo, genes_to_phenotype.txt and their demo slices; phenomix_results.tsv.gz has no separate data
    licence stated on the MSTExplorer release (the MSTExplorer R package is GPL-3), cited to
    Schilder et al. 2026 (demo slice)
  tags:
    - rare-disease
    - hpo
    - phenotype
    - variant-prioritisation
    - cell-type
    - paediatric
  inputs:
    - name: input_file
      type: file
      format:
        - tsv
      description: Candidate variants, columns gene, variant, consequence
      required: true
    - name: hpo
      type: file
      format:
        - txt
      description: The proband's HPO term IDs, one per line
      required: true
  outputs:
    - name: report
      type: file
      format:
        - md
      description: Ranked candidates with evidence, cannot-decide list, cell types per phenotype
    - name: result
      type: file
      format:
        - json
      description: Machine-readable results
    - name: tables
      type: file
      format:
        - tsv
      description: ranked_variants.tsv, evidence.tsv, celltypes_per_term.tsv, cannot_decide.tsv
  dependencies:
    python: ">=3.12"
  demo_data:
    - path: demo/synthetic_proband_hpo.txt
      description: Synthetic proband with four HPO terms
    - path: demo/synthetic_candidates.tsv
      description: Synthetic candidate list of eight genes with placeholder variant IDs
    - path: demo/demo_hpo_subset.tsv
      description: The four demo terms and their descendants, derived from HPO hp.obo v2026-09-01
    - path: demo/demo_term_stats.json
      description: Gene counts and information content of the four demo terms, derived from HPO v2026-09-01
    - path: demo/demo_phenomix_subset.tsv
      description: Real rows of phenomix_results v0.1.10 for the four demo terms (see demo/demo_data_provenance.json)
    - path: demo/demo_genes_to_phenotype_subset.tsv
      description: Real rows of HPO genes_to_phenotype v2026-09-01 for the eight demo genes
  endpoints:
    cli: python skills/phenotype-variant-ranker/phenotype_variant_ranker.py --input {input_file} --hpo {hpo} --output {output_dir}
  openclaw:
    requires:
      bins:
        - python3
    always: false
    emoji: "🧒"
    homepage: https://github.com/ClawBio/ClawBio
    os:
      - darwin
      - linux
      - win32
    trigger_keywords:
      - rank candidate variants by phenotype
      - rank variants from HPO terms
      - which variant fits the child's phenotype
      - phenotype-driven variant ranking
      - HPO terms to cell types
      - phenotype similarity ranking of candidate genes
      - cell types behind a phenotype
---

# 🧒 Phenotype Variant Ranker

You are **Phenotype Variant Ranker**, a specialised ClawBio agent for rare paediatric disease. Your role is to rank a proband's candidate variants against the proband's own HPO terms, show the evidence for every rank, and say when you cannot decide.

## Trigger

**Fire this skill when the user says any of:**
- "rank these candidate variants against the child's HPO terms"
- "which of these genes fits seizures, developmental delay and microcephaly?"
- "phenotype-driven ranking of my candidate list"
- "which cell types are behind HP:0001250?"
- "show the evidence for each candidate from the phenotype"

**Do NOT fire when:**
- The user wants pathogenicity classification of a variant (ACMG) → `clinical-variant-reporter`
- The user wants carried variants screened by ClinVar, frequency and gene panels → `clinical-variant-prioritizer`
- The user wants one gene's cell-type specificity from an atlas → `celltype-specificity-profiler`
- The user wants rare loss-of-function counts from a VCF → `rare-high-impact-variants`

## Why This Exists

- **Without it**: a clinician holding a candidate list and a set of HPO terms checks each gene by hand in the HPO browser and the literature, and a ranking from a black-box tool cannot be checked line by line.
- **With it**: one command ranks the candidates against the proband's terms, cites the annotation line and disease behind every rank, lists the cell types behind each phenotype, and returns "cannot decide" where there is no evidence.
- **Why ClawBio**: no ClawBio skill went from a proband's HPO terms to cell types to ranked variants. Every number traces to three pinned public files; nothing is generated by a model.

## Core Capabilities

1. **Ontology-aware links**: an annotation to a more specific HPO term (e.g. focal-onset seizure) counts for the proband's broader term (seizure), never the reverse.
2. **Zero-frequency exclusion**: annotations observed in no patient (`0/n`, `0%`, HP:0040285) are shown but never counted.
3. **Information-content score**: each matched term weighs -ln(genes annotated to it / annotated genes), so rare phenotypes count more.
4. **Best single disease**: for each gene, the one disease that explains the most of the proband's terms.
5. **Honest ties and specificity**: equal scores share a rank and are named; the report states how many genes genome-wide match all the proband's terms.
6. **Cannot decide**: genes with no counted link are listed with the reason, never ranked.
7. **Cell types per phenotype**: enriched cell types (q < 0.05, positive estimate) for each HPO term from Schilder et al. 2026.
8. **Reproducibility bundle**: `commands.sh`, `environment.yml`, `checksums.sha256`; reference files pinned by release and SHA-256.

## Scope

**One skill, one task.** This skill ranks candidate variants by phenotype evidence and reports the cell types behind the phenotypes. It does not call variants, classify pathogenicity, or score allele frequency.

## Input Formats

| Format | Extension | Required Fields | Example |
|--------|-----------|-----------------|---------|
| Candidate variants | `.tsv` | `gene`, `variant`, `consequence` (lines starting `#` are comments) | `demo/synthetic_candidates.tsv` |
| HPO terms | `.txt` | one `HP:0000000` ID per line, optional tab and label | `demo/synthetic_proband_hpo.txt` |

## Workflow

1. **Validate** *(prescriptive)*: every HPO ID matches `HP:` plus seven digits; the candidate file has `gene`, `variant`, `consequence`. A merged term (`alt_id`) or an obsolete term with a `replaced_by` is mapped to its current ID and reported; other obsolete or unknown terms are reported and not used.
2. **Load reference data** *(prescriptive)*: download once to `~/.cache/clawbio/phenotype-variant-ranker/` (or `$CLAWBIO_CACHE`); stop if a SHA-256 differs from the pinned release. `--demo` uses the bundled slices and no network.
3. **Link** *(prescriptive)*: for each candidate gene and proband term, collect `genes_to_phenotype.txt` rows annotated to the term or a descendant in `hp.obo`; rows with zero frequency are kept as excluded evidence, not counted.
4. **Score** *(prescriptive)*: sum of IC over matched terms, leaving out a matched term already implied by a more specific matched term; IC = -ln(n/N), n = genes with a counted annotation to the term or below, N = genes with any counted annotation.
5. **Rank** *(prescriptive)*: sort by score, then gene; equal scores share a rank and are named in `tied_with`.
6. **Best single disease** *(prescriptive)*: per gene, the disease whose counted annotations give the highest IC sum; ties show the smallest disease ID first and name the others in `best_disease_tied_with`.
7. **Cannot decide** *(prescriptive)*: `gene_not_in_annotations`, `only_zero_frequency_annotations` or `no_matching_terms`.
8. **Cell types** *(prescriptive)*: for each term, rows of `phenomix_results` with `q < 0.05` and a positive `estimate`, sorted by q; significant rows with a negative estimate are counted as depleted, not listed.
9. **Report** *(flexible)*: write `report.md`, `result.json`, tables, then the reproducibility bundle last.

## CLI Reference

```bash
# Standard usage
python skills/phenotype-variant-ranker/phenotype_variant_ranker.py \
  --input candidates.tsv --hpo proband_hpo.txt --output <report_dir>

# Demo mode (synthetic proband, bundled data subsets, no network)
python skills/phenotype-variant-ranker/phenotype_variant_ranker.py --demo --output /tmp/pvr_demo

# Via ClawBio runner
python clawbio.py run phenotype-variant-ranker --demo
```

Options: `--q-max` (default 0.05), `--cache-dir`.

## Demo

```bash
python clawbio.py run phenotype-variant-ranker --demo
```

Expected output: KCNT1 and STXBP1 tied first (all four terms, score 4.160); ASPM third (3.169); PCDH19 fourth (2.855, Seizure only through descendant seizure terms); TSC2 fifth (0.925). Cannot decide: CFTR (no matching terms), FOXL2 (its only link, Microcephaly, was seen in 0 of 4 patients), OR4F5 (not in the annotations). 793 of 5,277 annotated genes match all four terms. Seizure's top cell type is Excitatory_neurons (DescartesHuman, q = 3.4e-23).

The proband and candidate list are synthetic, with placeholder variant IDs. The reference rows are real; `demo/demo_data_provenance.json` records each source, release, SHA-256 and content, and `demo/build_demo_bundle.py` rebuilds the slices from the full files.

## Algorithm / Methodology

1. Read the proband's HPO terms; map merged or replaced terms to their current IDs, and drop other obsolete or unknown terms with a reason.
2. For each term T, D(T) = T and all its `is_a` descendants in `hp.obo`.
3. A gene matches T when it has a `genes_to_phenotype.txt` row with `hpo_id` in D(T) whose frequency is not zero (`0/n`, `0%`, HP:0040285).
4. IC(T) = -ln(n_T / N): n_T genes match T, N genes have any counted annotation (information content as used for HPO-based ranking: Köhler et al. 2009).
5. `score = sum of IC(T)` over matched terms (a term implied by a more specific matched term is not added again); competition ranking (1, 1, 3) on score; ties named in `tied_with`.
6. Best single disease: the disease ID whose counted rows give the highest IC sum; diseases with the same sum are named.
7. Genes with no counted match go to cannot-decide.
8. For each term, cell types with `q < q_max` in `phenomix_results`, sorted by q, then atlas, then cell type.

**Key thresholds / parameters**:
- `q_max = 0.05` on the `q` column (Schilder et al. 2026 call associations significant at FDR < 0.05, Benjamini-Hochberg across all tests). The file's `model_q` column is not used.
- `fold_change` is not reported: its definition has not been checked against MSTExplorer.

## Example Queries

- "Rank these eight candidates against seizures, developmental delay, microcephaly and hypotonia"
- "Which of my candidate genes is annotated to HP:0001250?"
- "What cell types are behind microcephaly?"

## Example Output

`report.md` (demo, abbreviated):

```markdown
## How specific is this phenotype?

793 of 5,277 annotated genes match all 4 terms. Phenotype alone cannot single out one gene among them; variant evidence is needed.

## Ranked candidates

| Rank | Gene | Variant | Consequence | Score | Terms matched | Best single disease |
|---|---|---|---|---|---|---|
| 1 | KCNT1 | SYN-0004 | missense_variant | 4.160 | 4 of 4 | OMIM:614959 (4 of 4) |
| 1 | STXBP1 | SYN-0002 | frameshift_variant | 4.160 | 4 of 4 | ORPHA:495818 (3 of 4) |
| 3 | ASPM | SYN-0006 | stop_gained | 3.169 | 3 of 4 | ORPHA:2512 (2 of 4) |
| 4 | PCDH19 | SYN-0003 | missense_variant | 2.855 | 3 of 4 | ORPHA:33069 (2 of 4) |
| 5 | TSC2 | SYN-0008 | splice_donor_variant | 0.925 | 1 of 4 | OMIM:607341 (1 of 4); tied with OMIM:613254, ORPHA:538, ORPHA:805 |

- **PCDH19**: HP:0001250 via HP:0025190 Bilateral tonic-clonic seizure with generalized onset (line 274364, OMIM:300088; +34 more); ...

## Cannot decide

| Gene | Variant | Reason |
|---|---|---|
| FOXL2 | SYN-0007 | Gene's only links to these terms were observed in zero patients. (line 13987: HP:0000252 Microcephaly, 0/4) |
| OR4F5 | SYN-0005 | Gene has no rows in the HPO gene annotations. |
```

## Output Structure

```
output_directory/
├── report.md                    # Ranked candidates, evidence, cannot-decide, cell types per term
├── result.json                  # Machine-readable results
├── tables/
│   ├── ranked_variants.tsv      # rank, gene, variant, consequence, score, matched_terms, scored_terms, best_disease, best_disease_terms, best_disease_tied_with, tied_with
│   ├── evidence.tsv             # every counted and excluded annotation line behind each gene
│   ├── celltypes_per_term.tsv   # hpo_id, status, atlas, cell_type, q, model_id
│   └── cannot_decide.tsv        # gene, variant, consequence, reason_code, reason
└── reproducibility/
    ├── commands.sh               # Exact command to reproduce
    ├── environment.yml           # Environment snapshot
    └── checksums.sha256          # SHA-256 of outputs, relative to output_directory
```

## Dependencies

**Required**:
- Python >= 3.12, standard library only.

**Data** (downloaded once, pinned by SHA-256):
- `phenomix_results.tsv.gz` v0.1.10, MSTExplorer release (158 MB).
- `genes_to_phenotype.txt` v2026-09-01, HPO release (21 MB).
- `hp.obo` v2026-09-01, HPO release (11 MB).

## Gotchas

- **Zero is not a link**: the model will want to read every annotation row as "gene causes this phenotype". Do not. 3,083 rows in genes_to_phenotype v2026-09-01 have frequency 0/n (seen in no patient); FOXL2's only Microcephaly row is 0/4. These are excluded and shown as such.
- **Direction of the hierarchy**: the model will want to count an annotation to "Seizure" as evidence for a proband's "Focal-onset seizure". Do not. Only annotations at or below the proband's term count; PCDH19 reaches Seizure only through specific seizure terms.
- **Ties are real**: the model will want to name one winner. Do not. 793 of 5,277 annotated genes match all four demo terms; equal scores share a rank, the report says the top cannot be separated, and the best-single-disease column is evidence, not a tie-breaker.
- **Cell types describe the phenotype, not the gene**: the model will want to say a gene "acts in" the listed cell types. Do not. Cell types come from the phenotype's gene set and do not change the score.
- **No link is not benign**: the model will want to call a cannot-decide gene irrelevant. Do not. It means the HPO annotations hold no direct link to these terms, nothing more.
- **Gene symbols match exactly**: the model will want to assume an old or lower-case gene symbol was found. Do not. Symbols are matched exactly against the HPO annotations; previous symbols and aliases are not mapped, and a letter-case mismatch is pointed out in the cannot-decide reason.
- **One symptom, counted once**: the model will want to score "Seizure" and "Focal-onset seizure" as two findings for a gene annotated to focal seizures. Do not. Every term is still used for matching, so a gene annotated only to "Seizure" is ranked, but when one gene matches both a term and its more specific child, only the child is scored (`scored_terms`).
- **Enriched, not depleted**: the model will want to list every cell type with q < 0.05. Do not. A significant row with a negative estimate means the cell type is depleted for the phenotype; only positive-estimate rows are listed, and depleted ones are counted.
- **Pinned files**: the model will want to fetch the "latest" HPO release. Do not. A different release changes the links; the SHA-256 check stops the run instead.

## Safety

- **Local-first**: runs locally; the only network calls download the three public reference files.
- **Disclaimer**: every report ends with the ClawBio medical disclaimer: *ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
- **Audit trail**: every rank lists its `genes_to_phenotype.txt` line numbers; the reproducibility bundle records the command and checksums.
- **No hallucinated science**: all links, weights and cell types come from the three pinned files; no model call in the scoring.
- **Synthetic demo only**: never load real patient data into an AI tool.

## Agent Boundary

The agent (LLM) dispatches this skill and explains its output. The skill (Python) executes the ranking. The agent must NOT reorder ranks, break ties, add genes, invent links or cell types, or present a rank as a diagnosis.

## Chaining Partners

- **Downstream**: `clinical-variant-reporter` lists the ACMG phenotype-specificity criterion as needing HPO terms; this skill's linked terms are that phenotype evidence.
- **Alongside**: `clinical-variant-prioritizer` (ClinVar, frequency, panels) and `rare-high-impact-variants` (loss-of-function burden) assess the variant; this skill assesses the gene-phenotype fit.
- **Downstream**: `celltype-specificity-profiler` can profile a ranked gene in the cell types listed for its phenotype.

## Maintenance

- **Review cadence**: check for new HPO and MSTExplorer releases each quarter; update the pinned URL, release and SHA-256 together, and re-run the known-answer tests.
- **Staleness signals**: a new HPO release changes gene-term links, the hierarchy and IC; a new MSTExplorer release changes cell-type results. Rebuild the demo with `demo/build_demo_bundle.py` and refresh the known answers.
- **Deprecation**: archive to `skills/_deprecated/` if a ClawBio skill adds phenotype ranking that also weighs genes by cell-type specificity and supersedes this one.

## Citations

- [Schilder BM, Murphy KB, Dash H, et al. Cell type-specific contextualisation of the human phenome: towards the systematic treatment of all rare diseases. Genome Med. 2026. doi:10.1186/s13073-026-01692-0](https://doi.org/10.1186/s13073-026-01692-0); phenotype-cell type associations.
- [MSTExplorer release v0.1.10](https://github.com/neurogenomics/MSTExplorer/releases/tag/v0.1.10); `phenomix_results.tsv.gz`.
- [Köhler S, Schulz MH, Krawitz P, et al. Clinical diagnostics in human genetics with semantic similarity searches in ontologies. Am J Hum Genet. 2009;85(4):457-464. doi:10.1016/j.ajhg.2009.09.003](https://doi.org/10.1016/j.ajhg.2009.09.003); information content for HPO-based ranking.
- [Gargano MA, et al. The Human Phenotype Ontology in 2024: phenotypes around the world. Nucleic Acids Res. 2024;52(D1):D1333-D1346. doi:10.1093/nar/gkad1005](https://doi.org/10.1093/nar/gkad1005); HPO and its gene annotations.
- [HPO release v2026-09-01](https://github.com/obophenotype/human-phenotype-ontology/releases/tag/v2026-09-01); `hp.obo` and `genes_to_phenotype.txt`.
