# Methods and file contracts

## Genotype preparation

The workflow accepts a modern variant-major PLINK 1 binary fileset. Dosage counts BIM allele 1 (A1). Only biallelic autosomal A/C/G/T SNPs with unique IDs and positions enter sample QC. After sample missingness filtering, variants must pass observed MAF and missingness thresholds. Both filters are calculated from the data in the current sample. The workflow avoids pooled Hardy–Weinberg filtering because structure can create pooled genotype frequency departures. For source datasets with ancestry labels, ancestry-stratified HWE can be added upstream as a separate QC step. See the [PLINK BED encoding](https://www.cog-genomics.org/plink2/formats) and [PLINK KING notes](https://www.cog-genomics.org/plink/2.0/distance).

A seeded marker subset undergoes greedy LD pruning within chromosome and the configured base-pair window. The KING-robust between-family estimator uses pairwise observed calls on these markers. FAM parent/child links also create exclusion edges. The relationship cutoff defaults to 0.0884, targeting second-degree and closer relationships. The greedy filter removes the highest-degree individual until no flagged pair remains. The final sample undergoes variant QC and a second LD pruning pass. PCA uses mean-imputed, allele-frequency standardized dosages with a sign convention based on the largest absolute loading in sample space. Both cohorts share the PCA basis. Clustering on PC1–PC4 and alternating allocations within clusters balance coarse ancestry and sample size without requiring external ancestry labels.

Causal sites are chosen randomly from the pruned markers and screened for pairwise dosage r² across all chromosomes. Their genetic contribution uses observed A1 counts with pooled-mean imputation for sporadic missing calls. The clean exports preserve original genotype calls, including missing calls. They clear legacy phenotypes and retain only within-cohort parent IDs. The before/after source SHA-256 digests and cohort-to-source dosage comparisons are recorded in the manifest.

## Phenotype model

Age uses a truncated normal distribution on 18–80 years. BMI uses a truncated log-normal model on 14–65 kg/m² with age and sex terms. The simulator preserves FAM sex codes 1 and 2 and labels simulated values in `sex_source`. Centre has three levels. Batch levels follow the supplied probabilities. Cohort overrides may change the distribution settings. Model covariates use age centered at 45, BMI centered at 25, male as an indicator, and level 1 as the reference for centre/batch. PC effects are specified by name. The baseline adjustment design also includes a cohort indicator.

Each quantitative scenario uses a common intercept and fixed covariate terms, an additive A1-dosage score, and participant-level independent Gaussian residuals. With fixed covariate terms held out of the variance budget, the configured model ratio is `Var(G)/(Var(G) + residual_variance)` in the pooled retained sample. This ratio excludes the covariate variance and its covariance with G. It is distinct from partial heritability estimated after projecting genotype scores onto the covariates. The scenario betas are scaled to target `h2 * residual_variance / (1 - h2)`. The report shows the target, the pooled and per-cohort realized genetic variances, and the realized ratio. Quantitative variance uses the phenotype’s arbitrary units squared. Optional cohort heterogeneity multiplies each shared effect by an independent Normal(1, heterogeneity_sd) draw and can move the realized variance away from the target. A causal row’s variance contribution is the shared beta squared times the empirical dosage variance. The summed contributions can differ from the total genetic variance because of LD and heterogeneity.

The binary trait uses a probit liability with the same dose coding and configurable covariate scale. The threshold is solved so the mean expected disease probability conditional on the fixed source sample equals the requested prevalence. The realized unascertained case fraction varies with the liability draw. Balanced and imbalanced columns use case/control subsampling from that liability draw. These are overlapping alternative analysis sets. Binary effects are liability-scale coefficients. PLINK coding is 1 for controls, 2 for cases, and -9 for unobserved participants. Quantitative missing values are written as `NA`. Phenotype and covariate tables use FID/IID keys and preserve FAM order.

## Outputs and blind benchmarking

The two cohort directories contain `genotypes.{bed,bim,fam}`, the two phenotype TSVs and `covariates.tsv`. The root files contain the pooled tables, frozen configuration, manifest and standalone HTML report. The `causal_variants.tsv` link points into `truth/`, which also holds the independent error manifest. Related-pair and PCA marker files record key preparation decisions.

The bundled reference benchmark runs pooled, covariate-adjusted OLS and binary logistic score tests. Its association kernels receive only genotype, phenotype and covariate arrays. The panel contains the pruned candidates plus a genotype-only sample of additional QC-passing markers. The released cohort exports contain the entire QC-passing variant set. Repeat estimates reuse the source genotype data and covariates and redraw causal sites, effects and residual errors across seeds. Replicate-level results and Monte Carlo standard errors are in `benchmark/`. The primary seed also produces truth-blind summary tables, a QQ plot and a Manhattan plot. Logistic score tests report Z and p. Liability betas cannot be directly compared with logistic odds ratios.

- Exact-null type I error uses p ≤ 0.05 where the modeled marginal effect is zero. It primarily uses the null trait.
- Direct power uses p ≤ 5e-8 by default. Proxy recovery also credits significant noncausal markers that reach the configured dosage LD threshold. Proxies are assessed within the benchmark panel. Tag-based false discovery rate averages the fraction of significant hits outside causal and proxy sites across all runs, assigning zero to runs with no hits.
- Expected quantitative power uses a noncentral t approximation from the covariate-adjusted dosage, modeled marginal effect, configured residual variance and residual degrees of freedom. Omitted genetic signal can reduce power relative to the approximation.
- Structural betas describe effects in the generative model. Marginal betas project the full modeled genetic component onto one covariate-adjusted genotype at a time. Reported RMSE and interval coverage distinguish these estimands. The asymptotic binary score test can be unstable in small or highly ascertained samples. Failures appear in the replicate table.
- Error directories overlay changed files onto `controlled_errors/baseline/` by filename. Genotype errors that change dimensions include their complete triplet. The overlap fixture includes two materialized benchmark-panel cohorts and their membership table. Orientation changes deliberately disagree with the baseline allele order. Single-dataset checks without an allele reference cannot identify such a swap. Signals for stratification, confounding and batch effects use partial F tests. The confounding fixture reassigns ages along noisy PC1 ranks while preserving the marginal age distribution. An age–PC1 rank correlation confirms that the affected covariate is associated with genotype-derived ancestry. These association diagnostics are sample-size-dependent.
- The reference benchmark is directly reusable without downstream skills. To test another GWAS implementation, run it on blind inputs, align summary rows by variant and effect allele, then compare against the truth in a separate scoring step. Keep the unmodified reference and altered fixtures in distinct output paths.

The two cohorts share ascertainment conditions, genotyping source and a PCA basis. They are simulated cohorts derived from one source dataset and do not constitute independent external biological replication.

## Workspace harmonizer check

If you have a separate checkout of the compatible GWAS harmonizer scripts, you can test it after validating the core simulation with a same-sample synthetic reference panel. For the supplied HapMap Phase 3 release 3, use hg18 and keep all coordinates in the original BIM coordinate system. This is a matched-panel software check. It does not establish external reference transferability. See the [NCI HapMap release description](https://dceg.cancer.gov/fellowship-training/training-resources-for-fellows-and-staff/genetic-genomic-tools.pdf#page=16).

```sh
python3 skills/gwas-simulation/scripts/gwas_sim_benchmark_harmonizer.py \
  --simulation results/simulation --harmonizer-scripts /path/to/gwas-harmonizer/scripts \
  --out results/simulation/benchmark/harmonizer --build hg18
```

The adapter verifies accepted beta directions against A2 coding and injects a frequency-inconsistent allele swap, an out-of-range p value, and a duplicate summary variant. It requires a complete null phenotype to use the same study and reference sample. The harmonizer receives no causal model or injected-error manifest. See `validation.json` for the audit counts.

## Full per-cohort scans and refinement

Run the standalone, truth-blind cohort association stage and then the separate scoring stage:

```sh
skill=skills/gwas-simulation
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 "$skill/scripts/gwas_sim_refine.py" \
  --simulation results/simulation --out results/full_gwas
python3 "$skill/scripts/gwas_sim_validate_full.py" \
  --simulation results/simulation --full-gwas results/full_gwas
```

The full scan uses the existing clean cohort files, checks HWE within four pooled PC-derived clusters, and tests every exported variant. Exact, two-sided HWE p values condition on minor allele count. HWE is a diagnostic here because cluster sizes are small and clusters approximate ancestry. Report strata with fewer than ten genotype calls as untested. See [Wigginton et al., 2005](https://pmc.ncbi.nlm.nih.gov/articles/PMC1199378/).

Quantitative regressions use the full adjustment design. For binary traits, nuisance ridge regularization stabilizes the logistic null under separation. Compare three penalties in each of two covariate designs. The reduced design uses age, BMI, sex, PC1 and PC2. Select by fit completion and closeness to a 0.05 nominal rejection rate on 20 parametric null draws, then evaluate on 30 distinct draws. Both designs use the same null outcomes for each seed. The null outcomes are simulated from the full-design fitted ridge probabilities. Calibration applies to those simulated conditions and can change under stronger covariate confounding. Inspect the 3.5–6.5% held-out screening range and fit failures. The p values are approximate, and a screen at 0.05 cannot establish calibration at genome-wide thresholds. Binary outputs are Z scores and p values. See [Šinkovec et al. on ridge estimation under separation](https://arxiv.org/abs/2011.14865).

The variant manifest is `cohort_*/variants.tsv.gz`. Each phenotype's NPZ contains row-aligned arrays in that exact order. Quantitative arrays include `beta`, `se`, `p` and `mac`. Binary arrays include `z`, `p` and `mac`. Both include `qc_pass`, `invalid_model` and `low_mac`. Quantitative and binary MAC thresholds are 5 and 10, respectively. P values for failing variants are retained for diagnosis and omitted from plots and top-hit tables. `genotype_qc.npz` stores aligned call counts, A1 frequencies and HWE p values. Attach columns to the marker table for downstream tools using `pd.read_csv(variants, sep="\t").assign(**dict(np.load(stats)))`.

The HTML report links a QQ and Manhattan panel for each phenotype and cohort. The independent truth audit validates ordered allele keys, source hashes and p-value/statistic consistency. It scores causal direction, direct and LD-proxy recovery, and quantitative structural effect error and interval coverage. Cohort GWAS and calibration scripts do not read causal truth.
