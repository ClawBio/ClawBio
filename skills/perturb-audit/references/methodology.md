# Methodology and provenance

The user confirmed the transferred engine is their own implementation on
2026-12-07. Integration uses ClawBio's MIT license. No originating checkout was
accessed, imported or installed. Historical provenance strings only: source
commit `991e0e9e9ae914451d691bf28690336794a72a71`, source path
`src/vcc2026/data/assemble.py`. Original normalized UTF-8/LF extraction SHA-256:
`6a7aa6734ff4dcd352bc3cf72bc1819a1b180f824a45f1904fc8118916330285`.
The fingerprint regression deliberately pins the refactored core separately;
provenance.json hashes the whole integrated engine at runtime.

## Agreement and support

Shared: both effects finite. Expressed: shared and both compatible control
values finite and >= expression_floor. Responding: expressed and either raw
absolute effect > magnitude_threshold. Missing controls do not disable filtering.
Cosine=dot(x,y)/(norm(x)*norm(y)); Spearman uses average tied ranks. Zero norms,
constant ranks and insufficient support are undefined. Sign agreement uses
ordinary sign semantics, including zero, on the raw-selected responding union;
after centering the signs are transformed. Magnitude ratios are median/IQR of
abs(right)/abs(left), supported above threshold on both transformed sides.
Counts of shared, expressed, responding, selected and ratio-supported genes persist.

Only different sources pair. Generic Tier A requires exact biological identity
and condition. Same biology/different condition is always excluded. Tier B
requires different biology; same_condition also requires the same condition.
cross_biology_any_condition explicitly permits cross-condition Tier B comparisons.
Neither matching keys nor high cosine alone establish technical replication.

signature_id asserts cross-source intervention equivalence including dose/time.
Replicate aggregation is upstream. Missing effect combinations remain NaN.
Excluded contexts/types and completely unmeasured signatures are removed before
descriptive means; missing controls remain unavailable evidence.

## Mismatch controls and heuristic hints

For fixed sources/contexts compare left g to right h!=g, uniformly sampling
distinct shared identities without replacement. These are directed controls.
Each uses the same mask rules, but actual gene axes may differ by candidate.
Discrimination=(wins+0.5*ties)/valid_null; absolute cosine tie tolerance=1e-12.
Identical generic responses give 0.5; orthogonal matched responses beating every
mismatch give 1. This is not a p-value, probability, official PDS or ceiling.
Context-median and pooled rates are separate. Equal signature/source-pair votes
prevent larger context panels dominating the summaries.

Each hint-eligible context individually needs min_null_for_weight valid distinct
mismatches; pooling weak contexts cannot meet this. Hint=
clip(weight_cosine,0,1)*clip(2*weight_discrimination_score-1,0,1); complementary
shrinkage is descriptive. No prediction is made or modified.

## Centering, residual PCA and cancellation

Rows are signatures; columns are outcomes. gene_centered removes a row mean;
target_centered removes per-gene block means; double_centered removes block
means then row means. col_orthogonal row-centers then projects out the
row-centered block mean. Zero contrast leaves the row-centered vector. Row and
projection terms use each actual finite/expressed/all-or-responding axis.
Raw effects and response selection never change. Pure scalar-amplitude effects
can have zero orthogonal residual and unavailable directional metrics.

Energy separates row (including grand mean), column contrast and interaction.
Column-constant missingness yields an exact decomposition; irregular NaNs yield
an approximate measured-entry decomposition with closure error. Chunked
LinearOperator/svds estimates residual PCA without a second dense centered matrix.
Mean imputation occurs only inside its operator. Status distinguishes unrequested,
measured, nonconverged and insufficient/zero interaction. Unavailable PCA is not
absence of structure. These operations are not first-SVD removal of raw effects.

Attenuation=abs(sum(effect))/sum(abs(effect)) on the same supported sources.
Zero denominator is undefined. Tier A fixes signature/full context. Tier B first
averages biological identities within each source then uses maximal source
groups with disjoint biological-identity sets; over 256 groups raises. Generic
same_condition stratifies cancellation by condition and retains condition_id.
Group ratios average within signature/coverage bin before gene-level aggregation.
Tier B remains biology/context-confounded and can include within-source cancellation.
A declining coverage curve is descriptive, not causal evidence.

## Threshold provenance and limitations

Inherited, uncalibrated defaults: effect magnitude 0.5, fraction baseline floor
1e-5, 50 all-axis genes, 20 responding genes, 20 signatures for decisions,
256 sampled mismatches, 200 individually valid mismatches for hints, 256 plot
samples, seed 17, PCA alignment 0.8, 250-query checkpoints, null batch size 32.
Generic manifests explicitly declare unit-bearing thresholds for their scales.
Strong sign/cosine boundaries=0.8/0.5; weak=0.6/0.1; magnitude IQR fold >=2
flags variation. Specificity requires median discrimination >0.55 and excess
cosine >0.02 with minimum support. Centering also checks mismatched cosine
against 0.1. Fixed label boundaries remain inherited v0.1 heuristics, persisted
in policy.json. Support/sampling/PCA settings are configurable. Quartiles are
descriptive distributions, never confidence intervals.

Inputs and wide effects reside in memory. Chunking does not make ingestion out
of core. Null work scales with queries*candidates*genes. Checkpoints publish
completion last, retain RNG state and hash values/metadata/policy; version 2
invalidates pre-refactoring caches. Only local trusted, single-writer caches are
supported. All context means fit supplied eligible rows; no fold-safe training
fit/transform API exists. Use fold-isolated inputs for model development.

Unavailable: first-SVD removal, compatible-SE noise correction, independent-split
magnitude products, training-only DE-frequency baselines, biological bootstrap
intervals, direct-target exclusion and baseline-free analysis. Identifier
harmonization, fixed-common-axis/bidirectional mismatch sensitivity and calibrated
uncertainty are optional follow-ups. Optional SE/discovery/split columns activate
no extra method.

## Supporting evidence

Supplied citation: Liu et al., *Transcriptional perturbation effects remain
structured beyond the leading global trend*, bioRxiv v1,
[DOI 10.64898/2026.10.05.756839](https://www.biorxiv.org/content/10.64898/2026.10.05.756839v1).
Citation/method comparison came from the transfer specification; the paper and
its originating analysis code were not independently inspected. This supports
motivation, not the sole specification. Differences of mean log-normalized
expression differ from legacy log2 fold changes of equal-cell mean normalized
fractions (upstream fraction pseudocount 1e-6). This skill does not claim the
paper's full noise-corrected or independent-split methodology.
