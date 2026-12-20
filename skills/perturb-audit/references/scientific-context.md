# perturb-audit

Audit agreement in precomputed perturbation-response signatures across experiments.
See [SKILL.md](../SKILL.md) for the workflow and CLI, and
[methodology.md](methodology.md) for numerical definitions and limitations.

## Motivation

Perturbation-response research motivates asking which parts of an observed response
transfer across experiments: a pattern shared by many perturbations, agreement
specific to the same intervention, response direction, or effect magnitude.
High similarity alone does not distinguish these possibilities. Shared structure
can also persist after removing a leading global trend, so residual agreement
still needs to be assessed for perturbation specificity. Liu et al.'s findings
motivate this distinction; PIE's population-level response modeling and
cross-dataset generalization motivate examining what response information
transfers. Both are discussed in [Related work](#related-work).

The implementation grew out of reference-data comparisons during our Virtual
Cell Challenge research. Those comparisons shaped the practical diagnostic
workflow. This is implementation provenance alongside the broader scientific
motivation; it does not establish that the diagnostics or their thresholds are
universally valid. The engine's transfer history is recorded in
[methodology.md](methodology.md).

The implemented diagnostics address these questions:

| Audit question | Implemented diagnostic |
|---|---|
| Do matched interventions agree beyond a shared response? | Compare matched signatures with sampled, distinct mismatched signatures while holding the source/context pair fixed; report excess cosine and tie-aware discrimination. |
| How sensitive is agreement to shared offsets and response patterns? | Compare raw effects with row centering, per-gene block mean removal and double centering; report energy decomposition, residual PCA and, when indicated, projection off the row-centered block mean (`col_orthogonal`). |
| Does direction transfer along with magnitude? | Report cosine, tied-rank Spearman, responding-gene sign agreement and absolute right/left magnitude ratios, with their support counts. |
| Can pooling obscure opposing responses? | Measure signed attenuation/cancellation within controlled groups using `abs(sum(effects))/sum(abs(effects))`; retain undefined denominators. |
| Are comparisons supported and contexts comparable? | Track shared, expressed and responding genes, missing controls and exclusions; separate matched biology/condition comparisons from comparisons across biological identities that remain context-confounded. |

Centering and `col_orthogonal` are different from removing the first SVD component
of raw effects; that operation is not implemented. Residual PCA describes
remaining structure, and a residual match alone does not establish specificity.
Discrimination is descriptive, not a p-value. Reliability hints are support-gated
heuristics and do not modify effects or predictions. The inherited thresholds
are uncalibrated policies recorded in `policy.json`; neither cited paper validates
our particular cutoffs. See the [methodology](methodology.md) for the
exact definitions and unsupported methods.

The skill is dataset-independent: it consumes local effect tables with explicitly
declared intervention identities, biological contexts, conditions, compatible
effect scales and controls. CRISPR, chemical and environmental interventions can
use the generic schema when those requirements are met. No Virtual Cell Challenge
dataset or originating project is required. Effect estimation stays upstream;
this skill audits supplied responses rather than training a prediction model.
See the [input schema](input-schema.md).

## Related work

- **Liu et al., [“Transcriptional perturbation effects remain structured beyond
  the leading global trend”](https://www.biorxiv.org/content/10.64898/2026.10.05.756839v1).**
  The authors report a shared global response and structure remaining beyond it,
  including cross-dataset agreement and a shared hierarchy of responsive genes.
  This motivates distinguishing shared structure from perturbation-specific
  agreement, including after global-trend removal. Our matched/mismatched
  comparisons and centering/residual diagnostics address related audit questions;
  they do not reproduce the paper's full methodology. This description was
  checked against [coauthor Jingshu Wang's summary](https://jingshuw.org/post/perturbation-structure-2026/);
  the bioRxiv full text was inaccessible, and the paper's analysis code was not
  independently inspected.
- **PIE, [“Generalizing perturbation effects across unseen perturbations,
  contexts and datasets”](https://arcinstitute.org/news/pie).**
  Arc's overview describes modeling population-level responses, including
  differential-expression direction and magnitude, and transferring learned
  signals across datasets. This motivates auditing which response information
  transfers across experiments. Our direction, magnitude, specificity and
  cancellation diagnostics describe agreement in supplied effects; they do not
  implement PIE's predictive model or establish its generalization performance.
  This description is based on Arc's linked overview.

These works provide scientific context for the audit questions. We do not claim
that either implements the same diagnostic suite or validates our heuristic
thresholds, reliability hints or decision labels.
