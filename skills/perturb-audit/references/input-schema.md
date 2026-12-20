# Input schema v1

Pass a JSON manifest to --input. Local table paths resolve relative to it.
CSV/TSV/Parquet are supported; no downloads or identifier mapping occur.

```json
{
  "schema_version": 1,
  "mode": "generic",
  "effects": "effects.csv",
  "contexts": "contexts.csv",
  "signatures": "signatures.csv",
  "baselines": "baselines.csv",
  "effect_scale": "log2fc_mean_fraction",
  "effect_definition": "equal-cell mean normalized fractions; fraction pseudocount=1e-6; matched controls",
  "effect_direction": "perturbed_minus_control",
  "gene_namespace": "HGNC symbols; specify release",
  "baseline_scale": "mean_fraction",
  "baseline_mode": "expressed",
  "pairing_policy": "same_condition",
  "eligible_intervention_types": ["crispri", "chemical", "environmental"],
  "magnitude_threshold": 0.5,
  "expression_floor": 0.00001
}
```

Scale pairs: log2fc_mean_fraction/mean_fraction means log2((perturbed mean
fraction+p)/(control mean fraction+p)) and compatible equal-cell control fractions
in [0,1]. Declare p, normalization/panel, cell weighting and controls exactly.
difference_mean_log_expression/mean_log_expression means mean transformed
perturbed expression minus mean transformed control expression; declare log
base, normalization and control definition. Use compatible mean control values.
No estimand conversion or mixing occurs. expression_floor must be finite and
positive in baseline units; magnitude_threshold finite and nonnegative in effect
units. Zero/negative baseline floors and baseline-free mode are unavailable.
Optional per-row effect_scale/effect_definition/effect_direction/gene_namespace/
baseline_scale declarations must exactly agree. Units cannot be inferred from
values alone; the manifest is the user's assertion of compatibility.

Effects long: unique nonmissing (source_id,context_id,signature_id,outcome_gene)
and numeric signed effect. Wide: unique (source_id,context_id,signature_id) and
numeric effect_<outcome_gene>. Absent combinations/NaNs stay unavailable; zero
stays measured zero. Booleans/infinities/malformed numbers and duplicate headers
or keys are rejected. IDs are nonempty strings, never positional alignment.

Contexts: unique (source_id,context_id), explicit biological_id/condition_id and
real boolean include. Optional baseline_usable false/null withholds that
baseline. Two context IDs resolving to identical biology/condition within one
source are ambiguous and rejected. Batch/platform/donor metadata are retained;
if they affect comparability, encode that in declared identity/condition.

Signatures: one unique signature_id plus intervention_type, intervention_id,
dose_id,time_id. This ID asserts full intervention equivalence across sources;
use different IDs for different compounds/doses/times/constructs. An explicit
not_applicable value is appropriate only where scientifically justified.
Optional target_gene is not fabricated for drugs. Replicates must be aggregated
upstream; duplicates/conflicting annotations are rejected.

Baselines: unique (source_id,context_id,outcome_gene), baseline_value and
baseline_scale. Missing rows/values are unavailable; no fabricated controls.
Contexts with no baseline rows are allowed; missing context metadata is rejected.
Optional effect_se,pvalue,padj,split_id are unused; they do not enable additional
methods. Retain original inputs, whose checksums are recorded.

same_condition requires identical condition for both tiers; A has same biology,
B different biology. cross_biology_any_condition explicitly permits Tier B
condition differences. Same biology/different condition is always excluded.
Cancellation follows the same condition restriction. Resolved context keys are
collision-free JSON [biological_id,condition_id] pairs; context_metadata retains
source-local IDs and other supplied annotations.

## Legacy compatibility

Set mode=legacy_crispri, pairing_policy=legacy, effect_scale=log2fc_mean_fraction,
baseline_scale=mean_fraction and declare all other semantic fields/thresholds.
Reference effects and contexts only. Effects require source,cell_line,target_gene,
modality,target_type,delta_<gene>. Only crispri/gene rows are eligible. Contexts
require source,cell_line,context,is_challenge (real boolean), optional
baseline_usable,baseline_fraction_<gene>. is_challenge=true excludes the row
from reference lookup. Original fallback and `::` biology-prefix parsing are
preserved only in this compatibility mode. Distinct aliases resolving to one
source/context/signature are rejected. Baselines must be fractions in [0,1].
The public CLI requires the explicit manifest. The independent programmatic
engine still defaults to legacy_crispri. Public exports use neutral identity
names; only engine internals retain historical target_gene/cell_line names.
