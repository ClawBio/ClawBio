# Perturbation Response Audit

Compare precomputed perturbation-response datasets for reproducibility, shared
response patterns and perturbation-specific agreement. See [SKILL.md](SKILL.md)
for the workflow, [input schema](references/input-schema.md) for table contracts,
and [scientific context](references/scientific-context.md) for motivation.

## Usage

```bash
uv run --extra perturb-audit python clawbio.py run perturb-audit \
  --demo --output output/perturb_demo
```

### Compare processed public datasets

Compare shared CRISPRi targets between Replogle 2022 K562 and Nadig 2025 Jurkat
to assess whether their expression responses agree beyond a generic shared
signature. This is an illustrative workflow: no downloading, preprocessing or
real-data validation is performed here.

Assume aligned effects and compatible control profiles have already been
exported to `data/replogle_nadig/`. The implemented CLI reads a JSON analysis
manifest rather than a separate `--contexts` flag. Prepare
`data/replogle_nadig/audit.json` using the [manifest contract](references/input-schema.md).
For exports in the legacy CRISPRi schema, set `mode` to `legacy_crispri` and
`pairing_policy` to `legacy`; its table-path fields are:

```json
{
  "effects": "effects.parquet",
  "contexts": "contexts.parquet"
}
```

This excerpt is not a complete manifest. Also declare the actual compatible
effect/baseline scales, effect definition, direction, gene namespace and
unit-appropriate thresholds required by the schema. Study names alone do not
establish those declarations. Then run:

```bash
uv run --extra perturb-audit python clawbio.py run perturb-audit \
  --input data/replogle_nadig/audit.json \
  --output output/replogle_nadig_audit
```

Inspect matched-versus-mismatched agreement, centering sensitivity and signed
cancellation in `report.md`, `tables/` and `figures/`. This comparison assesses
cross-cell-line transfer (Tier B), with study and biological differences both
contributing. It does not by itself establish technical replication.
