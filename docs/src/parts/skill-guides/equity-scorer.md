## Guide

Compute the HEIM (Health Equity Index for Minorities) score for a genomic dataset. Measures population representation, allele frequency divergence (FST), heterozygosity balance, and sample-size equity across cohorts.

### Quick Demo

```bash
python3 skills/equity-scorer/equity_scorer.py \
  --input examples/demo_populations.vcf \
  --pop-map examples/demo_population_map.csv \
  --output /tmp/equity_demo
```

### CLI Reference {#cli}

```bash
# From a multi-sample VCF with population map
python3 skills/equity-scorer/equity_scorer.py \
  --input <vcf_or_csv> \
  --pop-map <population_map.csv> \
  --output <report_dir>

# From an ancestry CSV (no VCF needed)
python3 skills/equity-scorer/equity_scorer.py \
  --input <ancestry.csv> \
  --output <report_dir>

# Custom dimension weights
python3 skills/equity-scorer/equity_scorer.py \
  --input <vcf_or_csv> \
  --pop-map <csv> \
  --weights 0.35,0.25,0.20,0.20 \
  --output <report_dir>
```

| Argument    | Required | Description                                                                         |
| ----------- | -------- | ----------------------------------------------------------------------------------- |
| `--input`   | Yes      | Path to multi-sample VCF or ancestry CSV                                            |
| `--pop-map` | No       | CSV mapping sample IDs to population labels                                         |
| `--output`  | No       | Output directory for report and figures (default: `equity_report`)                  |
| `--weights` | No       | Comma-separated weights for the four HEIM dimensions (default: 0.35,0.25,0.20,0.20) |

### Output

- `report.md` -- HEIM equity report with per-dimension scores and overall index
- `figures/` -- Ancestry bar chart and HEIM gauge, plus FST heatmap, heterozygosity and PCA plots for a VCF
- `tables/` -- Per-population metrics (CSV)
- `reproducibility/` -- `commands.sh`, `environment.yml` and `checksums.sha256`
