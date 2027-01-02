## Guide

Generate personalised nutrigenomics recommendations from 23andMe, AncestryDNA, MyHeritage or VCF data. Maps genotypes for MTHFR, lactose tolerance, caffeine metabolism, vitamin D, omega-3, and other diet-relevant variants to actionable dietary guidance.

### Quick Demo

```bash
python3 skills/nutrigx/nutrigx.py \
  --input skills/nutrigx/tests/synthetic_patient.csv \
  --output /tmp/nutrigx_demo
```

### CLI Reference {#cli}

```bash
python3 skills/nutrigx/nutrigx.py \
  --input <patient_file> \
  --output <report_dir>
```

| Argument   | Required | Description                                                          |
| ---------- | -------- | -------------------------------------------------------------------- |
| `--input`  | Yes      | Path to a 23andMe, AncestryDNA, MyHeritage or VCF file               |
| `--output` | No       | Output directory for report and figures (default: `nutrigx_results`) |

### Output

- `nutrigx_report.md` -- Personalised nutrigenomics report with dietary recommendations
- `nutrigx_radar.png` and `nutrigx_heatmap.png` -- Nutrient scores and gene-by-nutrient chart
- `result.json` -- The same results as data
- `reproducibility/` -- `commands.sh`, `environment.yml` and `checksums.sha256`
