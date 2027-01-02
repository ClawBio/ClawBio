## Guide

Generate a personalised pharmacogenomics report from 23andMe or AncestryDNA data. Maps genotypes to drug-gene interactions using CPIC clinical guidelines.

### Quick Demo

```bash
python3 skills/pharmgx-reporter/pharmgx_reporter.py \
  --input skills/pharmgx-reporter/demo_patient.txt \
  --output /tmp/pharmgx_demo
```

### What It Does

1. Parses consumer genetic data (23andMe, AncestryDNA)
2. Extracts pharmacogenomically relevant SNPs (CYP2D6, CYP2C19, CYP2C9, DPYD, SLCO1B1, VKORC1, etc.)
3. Calls star alleles and maps to metaboliser phenotypes
4. Looks up CPIC drug-gene interactions
5. Generates a Markdown report with drug recommendations, risk flags, and reproducibility bundle

### CLI Reference {#cli}

```bash
python3 skills/pharmgx-reporter/pharmgx_reporter.py \
  --input <patient_file> \
  --output <report_dir>
```

| Argument   | Required | Description                                  |
| ---------- | -------- | -------------------------------------------- |
| `--input`  | Yes      | Path to 23andMe or AncestryDNA file          |
| `--output` | No       | Output directory (default: `pharmgx_report`) |

### Safety Rules

- If DPYD*2A detected and fluorouracil in drug list: report MUST include lethal-dose warning
- Drug-gene mappings traced to CPIC guideline version (declared in SKILL.md), where a CPIC guideline exists
- Guideline version monitored; skill flagged when CPIC publishes updates

### Output

- `report.md` — Full pharmacogenomics report
- `report.html` — The same report as a web page
- `result.json` — The same results as data
- `reproducibility/` — `commands.sh`, `environment.yml` and `checksums.sha256`
