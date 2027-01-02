## Guide

Query a variant by rsID across eight genomic databases in a single call: Ensembl, GWAS Catalog, Open Targets, UK Biobank, FinnGen, Biobank Japan, GTEx, and LocusZoom. Returns unified trait associations, allele frequencies, eQTL data, and clinical significance.

### Quick Demo

```bash
python3 skills/gwas-lookup/gwas_lookup.py \
  --demo \
  --output /tmp/gwas_lookup_demo
```

### CLI Reference {#cli}

```bash
# Look up a single variant
python3 skills/gwas-lookup/gwas_lookup.py \
  --rsid rs3798220 \
  --output <report_dir>

# Skip specific databases
python3 skills/gwas-lookup/gwas_lookup.py \
  --rsid rs3798220 \
  --skip gtex,bbj \
  --output <report_dir>

# Demo mode (pre-fetched rs3798220)
python3 skills/gwas-lookup/gwas_lookup.py \
  --demo \
  --output /tmp/gwas_lookup_demo
```

| Argument   | Required | Description                                  |
| ---------- | -------- | -------------------------------------------- |
| `--rsid`   | Yes*     | Variant rsID to query                        |
| `--output` | Yes      | Output directory for report and tables       |
| `--skip`   | No       | Comma-separated list of databases to skip    |
| `--demo`   | No       | Run with pre-fetched demo data for rs3798220 |

*Not required when using `--demo`.

### Output

- `report.md` -- Unified variant report with cross-database findings
- `tables/` -- Per-database association tables (CSV)
- `figures/` -- GWAS trait plot and allele frequencies by population
- `reproducibility/` -- `commands.sh`, `environment.yml` and `checksums.sha256`
