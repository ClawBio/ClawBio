# Trio QC

Validate rare disease trio samples (proband + mother + father) using [Somalier](https://github.com/brentp/somalier) for relatedness, sex inference, and sample identity verification.

> **[View Interactive Wiki](https://drmaly.github.io/ClawBio/trio-qc-wiki.html)** - Comprehensive guide with scenarios, visualizations, and examples.

**Skill Location:** `skills/trio-qc/`

## Quick Start

```bash
# 1. Install somalier
brew install somalier                # macOS
# or: conda install -c bioconda somalier  # Linux/macOS

# 2. Download sites file (one-time, ~2MB)
wget https://github.com/brentp/somalier/releases/download/v0.2.19/sites.hg38.vcf.gz

# 3. Run on your trio
python skills/trio-qc/trio_qc.py \
  --input proband.bam mother.bam father.bam \
  --ped family.ped \
  --reference hg38.fa \
  --sites sites.hg38.vcf.gz \
  --output ./trio_qc_results

# Or test without any data (demo mode)
python skills/trio-qc/trio_qc.py --demo
```

**You provide:**
- 3 BAM/CRAM files (proband, mother, father)
- 1 PED file defining the trio relationships
- Reference genome (hg38.fa) and sites VCF

**You get:**
- Pass/fail report for 12 validation checks
- Relatedness verification, sex concordance, sample integrity

## Installation

### 1. Install Somalier

**macOS (Homebrew):**
```bash
brew install somalier
```

**Linux/macOS (Conda - recommended):**
```bash
conda install -c bioconda somalier
```

**Verify installation:**
```bash
somalier --version
# somalier version: 0.2.19 or higher
```

### 2. Download Sites File

Somalier requires a sites VCF file matching your reference genome:

```bash
# For GRCh38/hg38
wget https://github.com/brentp/somalier/releases/download/v0.2.19/sites.hg38.vcf.gz

# For GRCh37/hg19
wget https://github.com/brentp/somalier/releases/download/v0.2.19/sites.GRCh37.vcf.gz
```

## Usage

### With BAM/CRAM Files

```bash
python skills/trio-qc/trio_qc.py \
  --input proband.bam mother.bam father.bam \
  --ped family.ped \
  --reference hg38.fa \
  --sites sites.hg38.vcf.gz \
  --output /tmp/trio_qc
```

### With Pre-extracted Somalier Files

If you've already run `somalier extract`, provide the `.somalier` files directly:

```bash
python skills/trio-qc/trio_qc.py \
  --somalier proband.somalier mother.somalier father.somalier \
  --ped family.ped \
  --output /tmp/trio_qc
```

### Demo Mode

Run without real data or somalier binary to verify the skill works:

```bash
python skills/trio-qc/trio_qc.py --demo --output /tmp/demo
```

### MCP Server Mode (Claude Integration)

Run as an MCP server for Claude Desktop integration:

```bash
python skills/trio-qc/trio_qc.py --mode mcp
```

Add to `claude_desktop_config.json`:
```json
{
  "mcpServers": {
    "trio-qc": {
      "command": "python",
      "args": ["/path/to/skills/trio-qc/trio_qc.py", "--mode", "mcp"]
    }
  }
}
```

### Batch Processing (Multiple Trios)

Process multiple families against shared Somalier output:

```bash
python skills/trio-qc/trio_qc.py \
  --batch family1.ped family2.ped family3.ped \
  --samples-tsv somalier.samples.tsv \
  --pairs-tsv somalier.pairs.tsv \
  --output /tmp/batch_results
```

### Docker

```bash
# Build
docker build -t clawbio-trio-qc skills/trio-qc/

# Run demo
docker run clawbio-trio-qc --demo

# Run with data
docker run -v /data:/data clawbio-trio-qc \
  --ped /data/trio.ped \
  --somalier /data/*.somalier \
  --output /data/output
```

### Via ClawBio CLI

```bash
# With files
python clawbio.py run trio-qc \
  --input proband.bam mother.bam father.bam \
  --ped family.ped \
  --reference hg38.fa \
  --sites sites.hg38.vcf.gz

# Demo mode
python clawbio.py run trio-qc --demo
```

## PED File Format

The pedigree file defines family relationships. Format: tab-separated, 6 columns.

```
# family_id  sample_id  father_id  mother_id  sex  phenotype
# Sex: 1=male, 2=female, 0=unknown
# Phenotype: 1=unaffected, 2=affected, 0=unknown

FAM001  PROBAND_01  FATHER_01  MOTHER_01  2  2
FAM001  MOTHER_01   0          0          2  1
FAM001  FATHER_01   0          0          1  1
```

The proband is identified as the sample with both father_id and mother_id specified.

## Output

```
output/trio-qc-<timestamp>/
├── report.md              # QC report with pass/fail table
├── result.json            # Machine-readable results
├── tables/
│   ├── samples.csv        # Per-sample metrics
│   └── pairs.csv          # Pairwise relatedness
├── figures/
│   ├── somalier.html      # Interactive Somalier visualization
│   └── relatedness.png    # Relatedness scatter plot
└── reproducibility/
    ├── commands.sh        # Commands to reproduce
    ├── environment.yml    # Conda environment
    └── checksums.sha256   # File checksums
```

**Batch mode output:**
```
output/
└── batch_results.json     # Summary of all trios processed
```

### Example Report

```markdown
# Trio QC Report

## Summary
| Check | Status | Expected | Observed |
|-------|--------|----------|----------|
| Proband-Mother relatedness | PASS | 0.40-0.60 | 0.501 |
| Proband-Father relatedness | PASS | 0.40-0.60 | 0.490 |
| Proband-Mother IBS0 | PASS | <=5 | 0 |
| Proband-Father IBS0 | PASS | <=5 | 3 |
| Parents unrelated | PASS | <0.05 | 0.001 |
| Proband sex concordance | PASS | female | female |
| Mother sex concordance | PASS | female | female |
| Father sex concordance | PASS | male | male |
| Proband integrity | PASS | >=5000 | 16870 |
| Mother integrity | PASS | >=5000 | 16941 |
| Father integrity | PASS | >=5000 | 16937 |
| No duplicates | PASS | <0.80 | max=0.501 |
```

## Validation Thresholds

| Check | Threshold | Rationale |
|-------|-----------|-----------|
| Parent-child relatedness | 0.40 - 0.60 | First-degree relatives share ~50% alleles |
| Parent-child IBS0 | <= 5 | Zero shared alleles sites should be rare (allows sequencing error) |
| Parents unrelated | < 0.05 | Below first-cousin threshold |
| Duplicate detection | >= 0.80 | Indicates sample swap or contamination |
| Minimum genotype calls | >= 5000 | Quality/contamination indicator |

## Test Data

The `test_data/` directory contains test scenarios for development and CI:

### Real 1000 Genomes Data (`scenarios_real/`)

Extracted from 1000 Genomes Project Phase 3 via Somalier:

| Scenario | Description | Expected |
|----------|-------------|----------|
| `real_trio_GIH/` | Gujarati Indian trio (NA20900/NA20882/NA20891) | All 12 checks PASS |
| `real_unrelated_as_trio/` | Unrelated samples from CEU/YRI/GIH mislabeled as trio | Relatedness checks FAIL |

**Real trio details:**
- **Proband**: NA20900 (daughter)
- **Mother**: NA20882
- **Father**: NA20891
- **Population**: GIH (Gujarati Indian from Houston)
- **Source**: [1000 Genomes](https://www.internationalgenome.org/) via [Zenodo somalier files](https://zenodo.org/record/8307948)

### Synthetic Scenarios (`scenarios/`)

Synthetic data with controlled failure modes:

| Scenario | Description | Expected |
|----------|-------------|----------|
| `pass_valid_trio` | Valid trio with correct relationships | All checks PASS |
| `fail_sample_swap` | Same sample used twice (duplicate) | Duplicate detection FAIL |
| `fail_wrong_parent` | Unrelated sample as parent | Relatedness FAIL |
| `fail_sex_mismatch` | PED sex doesn't match inferred | Sex concordance FAIL |
| `fail_low_quality` | Low genotype call count | Integrity check FAIL |
| `warn_consanguinity` | Related parents | Parents unrelated WARN |

### Running Tests with Real Data

```bash
# Using the committed real 1KG scenarios
uv run pytest skills/trio-qc/tests/test_trio_qc.py::TestRealData -v

# All tests
uv run pytest skills/trio-qc/tests/ -v
```

### Downloading Full 1KG Dataset (Optional)

To experiment with more 1000 Genomes samples:

```bash
cd skills/trio-qc/test_data
./download.sh                    # Download 2504 .somalier files (~83MB)
./download.sh --relate           # Also run somalier relate
```

## MCP Tools

When running in MCP mode, the following tools are available:

| Tool | Description |
|------|-------------|
| `validate_trio` | Run full trio validation from PED + Somalier TSV files |
| `run_trio_qc_demo` | Generate synthetic demo data and run validation |
| `parse_ped_file` | Parse PED file and identify trio members |
| `check_somalier_binary` | Check if Somalier is installed |
| `run_somalier_extract` | Extract genotypes from BAM/CRAM/VCF |
| `run_somalier_relate` | Compute pairwise relatedness |
| `get_qc_thresholds` | Return validation thresholds with descriptions |

## Programmatic API

```python
from skills.trio_qc.api import run

result = run(
    somalier_dir="/path/to/somalier/output",
    proband_id="PROBAND_01",
    mother_id="MOTHER_01",
    father_id="FATHER_01"
)

if result["all_passed"]:
    print("Trio validation passed!")
else:
    for check in result["checks"]:
        if check["status"] == "FAIL":
            print(f"FAILED: {check['name']}")
```

## Troubleshooting

### "somalier not found"

Install via Homebrew or Conda:
```bash
brew install somalier
# or
conda install -c bioconda somalier
```

### Low genotype call counts

This may indicate:
- Low sequencing coverage
- Sample contamination
- Incorrect sites VCF (wrong genome build)

### Parents show elevated relatedness

If parents are related (consanguinity), standard thresholds may flag false warnings. The report will note consanguinity and adjust interpretation.

### Sex inference shows "unknown"

Somalier infers sex from X/Y chromosome data. Low coverage on sex chromosomes or unusual karyotypes may prevent inference.

## Citations

Pedersen BS, et al. **Somalier: rapid relatedness estimation for cancer and germline studies using efficient genome sketches.** Genome Medicine (2020). https://doi.org/10.1186/s13073-020-00761-2

## License

MIT
