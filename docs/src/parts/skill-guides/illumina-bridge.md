## Guide

Import a DRAGEN result folder from an Illumina sequencer into ClawBio. The skill finds the VCF, SampleSheet and QC metrics, writes a sample manifest, and suggests which skill to run next. It can also add project and analysis metadata from Illumina Connected Analytics (ICA).

### Quick Demo

```bash
python3 skills/illumina-bridge/illumina_bridge.py --demo --output /tmp/illumina_demo
```

### CLI Reference {#cli}

```bash
# Import a DRAGEN export folder
python3 skills/illumina-bridge/illumina_bridge.py \
  --input <bundle_dir> \
  --output <report_dir>

# Add metadata from ICA
python3 skills/illumina-bridge/illumina_bridge.py \
  --input <bundle_dir> \
  --metadata-provider ica \
  --ica-project-id <project_id> \
  --ica-run-id <analysis_id> \
  --output <report_dir>
```

### Output

- `report.md` -- Import report with the QC summary and the suggested next skill
- `tables/sample_manifest.csv` -- One row per sample
- `result.json` -- The same results as data
- `reproducibility/` -- `commands.sh`, `environment.yml` and `checksums.sha256`

### Requirements

- Nothing extra for a local import
- For ICA metadata: an ICA API key in the `ILLUMINA_ICA_API_KEY` environment variable and the `requests` Python package
