<!-- markdownlint-disable MD041 -- included under the page's own heading -->

<!-- The opening lines of one skill's files, read from skills/pharmgx-reporter/ at build time, and of what
`clawbio run pharmgx --demo` wrote on 22 December 2026 (the bundled demo data, no patient). -->

::: code-group

```yaml [SKILL.md]
<!--@include: ../../../skills/pharmgx-reporter/SKILL.md{1,16}-->
```

```python [pharmgx_reporter.py]
<!--@include: ../../../skills/pharmgx-reporter/pharmgx_reporter.py{1,16}-->
```

```text [demo_patient.txt]
<!--@include: ../../../skills/pharmgx-reporter/demo_patient.txt{1,8}-->
```

```python [tests/test_repro_bundle.py]
<!--@include: ../../../skills/pharmgx-reporter/tests/test_repro_bundle.py{1,16}-->
```

```text [output/report.md]
# ClawBio PharmGx Report

**Date**: 2026-12-22 23:54 UTC
**Input**: `demo_patient.txt`
**Format detected**: 23andme
**Checksum (SHA-256)**: `ffe44b340edfbb21abf648f00c2ce68715f5c9453a590caef753bc25e316c5cc`
**Total SNPs in file**: 23
**Pharmacogenomic SNPs found**: 23/33
**Genes profiled**: 13
**Drugs assessed**: 59

```

```json [output/result.json]
{
  "skill": "pharmgx",
  "version": "0.2.0",
  "completed_at": "2026-12-22T23:54:04.359963+00:00",
  "input_checksum": "sha256:ffe44b340edfbb21",
  "datasets": [
    {
      "namespace": "https://api.cpicpgx.org",
      "name": "diplotype_phenotype",
      "version": "2026-10-05"
    },
    {
      "namespace": "https://files.cpicpgx.org",
      "name": "DPYD_Diplotype_Phenotype_Table.xlsx",
      "version": "2026-08-07"
    }
```

```bash [output/reproducibility/commands.sh]
#!/usr/bin/env bash
# Reproduce this ClawBio PharmGx report. Input SHA-256: ffe44b340edfbb21abf648f00c2ce68715f5c9453a590caef753bc25e316c5cc
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUTPUT_DIR="$(dirname "$SCRIPT_DIR")"
if [ -z "${CLAWBIO_ROOT:-}" ]; then
  for _start in "$SCRIPT_DIR" "$PWD"; do
    _dir="$_start"
    while [ "$_dir" != "/" ] && [ ! -d "$_dir/skills" ]; do _dir="$(dirname "$_dir")"; done
    if [ -d "$_dir/skills" ]; then CLAWBIO_ROOT="$_dir"; break; fi
  done
fi
CLAWBIO_ROOT="${CLAWBIO_ROOT:-}"
if [ ! -d "$CLAWBIO_ROOT/skills" ]; then
  echo "Cannot find the ClawBio checkout (CLAWBIO_ROOT=${CLAWBIO_ROOT:-unset})." >&2
  echo "Run this from inside a ClawBio clone, or set CLAWBIO_ROOT=/path/to/ClawBio." >&2
  exit 1
fi

"${PYTHON:-python3}" "$CLAWBIO_ROOT/skills/pharmgx-reporter/pharmgx_reporter.py" \
  --demo \
  --output \
  "$OUTPUT_DIR"
```

```text [output/reproducibility/checksums.sha256]
9d6a8c512ba3a73cc01ad83c7cc2920f166c13d18d4fe840855861e135fe8a9b  report.md
5bfd4865f7a5a0161de3611302333fdbabccef6fa7433cedbe77c48cf5814978  report.html
56f48f2e075ae8b4e8262366ce8001f3c59cc95de4ac8ee6f77f1aaf167abb41  result.json
3f8bf0dd57fd9e94e14ebaa2a931d89cde84e54ec0c6da90aa89c938e5d07375  reproducibility/commands.sh
018da3da44bc8bb38fbba5e4311df046ccf1bbd040cdea8f1faf18b8f0b309d9  reproducibility/environment.yml
```

:::
