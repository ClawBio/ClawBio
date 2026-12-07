#!/usr/bin/env bash
# IEI Navigator 0.1.0 (rule set a3ce00d07a2a)
# Rerun with the same SOURCE_DATE_EPOCH for byte-identical outputs, then check them with:
#   cd <output dir> && shasum -a 256 -c reproducibility/checksums.sha256
export SOURCE_DATE_EPOCH=1796472000
python3 iei_navigator.py --demo scid --genetic-result demo/synthetic_scid_infant_result.csv --lang fr,ar --output demo/example_output
