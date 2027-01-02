#!/bin/bash
# Download real 1000 Genomes somalier files for integration testing
#
# This script downloads pre-extracted .somalier files from Zenodo
# and optionally runs somalier relate to generate real TSV outputs.
#
# Usage:
#   ./download.sh              # Download somalier files only
#   ./download.sh --relate     # Also run somalier relate (requires somalier binary)

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_DIR="${SCRIPT_DIR}/1kg-somalier"
ZENODO_URL="https://zenodo.org/records/3458557/files/1kg.somalier.tar.gz?download=1"

echo "=== 1000 Genomes Somalier Data Download ==="
echo ""

# Download somalier files from Zenodo
if [ -d "${DATA_DIR}" ] && [ "$(ls -A ${DATA_DIR}/*.somalier 2>/dev/null | wc -l)" -gt 100 ]; then
    echo "Somalier files already downloaded (${DATA_DIR})"
else
    echo "Downloading 1KG somalier files from Zenodo (~83MB)..."
    mkdir -p "${DATA_DIR}"
    curl -L -o "${SCRIPT_DIR}/1kg.somalier.tar.gz" "${ZENODO_URL}"
    echo "Extracting..."
    tar -xzf "${SCRIPT_DIR}/1kg.somalier.tar.gz" -C "${SCRIPT_DIR}"
    rm "${SCRIPT_DIR}/1kg.somalier.tar.gz"
    echo "Downloaded $(ls ${DATA_DIR}/*.somalier | wc -l) somalier files"
fi

# Download pedigree file
PEDIGREE_URL="http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt"
if [ ! -f "${SCRIPT_DIR}/1kg_pedigree.txt" ]; then
    echo ""
    echo "Downloading 1KG pedigree file..."
    curl -sL "${PEDIGREE_URL}" -o "${SCRIPT_DIR}/1kg_pedigree.txt"
    echo "Downloaded pedigree for $(wc -l < ${SCRIPT_DIR}/1kg_pedigree.txt) samples"
fi

# Optionally run somalier relate
if [ "${1:-}" = "--relate" ]; then
    echo ""
    echo "Running somalier relate..."

    if ! command -v somalier &> /dev/null; then
        echo "ERROR: somalier binary not found in PATH"
        echo "Install with: brew install somalier (macOS) or conda install -c bioconda somalier"
        exit 1
    fi

    OUTPUT_DIR="${SCRIPT_DIR}/1kg-relate-output"
    mkdir -p "${OUTPUT_DIR}"

    # Run relate on all samples (this will take a while!)
    echo "This may take several minutes for 2504 samples..."
    somalier relate \
        -o "${OUTPUT_DIR}/1kg" \
        "${DATA_DIR}"/*.somalier

    echo ""
    echo "Generated:"
    echo "  ${OUTPUT_DIR}/1kg.samples.tsv"
    echo "  ${OUTPUT_DIR}/1kg.pairs.tsv"
    echo "  ${OUTPUT_DIR}/1kg.html"
fi

echo ""
echo "=== Download Complete ==="
echo ""
echo "Available data:"
echo "  Somalier files: ${DATA_DIR}/"
echo "  Pedigree file:  ${SCRIPT_DIR}/1kg_pedigree.txt"
echo ""
echo "To run somalier relate: ./download.sh --relate"
