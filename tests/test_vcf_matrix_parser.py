"""Regression tests for multi-allelic genotype dosages in parse_vcf_matrix."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from clawbio.common.parsers import parse_vcf_matrix


def test_parse_vcf_matrix_multi_allelic_dosages(tmp_path: Path) -> None:
    """Multi-allelic GT calls must yield alt-allele dosages in {-1, 0, 1, 2}."""
    vcf = tmp_path / "multiallelic.vcf"
    vcf.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.2",
                '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tS5\tS6\tS7",
                # Bi-allelic and multi-allelic diploid calls (unphased and phased) + missing
                "chr20\t100\trs1\tA\tC,G\t.\tPASS\t.\tGT\t0/0\t0/1\t0/2\t1/2\t2/2\t0|2\t./.",
                # Haploid calls (e.g. chrX males): 0 -> 0, 1 -> 2, 2 -> 2, . -> -1
                "chrX\t200\trs2\tG\tA,T\t.\tPASS\t.\tGT\t0\t1\t2\t.\t0/.\t1|2\t2|2",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    samples, variant_ids, matrix = parse_vcf_matrix(vcf)

    assert samples == ["S1", "S2", "S3", "S4", "S5", "S6", "S7"]
    assert variant_ids == ["rs1", "rs2"]
    assert matrix.shape == (7, 2)

    # Column 0 (rs1): 0/0->0, 0/1->1, 0/2->1, 1/2->2, 2/2->2, 0|2->1, ./.->-1
    assert matrix[:, 0].tolist() == [0, 1, 1, 2, 2, 1, -1]
    # Column 1 (rs2): 0->0, 1->2, 2->2, .->-1, 0/.->-1, 1|2->2, 2|2->2
    assert matrix[:, 1].tolist() == [0, 2, 2, -1, -1, 2, 2]

    # Valid (non-missing) entries must stay strictly within [0, 2], so AF <= 1.0
    valid = matrix[matrix >= 0]
    assert int(np.max(valid)) <= 2
    assert int(np.min(valid)) >= 0
