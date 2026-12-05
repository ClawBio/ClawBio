# Trio QC Report

**Date**: 2026-12-05 12:53 UTC
**Mode**: Demo (synthetic data)
**Overall Status**: **PASS**

## Trio Members

- **Proband**: PROBAND_01
- **Mother**: MOTHER_01
- **Father**: FATHER_01

## Validation Checks

| Check | Status | Expected | Observed | Details |
|-------|--------|----------|----------|---------|
| Proband-Mother relatedness | PASS | 0.4-0.6 | 0.498 |  |
| Proband-Father relatedness | PASS | 0.4-0.6 | 0.502 |  |
| Proband-Mother IBS0 | PASS | <=5 | 0 |  |
| Proband-Father IBS0 | PASS | <=5 | 0 |  |
| Parents unrelated | PASS | <0.05 | 0.001 |  |
| PROBAND_01 sex concordance | PASS | F | female |  |
| MOTHER_01 sex concordance | PASS | F | female |  |
| FATHER_01 sex concordance | PASS | M | male |  |
| PROBAND_01 integrity | PASS | >=5000 | 16800 |  |
| MOTHER_01 integrity | PASS | >=5000 | 16750 |  |
| FATHER_01 integrity | PASS | >=5000 | 16780 |  |
| No duplicates | PASS | all pairs <0.8 | no duplicates found |  |

## Summary

- **Total checks**: 12
- **Passed**: 12
- **Failed**: 0

## Thresholds Used

| Parameter | Value | Source |
|-----------|-------|--------|
| Parent-child relatedness | 0.4-0.6 | Somalier docs |
| Parent-child IBS0 | <=5 | Near-zero for first-degree |
| Unrelated threshold | <0.05 | Below first-cousin |
| Duplicate threshold | >=0.8 | Sample swap indicator |
| Min genotype calls | 5000 | Quality indicator |

## Interpretation

- **PASS**: All checks passed, trio relationships are confirmed.
- **FAIL**: One or more checks failed. Review individual failures for details.
- **Parent-child IBS0 > 0**: Indicates potential Mendelian errors or sample swap.
- **Low genotype calls**: May indicate contamination, low coverage, or extraction failure.

---

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
