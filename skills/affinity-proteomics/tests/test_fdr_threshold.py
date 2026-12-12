"""The --fdr contract must control significance independently of effect size."""
import importlib.util
import sys
from pathlib import Path

import pandas as pd
import pytest
from hypothesis import given, settings, strategies as st
from scipy.stats import t

pytestmark = pytest.mark.skipif(importlib.util.find_spec("statsmodels") is None,
                              reason="needs affinity-proteomics extra")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from affinity_proteomics import ProteomicsData, differential_abundance


def cohort(shift):
    return ProteomicsData(
        platform="olink",
        expression=pd.DataFrame({"P1": [shift, shift+1, shift+2, 0, 1, 2]}),
        sample_info=pd.DataFrame({"Group": ["Case"]*3 + ["Control"]*3}),
        protein_info=pd.DataFrame({"gene_symbol": ["P1"]}, index=["P1"]),
        qc_summary={},
    )


@pytest.mark.parametrize("shift,alpha,expected", [(3, .01, False), (2, .1, True), (3, .05, True)])
def test_requested_fdr_controls_significance(shift, alpha, expected):
    # Independent Welch calculation: each group variance=1, n=3, df=4.
    # One protein means BH-adjusted P equals the unadjusted P.
    expected_p = 2*t.sf(shift/(2/3)**.5, 4)
    result, = differential_abundance(cohort(shift), "Group", ("Case", "Control"),
                                    fdr_threshold=alpha)
    assert result.padj == pytest.approx(expected_p, rel=1e-12)
    assert result.significant is expected


@settings(max_examples=20, derandomize=True, deadline=None)
@given(st.floats(min_value=.001, max_value=.2, allow_nan=False, allow_infinity=False))
def test_fdr_matches_adjusted_p_and_retains_effect_filter(alpha):
    result, = differential_abundance(cohort(3), "Group", ("Case", "Control"),
                                    fdr_threshold=alpha)
    assert result.significant == (result.padj <= alpha)
    filtered, = differential_abundance(cohort(3), "Group", ("Case", "Control"),
                                      fdr_threshold=alpha, fc_threshold=4)
    assert filtered.padj == pytest.approx(result.padj)
    assert not filtered.significant


def test_uses_bh_adjusted_p_for_multiple_proteins():
    data = cohort(3)
    data.expression["P2"] = [2, 3, 4, 0, 1, 2]
    results = {r.protein_id: r for r in differential_abundance(
        data, "Group", ("Case", "Control"), fdr_threshold=.03)}
    # BH for two ordered P values: q1=min(2*p1,p2), q2=p2.
    p1, p2 = (2*t.sf(shift/(2/3)**.5, 4) for shift in (3, 2))
    assert results["P1"].padj == pytest.approx(min(2*p1, p2), rel=1e-12)
    assert results["P2"].padj == pytest.approx(p2, rel=1e-12)
    assert p1 < .03 < results["P1"].padj
    assert not results["P1"].significant
    assert not results["P2"].significant
