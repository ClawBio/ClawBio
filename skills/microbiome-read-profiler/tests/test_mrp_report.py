"""Tests for microbiome_read_profiler_report.py helpers that need no run."""
from __future__ import annotations

import math

from hypothesis import given, settings
from hypothesis import strategies as st

MEDIANS = st.none() | st.just(float("nan")) | st.just(float("inf")) | st.floats(0, 100)


def _res(medians: list) -> dict:
    return {"classified_pct_by_group": {f"g{i}": {"median": m} for i, m in enumerate(medians)}}


def _finite(medians):
    return [m for m in medians if m is not None and math.isfinite(m)]


def test_groups_differ_ignores_missing_and_nan_medians(mrp):
    assert mrp.report.groups_differ(_res([float("nan"), float("nan")])) is False
    assert mrp.report.groups_differ(_res([None, 80.0])) is False
    assert mrp.report.groups_differ(_res([None, 80.0, 70.0])) is True
    assert mrp.report.groups_differ(_res([80.0, 80.0, float("nan")])) is False


@settings(max_examples=300)
@given(st.lists(MEDIANS, max_size=6))
def test_fewer_than_two_finite_medians_never_fires(mrp, medians):
    if len(_finite(medians)) < 2:
        assert mrp.report.groups_differ(_res(medians)) is False


@settings(max_examples=300)
@given(st.lists(MEDIANS, max_size=6), st.randoms(use_true_random=False))
def test_group_order_does_not_change_the_result(mrp, medians, rnd):
    shuffled = list(medians)
    rnd.shuffle(shuffled)
    assert mrp.report.groups_differ(_res(medians)) == mrp.report.groups_differ(_res(shuffled))


@settings(max_examples=300)
@given(st.lists(MEDIANS, max_size=6))
def test_fires_exactly_when_finite_medians_differ(mrp, medians):
    finite = _finite(medians)
    assert mrp.report.groups_differ(_res(medians)) == (len(finite) >= 2 and len(set(finite)) > 1)
