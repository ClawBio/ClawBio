"""Hypothesis property tests for microbiome_cohort_stats.py (API: see test_mcs_known_answers.py)."""
from __future__ import annotations

import math

import numpy as np
import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st
from scipy import stats
from scipy.spatial.distance import pdist, squareform

NAN, INF = float("nan"), float("inf")


def refuses(fn, *args, **kwargs) -> bool:
    """True when fn raised ValueError or returned nothing finite (no confident number)."""
    try:
        out = fn(*args, **kwargs)
    except ValueError:
        return True
    arr = np.asarray(out, dtype=float)
    return arr.size == 0 or not np.all(np.isfinite(arr))


@st.composite
def count_vectors(draw, min_size=2, max_size=12):
    xs = draw(st.lists(st.integers(0, 500), min_size=min_size, max_size=max_size))
    xs[0] = max(xs[0], 1)  # at least one read
    return np.array(xs)


@st.composite
def count_tables(draw, min_samples=2, max_samples=6):
    s = draw(st.integers(2, 8))
    n = draw(st.integers(min_samples, max_samples))
    rows = draw(st.lists(st.lists(st.integers(0, 500), min_size=s, max_size=s), min_size=n, max_size=n))
    arr = np.array(rows)
    arr[:, 0] = np.maximum(arr[:, 0], 1)
    return arr


# --------------------------------------------------------------------------- alpha

@given(count_vectors(), st.integers(2, 50), st.randoms(use_true_random=False))
def test_alpha_is_bounded_and_invariant_to_scale_and_species_order(mcs, x, k, rnd):
    s = int((x > 0).sum())
    h, g = mcs.shannon(x), mcs.gini_simpson(x)
    assert -1e-12 <= h <= math.log(len(x)) + 1e-12 and h <= math.log(s) + 1e-12
    assert -1e-12 <= g <= 1 - 1 / s + 1e-12
    assert mcs.shannon(x * k) == pytest.approx(h, abs=1e-9)  # constant factor: proportions unchanged
    assert mcs.gini_simpson(x * k) == pytest.approx(g, abs=1e-9)
    perm = list(x)
    rnd.shuffle(perm)
    assert mcs.shannon(np.array(perm)) == pytest.approx(h, abs=1e-9)
    assert mcs.gini_simpson(np.array(perm)) == pytest.approx(g, abs=1e-9)


BAD_VECTORS = st.one_of(
    st.just([]), st.just([0, 0, 0]),
    st.lists(st.sampled_from([NAN, INF, -INF]) | st.floats(0, 100), min_size=1, max_size=6).filter(
        lambda xs: any(not math.isfinite(v) for v in xs)),
    st.lists(st.floats(-100, -0.5), min_size=1, max_size=5),
)


@given(BAD_VECTORS)
@example([])
@example([NAN, 1.0])
@example([INF, 1.0])
@example([0, 0, 0])
@example([-1.0, 3.0])
def test_alpha_never_gives_a_confident_number_for_nan_inf_negative_empty_or_zero_input(mcs, x):
    assert refuses(mcs.shannon, np.array(x, dtype=float))
    assert refuses(mcs.gini_simpson, np.array(x, dtype=float))


# --------------------------------------------------------------------------- Bray-Curtis, CLR

@given(count_tables(), st.integers(2, 20), st.randoms(use_true_random=False))
def test_bray_curtis_in_unit_interval_symmetric_and_order_and_scale_invariant(mcs, table, k, rnd):
    dm = mcs.bray_curtis_matrix(table)
    assert np.all(dm >= -1e-12) and np.all(dm <= 1 + 1e-12)
    assert np.allclose(dm, dm.T, atol=1e-12) and np.allclose(np.diag(dm), 0, atol=1e-12)
    # scaling one sample's counts by a constant leaves its proportions, hence the distances, unchanged
    scaled = table.copy()
    scaled[0] = scaled[0] * k
    assert np.allclose(mcs.bray_curtis_matrix(scaled), dm, atol=1e-9)
    # sample order and species order do not change the distances
    rows = list(range(len(table)))
    cols = list(range(table.shape[1]))
    rnd.shuffle(rows)
    rnd.shuffle(cols)
    shuffled = mcs.bray_curtis_matrix(table[np.ix_(rows, cols)])
    assert np.allclose(shuffled, dm[np.ix_(rows, rows)], atol=1e-12)


@given(count_tables(), st.sampled_from([NAN, INF, -1.0]))
def test_bray_curtis_refuses_nan_inf_negative_and_empty_samples(mcs, table, bad):
    broken = table.astype(float)
    broken[0, 0] = bad
    assert refuses(mcs.bray_curtis_matrix, broken)
    zero_row = table.astype(float)
    zero_row[0] = 0
    assert refuses(mcs.bray_curtis_matrix, zero_row)
    assert refuses(mcs.bray_curtis_matrix, np.zeros((0, 3)))


@given(count_tables(), st.randoms(use_true_random=False))
def test_clr_rows_sum_to_zero_and_do_not_depend_on_species_or_sample_order(mcs, table, rnd):
    out = mcs.clr(table)
    assert np.allclose(out.sum(axis=1), 0, atol=1e-9)
    cols = list(range(table.shape[1]))
    rows = list(range(len(table)))
    rnd.shuffle(cols)
    rnd.shuffle(rows)
    assert np.allclose(mcs.clr(table[np.ix_(rows, cols)]), out[np.ix_(rows, cols)], atol=1e-9)


@given(count_tables(), st.sampled_from([NAN, INF, -1.0]))
def test_clr_refuses_nan_inf_negative_and_empty_input(mcs, table, bad):
    broken = table.astype(float)
    broken[0, 0] = bad
    assert refuses(mcs.clr, broken)
    assert refuses(mcs.clr, np.zeros((0, 4)))


# --------------------------------------------------------------------------- rarefaction

@given(count_vectors(min_size=2), st.data())
def test_rarefy_keeps_exact_depth_never_exceeds_counts_and_is_seeded(mcs, x, data):
    depth = data.draw(st.integers(1, int(x.sum())))
    out = np.asarray(mcs.rarefy(x, depth, seed=42))
    assert out.shape == x.shape and int(out.sum()) == depth
    assert np.all(out >= 0) and np.all(out <= x)
    assert np.array_equal(out, mcs.rarefy(x, depth, seed=42))


@given(count_vectors())
def test_rarefy_refuses_depth_above_total_and_invalid_counts(mcs, x):
    assert refuses(mcs.rarefy, x, int(x.sum()) + 1, seed=42)
    assert refuses(mcs.rarefy, np.array([NAN, 5.0]), 3, seed=42)
    assert refuses(mcs.rarefy, np.array([]), 1, seed=42)


# --------------------------------------------------------------------------- BH and Wilcoxon

@given(st.lists(st.floats(0, 1), min_size=1, max_size=15), st.randoms(use_true_random=False))
def test_bh_q_values_are_monotone_at_least_p_at_most_one_and_order_free(mcs, p, rnd):
    p = np.array(p)
    q = np.asarray(mcs.bh_adjust(p))
    assert np.all(q >= p - 1e-12) and np.all(q <= 1 + 1e-12)
    order = np.argsort(p, kind="stable")
    assert np.all(np.diff(q[order]) >= -1e-12)  # q never decreases as p increases
    assert np.allclose(q, stats.false_discovery_control(p, method="bh"), atol=1e-12)
    idx = list(range(len(p)))
    rnd.shuffle(idx)
    assert np.allclose(np.asarray(mcs.bh_adjust(p[idx])), q[idx], atol=1e-12)


@given(st.lists(st.floats(0, 1), min_size=1, max_size=6))
@example([NAN, 0.01])
def test_bh_refuses_nan_p_values(mcs, p):
    assert refuses(mcs.bh_adjust, np.array(p + [NAN]))
    assert refuses(mcs.bh_adjust, np.array([]))


@given(st.lists(st.integers(0, 6), min_size=3, max_size=8), st.lists(st.integers(0, 6), min_size=3, max_size=8))
def test_wilcoxon_p_is_a_probability_and_symmetric_in_the_groups(mcs, x, y):
    r1, r2 = mcs.wilcoxon_rank_sum(x, y), mcs.wilcoxon_rank_sum(y, x)
    assert 0.0 <= r1["p_value"] <= 1.0
    assert r1["p_value"] == pytest.approx(r2["p_value"], abs=1e-9)
    assert r1["method"] in {"exact", "asymptotic"}
    if len(set(x) | set(y)) < len(x) + len(y):
        assert r1["method"] == "asymptotic"  # ties are never tested exactly


def test_wilcoxon_refuses_empty_or_nan_groups(mcs):
    assert refuses(lambda: mcs.wilcoxon_rank_sum([], [1, 2, 3])["p_value"])
    assert refuses(lambda: mcs.wilcoxon_rank_sum([NAN, 1, 2], [1, 2, 3])["p_value"])


# --------------------------------------------------------------------------- PERMANOVA / PERMDISP order

@st.composite
def two_group_points(draw):
    n = draw(st.integers(3, 5))
    seed = draw(st.integers(0, 10_000))
    rng = np.random.default_rng(seed)
    pts = np.vstack([rng.normal(0, 1, (n, 3)), rng.normal(1.5, 1, (n, 3))])
    return squareform(pdist(pts)), ["a"] * n + ["b"] * n


@settings(deadline=None, max_examples=15)
@given(two_group_points(), st.randoms(use_true_random=False))
def test_permanova_and_permdisp_statistics_do_not_depend_on_sample_order(mcs, case, rnd):
    d, labels = case
    idx = list(range(len(labels)))
    rnd.shuffle(idx)
    d2, labels2 = d[np.ix_(idx, idx)], [labels[i] for i in idx]
    for fn in (mcs.permanova, mcs.permdisp):
        a, b = fn(d, labels, permutations=1999, seed=42), fn(d2, labels2, permutations=1999, seed=42)
        assert a["statistic"] == pytest.approx(b["statistic"], rel=1e-6, abs=1e-9)
        # Monte-Carlo noise only. With 499 permutations the SD of a difference of two p-values is about
        # 0.03 and Hypothesis found an ordering pair 0.12 apart (0.588 vs 0.708; 40 random orderings of
        # that case spread 0.61-0.72, i.e. noise). 1999 permutations halve the SD, leaving ~8 SD of margin.
        assert abs(a["p_value"] - b["p_value"]) < 0.12


@settings(deadline=None, max_examples=15)
@given(two_group_points())
def test_permutation_p_values_are_valid_probabilities_with_the_plus_one_floor(mcs, case):
    d, labels = case
    for fn in (mcs.permanova, mcs.permdisp):
        p = fn(d, labels, permutations=99, seed=42)["p_value"]
        assert 1 / 100 - 1e-12 <= p <= 1.0  # (1 + #extreme) / (1 + permutations): never exactly 0


def test_permanova_refuses_nan_distances_and_a_single_group(mcs):
    d = np.array([[0, 1, 2], [1, 0, 1], [2, 1, 0.0]])
    bad = d.copy()
    bad[0, 1] = bad[1, 0] = NAN
    assert refuses(lambda: [mcs.permanova(bad, ["a", "a", "b"])["statistic"]])
    assert refuses(lambda: [mcs.permanova(d, ["a", "a", "a"])["statistic"]])
    assert refuses(lambda: [mcs.permdisp(d, ["a", "a", "a"])["statistic"]])


# --------------------------------------------------------------------------- parsers round-trip

@settings(deadline=None, max_examples=20)
@given(count_tables(min_samples=1, max_samples=4), st.randoms(use_true_random=False))
def test_bracken_directory_parser_round_trips_counts_whatever_the_row_order(mcs, tmp_path_factory, table, rnd):
    """Write a count table as Bracken files (columns as in Bracken's output), read it back."""
    d = tmp_path_factory.mktemp("rt")
    species = [f"Species_{i}" for i in range(table.shape[1])]
    for i, row in enumerate(table):
        lines = ["name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads"]
        body = [f"{s}\t{900000 + j}\tS\t{c}\t0\t{c}\t{c / row.sum():.5f}"
                for j, (s, c) in enumerate(zip(species, row)) if c > 0]
        rnd.shuffle(body)
        (d / f"S{i}.bracken").write_text("\n".join(lines + body) + "\n")
    df = mcs.load_bracken_dir(d)
    assert sorted(df.index) == sorted(f"S{i}" for i in range(len(table)))
    for i, row in enumerate(table):
        got = df.loc[f"S{i}"].reindex(species).fillna(0).to_numpy()
        assert np.array_equal(got.astype(int), row)


@settings(deadline=None, max_examples=20)
@given(st.lists(st.tuples(st.sampled_from(["A", "B", "C"]), st.sampled_from(["sample", "negative_control"])),
                min_size=1, max_size=8))
def test_sample_sheet_parser_round_trips_and_skips_comment_lines(mcs, tmp_path_factory, rows):
    p = tmp_path_factory.mktemp("sheet") / "sheet.csv"
    body = [f"S{i},{g},{t}" for i, (g, t) in enumerate(rows)]
    p.write_text("# SYNTHETIC test data, not from any person\nsample_id,group,sample_type\n" + "\n".join(body) + "\n")
    df = mcs.read_sample_sheet(p)
    assert list(df["sample_id"]) == [f"S{i}" for i in range(len(rows))]
    assert list(df["group"]) == [g for g, _ in rows]
    assert list(df["sample_type"]) == [t for _, t in rows]
