"""Known-answer tests for microbiome_cohort_stats.py (expected values from OUTSIDE our code).

REQUIRED INTERNAL API (the tests fix it; the script `microbiome_cohort_stats.py` must provide it)
=================================================================================================
Pure maths (numpy in, numpy/float out; counts or proportions along the last axis):
  shannon(x)            -> float   natural log, 0*log0 = 0, x 1-D counts or proportions
  gini_simpson(x)       -> float   1 - sum(p^2)
  observed_species(x)   -> int     number of entries > 0
      shannon / gini_simpson on NaN, inf, negative, empty or all-zero input return nan
      (observed_species raises ValueError there). Never a finite "confident" number.
  bray_curtis_matrix(counts)  -> ndarray (n, n)   counts: (n_samples, n_species); each row is turned
                                  into proportions first; a row that sums to 0, or any NaN/inf/negative,
                                  raises ValueError (or yields NaN: tests accept either)
  rarefy(counts, depth, seed=42) -> int ndarray, same length, sum == depth exactly, each entry <=
                                  the original; ValueError if depth > sum(counts) or invalid input
  clr(counts, pseudocount=0.5)   -> ndarray (n, s) = log(x + pc) - row mean of log(x + pc);
                                  ValueError on NaN/inf/negative/empty
  bh_adjust(p)          -> ndarray  Benjamini-Hochberg q-values, same order as p; ValueError on NaN
  wilcoxon_rank_sum(x, y) -> dict(p_value=float, method="exact"|"asymptotic")  two-sided, scipy
                                  mannwhitneyu(method="auto") rules; ValueError on empty/NaN
  pcoa(dm)              -> (coords (n, k) ndarray, eigvals (n,) ndarray sorted descending, NEGATIVE
                                  eigenvalues kept) from the Gower-centred matrix -0.5*J*D^2*J
  permanova(dm, labels, permutations=999, seed=42) -> dict(statistic, p_value, n_permutations)
  permdisp(dm, labels, permutations=999, seed=42)  -> dict(statistic, p_value, n_negative_radicand)
                                  vegan betadisper defaults: spatial median, no bias adjustment,
                                  negative-eigenvalue axes subtracted (imaginary part), negative
                                  radicand set to 0 and counted; statistic = ANOVA F of the distances
Parsers:
  read_sample_sheet(path) -> pandas.DataFrame, lines starting '#' skipped; columns sample_id, group,
                                  sample_type (+ extras kept); ValueError on a missing column, a
                                  sample_type outside {sample, negative_control, positive_control}
                                  or a duplicate sample_id
  load_bracken_dir(path)  -> pandas.DataFrame, index sample_id (file name without extension),
                                  columns species name, values new_est_reads (via claw-metagenomics'
                                  parse_bracken_output)
  load_metaphlan_table(path) -> (DataFrame of PROPORTIONS (% / 100), index sample_id, columns species;
                                  strain (t__) and higher-rank rows dropped, database_version str
                                  from the '#mpa_v...' first line)
CLI:
  main(argv=None) -> int   0 on a completed run (abstentions are NOT errors); non-zero (or SystemExit)
                           on invalid input, with a message naming the problem.
  Flags: --input --output --demo --metadata --compare A,B --database-name --database-version.

result.json (envelope: skill, version, completed_at, input_checksum, datasets, summary, data)
  summary: flat ints, keys:
    samples_in_sheet, samples_passed (non-control samples passing the read-depth gate),
    samples_excluded, excluded_reads_below_gate, controls_total, negative_controls_flagged,
    negative_controls_provided (bool), samples_in_one_input_only, comparisons_tested,
    insufficient_evidence_group_size, insufficient_evidence_dispersion,
    insufficient_evidence_paired_design, analyses_not_assessed, species_tested,
    species_significant, permdisp_negative_radicand,
    comparisons_with_ignored_pairing (comparisons that RAN unpaired although a pair_id links samples
    across the compared groups; 0 when there is no pair_id)
  data:
    samples: [{sample_id, status: passed|excluded|control, reason}]
    groups: {group: {n_passing:int, status: "tested" | "insufficient evidence ..."}}
    profile_only_samples: [ids], sheet_only_samples: [ids]
    negative_controls: [{sample_id, passed: bool, top_species: str}]
    alpha: {rarefaction_depth: int}  (Bracken input only)
    beta: {global: {permanova_p, permdisp_p, verdict}}   (verdict starts "insufficient evidence"
          when abstaining)
    differential_abundance: {significant: [{species, q_value, direction}]} direction is
          "higher CLR in <group>" and never says "abundance"
tables/alpha_diversity.csv columns: sample_id, shannon, gini_simpson, observed_species
report.md sections: "# " title, DATA QUALITY WARNING, "## Limitations", "## Not assessed", disclaimer.

Sources of the expected values are cited in each docstring; none is computed with the code under test.
Tests that need scikit-bio skip when it is missing (extra: `uv sync --extra microbiome-cohort-stats`).
"""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy import stats
from scipy.spatial.distance import braycurtis, pdist, squareform


# --------------------------------------------------------------------------- alpha diversity

@pytest.mark.parametrize("S", [2, 3, 4, 10])
def test_shannon_of_uniform_community_is_ln_S(mcs, S):
    """Shannon (1948): H' = -sum p ln p = ln S when all S species have equal abundance (closed form)."""
    assert mcs.shannon(np.full(S, 25)) == pytest.approx(math.log(S), abs=1e-12)


def test_four_equal_species_give_shannon_ln4(mcs):
    """Worked example: 4 species with 10 reads each -> H' = ln 4 = 1.3862944 (Shannon 1948)."""
    assert mcs.shannon(np.array([10, 10, 10, 10])) == pytest.approx(1.3862943611198906, abs=1e-12)


@pytest.mark.parametrize("S", [2, 3, 5, 8])
def test_gini_simpson_of_uniform_community_is_one_minus_one_over_S(mcs, S):
    """Simpson (1949): 1 - sum p^2 = 1 - S*(1/S)^2 = 1 - 1/S for a uniform community (closed form)."""
    assert mcs.gini_simpson(np.full(S, 7)) == pytest.approx(1 - 1 / S, abs=1e-12)


def test_alpha_hand_computed_three_species_example(mcs):
    """Counts 1,1,2 -> p = .25,.25,.5. Hand: H' = 2*(.25 ln4) + .5 ln2 = 1.5 ln2; Gini-Simpson = 1-(1/16+1/16+1/4) = 0.625."""
    x = np.array([1, 1, 2])
    assert mcs.shannon(x) == pytest.approx(1.5 * math.log(2), abs=1e-12)
    assert mcs.gini_simpson(x) == pytest.approx(0.625, abs=1e-12)


def test_single_species_community_has_zero_alpha_diversity(mcs):
    """One species: H' = 0 and Gini-Simpson = 1 - 1 = 0 (definitions)."""
    assert mcs.shannon(np.array([50, 0, 0])) == pytest.approx(0.0, abs=1e-12)
    assert mcs.gini_simpson(np.array([50, 0, 0])) == pytest.approx(0.0, abs=1e-12)


def test_observed_species_counts_nonzero_entries(mcs):
    """Observed species = richness = number of species with at least one read (definition)."""
    assert mcs.observed_species(np.array([5, 0, 1, 0, 9])) == 3


def test_alpha_matches_scikit_bio(mcs):
    """Independent implementation: scikit-bio shannon (natural log) and simpson (= 1 - sum p^2)."""
    skbio_alpha = pytest.importorskip("skbio.diversity.alpha")
    rng = np.random.default_rng(3)
    for _ in range(5):
        x = rng.integers(0, 200, size=12)
        x[0] += 1
        assert mcs.shannon(x) == pytest.approx(skbio_alpha.shannon(x), abs=1e-10)
        assert mcs.gini_simpson(x) == pytest.approx(skbio_alpha.simpson(x), abs=1e-10)
        assert mcs.observed_species(x) == int(skbio_alpha.observed_features(x))


# --------------------------------------------------------------------------- Bray-Curtis, CLR

def test_bray_curtis_hand_computed_pair(mcs):
    """Bray & Curtis (1957): BC = sum|x-y| / sum(x+y). x=[1,0,2], y=[2,1,0] -> 4/6 = 2/3 (hand)."""
    dm = mcs.bray_curtis_matrix(np.array([[1, 0, 2], [2, 1, 0]]))
    assert dm[0, 1] == pytest.approx(2 / 3, abs=1e-12)


def test_bray_curtis_of_identical_samples_is_zero_and_disjoint_is_one(mcs):
    """BC = 0 for identical communities and 1 for communities sharing no species (definition)."""
    dm = mcs.bray_curtis_matrix(np.array([[3, 1, 0], [3, 1, 0], [0, 0, 5]]))
    assert dm[0, 1] == pytest.approx(0.0, abs=1e-12)
    assert dm[0, 2] == pytest.approx(1.0, abs=1e-12)


def test_bray_curtis_matches_scipy_on_proportions(mcs):
    """Independent implementation: scipy.spatial.distance.braycurtis on the row proportions."""
    rng = np.random.default_rng(11)
    counts = rng.integers(0, 100, size=(6, 9))
    counts[:, 0] += 1
    props = counts / counts.sum(axis=1, keepdims=True)
    expected = squareform(pdist(props, "braycurtis"))
    assert np.allclose(mcs.bray_curtis_matrix(counts), expected, atol=1e-12)
    assert mcs.bray_curtis_matrix(counts)[0, 1] == pytest.approx(braycurtis(props[0], props[1]), abs=1e-12)


def test_clr_hand_computed_two_species_with_pseudocount(mcs):
    """Aitchison (1982) CLR: counts [1,3], pseudocount 0.5 -> log(1.5), log(3.5) minus their mean;
    = +/- 0.5*ln(3.5/1.5) (closed form), and the row sums to 0."""
    out = mcs.clr(np.array([[1, 3]]), pseudocount=0.5)
    half = 0.5 * math.log(3.5 / 1.5)
    assert out[0] == pytest.approx([-half, half], abs=1e-12)
    assert out.sum() == pytest.approx(0.0, abs=1e-12)


# --------------------------------------------------------------------------- BH and Wilcoxon

def test_bh_hand_computed_three_p_values(mcs):
    """Benjamini & Hochberg (1995): p=[.01,.04,.03], m=3. Sorted .01,.03,.04 -> raw .03,.045,.04;
    enforce monotone from the top -> .03,.04,.04; back in input order [.03,.04,.04] (hand)."""
    assert mcs.bh_adjust(np.array([0.01, 0.04, 0.03])) == pytest.approx([0.03, 0.04, 0.04], abs=1e-12)


def test_bh_matches_scipy_on_the_1995_example_p_values(mcs):
    """Independent implementation: scipy.stats.false_discovery_control(method='bh'), on the 15
    p-values of the worked example in Benjamini & Hochberg (1995)."""
    p = np.array([0.0001, 0.0004, 0.0019, 0.0095, 0.0201, 0.0278, 0.0298, 0.0344, 0.0459,
                  0.3240, 0.4262, 0.5719, 0.6528, 0.7590, 1.000])
    assert mcs.bh_adjust(p) == pytest.approx(stats.false_discovery_control(p, method="bh"), abs=1e-12)


def test_smallest_exact_two_sided_wilcoxon_p_for_3_vs_3_is_0_1(mcs):
    """Complete separation 3 vs 3: C(6,3)=20 rank arrangements, 2 as extreme -> two-sided p = 2/20 = 0.1
    (closed form; also the spec fact that 3 vs 3 cannot reach p < 0.05)."""
    r = mcs.wilcoxon_rank_sum([1, 2, 3], [4, 5, 6])
    assert r["p_value"] == pytest.approx(0.1, abs=1e-12)
    assert r["method"] == "exact"


def test_smallest_exact_two_sided_wilcoxon_p_for_6_vs_6(mcs):
    """6 vs 6: C(12,6)=924 arrangements, p = 2/924 = 0.002165 (closed form; spec 'Real-data' section)."""
    r = mcs.wilcoxon_rank_sum(list(range(6)), list(range(10, 16)))
    assert r["p_value"] == pytest.approx(2 / 924, abs=1e-12)


def test_wilcoxon_matches_scipy_and_records_method_with_ties(mcs):
    """Independent implementation: scipy.stats.mannwhitneyu. 'auto' uses the exact test with no ties and
    <= 8 per group, otherwise the asymptotic one (tie-corrected); the method used is reported."""
    x, y = [0, 0, 1, 2, 3, 0], [2, 3, 4, 4, 5, 6]  # ties -> asymptotic
    r = mcs.wilcoxon_rank_sum(x, y)
    expected = stats.mannwhitneyu(x, y, alternative="two-sided", method="asymptotic")
    assert r["method"] == "asymptotic"
    assert r["p_value"] == pytest.approx(expected.pvalue, abs=1e-12)


# --------------------------------------------------------------------------- PERMANOVA, PCoA, PERMDISP

def _line_dm():
    pts = np.array([0.0, 1.0, 10.0, 11.0])
    return np.abs(pts[:, None] - pts[None, :])


def test_permanova_pseudo_f_hand_computed_on_a_line(mcs):
    """Anderson (2001): F = (SS_A/(g-1)) / (SS_W/(N-g)), SS_T = (1/N) sum_{i<j} d^2, SS_W = sum_g (1/n_g) sum d^2.
    Points 0,1 | 10,11: SS_T = 404/4 = 101, SS_W = 1/2 + 1/2 = 1, SS_A = 100, F = 100 / (1/2) = 200 (hand)."""
    r = mcs.permanova(_line_dm(), ["x", "x", "y", "y"], permutations=999, seed=42)
    assert r["statistic"] == pytest.approx(200.0, abs=1e-9)


def test_permanova_p_value_of_four_samples_cannot_be_significant(mcs):
    """With 2 vs 2 there are only 3 distinct partitions, so the exact permutation p is 1/3 (combinatorics);
    the 999-permutation estimate must stay near it (never an apparently significant p)."""
    r = mcs.permanova(_line_dm(), ["x", "x", "y", "y"], permutations=999, seed=42)
    assert 0.25 < r["p_value"] < 0.42


def _bc_table(seed=5, n=5):
    rng = np.random.default_rng(seed)
    a = rng.dirichlet(np.array([8, 2, 2, 1, 1, 1, 1, 1.0]) * 5, size=n)
    b = rng.dirichlet(np.array([1, 1, 2, 8, 2, 1, 1, 1.0]) * 5, size=n)
    props = np.vstack([a, b])
    return squareform(pdist(props, "braycurtis")), ["a"] * n + ["b"] * n


def test_permanova_pseudo_f_matches_scikit_bio(mcs):
    """Independent implementation: skbio.stats.distance.permanova (pseudo-F on the same distance matrix)."""
    skbio = pytest.importorskip("skbio")
    from skbio.stats.distance import permanova as sk_permanova

    d, labels = _bc_table()
    ref = sk_permanova(skbio.DistanceMatrix(d), labels, permutations=999, seed=1)
    ours = mcs.permanova(d, labels, permutations=999, seed=42)
    assert ours["statistic"] == pytest.approx(float(ref["test statistic"]), rel=1e-9)
    assert ours["p_value"] < 0.05 and float(ref["p-value"]) < 0.05


def test_pcoa_eigenvalues_match_scikit_bio_and_numpy_gower_matrix(mcs):
    """Independent: skbio.stats.ordination.pcoa (method='eigh') gives the positive eigenvalues (it clips
    negatives to 0); numpy.linalg.eigvalsh of the Gower-centred matrix -0.5*J*D^2*J gives all of them,
    including the negative ones the skill must keep and report."""
    pytest.importorskip("skbio")
    from skbio import DistanceMatrix
    from skbio.stats.ordination import pcoa as sk_pcoa

    d, _ = _bc_table()
    n = len(d)
    j = np.eye(n) - 1 / n
    gower = -0.5 * j @ (d ** 2) @ j
    all_eig = np.sort(np.linalg.eigvalsh(gower))[::-1]
    coords, eig = mcs.pcoa(d)
    assert np.allclose(np.sort(np.asarray(eig))[::-1], all_eig, atol=1e-9)
    assert (np.asarray(eig) < -1e-9).sum() >= 1  # Bray-Curtis is not Euclidean: negatives are kept
    ref = sk_pcoa(DistanceMatrix(d), method="eigh", number_of_dimensions=0, warn_neg_eigval=False)
    pos = np.sort(np.asarray(eig)[np.asarray(eig) > 1e-9])[::-1]
    assert pos == pytest.approx(np.sort(ref.eigvals.values)[::-1][: len(pos)], abs=1e-9)
    # axis k has squared length equal to its eigenvalue (definition of the principal coordinates)
    assert (np.asarray(coords) ** 2).sum(axis=0)[0] == pytest.approx(float(np.max(all_eig)), abs=1e-9)


def _two_d_points():
    rng = np.random.default_rng(21)
    g1 = rng.normal(0, 0.5, size=(6, 2))
    g2 = rng.normal(0, 2.0, size=(6, 2)) + np.array([5.0, 0.0])
    pts = np.vstack([g1, g2])
    return squareform(pdist(pts, "euclidean")), pts, ["a"] * 6 + ["b"] * 6


def test_permdisp_statistic_matches_scikit_bio_median_on_euclidean_points(mcs):
    """Independent implementation: skbio.stats.distance.permdisp(test='median') (F of distances to the
    spatial/geometric median). Euclidean 2-D points have no negative eigenvalues, so scikit-bio (which drops
    negative axes) and vegan-style handling agree. Not comparable on Bray-Curtis (negative axes differ)."""
    skbio = pytest.importorskip("skbio")
    from skbio.stats.distance import permdisp as sk_permdisp

    d, _, labels = _two_d_points()
    ref = sk_permdisp(skbio.DistanceMatrix(d), labels, test="median", permutations=999, seed=1)
    ours = mcs.permdisp(d, labels, permutations=999, seed=42)
    assert ours["statistic"] == pytest.approx(float(ref["test statistic"]), rel=1e-3)
    assert ours["n_negative_radicand"] == 0


def test_permdisp_statistic_matches_scipy_spatial_median_oracle(mcs):
    """Independent oracle needing no scikit-bio: distances of each 2-D point to its group's spatial median
    found with scipy.optimize.minimize (Fermat-Weber point), then scipy.stats.f_oneway (Anderson 2006)."""
    from scipy.optimize import minimize

    d, pts, labels = _two_d_points()
    groups = []
    for g in ("a", "b"):
        gp = pts[np.array(labels) == g]
        med = minimize(lambda m: np.linalg.norm(gp - m, axis=1).sum(), gp.mean(axis=0),
                       method="Nelder-Mead", options={"xatol": 1e-10, "fatol": 1e-12}).x
        groups.append(np.linalg.norm(gp - med, axis=1))
    expected = stats.f_oneway(*groups).statistic
    assert mcs.permdisp(d, labels, permutations=99, seed=42)["statistic"] == pytest.approx(expected, rel=1e-3)


@pytest.mark.skip(reason="TODO(science-lead / R access): known-answer test against a SAVED vegan betadisper "
                         "output (type='median', bias.adjust=FALSE) on a small fixture, with the vegan "
                         "version and date. R is not installed here; no numbers are fabricated.")
def test_permdisp_matches_saved_vegan_betadisper_output(mcs):
    """Placeholder: negative-eigenvalue handling (subtract imaginary axes, radicand < 0 -> 0 with a
    warning) is only pinned by a vegan reference output. Add the fixture, version and date here."""
