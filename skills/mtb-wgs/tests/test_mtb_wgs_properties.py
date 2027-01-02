"""Property-based and known-answer tests for mtb-wgs maths, parsing, and staging."""

import gzip
import importlib.util
import math
from pathlib import Path

import pytest
from hypothesis import example, given, settings, strategies as st

SKILL = Path(__file__).resolve().parents[1]


def _load(name: str, filename: str):
    spec = importlib.util.spec_from_file_location(name, SKILL / filename)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


mtb = _load("mtb_wgs", "mtb_wgs.py")
stage = _load("mtb_wgs_stage", "mtb_wgs_stage.py")

DRUGS = sorted({
    *mtb.FIRST_LINE,
    *mtb.FQ,
    *mtb.GROUP_A_BL,
    "amikacin",
    "kanamycin",
    "ethionamide",
})
GENES = ["rpoB", "katG", "fabG1", "gyrA", "embB", "pncA", "rrs", "Rv0678", "rplC"]
VALID_AF = st.floats(min_value=0.01, max_value=1.0, allow_nan=False, allow_infinity=False)
NONFINITE_OR_ZERO_AF = st.sampled_from([0.0, -0.1, float("nan"), float("inf"), float("-inf")])
VALID_DEPTH = st.just(0) | st.integers(min_value=10, max_value=500)
LOW_DEPTH = st.integers(min_value=1, max_value=9)

variant_strategy = st.fixed_dictionaries({
    "gene": st.sampled_from(GENES),
    "change": st.sampled_from(["p.Ser450Leu", "p.Ser315Thr", "p.Asp94Gly", "p.Met306Val"]),
    "drug": st.sampled_from(DRUGS),
    "freq": VALID_AF,
    "depth": VALID_DEPTH,
    "confidence": st.sampled_from(["", "Assoc w R", "demo-table (verify vs catalogue)"]),
})


def _tier(cat: str) -> int:
    if cat.startswith("XDR-TB"):
        return 4
    if "pre-XDR" in cat:
        return 3
    if cat.startswith("MDR-TB"):
        return 2
    if cat.startswith(("RR-TB", "Hr-TB", "Other resistance")):
        return 1
    return 0


# ── Classification properties ────────────────────────────────────────────────


@given(st.lists(variant_strategy, max_size=12), st.randoms(use_true_random=False))
def test_classify_and_flags_are_order_independent(variants, rng):
    """Reordering input variants must never change the category, drug set, or flags."""
    shuffled = list(variants)
    rng.shuffle(shuffled)

    cat_a, res_a = mtb.classify(variants)
    cat_b, res_b = mtb.classify(shuffled)

    assert cat_a == cat_b
    assert set(res_a) == set(res_b)
    assert mtb.flags(variants, {}) == mtb.flags(shuffled, {})


@given(st.lists(variant_strategy, max_size=12))
def test_classify_never_reports_susceptible(variants):
    """Absence of a known variant must never be phrased as 'susceptible'."""
    cat, _ = mtb.classify(variants)
    assert "susceptible" not in cat.lower()


@given(st.lists(variant_strategy, max_size=10), variant_strategy)
def test_adding_valid_resistance_variant_never_downgrades_tier(base, extra):
    """Adding a high-depth resistance variant never removes drugs or weakens the WHO tier."""
    cat_before, res_before = mtb.classify(base)
    cat_after, res_after = mtb.classify(base + [extra])

    assert set(res_before) <= set(res_after)
    assert _tier(cat_after) >= _tier(cat_before)


@given(
    st.lists(variant_strategy, max_size=8),
    st.sampled_from(DRUGS),
    LOW_DEPTH,
    VALID_AF,
)
def test_low_depth_variant_never_changes_classification(base, drug, depth, freq):
    """Variants with measured depth 1..9 are inconclusive and must not enter res or category."""
    low_var = {
        "gene": "rpoB",
        "change": "p.Ser450Leu",
        "drug": drug,
        "freq": freq,
        "depth": depth,
        "confidence": "Assoc w R",
    }
    cat_before, res_before = mtb.classify(base)
    cat_after, res_after = mtb.classify(base + [low_var])

    assert cat_after == cat_before
    assert res_after == res_before


@given(
    st.lists(variant_strategy, max_size=8),
    st.sampled_from(DRUGS),
    NONFINITE_OR_ZERO_AF,
    VALID_DEPTH,
)
@example(base=[], drug="rifampicin", bad_af=float("nan"), depth=50)
@example(base=[], drug="rifampicin", bad_af=0.0, depth=50)
def test_nonfinite_or_zero_af_never_produces_resistant_call(base, drug, bad_af, depth):
    """NaN, infinity, or <= 0 allele fraction must never count toward resistance."""
    bad_var = {
        "gene": "rpoB",
        "change": "p.Ser450Leu",
        "drug": drug,
        "freq": bad_af,
        "depth": depth,
        "confidence": "Assoc w R",
    }
    cat_before, res_before = mtb.classify(base)
    cat_after, res_after = mtb.classify(base + [bad_var])

    assert cat_after == cat_before
    assert res_after == res_before


@given(st.lists(variant_strategy, min_size=1, max_size=8), st.sampled_from([str.lower, str.upper, str.title]))
def test_classify_is_case_insensitive_on_drug_names(variants, transform):
    recased = [{**v, "drug": transform(v["drug"])} for v in variants]
    cat_orig, res_orig = mtb.classify(variants)
    cat_new, res_new = mtb.classify(recased)
    assert cat_orig == cat_new
    assert set(res_orig) == set(res_new)


# ── VCF parsing properties ───────────────────────────────────────────────────

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=NC_000962.3,length=4411532>\n"
    "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele fraction\">\n"
    "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


@settings(deadline=None, max_examples=50)
@given(
    site_indices=st.lists(st.integers(0, len(mtb.DEMO_SITES) - 1), unique=True, max_size=5),
    afs=st.lists(st.floats(0.01, 1.0, allow_nan=False, allow_infinity=False), min_size=5, max_size=5),
    dps=st.lists(st.integers(1, 300), min_size=5, max_size=5),
    noise_pos=st.integers(900_000, 999_999),
    noise_af=st.floats(0.01, 1.0, allow_nan=False, allow_infinity=False),
    rng=st.randoms(use_true_random=False),
)
def test_parse_vcf_and_vcf_gz_roundtrip_and_order_invariance(
    tmp_path_factory, site_indices, afs, dps, noise_pos, noise_af, rng
):
    """VCF and VCF.gz parse identically, ignore non-catalogue loci, and are row-order invariant."""
    d = tmp_path_factory.mktemp("vcf")
    rows = []
    expected_mid = 0
    for idx, i in enumerate(site_indices):
        pos, ref, alt, *_ = mtb.DEMO_SITES[i]
        af = round(afs[idx], 2)
        dp = dps[idx]
        if 0.10 <= af <= 0.90:
            expected_mid += 1
        rows.append(f"NC_000962.3\t{pos}\t.\t{ref}\t{alt}\t500\tPASS\tAF={af:.2f};DP={dp}\n")

    n_af = round(noise_af, 2)
    if 0.10 <= n_af <= 0.90:
        expected_mid += 1
    rows.append(f"NC_000962.3\t{noise_pos}\t.\tG\tA\t500\tPASS\tAF={n_af:.2f};DP=75\n")

    shuffled = list(rows)
    rng.shuffle(shuffled)

    vcf_path = d / "sample.vcf"
    gz_path = d / "sample.vcf.gz"
    shuf_path = d / "shuffled.vcf"

    vcf_path.write_text(VCF_HEADER + "".join(rows), encoding="utf-8")
    with gzip.open(gz_path, "wt", encoding="utf-8") as fh:
        fh.write(VCF_HEADER + "".join(rows))
    shuf_path.write_text(VCF_HEADER + "".join(shuffled), encoding="utf-8")

    parsed_vcf = mtb.parse_vcf(str(vcf_path))
    parsed_gz = mtb.parse_vcf(str(gz_path))
    parsed_shuf = mtb.parse_vcf(str(shuf_path))

    assert parsed_vcf == parsed_gz
    assert len(parsed_vcf["variants"]) == len(site_indices)
    assert parsed_vcf["intermediate_freq_snps"] == expected_mid
    assert parsed_shuf["intermediate_freq_snps"] == expected_mid
    assert mtb.classify(parsed_vcf["variants"])[0] == mtb.classify(parsed_shuf["variants"])[0]
    assert mtb.flags(parsed_vcf["variants"], parsed_vcf) == mtb.flags(parsed_shuf["variants"], parsed_shuf)


@settings(deadline=None, max_examples=50)
@given(
    site_idx=st.integers(0, len(mtb.DEMO_SITES) - 1),
    other_af=st.floats(0.20, 0.95, allow_nan=False, allow_infinity=False),
    cat_af=st.floats(0.05, 0.95, allow_nan=False, allow_infinity=False),
    omit_second_af=st.booleans(),
)
@example(site_idx=0, other_af=0.90, cat_af=0.15, omit_second_af=True)
def test_multiallelic_vcf_never_reads_af_from_neighbour_allele(
    tmp_path_factory, site_idx, other_af, cat_af, omit_second_af
):
    """In a multiallelic VCF site, a resistance allele must never inherit a neighbour ALT's AF."""
    pos, ref, cat_alt, *_ = mtb.DEMO_SITES[site_idx]
    other_alt = next(b for b in "ACGT" if b not in (ref, cat_alt))
    d = tmp_path_factory.mktemp("multi")
    vcf_path = d / "multi.vcf"

    af_str = f"{other_af:.2f}" if omit_second_af else f"{other_af:.2f},{cat_af:.2f}"
    row = f"NC_000962.3\t{pos}\t.\t{ref}\t{other_alt},{cat_alt}\t500\tPASS\tAF={af_str};DP=60\n"
    vcf_path.write_text(VCF_HEADER + row, encoding="utf-8")

    parsed = mtb.parse_vcf(str(vcf_path))
    assert len(parsed["variants"]) == 1
    got_af = parsed["variants"][0]["freq"]
    if omit_second_af:
        assert math.isnan(got_af)
    else:
        assert math.isclose(got_af, round(cat_af, 2), abs_tol=1e-9)


# ── QC threshold properties ──────────────────────────────────────────────────


@given(
    depth=(
        st.floats(0, 200, allow_nan=False, allow_infinity=False)
        | st.sampled_from([float("nan"), float("inf"), float("-inf"), None, "", "NA", "bad"])
    ),
    mapped=(
        st.floats(0, 100, allow_nan=False, allow_infinity=False)
        | st.sampled_from([float("nan"), float("inf"), float("-inf"), None, "", "NA", "bad"])
    ),
)
@example(depth="", mapped=0.0)
@example(depth=0.0, mapped=95.0)
@example(depth=float("nan"), mapped=float("nan"))
def test_qc_flags_thresholds_and_nonfinite_safety(depth, mapped):
    """QC flags fire at <30x depth (including 0x) and <90% mapped, and stay safe on NaN/bad text."""
    qc = {"target_median_depth": depth, "percent_reads_mapped": mapped}
    out = mtb.qc_flags(qc)

    if isinstance(depth, float) and math.isfinite(depth) and depth < 30:
        assert any("<30x" in f for f in out)
    else:
        assert not any("<30x" in f for f in out)

    if isinstance(mapped, float) and math.isfinite(mapped) and mapped < 90:
        assert any("<90%" in f for f in out)
    else:
        assert not any("<90%" in f for f in out)


# ── FASTQ interleaving round-trip property ───────────────────────────────────


@settings(deadline=None, max_examples=30)
@given(
    n_pairs=st.integers(min_value=3, max_value=10),
    style=st.sampled_from(["slash", "sra", "casava"]),
    gzipped=st.booleans(),
    seqs=st.lists(
        st.tuples(
            st.text("ACGT", min_size=12, max_size=24),
            st.text("ACGT", min_size=12, max_size=24),
        ),
        min_size=10,
        max_size=10,
    ),
)
def test_interleaved_fastq_detection_and_deinterleave_roundtrip(
    tmp_path_factory, n_pairs, style, gzipped, seqs
):
    """Interleaving paired reads and running deinterleave must round-trip R1 and R2 exactly."""
    d = tmp_path_factory.mktemp("fq")
    interleaved = d / ("reads.fastq.gz" if gzipped else "reads.fastq")
    out1 = d / "out_1.fastq.gz"
    out2 = d / "out_2.fastq.gz"

    expected_r1, expected_r2, combined = [], [], []
    for idx in range(n_pairs):
        s1, s2 = seqs[idx]
        q1, q2 = "I" * len(s1), "H" * len(s2)
        if style == "slash":
            h1, h2 = f"@read{idx}/1", f"@read{idx}/2"
        elif style == "sra":
            h1, h2 = f"@SRR12345.{idx + 1}.1", f"@SRR12345.{idx + 1}.2"
        else:
            h1, h2 = f"@inst:1:fc:1:1:{idx} 1:N:0:ACGT", f"@inst:1:fc:1:1:{idx} 2:N:0:ACGT"
        rec1 = f"{h1}\n{s1}\n+\n{q1}\n"
        rec2 = f"{h2}\n{s2}\n+\n{q2}\n"
        expected_r1.append(rec1)
        expected_r2.append(rec2)
        combined.extend([rec1, rec2])

    payload = "".join(combined)
    if gzipped:
        with gzip.open(interleaved, "wt", encoding="utf-8") as fh:
            fh.write(payload)
    else:
        interleaved.write_text(payload, encoding="utf-8")

    assert stage.is_interleaved(str(interleaved)) is True
    count = stage.deinterleave(str(interleaved), str(out1), str(out2))
    assert count == n_pairs
    with gzip.open(out1, "rt", encoding="utf-8") as f1, gzip.open(out2, "rt", encoding="utf-8") as f2:
        assert f1.read() == "".join(expected_r1)
        assert f2.read() == "".join(expected_r2)


# ── Known-answer test (WHO 2021 definitions) ─────────────────────────────────


@pytest.mark.parametrize(
    "drugs, expected_prefix",
    [
        (["isoniazid"], "Hr-TB"),
        (["rifampicin"], "RR-TB"),
        (["rifampicin", "isoniazid"], "MDR-TB"),
        (["rifampicin", "isoniazid", "levofloxacin"], "pre-XDR-TB (WHO 2021)"),
        (["rifampicin", "moxifloxacin"], "RR-TB with fluoroquinolone resistance (pre-XDR)"),
        (["rifampicin", "isoniazid", "levofloxacin", "bedaquiline"], "XDR-TB (WHO 2021)"),
        (["rifampicin", "moxifloxacin", "linezolid"], "XDR-TB (WHO 2021)"),
    ],
)
def test_who_2021_resistance_definitions_known_answers(drugs, expected_prefix):
    """Known-answer test from WHO (2021) 'Meeting report of the WHO expert consultation
    on the definition of extensively drug-resistant tuberculosis' (ISBN 978-92-4-001866-2):
    pre-XDR = MDR/RR-TB + any fluoroquinolone; XDR = pre-XDR + >=1 Group A drug
    (bedaquiline or linezolid).
    """
    variants = [
        {"gene": "g", "change": "c", "drug": d, "freq": 1.0, "depth": 50, "confidence": "Assoc w R"}
        for d in drugs
    ]
    cat, _ = mtb.classify(variants)
    assert cat.startswith(expected_prefix)
