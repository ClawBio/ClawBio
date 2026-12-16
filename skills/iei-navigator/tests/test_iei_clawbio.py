"""Property and demo snapshot tests, run in the ClawBio dev environment (`uv run pytest`).

They need pytest, Hypothesis and inline-snapshot, so they are skipped when the skill runs on its own with
`python3 -m unittest discover -s tests` (standard library only).
"""
import math
import sys
import tempfile
import unittest
from pathlib import Path

try:
    import pytest
    from hypothesis import example, given, settings, strategies as st
    from inline_snapshot import snapshot
except ImportError:
    raise unittest.SkipTest("needs the ClawBio dev environment (pytest, hypothesis, inline-snapshot)")

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import iei_navigator as nav  # noqa: E402

RANK = {"none": 0, "routine": 1, "high": 2, "urgent": 3}


def load(rows):
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp) / "labs.csv"
        p.write_text("test,value,unit\n" + "".join(f"{t},{v!r},{u}\n" for t, v, u in rows), encoding="utf-8")
        return nav.load_labs(p)


def triage(age, labs):
    return nav.triage({"age_months": age, "features": []}, labs)


# ---------------------------------------------------------------- unit conversion
@settings(deadline=None)
@given(test=st.sampled_from(["ALC", "ANC", "WBC", "PLT"]), value=st.floats(0.01, 250))
def test_cell_counts_read_the_same_in_every_unit(test, value):
    labs, _ = load([(test, value, "10^9/L")])
    for unit, factor in (("cells/uL", 1000), ("/mm3", 1000), ("10^3/uL", 1)):
        other, _ = load([(test, value * factor, unit)])
        assert other.keys() == labs.keys()
        for k in labs:
            assert other[k] == pytest.approx(labs[k], abs=1e-3)


@settings(deadline=None)
@given(test=st.sampled_from(["IgG", "IgA", "IgM"]), value=st.floats(0.01, 19))
def test_immunoglobulins_read_the_same_in_g_per_l_and_mg_per_dl(test, value):
    a, _ = load([(test, value, "g/L")])
    b, _ = load([(test, value * 100, "mg/dL")])
    assert b == pytest.approx(a, abs=1e-3)


@settings(deadline=None)
@given(test=st.sampled_from(["ALC", "ANC", "IgG", "IgA", "IgM", "HB"]),
       value=st.floats(-10, 1e6) | st.just(float("inf")) | st.just(float("nan")))
@example(test="ALC", value=850.0)  # 850 cells/uL typed as 850 x10^9/L
@example(test="ALC", value=float("nan"))  # was accepted silently and then ignored by every rule
def test_an_implausible_or_non_finite_value_is_never_scored(test, value):
    unit = {"IgG": "g/L", "IgA": "g/L", "IgM": "g/L", "HB": "g/L"}.get(test, "10^9/L")
    labs, warnings = load([(test, value, unit)])
    if test in labs:
        v = labs[test]
        assert math.isfinite(v) and v <= nav.PLAUSIBLE_MAX[test]  # finite and plausible
    else:
        assert warnings


# ---------------------------------------------------------------- age cut-offs
@settings(deadline=None)
@given(age=st.integers(0, 215), value=st.floats(1.0, 2.99))
def test_lymphocytes_between_1_and_3_are_low_only_under_2_years(age, value):
    fired = {f["rule"] for f in triage(age, {"ALC": value})["rules_fired"]}
    assert ("alc_infant" in fired) == (age < 24)
    assert "alc_older" not in fired


@settings(deadline=None)
@given(age=st.integers(0, 215), analyte=st.sampled_from(["ALC", "ANC", "PLT"]),
       hi=st.floats(0.0, 200), drop=st.floats(0.0, 1.0))
def test_a_lower_count_never_lowers_urgency_or_drops_a_flag(age, analyte, hi, drop):
    lo = hi * drop
    high, low = triage(age, {analyte: hi}), triage(age, {analyte: lo})
    assert RANK[low["urgency"]] >= RANK[high["urgency"]]
    assert {f["rule"] for f in high["rules_fired"]} <= {f["rule"] for f in low["rules_fired"]} | {
        "anc_mild", "anc_moderate"}  # a neutrophil grade is replaced by the next grade down, not dropped


@settings(deadline=None)
@given(features=st.lists(st.sampled_from(sorted(r["feature_id"] for r in nav.read_csv("features.csv"))),
                         min_size=1, max_size=6, unique=True), age=st.integers(0, 215), seed=st.randoms())
def test_result_does_not_depend_on_the_order_of_ticked_signs(features, age, seed):
    shuffled = list(features)
    seed.shuffle(shuffled)
    a = nav.triage({"age_months": age, "features": features}, {})
    b = nav.triage({"age_months": age, "features": shuffled}, {})
    assert a["urgency"] == b["urgency"]
    assert [(s["category"], s["level"]) for s in a["suspected"]] == [(s["category"], s["level"]) for s in b["suspected"]]


# ---------------------------------------------------------------- demo snapshot
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path, monkeypatch):
    from clawbio.common import demo_runner

    monkeypatch.setenv("SOURCE_DATE_EPOCH", "1796472000")  # the report date would otherwise change every day
    assert demo_runner.demo_outputs("iei-navigator", tmp_path) == snapshot({'referral_letter.html': """\
<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>Referral to paediatric immunology</title><style>
@page{size:A4;margin:14mm}body{font:13px/1.45 system-ui,-apple-system,'Segoe UI',sans-serif;color:#10223A;max-width:780px;margin:24px auto;padding:0 18px}
h1{font-size:21px;margin:0 0 6px}h2{font-size:14px;margin:14px 0 4px;color:#1F5FA8;text-transform:uppercase;letter-spacing:.03em}
p,ul{margin:4px 0}ul{padding-inline-start:20px}ul.tick{list-style:none;padding-inline-start:4px}ul.two{columns:2;column-gap:28px}
.u{display:inline-block;color:#fff;font-weight:700;padding:3px 10px;border-radius:5px;background:#1565c0}.u.urgent{background:#c62828}.u.high{background:#e65100}.u.none{background:#2e7d32}
table.who{border-collapse:collapse;width:100%;margin-top:8px}.who th{text-align:start;font-weight:600;width:38%;padding:6px 0;vertical-align:bottom}
.blank{display:block;border-bottom:1px solid #10223A;height:20px}.sign{margin-top:22px}small{color:#4a5b72}footer{margin-top:16px;font-size:11px;color:#4a5b72}
.noprint{margin:0 0 14px}.noprint button{font:inherit;font-weight:700;background:#C2410C;color:#fff;border:0;border-radius:6px;padding:8px 16px;cursor:pointer}
@media print{.noprint{display:none}body{margin:0;max-width:none;font-size:11.5px;line-height:1.35}h1{font-size:18px}h2{font-size:12px;margin:9px 0 2px}.who th{padding:3px 0}.blank{height:16px}.sign{margin-top:14px}}
</style></head><body>
<div class="noprint"><button onclick="window.print()">Print or save as PDF</button></div>
<h1>Referral to paediatric immunology</h1>
<p class="u urgent">Urgency: URGENT</p><table class="who"><tr><th>To</th><td><span class="blank"></span></td></tr><tr><th>From (clinician, hospital, phone)</th><td><span class="blank"></span></td></tr><tr><th>Date</th><td><bdi>2026-12-05</bdi></td></tr></table><h2>Patient</h2><p>Study code: <bdi>SYNTH-SCID-01</bdi> · 5 months · female · <bdi>Nigeria</bdi> · Parents related: yes · HIV-unexposed (mother HIV-negative) · Moderate acute malnutrition</p><h2>Reason for referral</h2><p>Suspected inborn error of immunity. Closest pattern match: <b>Severe or combined T- and B-cell immunodeficiency (SCID/CID)</b> <small>(pattern match, not a diagnosis)</small></p><h2>Signs</h2><ul class="two"><li>Sibling or close relative died in infancy of infection or unexplained illness</li><li>Persistent thrush in mouth or fungal infection on skin</li><li>Chronic or persistent diarrhoea in infancy</li><li>Failure of an infant to gain weight or grow normally</li><li>Complication at or after BCG (regional lymphadenitis or disseminated BCG)</li></ul><h2>Blood results outside the range for age</h2><ul><li>Lymphocytes: <bdi dir="ltr">0.85 x10^9/L</bdi> <b>below 10th centile</b> <small>(reference 3.9–9.0; 10th–90th centile)</small></li><li>IgG: <bdi dir="ltr">1.2 g/L</bdi> <b>low</b> <small>(reference 1.97–10.13; 2.5th–97.5th centile)</small></li><li>IgM: <bdi dir="ltr">0.1 g/L</bdi> <b>low</b> <small>(reference 0.27–1.95; 2.5th–97.5th centile)</small></li><li>CD3 T cells: <bdi dir="ltr">30 cells/µL</bdi> <b>below 10th centile</b> <small>(reference 2500–5600; 10th–90th centile)</small></li><li>CD4 T cells: <bdi dir="ltr">20 cells/µL</bdi> <b>below 10th centile</b> <small>(reference 1800–4000; 10th–90th centile)</small></li><li>CD8 T cells: <bdi dir="ltr">10 cells/µL</bdi> <b>below 10th centile</b> <small>(reference 590–1600; 10th–90th centile)</small></li><li>CD19 B cells: <bdi dir="ltr">10 cells/µL</bdi> <b>below 10th centile</b> <small>(reference 430–3000; 10th–90th centile)</small></li></ul><h2>Lymphocyte pattern</h2><p><b dir="ltr">T−B−NK+</b>. Genes IUIS 2024 lists with this pattern: <i dir="ltr">RAG1, RAG2, DCLRE1C, PRKDC, NHEJ1, LIG4</i></p><h2>Safety measures advised (tick when done)</h2><ul class="tick"><li>☐ Give no live vaccines (BCG, rotavirus, oral polio, MMR, varicella, yellow fever) until T-cell immunity has been checked.</li><li>☐ If a transfusion is needed, use irradiated cellular blood components while tests are under way; follow local policy on CMV-safe components.</li><li>☐ Refer now to paediatric immunology. Survival after transplant for SCID was 94% when the transplant was done at 3.5 months of age or younger.</li></ul><h2>Tests requested or still to do</h2><ul class="two"><li>HIV test, to exclude acquired immunodeficiency (can be done here)</li><li>Repeat full blood count with differential (can be done here)</li><li>Albumin and urine protein, to rule out IgG loss through the kidneys or gut (can be done here)</li><li>Antibody response to vaccines already given (tetanus, pneumococcal) (can be done here)</li><li>Culture or PCR of the lesion to identify BCG or other mycobacteria (can be done here)</li><li>Naive T cells (CD45RA) and T-cell proliferation to mitogens at a reference lab</li><li>TREC count (T-cell receptor excision circles), the newborn screening test for SCID, where available (send to a reference lab)</li><li>Maternal T cells in the child&#x27;s blood (maternal engraftment), which can make the T-cell count look normal (send to a reference lab)</li><li>Targeted SCID/CID gene panel (see gene_panel.tsv) (send to a reference lab)</li></ul><table class="who sign"><tr><th>Name and signature</th><td><span class="blank"></span></td></tr></table>
<footer>Prepared with IEI Navigator, a research tool that is not a medical device. The full triage report, with every source, goes with this letter.</footer></body></html>\
""", 'report.html': """\
<!DOCTYPE html><html lang="en" dir="ltr"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>IEI Navigator triage report</title><style>
body{font:16px/1.6 system-ui,sans-serif;max-width:880px;margin:0 auto;padding:24px 16px;color:#10223a}
h1{font-size:28px;margin:0 0 4px}h2{font-size:19px;margin-top:28px}
.u{display:inline-block;background:#c62828;color:#fff;padding:6px 14px;border-radius:6px;font-weight:700}
.alert{background:#fff1e6;border-inline-start:4px solid #ff7a1a;padding:8px 14px;padding-inline-start:28px}
.gate{border:1px solid #d9d3c7;border-inline-start:6px solid #1565c0;border-radius:8px;padding:4px 16px 8px;margin:14px 0}.gate h2{margin-top:8px}.gate.refer{border-inline-start-color:#c62828;background:#fdecea}.gate.go{border-inline-start-color:#2e7d32}.gate.check{border-inline-start-color:#e65100;background:#fff8f0}.gate.stop,.gate.done{border-inline-start-color:#607d8b}.gate.wait{border-inline-start-color:#1565c0}
table{border-collapse:collapse;width:100%;font-size:14px}td,th{border-bottom:1px solid #d5e3ee;padding:6px;text-align:start;vertical-align:top}
.wrap{overflow-x:auto}.care{background:#eef6f3;border-inline-start:4px solid #1F6F5C;padding:8px 14px;padding-inline-start:28px}.after{background:#eef2fb;border-inline-start:4px solid #3949ab;padding:8px 14px;padding-inline-start:28px}
.verdict{font-weight:700}.verdict.confirmed{color:#1F6F5C}.verdict.vus,.verdict.negative,.verdict.one_hit{color:#8a5a00}.nomatch{background:#fff6e5;border-inline-start:4px solid #e65100;padding:8px 14px}small{color:#4a5b72}a{color:#1F5FA8}.sources{font-size:13px;color:#4a5b72}footer{margin-top:32px;font-size:13px;color:#4a5b72}.flag{color:#c62828}
</style></head><body>
<h1>IEI Navigator triage report</h1>
<p><bdi>SYNTH-SCID-01</bdi> · <bdi>5 months</bdi> · female · <bdi>Nigeria</bdi> · <bdi>2026-12-05</bdi></p><p class="ctx"><b>Context</b>: HIV-unexposed (mother HIV-negative); Moderate acute malnutrition</p>
<p><span class="u">Urgency: URGENT</span></p>

<h2>Safety alerts</h2><ul class="alert"><li>Give no live vaccines (BCG, rotavirus, oral polio, MMR, varicella, yellow fever) until T-cell immunity has been checked. <small>(<a href="https://iris.who.int/handle/10665/260307" target="_blank" rel="noopener">WHO_BCG2018</a>, <a href="https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm" target="_blank" rel="noopener">CDC_ROTA2010</a>, <a href="https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html" target="_blank" rel="noopener">CDC_T81</a>)</small></li><li>If a transfusion is needed, use irradiated cellular blood components while tests are under way; follow local policy on CMV-safe components. <small>(<a href="https://doi.org/10.1111/bjh.17015" target="_blank" rel="noopener">BSH2020</a>)</small></li><li>Refer now to paediatric immunology. Survival after transplant for SCID was 94% when the transplant was done at 3.5 months of age or younger. <small>(<a href="https://pubmed.ncbi.nlm.nih.gov/25075835/" target="_blank" rel="noopener">PAI2014</a>)</small></li></ul>

<h2>Blood results</h2><div class="wrap"><table><tr><th>Test</th><th>Result</th><th>Reference for age</th><th>Source</th></tr><tr><td>Lymphocytes</td><td><bdi dir="ltr">0.85 x10^9/L</bdi> <b class="flag">below 10th centile</b></td><td>3.9–9.0 (10th–90th centile)</td><td><small><a href="https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext" target="_blank" rel="noopener">SHEARER2003</a></small></td></tr><tr><td>Neutrophils</td><td><bdi dir="ltr">2.1 x10^9/L</bdi></td><td>≥ 1.0 (lower limit)</td><td><small><a href="https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia" target="_blank" rel="noopener">PCH_NEUTROPENIA</a></small></td></tr><tr><td>Platelets</td><td><bdi dir="ltr">310 x10^9/L</bdi></td><td>140–450 (laboratory range)</td><td><small><a href="https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf" target="_blank" rel="noopener">ABPATH_CBC</a></small></td></tr><tr><td>Haemoglobin</td><td><bdi dir="ltr">105 g/L</bdi></td><td>≥ 90 (HLH-2004 cut-off; no WHO cut-off under 6 months)</td><td><small><a href="https://pubmed.ncbi.nlm.nih.gov/16937360/" target="_blank" rel="noopener">HLH2004</a></small></td></tr><tr><td>IgG</td><td><bdi dir="ltr">1.2 g/L</bdi> <b class="flag">low</b></td><td>1.97–10.13 (2.5th–97.5th centile)</td><td><small><a href="https://doi.org/10.3389/fimmu.2026.1969584" target="_blank" rel="noopener">PIZA2026</a></small></td></tr><tr><td>IgA</td><td><bdi dir="ltr">0.05 g/L</bdi></td><td>≤ 0.91 (97.5th centile)</td><td><small><a href="https://doi.org/10.3389/fimmu.2026.1969584" target="_blank" rel="noopener">PIZA2026</a></small></td></tr><tr><td>IgM</td><td><bdi dir="ltr">0.1 g/L</bdi> <b class="flag">low</b></td><td>0.27–1.95 (2.5th–97.5th centile)</td><td><small><a href="https://doi.org/10.3389/fimmu.2026.1969584" target="_blank" rel="noopener">PIZA2026</a></small></td></tr><tr><td>CD3 T cells</td><td><bdi dir="ltr">30 cells/µL</bdi> <b class="flag">below 10th centile</b></td><td>2500–5600 (10th–90th centile)</td><td><small><a href="https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext" target="_blank" rel="noopener">SHEARER2003</a></small></td></tr><tr><td>CD4 T cells</td><td><bdi dir="ltr">20 cells/µL</bdi> <b class="flag">below 10th centile</b></td><td>1800–4000 (10th–90th centile)</td><td><small><a href="https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext" target="_blank" rel="noopener">SHEARER2003</a></small></td></tr><tr><td>CD8 T cells</td><td><bdi dir="ltr">10 cells/µL</bdi> <b class="flag">below 10th centile</b></td><td>590–1600 (10th–90th centile)</td><td><small><a href="https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext" target="_blank" rel="noopener">SHEARER2003</a></small></td></tr><tr><td>CD19 B cells</td><td><bdi dir="ltr">10 cells/µL</bdi> <b class="flag">below 10th centile</b></td><td>430–3000 (10th–90th centile)</td><td><small><a href="https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext" target="_blank" rel="noopener">SHEARER2003</a></small></td></tr><tr><td>NK cells (CD16/56)</td><td><bdi dir="ltr">760 cells/µL</bdi></td><td>170–830 (10th–90th centile)</td><td><small><a href="https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext" target="_blank" rel="noopener">SHEARER2003</a></small></td></tr></table></div>
<h2>Lymphocyte pattern</h2><p><b dir="ltr">T−B−NK+</b>: T cells and B cells low (below the 10th centile for age), NK cells present.</p><p>Genes IUIS 2024 lists with this pattern: <i dir="ltr">RAG1, RAG2, DCLRE1C, PRKDC, NHEJ1, LIG4</i>; same B-cell pattern, NK cells not stated: <i dir="ltr">AK2, RAC2, NUDCD3</i> <small>(<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/" target="_blank" rel="noopener">IUIS2024</a>)</small></p><p><small>A guide for reading the gene panel, not a diagnosis: maternal T cells can raise the T-cell count, and leaky SCID and Omenn syndrome can have T cells.</small></p>
<h2>Suspected categories</h2><p><small>Pattern match, not a diagnosis: the sign weights are the author&#x27;s choices, listed in the clinician review pack for validation.</small></p><div class="wrap"><table><tr><th>Category</th><th>Pattern match</th><th>Why</th></tr><tr><td>Severe or combined T- and B-cell immunodeficiency (SCID/CID)</td><td>closest match</td><td>Sibling or close relative died in infancy of infection or unexplained illness; Persistent thrush in mouth or fungal infection on skin; Chronic or persistent diarrhoea in infancy; Failure of an infant to gain weight or grow normally; Complication at or after BCG (regional lymphadenitis or disseminated BCG); Lymphocyte count below 3.0 x10^9/L under 2 years (below the 10th centile of healthy infants at every age band) (measured 0.85 10^9/L); CD3 T cells below 0.05 x10^9/L, 50 cells/µL (PIDTC 2022 count for typical SCID, unless maternal T cells are present) (measured 0.03 10^9/L)</td></tr><tr><td>Predominantly antibody deficiency</td><td>possible match</td><td>Chronic or persistent diarrhoea in infancy; IgG 1.2 g/L is below the 2.5th percentile for age (1.97 g/L); IgM 0.1 g/L is below the 2.5th percentile for age (0.27 g/L)</td></tr><tr><td>Mendelian susceptibility to mycobacterial disease (MSMD)</td><td>possible match</td><td>Sibling or close relative died in infancy of infection or unexplained illness; Failure of an infant to gain weight or grow normally; Complication at or after BCG (regional lymphadenitis or disseminated BCG)</td></tr><tr><td>Combined immunodeficiency with syndromic features</td><td>weak match</td><td>Persistent thrush in mouth or fungal infection on skin; Failure of an infant to gain weight or grow normally</td></tr><tr><td>Phagocyte defect (number or function)</td><td>weak match</td><td>Complication at or after BCG (regional lymphadenitis or disseminated BCG)</td></tr></table></div>
<h2>Next tests, cheapest first</h2><ul><li class="here"><b>$</b> HIV test, to exclude acquired immunodeficiency (can be done here)</li><li class="here"><b>$</b> Repeat full blood count with differential (can be done here)</li><li class="here"><b>$</b> Albumin and urine protein, to rule out IgG loss through the kidneys or gut (can be done here)</li><li class="here"><b>$$</b> Antibody response to vaccines already given (tetanus, pneumococcal) (can be done here)</li><li class="here"><b>$$</b> Culture or PCR of the lesion to identify BCG or other mycobacteria (can be done here)</li><li class="send"><b>$$$</b> Naive T cells (CD45RA) and T-cell proliferation to mitogens at a reference lab</li><li class="send"><b>$$$</b> TREC count (T-cell receptor excision circles), the newborn screening test for SCID, where available (send to a reference lab)</li><li class="send"><b>$$$</b> Maternal T cells in the child&#x27;s blood (maternal engraftment), which can make the T-cell count look normal (send to a reference lab)</li><li class="send"><b>$$$$</b> Targeted SCID/CID gene panel (see gene_panel.tsv) (send to a reference lab)</li></ul>
<h2>While waiting for results</h2><p><small>For the treating specialist to confirm. No doses are given: follow local protocols.</small></p><ul class="care"><li>Before giving immunoglobulin or a blood transfusion, take blood for immunoglobulins, vaccine antibodies and lymphocyte tests: both treatments make these results hard to read for weeks to months. <small>(<a href="https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf" target="_blank" rel="noopener">AAAAI_IVIG</a>; practice principle)</small></li><li>Treat infections early: take cultures first, start antibiotics promptly, and expect to need longer courses than usual. <small>(<a href="https://rupress.org/jhi/article/2/1/e20250137/278580" target="_blank" rel="noopener">IEI_INFECTIONS_2025</a>; review)</small></li><li>Offer genetic counselling and check brothers and sisters, who may have the same condition before any symptoms. <small>(HEURISTIC; heuristic)</small></li><li>Protect from infection while tests are pending: a single room or care at home, strict hand hygiene, no contact with sick people. <small>(<a href="https://doi.org/10.3389/fped.2019.00481" target="_blank" rel="noopener">SCID_SUPPORT</a>; review)</small></li><li>Start Pneumocystis prophylaxis (co-trimoxazole) and immunoglobulin replacement, after the samples above are taken. <small>(<a href="https://doi.org/10.3389/fped.2019.00481" target="_blank" rel="noopener">SCID_SUPPORT</a>; review)</small></li><li>Many centres add antifungal prophylaxis (fluconazole). <small>(<a href="https://doi.org/10.3389/fped.2019.00481" target="_blank" rel="noopener">SCID_SUPPORT</a>; review)</small></li><li>BCG was given: discuss early treatment with two or more anti-mycobacterial drugs with the specialist, even if the child has no symptoms. <small>(<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/" target="_blank" rel="noopener">BCG_SCID_2022</a>, <a href="https://rupress.org/jhi/article/2/1/e20250137/278580" target="_blank" rel="noopener">IEI_INFECTIONS_2025</a>; case series)</small></li><li>Check the mother&#x27;s CMV status. If it is positive or unknown, specialists advise formula feeds instead of breast milk until the child is assessed. <small>(<a href="https://rupress.org/jhi/article/2/1/e20250137/278580" target="_blank" rel="noopener">IEI_INFECTIONS_2025</a>, <a href="https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf" target="_blank" rel="noopener">IDUK_SCID</a>; review)</small></li><li>If a blood transfusion is needed, give only irradiated cellular blood components until a T-cell immunodeficiency is excluded. <small>(<a href="https://doi.org/10.1111/bjh.17015" target="_blank" rel="noopener">BSH2020</a>; guideline)</small></li><li>Ask the transplant centre about HLA typing of the child and family early, so a donor can be found quickly. <small>(HEURISTIC; heuristic)</small></li></ul>


<h2>Notes</h2><ul><li>Parents are related: autosomal recessive disorders are more likely, so homozygous variants are ranked higher in VCF mode. <small>(<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/" target="_blank" rel="noopener">IUIS2024</a>)</small></li><li>Infant with failure to thrive: do the immune tests in parallel with tests for other causes, not after them. Delay in diagnosing SCID greatly reduces survival after transplant. <small>(<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/" target="_blank" rel="noopener">ESID2012</a>)</small></li><li>Moderate malnutrition: vaccine antibody responses were intact in most studies, so a poor response is not explained by moderate malnutrition. <small>(<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/" target="_blank" rel="noopener">RYTTER2014</a>)</small></li><li>Exclude HIV infection, malnutrition and acute viral illness as causes of a low lymphocyte count; repeat the count when the child is well. <small>(<a href="https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia" target="_blank" rel="noopener">MSD_LYMPHOPENIA</a>)</small></li></ul>
<h2>Gene panel</h2><p><small>Genes from the IUIS 2024 tables, one panel per category:</small></p><p><b>Severe or combined T- and B-cell immunodeficiency (SCID/CID)</b> (71): <bdi dir="ltr">ADA, AK2, B2M, BCL10, CARD11, CD247, CD3D, CD3E, CD3G, CD40, CD40LG, CD8A, CHUK, CIITA, COPG1, CORO1A, DCLRE1C, DOCK2, DOCK8, FCHO1, FOXI3, ICOS, ICOSLG, IKBKB, IKZF1, IKZF2, IL21, IL21R, IL2RG, IL7R, IRF4, ITK, ITPKB, JAK3, LAT, LCK, LCP2, LIG4, MALT1, MAN2B2, MAP3K14, MSN, NFATC1, NHEJ1, NUDCD3, PAX1, POLD1, POLD2, POLD3, PRIM1, PRKDC, PSMB10, PTPRC, RAC2, RAG1, RAG2, REL, RELB, RFX5, RFXANK, RFXAP, RHOH, SASH3, STK4, TAP1, TAP2, TAPBP, TFRC, TNFRSF4, TRAC, ZAP70</bdi></p>
<h2>Ranked variants</h2><div class="wrap"><table><tr><th>Gene</th><th>Variant</th><th>Zygosity</th><th>Rank points</th><th>Why</th></tr><tr><td><i>RAG1</i></td><td dir="ltr">chr11:36532000 AG&gt;A (frameshift variant)</td><td>homozygous</td><td>11</td><td>high-impact change; homozygous in a recessive gene; fits parental relatedness; inside a 19.02 Mb run of homozygosity</td></tr><tr><td><i>IL7R</i></td><td dir="ltr">chr5:35870000 C&gt;T (missense variant)</td><td>heterozygous</td><td>4</td><td>moderate-impact change; single heterozygous call in a recessive gene: look for a second variant</td></tr><tr><td><i>DCLRE1C</i></td><td dir="ltr">chr10:14900000 G&gt;A (missense variant)</td><td>homozygous</td><td>1</td><td>moderate-impact change; homozygous in a recessive gene; fits parental relatedness; not inside a detected run of homozygosity; ClinVar: benign; benign by frequency (AF 0.12, above 5%, ACMG BA1)</td></tr></table></div>
<h2>Runs of homozygosity</h2><p>1 autosomal run of homozygosity, 19.02 Mb in total (AutoMap method). In AutoMap&#x27;s validation cohort of patients from consanguineous families, the median total was 234.8 Mb (range 90.6 to 819.5 Mb, measured on SNP arrays). <small>(<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/" target="_blank" rel="noopener">AUTOMAP2021</a>)</small></p><div class="wrap"><table><tr><th>Chromosome</th><th>Start</th><th>End</th><th>Size (Mb)</th><th>Variants</th><th>% homozygous</th></tr><tr><td>11</td><td>30000000</td><td>49024342</td><td>19.02</td><td>62</td><td>98.39</td></tr></table></div>
<h2>Warnings</h2><ul><li>Some variants have no population frequency; absence from gnomAD is weak evidence for African children, whose genetic diversity is under-represented there.</li><li>Only 327 usable genotype calls; AutoMap requires at least 10,000 for reliable runs of homozygosity. Treat the ROH result as indicative only.</li></ul>
<h2>Sources</h2><ul class="sources"><li id="src-AAAAI_IVIG"><b><a href="https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf" target="_blank" rel="noopener">AAAAI_IVIG</a></b>: <bdi dir="ltr">AAAAI. Eight guiding principles for effective use of IVIG for patients with primary immunodeficiency. https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf</bdi></li><li id="src-ABPATH_CBC"><b><a href="https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf" target="_blank" rel="noopener">ABPATH_CBC</a></b>: <bdi dir="ltr">Base Lab Hematology. Pediatric CBC Reference Values (LTR10211), last approved 10/6/2014, revision 1.00; hosted by the American Board of Pathology. https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf</bdi></li><li id="src-AUTOMAP2021"><b><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/" target="_blank" rel="noopener">AUTOMAP2021</a></b>: <bdi dir="ltr">Quinodoz M et al. AutoMap is a high performance homozygosity mapping tool using next-generation sequencing data. Nat Commun 2021;12:518. https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/ ; code https://github.com/mquinodo/AutoMap</bdi></li><li id="src-BCG_SCID_2022"><b><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/" target="_blank" rel="noopener">BCG_SCID_2022</a></b>: <bdi dir="ltr">BCG disease in SCID: three decades of experience in a pediatric transplant center. J Clin Immunol 2022. https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/</bdi></li><li id="src-BSH2020"><b><a href="https://doi.org/10.1111/bjh.17015" target="_blank" rel="noopener">BSH2020</a></b>: <bdi dir="ltr">Foukaneli T, Kerr P, Bolton-Maggs PHB, et al. Guidelines on the use of irradiated blood components. Br J Haematol 2020;191(5):704-724. https://doi.org/10.1111/bjh.17015</bdi></li><li id="src-CDC_ROTA2010"><b><a href="https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm" target="_blank" rel="noopener">CDC_ROTA2010</a></b>: <bdi dir="ltr">MMWR 2010;59(22):687-688. https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm</bdi></li><li id="src-CDC_T81"><b><a href="https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html" target="_blank" rel="noopener">CDC_T81</a></b>: <bdi dir="ltr">CDC General Best Practice Guidelines, Altered Immunocompetence, Table 8-1. https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html</bdi></li><li id="src-DVORAK2023"><b><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC9905305/" target="_blank" rel="noopener">DVORAK2023</a></b>: <bdi dir="ltr">Dvorak CC et al. The diagnosis of severe combined immunodeficiency: implementation of the PIDTC 2022 Definitions. J Allergy Clin Immunol 2023;151(2):547-555.e5. doi:10.1016/j.jaci.2022.10.021. https://pmc.ncbi.nlm.nih.gov/articles/PMC9905305/</bdi></li><li id="src-ESID2012"><b><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/" target="_blank" rel="noopener">ESID2012</a></b>: <bdi dir="ltr">de Vries E, ESID Clinical Working Party. Patient-centred screening for primary immunodeficiency, a multi-stage diagnostic protocol designed for non-immunologists: 2011 update. Clin Exp Immunol 2012;167(1):108-119. https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/</bdi></li><li id="src-HAGUE1994"><b><a href="https://adc.bmj.com/content/70/4/260" target="_blank" rel="noopener">HAGUE1994</a></b>: <bdi dir="ltr">Hague RA et al. Early diagnosis of severe combined immunodeficiency syndrome. Arch Dis Child 1994;70:260-263. https://adc.bmj.com/content/70/4/260</bdi></li><li id="src-HEURISTIC"><b>HEURISTIC</b>: <bdi dir="ltr">This skill</bdi></li><li id="src-HLH2004"><b><a href="https://pubmed.ncbi.nlm.nih.gov/16937360/" target="_blank" rel="noopener">HLH2004</a></b>: <bdi dir="ltr">Henter JI et al. HLH-2004: diagnostic and therapeutic guidelines for hemophagocytic lymphohistiocytosis. Pediatr Blood Cancer 2007;48(2):124-131. https://pubmed.ncbi.nlm.nih.gov/16937360/</bdi></li><li id="src-IDUK_SCID"><b><a href="https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf" target="_blank" rel="noopener">IDUK_SCID</a></b>: <bdi dir="ltr">Immunodeficiency UK. Severe combined immunodeficiency (SCID), 2nd edition, 2024. https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf</bdi></li><li id="src-IEI_INFECTIONS_2025"><b><a href="https://rupress.org/jhi/article/2/1/e20250137/278580" target="_blank" rel="noopener">IEI_INFECTIONS_2025</a></b>: <bdi dir="ltr">How I Treat: Infections and inborn errors of immunity. J Hum Immun 2025;2(1):e20250137. https://rupress.org/jhi/article/2/1/e20250137/278580</bdi></li><li id="src-IUIS2024"><b><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/" target="_blank" rel="noopener">IUIS2024</a></b>: <bdi dir="ltr">Poli MC et al. Human inborn errors of immunity: 2024 update on the classification from the IUIS Expert Committee. J Hum Immun 2025. doi:10.70962/jhi.20250003. https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/</bdi></li><li id="src-IUIS2024_PHENO"><b><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC12829316/" target="_blank" rel="noopener">IUIS2024_PHENO</a></b>: <bdi dir="ltr">Bousfiha A et al. The 2024 update of IUIS phenotypic classification of human inborn errors of immunity. J Hum Immun 2025. https://pmc.ncbi.nlm.nih.gov/articles/PMC12829316/</bdi></li><li id="src-JMF"><b><a href="https://www.info4pi.org/wjmf/vickis-corner/primary-immunodeficiency-defined/10-warning-signs-of-primary-immunodeficiency/" target="_blank" rel="noopener">JMF</a></b>: <bdi dir="ltr">Jeffrey Modell Foundation. 10 Warning Signs of Primary Immunodeficiency, published 13 August 2022. https://www.info4pi.org/wjmf/vickis-corner/primary-immunodeficiency-defined/10-warning-signs-of-primary-immunodeficiency/</bdi></li><li id="src-MSD_LYMPHOPENIA"><b><a href="https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia" target="_blank" rel="noopener">MSD_LYMPHOPENIA</a></b>: <bdi dir="ltr">MSD Manual Professional, Lymphocytopenia. https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia</bdi></li><li id="src-MSD_SCID"><b><a href="https://www.merckmanuals.com/professional/immunology-allergic-disorders/immunodeficiency-disorders/severe-combined-immunodeficiency-scid" target="_blank" rel="noopener">MSD_SCID</a></b>: <bdi dir="ltr">MSD Manual Professional, Severe Combined Immunodeficiency. https://www.merckmanuals.com/professional/immunology-allergic-disorders/immunodeficiency-disorders/severe-combined-immunodeficiency-scid</bdi></li><li id="src-PAI2014"><b><a href="https://pubmed.ncbi.nlm.nih.gov/25075835/" target="_blank" rel="noopener">PAI2014</a></b>: <bdi dir="ltr">Pai SY et al. Transplantation outcomes for severe combined immunodeficiency, 2000-2009. N Engl J Med 2014;371(5):434-446. doi:10.1056/NEJMoa1401177. https://pubmed.ncbi.nlm.nih.gov/25075835/</bdi></li><li id="src-PATEL2019"><b><a href="https://doi.org/10.3389/fimmu.2019.00033" target="_blank" rel="noopener">PATEL2019</a></b>: <bdi dir="ltr">Patel SY, Carbone J, Jolles S. The expanding field of secondary antibody deficiency: causes, diagnosis, and management. Front Immunol 2019;10:33. https://doi.org/10.3389/fimmu.2019.00033</bdi></li><li id="src-PCH_NEUTROPENIA"><b><a href="https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia" target="_blank" rel="noopener">PCH_NEUTROPENIA</a></b>: <bdi dir="ltr">Perth Children&#x27;s Hospital. Neutropenia: pre-referral guideline. https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia</bdi></li><li id="src-PIZA2026"><b><a href="https://doi.org/10.3389/fimmu.2026.1969584" target="_blank" rel="noopener">PIZA2026</a></b>: <bdi dir="ltr">Piza CFST, Aranda CS, Machado LMO, Mendanha C, Rizzo MCFV, Guimaraes RRL, Gouveia-Pereira MP, Nobre FA, Ain ACDM, Condino-Neto A. Age-specific reference intervals for serum IgG, IgA, and IgM in healthy Brazilian children and adolescents. Front Immunol 2026;17:1969584. doi:10.3389/fimmu.2026.1969584</bdi></li><li id="src-RYTTER2014"><b><a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/" target="_blank" rel="noopener">RYTTER2014</a></b>: <bdi dir="ltr">Rytter MJH, Kolte L, Briend A, Friis H, Christensen VB. The immune system in children with malnutrition: a systematic review. PLoS One 2014;9(8):e105017. https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/</bdi></li><li id="src-SCID_SUPPORT"><b><a href="https://doi.org/10.3389/fped.2019.00481" target="_blank" rel="noopener">SCID_SUPPORT</a></b>: <bdi dir="ltr">Front Pediatr 2019;7:481 (doi:10.3389/fped.2019.00481); Dorsey MJ et al. Infections in infants with SCID: isolation, infection screening, and prophylaxis in PIDTC centers. J Clin Immunol 2021 (PMID 33006109)</bdi></li><li id="src-SHEARER2003"><b><a href="https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext" target="_blank" rel="noopener">SHEARER2003</a></b>: <bdi dir="ltr">Shearer WT, Rosenblatt HM, Gelman RS, et al. Lymphocyte subsets in healthy children from birth through 18 years of age: the Pediatric AIDS Clinical Trials Group P1009 study. J Allergy Clin Immunol 2003;112(5):973-980. https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext</bdi></li><li id="src-WHO_BCG2018"><b><a href="https://iris.who.int/handle/10665/260307" target="_blank" rel="noopener">WHO_BCG2018</a></b>: <bdi dir="ltr">WHO. BCG vaccines: WHO position paper, February 2018. Wkly Epidemiol Rec 2018;93(8):73-96. https://iris.who.int/handle/10665/260307</bdi></li></ul>
<footer>ClawBio is a research tool, not a medical device. This triage supports referral and test ordering; a clinician makes every clinical decision.</footer></body></html>\
""", 'report.md': """\
# IEI Navigator triage report

**Patient**: SYNTH-SCID-01, 5 months, female, Nigeria  \n\
**Date**: 2026-12-05  \n\
**Urgency**: **URGENT**  \n\
**Context**: HIV-unexposed (mother HIV-negative); Moderate acute malnutrition

## Safety alerts

- Give no live vaccines (BCG, rotavirus, oral polio, MMR, varicella, yellow fever) until T-cell immunity has been checked. _([WHO_BCG2018](https://iris.who.int/handle/10665/260307), [CDC_ROTA2010](https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm), [CDC_T81](https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html))_
- If a transfusion is needed, use irradiated cellular blood components while tests are under way; follow local policy on CMV-safe components. _([BSH2020](https://doi.org/10.1111/bjh.17015))_
- Refer now to paediatric immunology. Survival after transplant for SCID was 94% when the transplant was done at 3.5 months of age or younger. _([PAI2014](https://pubmed.ncbi.nlm.nih.gov/25075835/))_

## Blood results

| Test | Result | Reference for age | Source |
|---|---|---|---|
| Lymphocytes | 0.85 x10^9/L **below 10th centile** | 3.9–9.0 (10th–90th centile) | [SHEARER2003](https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext) |
| Neutrophils | 2.1 x10^9/L | ≥ 1.0 (lower limit) | [PCH_NEUTROPENIA](https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia) |
| Platelets | 310 x10^9/L | 140–450 (laboratory range) | [ABPATH_CBC](https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf) |
| Haemoglobin | 105 g/L | ≥ 90 (HLH-2004 cut-off; no WHO cut-off under 6 months) | [HLH2004](https://pubmed.ncbi.nlm.nih.gov/16937360/) |
| IgG | 1.2 g/L **low** | 1.97–10.13 (2.5th–97.5th centile) | [PIZA2026](https://doi.org/10.3389/fimmu.2026.1969584) |
| IgA | 0.05 g/L | ≤ 0.91 (97.5th centile) | [PIZA2026](https://doi.org/10.3389/fimmu.2026.1969584) |
| IgM | 0.1 g/L **low** | 0.27–1.95 (2.5th–97.5th centile) | [PIZA2026](https://doi.org/10.3389/fimmu.2026.1969584) |
| CD3 T cells | 30 cells/µL **below 10th centile** | 2500–5600 (10th–90th centile) | [SHEARER2003](https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext) |
| CD4 T cells | 20 cells/µL **below 10th centile** | 1800–4000 (10th–90th centile) | [SHEARER2003](https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext) |
| CD8 T cells | 10 cells/µL **below 10th centile** | 590–1600 (10th–90th centile) | [SHEARER2003](https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext) |
| CD19 B cells | 10 cells/µL **below 10th centile** | 430–3000 (10th–90th centile) | [SHEARER2003](https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext) |
| NK cells (CD16/56) | 760 cells/µL | 170–830 (10th–90th centile) | [SHEARER2003](https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext) |

## Lymphocyte pattern

**T−B−NK+**: T cells and B cells low (below the 10th centile for age), NK cells present.

Genes IUIS 2024 lists with this pattern: *RAG1, RAG2, DCLRE1C, PRKDC, NHEJ1, LIG4*; same B-cell pattern, NK cells not stated: *AK2, RAC2, NUDCD3* _([IUIS2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/))_

*A guide for reading the gene panel, not a diagnosis: maternal T cells can raise the T-cell count, and leaky SCID and Omenn syndrome can have T cells.*

## Suspected categories

*Pattern match, not a diagnosis: the sign weights are the author's choices, listed in the clinician review pack for validation.*

| Category | Pattern match | Why |
|---|---|---|
| Severe or combined T- and B-cell immunodeficiency (SCID/CID) | closest match | Sibling or close relative died in infancy of infection or unexplained illness; Persistent thrush in mouth or fungal infection on skin; Chronic or persistent diarrhoea in infancy; Failure of an infant to gain weight or grow normally; Complication at or after BCG (regional lymphadenitis or disseminated BCG); Lymphocyte count below 3.0 x10^9/L under 2 years (below the 10th centile of healthy infants at every age band) (measured 0.85 10^9/L); CD3 T cells below 0.05 x10^9/L, 50 cells/µL (PIDTC 2022 count for typical SCID, unless maternal T cells are present) (measured 0.03 10^9/L) |
| Predominantly antibody deficiency | possible match | Chronic or persistent diarrhoea in infancy; IgG 1.2 g/L is below the 2.5th percentile for age (1.97 g/L); IgM 0.1 g/L is below the 2.5th percentile for age (0.27 g/L) |
| Mendelian susceptibility to mycobacterial disease (MSMD) | possible match | Sibling or close relative died in infancy of infection or unexplained illness; Failure of an infant to gain weight or grow normally; Complication at or after BCG (regional lymphadenitis or disseminated BCG) |
| Combined immunodeficiency with syndromic features | weak match | Persistent thrush in mouth or fungal infection on skin; Failure of an infant to gain weight or grow normally |
| Phagocyte defect (number or function) | weak match | Complication at or after BCG (regional lymphadenitis or disseminated BCG) |

## Next tests, cheapest first

| Cost | Test |
|---|---|
| $ | HIV test, to exclude acquired immunodeficiency (can be done here) |
| $ | Repeat full blood count with differential (can be done here) |
| $ | Albumin and urine protein, to rule out IgG loss through the kidneys or gut (can be done here) |
| $$ | Antibody response to vaccines already given (tetanus, pneumococcal) (can be done here) |
| $$ | Culture or PCR of the lesion to identify BCG or other mycobacteria (can be done here) |
| $$$ | Naive T cells (CD45RA) and T-cell proliferation to mitogens at a reference lab |
| $$$ | TREC count (T-cell receptor excision circles), the newborn screening test for SCID, where available (send to a reference lab) |
| $$$ | Maternal T cells in the child's blood (maternal engraftment), which can make the T-cell count look normal (send to a reference lab) |
| $$$$ | Targeted SCID/CID gene panel (see gene_panel.tsv) (send to a reference lab) |

## While waiting for results

*For the treating specialist to confirm. No doses are given: follow local protocols.*

- Before giving immunoglobulin or a blood transfusion, take blood for immunoglobulins, vaccine antibodies and lymphocyte tests: both treatments make these results hard to read for weeks to months. _([AAAAI_IVIG](https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf); practice principle)_
- Treat infections early: take cultures first, start antibiotics promptly, and expect to need longer courses than usual. _([IEI_INFECTIONS_2025](https://rupress.org/jhi/article/2/1/e20250137/278580); review)_
- Offer genetic counselling and check brothers and sisters, who may have the same condition before any symptoms. _(HEURISTIC; heuristic)_
- Protect from infection while tests are pending: a single room or care at home, strict hand hygiene, no contact with sick people. _([SCID_SUPPORT](https://doi.org/10.3389/fped.2019.00481); review)_
- Start Pneumocystis prophylaxis (co-trimoxazole) and immunoglobulin replacement, after the samples above are taken. _([SCID_SUPPORT](https://doi.org/10.3389/fped.2019.00481); review)_
- Many centres add antifungal prophylaxis (fluconazole). _([SCID_SUPPORT](https://doi.org/10.3389/fped.2019.00481); review)_
- BCG was given: discuss early treatment with two or more anti-mycobacterial drugs with the specialist, even if the child has no symptoms. _([BCG_SCID_2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/), [IEI_INFECTIONS_2025](https://rupress.org/jhi/article/2/1/e20250137/278580); case series)_
- Check the mother's CMV status. If it is positive or unknown, specialists advise formula feeds instead of breast milk until the child is assessed. _([IEI_INFECTIONS_2025](https://rupress.org/jhi/article/2/1/e20250137/278580), [IDUK_SCID](https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf); review)_
- If a blood transfusion is needed, give only irradiated cellular blood components until a T-cell immunodeficiency is excluded. _([BSH2020](https://doi.org/10.1111/bjh.17015); guideline)_
- Ask the transplant centre about HLA typing of the child and family early, so a donor can be found quickly. _(HEURISTIC; heuristic)_

## Notes

- Parents are related: autosomal recessive disorders are more likely, so homozygous variants are ranked higher in VCF mode. _([IUIS2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/))_
- Infant with failure to thrive: do the immune tests in parallel with tests for other causes, not after them. Delay in diagnosing SCID greatly reduces survival after transplant. _([ESID2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/))_
- Moderate malnutrition: vaccine antibody responses were intact in most studies, so a poor response is not explained by moderate malnutrition. _([RYTTER2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/))_
- Exclude HIV infection, malnutrition and acute viral illness as causes of a low lymphocyte count; repeat the count when the child is well. _([MSD_LYMPHOPENIA](https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia))_

## Gene panel

Genes from the IUIS 2024 tables, one panel per category:

- **Severe or combined T- and B-cell immunodeficiency (SCID/CID)** (71): ADA, AK2, B2M, BCL10, CARD11, CD247, CD3D, CD3E, CD3G, CD40, CD40LG, CD8A, CHUK, CIITA, COPG1, CORO1A, DCLRE1C, DOCK2, DOCK8, FCHO1, FOXI3, ICOS, ICOSLG, IKBKB, IKZF1, IKZF2, IL21, IL21R, IL2RG, IL7R, IRF4, ITK, ITPKB, JAK3, LAT, LCK, LCP2, LIG4, MALT1, MAN2B2, MAP3K14, MSN, NFATC1, NHEJ1, NUDCD3, PAX1, POLD1, POLD2, POLD3, PRIM1, PRKDC, PSMB10, PTPRC, RAC2, RAG1, RAG2, REL, RELB, RFX5, RFXANK, RFXAP, RHOH, SASH3, STK4, TAP1, TAP2, TAPBP, TFRC, TNFRSF4, TRAC, ZAP70

## Ranked variants

| Gene | Variant | Zygosity | Rank points | Why |
|---|---|---|---|---|
| RAG1 | chr11:36532000 AG>A (frameshift variant) | homozygous | 11 | high-impact change; homozygous in a recessive gene; fits parental relatedness; inside a 19.02 Mb run of homozygosity |
| IL7R | chr5:35870000 C>T (missense variant) | heterozygous | 4 | moderate-impact change; single heterozygous call in a recessive gene: look for a second variant |
| DCLRE1C | chr10:14900000 G>A (missense variant) | homozygous | 1 | moderate-impact change; homozygous in a recessive gene; fits parental relatedness; not inside a detected run of homozygosity; ClinVar: benign; benign by frequency (AF 0.12, above 5%, ACMG BA1) |

## Runs of homozygosity

1 autosomal run of homozygosity, 19.02 Mb in total (AutoMap method). In AutoMap's validation cohort of patients from consanguineous families, the median total was 234.8 Mb (range 90.6 to 819.5 Mb, measured on SNP arrays). _([AUTOMAP2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/))_

| Chromosome | Start | End | Size (Mb) | Variants | % homozygous |
|---|---|---|---|---|---|
| 11 | 30000000 | 49024342 | 19.02 | 62 | 98.39 |

## Warnings

- Some variants have no population frequency; absence from gnomAD is weak evidence for African children, whose genetic diversity is under-represented there.
- Only 327 usable genotype calls; AutoMap requires at least 10,000 for reliable runs of homozygosity. Treat the ROH result as indicative only.

## Sources

- **[AAAAI_IVIG](https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf)**: AAAAI. Eight guiding principles for effective use of IVIG for patients with primary immunodeficiency. https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf
- **[ABPATH_CBC](https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf)**: Base Lab Hematology. Pediatric CBC Reference Values (LTR10211), last approved 10/6/2014, revision 1.00; hosted by the American Board of Pathology. https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf
- **[AUTOMAP2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/)**: Quinodoz M et al. AutoMap is a high performance homozygosity mapping tool using next-generation sequencing data. Nat Commun 2021;12:518. https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/ ; code https://github.com/mquinodo/AutoMap
- **[BCG_SCID_2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/)**: BCG disease in SCID: three decades of experience in a pediatric transplant center. J Clin Immunol 2022. https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/
- **[BSH2020](https://doi.org/10.1111/bjh.17015)**: Foukaneli T, Kerr P, Bolton-Maggs PHB, et al. Guidelines on the use of irradiated blood components. Br J Haematol 2020;191(5):704-724. https://doi.org/10.1111/bjh.17015
- **[CDC_ROTA2010](https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm)**: MMWR 2010;59(22):687-688. https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm
- **[CDC_T81](https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html)**: CDC General Best Practice Guidelines, Altered Immunocompetence, Table 8-1. https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html
- **[DVORAK2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9905305/)**: Dvorak CC et al. The diagnosis of severe combined immunodeficiency: implementation of the PIDTC 2022 Definitions. J Allergy Clin Immunol 2023;151(2):547-555.e5. doi:10.1016/j.jaci.2022.10.021. https://pmc.ncbi.nlm.nih.gov/articles/PMC9905305/
- **[ESID2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/)**: de Vries E, ESID Clinical Working Party. Patient-centred screening for primary immunodeficiency, a multi-stage diagnostic protocol designed for non-immunologists: 2011 update. Clin Exp Immunol 2012;167(1):108-119. https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/
- **[HAGUE1994](https://adc.bmj.com/content/70/4/260)**: Hague RA et al. Early diagnosis of severe combined immunodeficiency syndrome. Arch Dis Child 1994;70:260-263. https://adc.bmj.com/content/70/4/260
- **HEURISTIC**: This skill
- **[HLH2004](https://pubmed.ncbi.nlm.nih.gov/16937360/)**: Henter JI et al. HLH-2004: diagnostic and therapeutic guidelines for hemophagocytic lymphohistiocytosis. Pediatr Blood Cancer 2007;48(2):124-131. https://pubmed.ncbi.nlm.nih.gov/16937360/
- **[IDUK_SCID](https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf)**: Immunodeficiency UK. Severe combined immunodeficiency (SCID), 2nd edition, 2024. https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf
- **[IEI_INFECTIONS_2025](https://rupress.org/jhi/article/2/1/e20250137/278580)**: How I Treat: Infections and inborn errors of immunity. J Hum Immun 2025;2(1):e20250137. https://rupress.org/jhi/article/2/1/e20250137/278580
- **[IUIS2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/)**: Poli MC et al. Human inborn errors of immunity: 2024 update on the classification from the IUIS Expert Committee. J Hum Immun 2025. doi:10.70962/jhi.20250003. https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/
- **[IUIS2024_PHENO](https://pmc.ncbi.nlm.nih.gov/articles/PMC12829316/)**: Bousfiha A et al. The 2024 update of IUIS phenotypic classification of human inborn errors of immunity. J Hum Immun 2025. https://pmc.ncbi.nlm.nih.gov/articles/PMC12829316/
- **[JMF](https://www.info4pi.org/wjmf/vickis-corner/primary-immunodeficiency-defined/10-warning-signs-of-primary-immunodeficiency/)**: Jeffrey Modell Foundation. 10 Warning Signs of Primary Immunodeficiency, published 13 August 2022. https://www.info4pi.org/wjmf/vickis-corner/primary-immunodeficiency-defined/10-warning-signs-of-primary-immunodeficiency/
- **[MSD_LYMPHOPENIA](https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia)**: MSD Manual Professional, Lymphocytopenia. https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia
- **[MSD_SCID](https://www.merckmanuals.com/professional/immunology-allergic-disorders/immunodeficiency-disorders/severe-combined-immunodeficiency-scid)**: MSD Manual Professional, Severe Combined Immunodeficiency. https://www.merckmanuals.com/professional/immunology-allergic-disorders/immunodeficiency-disorders/severe-combined-immunodeficiency-scid
- **[PAI2014](https://pubmed.ncbi.nlm.nih.gov/25075835/)**: Pai SY et al. Transplantation outcomes for severe combined immunodeficiency, 2000-2009. N Engl J Med 2014;371(5):434-446. doi:10.1056/NEJMoa1401177. https://pubmed.ncbi.nlm.nih.gov/25075835/
- **[PATEL2019](https://doi.org/10.3389/fimmu.2019.00033)**: Patel SY, Carbone J, Jolles S. The expanding field of secondary antibody deficiency: causes, diagnosis, and management. Front Immunol 2019;10:33. https://doi.org/10.3389/fimmu.2019.00033
- **[PCH_NEUTROPENIA](https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia)**: Perth Children's Hospital. Neutropenia: pre-referral guideline. https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia
- **[PIZA2026](https://doi.org/10.3389/fimmu.2026.1969584)**: Piza CFST, Aranda CS, Machado LMO, Mendanha C, Rizzo MCFV, Guimaraes RRL, Gouveia-Pereira MP, Nobre FA, Ain ACDM, Condino-Neto A. Age-specific reference intervals for serum IgG, IgA, and IgM in healthy Brazilian children and adolescents. Front Immunol 2026;17:1969584. doi:10.3389/fimmu.2026.1969584
- **[RYTTER2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/)**: Rytter MJH, Kolte L, Briend A, Friis H, Christensen VB. The immune system in children with malnutrition: a systematic review. PLoS One 2014;9(8):e105017. https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/
- **[SCID_SUPPORT](https://doi.org/10.3389/fped.2019.00481)**: Front Pediatr 2019;7:481 (doi:10.3389/fped.2019.00481); Dorsey MJ et al. Infections in infants with SCID: isolation, infection screening, and prophylaxis in PIDTC centers. J Clin Immunol 2021 (PMID 33006109)
- **[SHEARER2003](https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext)**: Shearer WT, Rosenblatt HM, Gelman RS, et al. Lymphocyte subsets in healthy children from birth through 18 years of age: the Pediatric AIDS Clinical Trials Group P1009 study. J Allergy Clin Immunol 2003;112(5):973-980. https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext
- **[WHO_BCG2018](https://iris.who.int/handle/10665/260307)**: WHO. BCG vaccines: WHO position paper, February 2018. Wkly Epidemiol Rec 2018;93(8):73-96. https://iris.who.int/handle/10665/260307

*ClawBio is a research tool, not a medical device. This triage supports referral and test ordering; a clinician makes every clinical decision.*
""", 'result.json': """\
{
  "skill": "iei-navigator",
  "version": "0.1.0",
  "date": "2026-12-05",
  "data_sha256": "96118b4eeca58c7a9ba3314647ce97b2e881f6b21cfd6e6cfa80d834dc84e95c",
  "patient": {
    "id": "SYNTH-SCID-01",
    "age_months": 5.0,
    "sex": "female",
    "country": "Nigeria",
    "consanguinity": true,
    "hiv": "unexposed",
    "malnutrition": "moderate",
    "available": [
      "fbc",
      "hiv",
      "biochem",
      "ig",
      "flow",
      "micro"
    ],
    "step": null,
    "hiv_test": "unknown",
    "albumin": "unknown",
    "urine_protein": "unknown",
    "medicines": [],
    "step_date": "2026-12-05",
    "treatments": [],
    "referred_date": null
  },
  "urgency": "urgent",
  "warning_signs": 2,
  "suspected": [
    {
      "category": "scid_cid",
      "name": "Severe or combined T- and B-cell immunodeficiency (SCID/CID)",
      "score": 23,
      "level": "strong",
      "reasons": [
        "Sibling or close relative died in infancy of infection or unexplained illness",
        "Persistent thrush in mouth or fungal infection on skin",
        "Chronic or persistent diarrhoea in infancy",
        "Failure of an infant to gain weight or grow normally",
        "Complication at or after BCG (regional lymphadenitis or disseminated BCG)",
        "Lymphocyte count below 3.0 x10^9/L under 2 years (below the 10th centile of healthy infants at every age band) (measured 0.85 10^9/L)",
        "CD3 T cells below 0.05 x10^9/L, 50 cells/\\u00b5L (PIDTC 2022 count for typical SCID, unless maternal T cells are present) (measured 0.03 10^9/L)"
      ],
      "capped": false
    },
    {
      "category": "antibody",
      "name": "Predominantly antibody deficiency",
      "score": 5,
      "level": "possible",
      "reasons": [
        "Chronic or persistent diarrhoea in infancy",
        "IgG 1.2 g/L is below the 2.5th percentile for age (1.97 g/L)",
        "IgM 0.1 g/L is below the 2.5th percentile for age (0.27 g/L)"
      ],
      "capped": false
    },
    {
      "category": "msmd",
      "name": "Mendelian susceptibility to mycobacterial disease (MSMD)",
      "score": 5,
      "level": "possible",
      "reasons": [
        "Sibling or close relative died in infancy of infection or unexplained illness",
        "Failure of an infant to gain weight or grow normally",
        "Complication at or after BCG (regional lymphadenitis or disseminated BCG)"
      ],
      "capped": false
    },
    {
      "category": "syndromic_cid",
      "name": "Combined immunodeficiency with syndromic features",
      "score": 2,
      "level": "weak",
      "reasons": [
        "Persistent thrush in mouth or fungal infection on skin",
        "Failure of an infant to gain weight or grow normally"
      ],
      "capped": false
    },
    {
      "category": "phagocyte",
      "name": "Phagocyte defect (number or function)",
      "score": 2,
      "level": "weak",
      "reasons": [
        "Complication at or after BCG (regional lymphadenitis or disseminated BCG)"
      ],
      "capped": false
    }
  ],
  "lab_flags": [
    {
      "rule": "alc_infant",
      "analyte": "ALC",
      "value": 0.85,
      "label": "Lymphocyte count below 3.0 x10^9/L under 2 years (below the 10th centile of healthy infants at every age band)",
      "urgency": "high",
      "source": "HAGUE1994;SHEARER2003;MSD_LYMPHOPENIA"
    },
    {
      "rule": "cd3_typical_scid",
      "analyte": "CD3",
      "value": 0.03,
      "label": "CD3 T cells below 0.05 x10^9/L, 50 cells/\\u00b5L (PIDTC 2022 count for typical SCID, unless maternal T cells are present)",
      "urgency": "urgent",
      "source": "DVORAK2023"
    },
    {
      "rule": "igg_low",
      "analyte": "IgG",
      "value": 1.2,
      "label": "IgG 1.2 g/L is below the 2.5th percentile for age (1.97 g/L)",
      "urgency": "high",
      "source": "PIZA2026"
    },
    {
      "rule": "igm_low",
      "analyte": "IgM",
      "value": 0.1,
      "label": "IgM 0.1 g/L is below the 2.5th percentile for age (0.27 g/L)",
      "urgency": "routine",
      "source": "PIZA2026"
    }
  ],
  "rules_fired": [
    {
      "rule": "sibling_infant_death",
      "label": "Sibling or close relative died in infancy of infection or unexplained illness",
      "source": "HEURISTIC"
    },
    {
      "rule": "persistent_thrush",
      "label": "Persistent thrush in mouth or fungal infection on skin",
      "source": "JMF;MSD_SCID"
    },
    {
      "rule": "chronic_diarrhoea",
      "label": "Chronic or persistent diarrhoea in infancy",
      "source": "MSD_SCID"
    },
    {
      "rule": "failure_to_thrive",
      "label": "Failure of an infant to gain weight or grow normally",
      "source": "JMF;MSD_SCID"
    },
    {
      "rule": "bcg_complication",
      "label": "Complication at or after BCG (regional lymphadenitis or disseminated BCG)",
      "source": "IUIS2024_PHENO"
    },
    {
      "rule": "alc_infant",
      "analyte": "ALC",
      "value": 0.85,
      "label": "Lymphocyte count below 3.0 x10^9/L under 2 years (below the 10th centile of healthy infants at every age band)",
      "urgency": "high",
      "source": "HAGUE1994;SHEARER2003;MSD_LYMPHOPENIA"
    },
    {
      "rule": "cd3_typical_scid",
      "analyte": "CD3",
      "value": 0.03,
      "label": "CD3 T cells below 0.05 x10^9/L, 50 cells/\\u00b5L (PIDTC 2022 count for typical SCID, unless maternal T cells are present)",
      "urgency": "urgent",
      "source": "DVORAK2023"
    },
    {
      "rule": "igg_low",
      "analyte": "IgG",
      "value": 1.2,
      "label": "IgG 1.2 g/L is below the 2.5th percentile for age (1.97 g/L)",
      "urgency": "high",
      "source": "PIZA2026"
    },
    {
      "rule": "igm_low",
      "analyte": "IgM",
      "value": 0.1,
      "label": "IgM 0.1 g/L is below the 2.5th percentile for age (0.27 g/L)",
      "urgency": "routine",
      "source": "PIZA2026"
    },
    {
      "rule": "scid_pattern",
      "label": "Infant lymphocytopenia together with a SCID presenting sign",
      "source": "MSD_SCID;MSD_LYMPHOPENIA;HAGUE1994"
    },
    {
      "rule": "jmf_two_signs",
      "label": "2 of the 10 warning signs (two or more: evaluate)",
      "source": "JMF"
    }
  ],
  "unknown_features": [],
  "alerts": [
    {
      "alert": "Give no live vaccines (BCG, rotavirus, oral polio, MMR, varicella, yellow fever) until T-cell immunity has been checked.",
      "source": "WHO_BCG2018;CDC_ROTA2010;CDC_T81"
    },
    {
      "alert": "If a transfusion is needed, use irradiated cellular blood components while tests are under way; follow local policy on CMV-safe components.",
      "source": "BSH2020"
    },
    {
      "alert": "Refer now to paediatric immunology. Survival after transplant for SCID was 94% when the transplant was done at 3.5 months of age or younger.",
      "source": "PAI2014"
    }
  ],
  "notes": [
    {
      "note": "Parents are related: autosomal recessive disorders are more likely, so homozygous variants are ranked higher in VCF mode.",
      "source": "IUIS2024"
    },
    {
      "note": "Infant with failure to thrive: do the immune tests in parallel with tests for other causes, not after them. Delay in diagnosing SCID greatly reduces survival after transplant.",
      "source": "ESID2012"
    },
    {
      "note": "Moderate malnutrition: vaccine antibody responses were intact in most studies, so a poor response is not explained by moderate malnutrition.",
      "source": "RYTTER2014"
    },
    {
      "note": "Exclude HIV infection, malnutrition and acute viral illness as causes of a low lymphocyte count; repeat the count when the child is well.",
      "source": "MSD_LYMPHOPENIA"
    }
  ],
  "first_line": [
    {
      "id": "fl_hiv",
      "test": "HIV test",
      "source": "ESID2012",
      "where": "here"
    },
    {
      "id": "fl_albumin",
      "test": "Albumin and total protein (part of the CMP), to look for protein loss",
      "source": "ESID2012;PATEL2019",
      "where": "here"
    },
    {
      "id": "fl_urine",
      "test": "Urine dipstick for protein, to look for protein loss through the kidneys",
      "source": "ESID2012;PATEL2019",
      "where": "here"
    },
    {
      "id": "fl_stool",
      "test": "Stool microscopy and culture, including Giardia and Cryptosporidium",
      "source": "ESID2012",
      "where": "here"
    }
  ],
  "next_tests": [
    {
      "cost": "$",
      "test": "HIV test, to exclude acquired immunodeficiency",
      "for": "scid_cid",
      "where": "here"
    },
    {
      "cost": "$",
      "test": "Repeat full blood count with differential",
      "for": "scid_cid",
      "where": "here"
    },
    {
      "cost": "$",
      "test": "Albumin and urine protein, to rule out IgG loss through the kidneys or gut",
      "for": "antibody",
      "where": "here"
    },
    {
      "cost": "$$",
      "test": "Antibody response to vaccines already given (tetanus, pneumococcal)",
      "for": "antibody",
      "where": "here"
    },
    {
      "cost": "$$",
      "test": "Culture or PCR of the lesion to identify BCG or other mycobacteria",
      "for": "msmd",
      "where": "here"
    },
    {
      "cost": "$$$",
      "test": "Naive T cells (CD45RA) and T-cell proliferation to mitogens at a reference lab",
      "for": "scid_cid",
      "where": "send"
    },
    {
      "cost": "$$$",
      "test": "TREC count (T-cell receptor excision circles), the newborn screening test for SCID, where available",
      "for": "scid_cid",
      "where": "send"
    },
    {
      "cost": "$$$",
      "test": "Maternal T cells in the child's blood (maternal engraftment), which can make the T-cell count look normal",
      "for": "scid_cid",
      "where": "send"
    },
    {
      "cost": "$$$$",
      "test": "Targeted SCID/CID gene panel (see gene_panel.tsv)",
      "for": "scid_cid",
      "where": "send"
    }
  ],
  "interim_care": [
    {
      "id": "general_samples",
      "care": "Before giving immunoglobulin or a blood transfusion, take blood for immunoglobulins, vaccine antibodies and lymphocyte tests: both treatments make these results hard to read for weeks to months.",
      "category": "scid_cid;syndromic_cid;antibody;phagocyte;msmd;innate;complement",
      "source": "AAAAI_IVIG",
      "evidence": "practice principle",
      "logged": []
    },
    {
      "id": "general_infections",
      "care": "Treat infections early: take cultures first, start antibiotics promptly, and expect to need longer courses than usual.",
      "category": "scid_cid;syndromic_cid;antibody;phagocyte;msmd;innate;complement",
      "source": "IEI_INFECTIONS_2025",
      "evidence": "review",
      "logged": []
    },
    {
      "id": "general_family",
      "care": "Offer genetic counselling and check brothers and sisters, who may have the same condition before any symptoms.",
      "category": "all",
      "source": "HEURISTIC",
      "evidence": "heuristic",
      "logged": []
    },
    {
      "id": "scid_isolation",
      "care": "Protect from infection while tests are pending: a single room or care at home, strict hand hygiene, no contact with sick people.",
      "category": "scid_cid",
      "source": "SCID_SUPPORT",
      "evidence": "review",
      "logged": []
    },
    {
      "id": "scid_pjp_ig",
      "care": "Start Pneumocystis prophylaxis (co-trimoxazole) and immunoglobulin replacement, after the samples above are taken.",
      "category": "scid_cid",
      "source": "SCID_SUPPORT",
      "evidence": "review",
      "logged": []
    },
    {
      "id": "scid_antifungal",
      "care": "Many centres add antifungal prophylaxis (fluconazole).",
      "category": "scid_cid",
      "source": "SCID_SUPPORT",
      "evidence": "review",
      "logged": []
    },
    {
      "id": "scid_bcg",
      "care": "BCG was given: discuss early treatment with two or more anti-mycobacterial drugs with the specialist, even if the child has no symptoms.",
      "category": "scid_cid",
      "source": "BCG_SCID_2022;IEI_INFECTIONS_2025",
      "evidence": "case series",
      "logged": []
    },
    {
      "id": "scid_cmv",
      "care": "Check the mother's CMV status. If it is positive or unknown, specialists advise formula feeds instead of breast milk until the child is assessed.",
      "category": "scid_cid",
      "source": "IEI_INFECTIONS_2025;IDUK_SCID",
      "evidence": "review",
      "logged": []
    },
    {
      "id": "scid_blood",
      "care": "If a blood transfusion is needed, give only irradiated cellular blood components until a T-cell immunodeficiency is excluded.",
      "category": "scid_cid",
      "source": "BSH2020",
      "evidence": "guideline",
      "logged": []
    },
    {
      "id": "scid_hla",
      "care": "Ask the transplant centre about HLA typing of the child and family early, so a donor can be found quickly.",
      "category": "scid_cid",
      "source": "HEURISTIC",
      "evidence": "heuristic",
      "logged": []
    }
  ],
  "lab_results": [
    {
      "test": "ALC",
      "value": 0.85,
      "unit": "x10^9/L",
      "low": 3.9,
      "high": 9.0,
      "basis": "10th\\u201390th centile",
      "flag": "below 10th centile",
      "source": "SHEARER2003"
    },
    {
      "test": "ANC",
      "value": 2.1,
      "unit": "x10^9/L",
      "low": 1.0,
      "high": null,
      "basis": "lower limit",
      "flag": "",
      "source": "PCH_NEUTROPENIA"
    },
    {
      "test": "PLT",
      "value": 310.0,
      "unit": "x10^9/L",
      "low": 140.0,
      "high": 450.0,
      "basis": "laboratory range",
      "flag": "",
      "source": "ABPATH_CBC"
    },
    {
      "test": "HB",
      "value": 105.0,
      "unit": "g/L",
      "low": 90.0,
      "high": null,
      "basis": "HLH-2004 cut-off; no WHO cut-off under 6 months",
      "flag": "",
      "source": "HLH2004"
    },
    {
      "test": "IgG",
      "value": 1.2,
      "unit": "g/L",
      "low": 1.97,
      "high": 10.13,
      "basis": "2.5th\\u201397.5th centile",
      "flag": "low",
      "source": "PIZA2026"
    },
    {
      "test": "IgA",
      "value": 0.05,
      "unit": "g/L",
      "low": null,
      "high": 0.91,
      "basis": "97.5th centile",
      "flag": "",
      "source": "PIZA2026"
    },
    {
      "test": "IgM",
      "value": 0.1,
      "unit": "g/L",
      "low": 0.27,
      "high": 1.95,
      "basis": "2.5th\\u201397.5th centile",
      "flag": "low",
      "source": "PIZA2026"
    },
    {
      "test": "CD3",
      "value": 30.0,
      "unit": "cells/\\u00b5L",
      "low": 2500.0,
      "high": 5600.0,
      "basis": "10th\\u201390th centile",
      "flag": "below 10th centile",
      "source": "SHEARER2003"
    },
    {
      "test": "CD4",
      "value": 20.0,
      "unit": "cells/\\u00b5L",
      "low": 1800.0,
      "high": 4000.0,
      "basis": "10th\\u201390th centile",
      "flag": "below 10th centile",
      "source": "SHEARER2003"
    },
    {
      "test": "CD8",
      "value": 10.0,
      "unit": "cells/\\u00b5L",
      "low": 590.0,
      "high": 1600.0,
      "basis": "10th\\u201390th centile",
      "flag": "below 10th centile",
      "source": "SHEARER2003"
    },
    {
      "test": "CD19",
      "value": 10.0,
      "unit": "cells/\\u00b5L",
      "low": 430.0,
      "high": 3000.0,
      "basis": "10th\\u201390th centile",
      "flag": "below 10th centile",
      "source": "SHEARER2003"
    },
    {
      "test": "NK",
      "value": 760.0,
      "unit": "cells/\\u00b5L",
      "low": 170.0,
      "high": 830.0,
      "basis": "10th\\u201390th centile",
      "flag": "",
      "source": "SHEARER2003"
    }
  ],
  "lymphocyte_pattern": {
    "pattern": "T\\u2212B\\u2212NK+",
    "genes": [
      "RAG1",
      "RAG2",
      "DCLRE1C",
      "PRKDC",
      "NHEJ1",
      "LIG4"
    ],
    "nk_not_stated": [
      "AK2",
      "RAC2",
      "NUDCD3"
    ],
    "source": "IUIS2024"
  },
  "roh": {
    "regions": [
      {
        "chrom": "11",
        "start": 30000000,
        "end": 49024342,
        "size_mb": 19.02,
        "variants": 62,
        "pct_hom": 98.39
      }
    ],
    "total_mb": 19.02,
    "usable_calls": 327,
    "warnings": [
      "Only 327 usable genotype calls; AutoMap requires at least 10,000 for reliable runs of homozygosity. Treat the ROH result as indicative only."
    ],
    "parameters": {
      "min_dp": 8,
      "af_low": 0.25,
      "af_high": 0.75,
      "window": 7,
      "window_hom": 5,
      "max_gap_mb": 10.0,
      "min_size_mb": 1.0,
      "min_variants": 25,
      "min_pct_hom": 88.0,
      "min_input_variants": 10000
    }
  },
  "genetic_followup": null,
  "gate": null,
  "changes": null,
  "previous_step": null,
  "timeline": null,
  "gene_panel": [
    "IL2RG",
    "JAK3",
    "IL7R",
    "PTPRC",
    "CD3D",
    "CD3E",
    "CD247",
    "CORO1A",
    "LAT",
    "LCP2",
    "RAG1",
    "RAG2",
    "DCLRE1C",
    "PRKDC",
    "NHEJ1",
    "LIG4",
    "ADA",
    "AK2",
    "RAC2",
    "NUDCD3",
    "CD40LG",
    "CD40",
    "ICOS",
    "ICOSLG",
    "CD3G",
    "CD8A",
    "ZAP70",
    "TAP1",
    "TAP2",
    "TAPBP",
    "B2M",
    "CIITA",
    "RFXANK",
    "RFX5",
    "RFXAP",
    "IKZF1",
    "DOCK8",
    "DOCK2",
    "POLD1",
    "POLD2",
    "POLD3",
    "PRIM1",
    "RHOH",
    "STK4",
    "TRAC",
    "LCK",
    "ITK",
    "MALT1",
    "CARD11",
    "BCL10",
    "IL21",
    "IL21R",
    "TNFRSF4",
    "IKBKB",
    "MAP3K14",
    "RELB",
    "MSN",
    "TFRC",
    "REL",
    "FCHO1",
    "PAX1",
    "ITPKB",
    "SASH3",
    "MAN2B2",
    "COPG1",
    "IKZF2",
    "CHUK",
    "IRF4",
    "NFATC1",
    "FOXI3",
    "PSMB10"
  ],
  "gene_panel_categories": [
    "scid_cid"
  ],
  "candidates": [
    {
      "gene": "RAG1",
      "chrom": "chr11",
      "pos": "36532000",
      "ref": "AG",
      "alt": "A",
      "zygosity": "homozygous",
      "category": "scid_cid",
      "disorder": "RAG deficiency",
      "inheritance": "AR",
      "consequence": "frameshift_variant",
      "impact": "HIGH",
      "clinvar": "",
      "gnomad_af": "",
      "score": 11,
      "benign_by_frequency": false,
      "why": "high-impact change; homozygous in a recessive gene; fits parental relatedness; inside a 19.02 Mb run of homozygosity"
    },
    {
      "gene": "IL7R",
      "chrom": "chr5",
      "pos": "35870000",
      "ref": "C",
      "alt": "T",
      "zygosity": "heterozygous",
      "category": "scid_cid",
      "disorder": "IL-7R\\u03b1 deficiency",
      "inheritance": "AR",
      "consequence": "missense_variant",
      "impact": "MODERATE",
      "clinvar": "",
      "gnomad_af": 0.0004,
      "score": 4,
      "benign_by_frequency": false,
      "why": "moderate-impact change; single heterozygous call in a recessive gene: look for a second variant"
    },
    {
      "gene": "DCLRE1C",
      "chrom": "chr10",
      "pos": "14900000",
      "ref": "G",
      "alt": "A",
      "zygosity": "homozygous",
      "category": "scid_cid",
      "disorder": "DCLRE1C (Artemis) deficiency",
      "inheritance": "AR",
      "consequence": "missense_variant",
      "impact": "MODERATE",
      "clinvar": "benign",
      "gnomad_af": 0.12,
      "score": 1,
      "benign_by_frequency": true,
      "why": "moderate-impact change; homozygous in a recessive gene; fits parental relatedness; not inside a detected run of homozygosity; ClinVar: benign; benign by frequency (AF 0.12, above 5%, ACMG BA1)"
    }
  ],
  "warnings": [
    "Some variants have no population frequency; absence from gnomAD is weak evidence for African children, whose genetic diversity is under-represented there.",
    "Only 327 usable genotype calls; AutoMap requires at least 10,000 for reliable runs of homozygosity. Treat the ROH result as indicative only."
  ],
  "sources": {
    "AAAAI_IVIG": "AAAAI. Eight guiding principles for effective use of IVIG for patients with primary immunodeficiency. https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf",
    "ABPATH_CBC": "Base Lab Hematology. Pediatric CBC Reference Values (LTR10211), last approved 10/6/2014, revision 1.00; hosted by the American Board of Pathology. https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf",
    "AUTOMAP2021": "Quinodoz M et al. AutoMap is a high performance homozygosity mapping tool using next-generation sequencing data. Nat Commun 2021;12:518. https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/ ; code https://github.com/mquinodo/AutoMap",
    "BCG_SCID_2022": "BCG disease in SCID: three decades of experience in a pediatric transplant center. J Clin Immunol 2022. https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/",
    "BSH2020": "Foukaneli T, Kerr P, Bolton-Maggs PHB, et al. Guidelines on the use of irradiated blood components. Br J Haematol 2020;191(5):704-724. https://doi.org/10.1111/bjh.17015",
    "CDC_ROTA2010": "MMWR 2010;59(22):687-688. https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm",
    "CDC_T81": "CDC General Best Practice Guidelines, Altered Immunocompetence, Table 8-1. https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html",
    "DVORAK2023": "Dvorak CC et al. The diagnosis of severe combined immunodeficiency: implementation of the PIDTC 2022 Definitions. J Allergy Clin Immunol 2023;151(2):547-555.e5. doi:10.1016/j.jaci.2022.10.021. https://pmc.ncbi.nlm.nih.gov/articles/PMC9905305/",
    "ESID2012": "de Vries E, ESID Clinical Working Party. Patient-centred screening for primary immunodeficiency, a multi-stage diagnostic protocol designed for non-immunologists: 2011 update. Clin Exp Immunol 2012;167(1):108-119. https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/",
    "HAGUE1994": "Hague RA et al. Early diagnosis of severe combined immunodeficiency syndrome. Arch Dis Child 1994;70:260-263. https://adc.bmj.com/content/70/4/260",
    "HEURISTIC": "This skill",
    "HLH2004": "Henter JI et al. HLH-2004: diagnostic and therapeutic guidelines for hemophagocytic lymphohistiocytosis. Pediatr Blood Cancer 2007;48(2):124-131. https://pubmed.ncbi.nlm.nih.gov/16937360/",
    "IDUK_SCID": "Immunodeficiency UK. Severe combined immunodeficiency (SCID), 2nd edition, 2024. https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf",
    "IEI_INFECTIONS_2025": "How I Treat: Infections and inborn errors of immunity. J Hum Immun 2025;2(1):e20250137. https://rupress.org/jhi/article/2/1/e20250137/278580",
    "IUIS2024": "Poli MC et al. Human inborn errors of immunity: 2024 update on the classification from the IUIS Expert Committee. J Hum Immun 2025. doi:10.70962/jhi.20250003. https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/",
    "IUIS2024_PHENO": "Bousfiha A et al. The 2024 update of IUIS phenotypic classification of human inborn errors of immunity. J Hum Immun 2025. https://pmc.ncbi.nlm.nih.gov/articles/PMC12829316/",
    "JMF": "Jeffrey Modell Foundation. 10 Warning Signs of Primary Immunodeficiency, published 13 August 2022. https://www.info4pi.org/wjmf/vickis-corner/primary-immunodeficiency-defined/10-warning-signs-of-primary-immunodeficiency/",
    "MSD_LYMPHOPENIA": "MSD Manual Professional, Lymphocytopenia. https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia",
    "MSD_SCID": "MSD Manual Professional, Severe Combined Immunodeficiency. https://www.merckmanuals.com/professional/immunology-allergic-disorders/immunodeficiency-disorders/severe-combined-immunodeficiency-scid",
    "PAI2014": "Pai SY et al. Transplantation outcomes for severe combined immunodeficiency, 2000-2009. N Engl J Med 2014;371(5):434-446. doi:10.1056/NEJMoa1401177. https://pubmed.ncbi.nlm.nih.gov/25075835/",
    "PATEL2019": "Patel SY, Carbone J, Jolles S. The expanding field of secondary antibody deficiency: causes, diagnosis, and management. Front Immunol 2019;10:33. https://doi.org/10.3389/fimmu.2019.00033",
    "PCH_NEUTROPENIA": "Perth Children's Hospital. Neutropenia: pre-referral guideline. https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia",
    "PIZA2026": "Piza CFST, Aranda CS, Machado LMO, Mendanha C, Rizzo MCFV, Guimaraes RRL, Gouveia-Pereira MP, Nobre FA, Ain ACDM, Condino-Neto A. Age-specific reference intervals for serum IgG, IgA, and IgM in healthy Brazilian children and adolescents. Front Immunol 2026;17:1969584. doi:10.3389/fimmu.2026.1969584",
    "RYTTER2014": "Rytter MJH, Kolte L, Briend A, Friis H, Christensen VB. The immune system in children with malnutrition: a systematic review. PLoS One 2014;9(8):e105017. https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/",
    "SCID_SUPPORT": "Front Pediatr 2019;7:481 (doi:10.3389/fped.2019.00481); Dorsey MJ et al. Infections in infants with SCID: isolation, infection screening, and prophylaxis in PIDTC centers. J Clin Immunol 2021 (PMID 33006109)",
    "SHEARER2003": "Shearer WT, Rosenblatt HM, Gelman RS, et al. Lymphocyte subsets in healthy children from birth through 18 years of age: the Pediatric AIDS Clinical Trials Group P1009 study. J Allergy Clin Immunol 2003;112(5):973-980. https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext",
    "WHO_BCG2018": "WHO. BCG vaccines: WHO position paper, February 2018. Wkly Epidemiol Rec 2018;93(8):73-96. https://iris.who.int/handle/10665/260307"
  },
  "source_links": {
    "AAAAI_IVIG": "https://www.aaaai.org/Aaaai/media/MediaLibrary/PDF%20Documents/Practice%20Resources/IVIG-guiding-principles.pdf",
    "ABPATH_CBC": "https://abpath.org/wp-content/uploads/2023/07/Pediatric-CBC-ref-ranges_2.1.21.pdf",
    "AUTOMAP2021": "https://pmc.ncbi.nlm.nih.gov/articles/PMC7822856/",
    "BCG_SCID_2022": "https://pmc.ncbi.nlm.nih.gov/articles/PMC8821078/",
    "BSH2020": "https://doi.org/10.1111/bjh.17015",
    "CDC_ROTA2010": "https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5922a3.htm",
    "CDC_T81": "https://www.cdc.gov/vaccines/hcp/imz-best-practices/altered-immunocompetence.html",
    "DVORAK2023": "https://pmc.ncbi.nlm.nih.gov/articles/PMC9905305/",
    "ESID2012": "https://pmc.ncbi.nlm.nih.gov/articles/PMC3248092/",
    "HAGUE1994": "https://adc.bmj.com/content/70/4/260",
    "HLH2004": "https://pubmed.ncbi.nlm.nih.gov/16937360/",
    "IDUK_SCID": "https://www.immunodeficiencyuk.org/wp-content/uploads/2024/09/SCID_Edition2_digi.pdf",
    "IEI_INFECTIONS_2025": "https://rupress.org/jhi/article/2/1/e20250137/278580",
    "IUIS2024": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12829761/",
    "IUIS2024_PHENO": "https://pmc.ncbi.nlm.nih.gov/articles/PMC12829316/",
    "JMF": "https://www.info4pi.org/wjmf/vickis-corner/primary-immunodeficiency-defined/10-warning-signs-of-primary-immunodeficiency/",
    "MSD_LYMPHOPENIA": "https://www.msdmanuals.com/professional/hematology-and-oncology/leukopenias/lymphocytopenia",
    "MSD_SCID": "https://www.merckmanuals.com/professional/immunology-allergic-disorders/immunodeficiency-disorders/severe-combined-immunodeficiency-scid",
    "PAI2014": "https://pubmed.ncbi.nlm.nih.gov/25075835/",
    "PATEL2019": "https://doi.org/10.3389/fimmu.2019.00033",
    "PCH_NEUTROPENIA": "https://www.pch.health.wa.gov.au/For-health-professionals/Referrals-to-PCH/Prereferral-guidelines/Neutropenia",
    "PIZA2026": "https://doi.org/10.3389/fimmu.2026.1969584",
    "RYTTER2014": "https://pmc.ncbi.nlm.nih.gov/articles/PMC4143239/",
    "SCID_SUPPORT": "https://doi.org/10.3389/fped.2019.00481",
    "SHEARER2003": "https://www.jacionline.org/article/S0091-6749(03)02030-X/fulltext",
    "WHO_BCG2018": "https://iris.who.int/handle/10665/260307"
  },
  "disclaimer": "ClawBio is a research tool, not a medical device. This triage supports referral and test ordering; a clinician makes every clinical decision."
}\
""", 'tables/candidates.tsv': """\
gene	chrom	pos	ref	alt	zygosity	category	disorder	inheritance	consequence	impact	clinvar	gnomad_af	score	benign_by_frequency	why
RAG1	chr11	36532000	AG	A	homozygous	scid_cid	RAG deficiency	AR	frameshift_variant	HIGH			11	False	high-impact change; homozygous in a recessive gene; fits parental relatedness; inside a 19.02 Mb run of homozygosity
IL7R	chr5	35870000	C	T	heterozygous	scid_cid	IL-7Rα deficiency	AR	missense_variant	MODERATE		0.0004	4	False	moderate-impact change; single heterozygous call in a recessive gene: look for a second variant
DCLRE1C	chr10	14900000	G	A	homozygous	scid_cid	DCLRE1C (Artemis) deficiency	AR	missense_variant	MODERATE	benign	0.12	1	True	moderate-impact change; homozygous in a recessive gene; fits parental relatedness; not inside a detected run of homozygosity; ClinVar: benign; benign by frequency (AF 0.12, above 5%, ACMG BA1)
""", 'tables/gene_panel.tsv': """\
gene	category	iuis_table	disorder	inheritance
IL2RG	scid_cid	1.1	γc deficiency (common gamma chain SCID, CD132 deficiency)	XL
JAK3	scid_cid	1.1	JAK3 deficiency	AR
IL7R	scid_cid	1.1	IL-7Rα deficiency	AR
PTPRC	scid_cid	1.1	CD45 deficiency	AR
CD3D	scid_cid	1.1	CD3δ deficiency	AR
CD3E	scid_cid	1.1	CD3ε deficiency	AR
CD247	scid_cid	1.1	CD3ζ deficiency	AR
CORO1A	scid_cid	1.1	Coronin-1A deficiency	AR
LAT	scid_cid	1.1	LAT deficiency	AR
LCP2	scid_cid	1.1	SLP76 deficiency	AR
RAG1	scid_cid	1.2	RAG deficiency	AR
RAG2	scid_cid	1.2	RAG deficiency	AR
DCLRE1C	scid_cid	1.2	DCLRE1C (Artemis) deficiency	AR
PRKDC	scid_cid	1.2	DNA-PKcs deficiency	AR
NHEJ1	scid_cid	1.2	Cernunnos/XLF deficiency	AR
LIG4	scid_cid	1.2	DNA ligase IV deficiency	AR
ADA	scid_cid	1.2	ADA deficiency	AR
AK2	scid_cid	1.2	AK2 defect	AR
RAC2	scid_cid	1.2	Activated RAC2 defect	AD
NUDCD3	scid_cid	1.2	NUDCD3 deficiency	AR
CD40LG	scid_cid	1.3	CD40 ligand (CD154) deficiency	XL
CD40	scid_cid	1.3	CD40 deficiency	AR
ICOS	scid_cid	1.3	ICOS deficiency	AR
ICOSLG	scid_cid	1.3	ICOSL deficiency	AR
CD3G	scid_cid	1.3	CD3γ deficiency	AR
CD8A	scid_cid	1.3	CD8 deficiency	AR
ZAP70	scid_cid	1.3	ZAP-70 deficiency (ZAP70 LOF); ZAP-70 combined hypomorphic and activating mutations	AR
TAP1	scid_cid	1.3	MHC class I deficiency	AR
TAP2	scid_cid	1.3	MHC class I deficiency	AR
TAPBP	scid_cid	1.3	MHC class I deficiency	AR
B2M	scid_cid	1.3	MHC class I deficiency	AR
CIITA	scid_cid	1.3	MHC class II deficiency group A, B, C, D	AR
RFXANK	scid_cid	1.3	MHC class II deficiency group A, B, C, D	AR
RFX5	scid_cid	1.3	MHC class II deficiency group A, B, C, D	AR
RFXAP	scid_cid	1.3	MHC class II deficiency group A, B, C, D	AR
IKZF1	scid_cid	1.3	IKAROS deficiency	AD
DOCK8	scid_cid	1.3	DOCK8 deficiency	AR
DOCK2	scid_cid	1.3	DOCK2 deficiency	AR
POLD1	scid_cid	1.3	Polymerase δ deficiency	AR
POLD2	scid_cid	1.3	Polymerase δ deficiency	AR
POLD3	scid_cid	1.3	Polymerase δ deficiency	AR
PRIM1	scid_cid	1.3	PRIM1 deficiency	AR
RHOH	scid_cid	1.3	RHOH deficiency	AR
STK4	scid_cid	1.3	STK4 deficiency	AR
TRAC	scid_cid	1.3	TCRα deficiency	AR
LCK	scid_cid	1.3	LCK deficiency	AR
ITK	scid_cid	1.3	ITK deficiency	AR
MALT1	scid_cid	1.3	MALT1 deficiency	AR
CARD11	scid_cid	1.3	CARD11 deficiency	AR
BCL10	scid_cid	1.3	BCL10 deficiency	AR
IL21	scid_cid	1.3	IL-21 deficiency	AR
IL21R	scid_cid	1.3	IL-21R deficiency	AR
TNFRSF4	scid_cid	1.3	OX40 deficiency	AR
IKBKB	scid_cid	1.3	IKBKB deficiency	AR
MAP3K14	scid_cid	1.3	NIK deficiency	AR
RELB	scid_cid	1.3	RelB deficiency	AR
MSN	scid_cid	1.3	Moesin deficiency	XL
TFRC	scid_cid	1.3	TFRC deficiency	AR
REL	scid_cid	1.3	c-Rel deficiency	AR
FCHO1	scid_cid	1.3	FCHO1 deficiency	AR
PAX1	scid_cid	1.3	PAX1 deficiency	AR
ITPKB	scid_cid	1.3	ITPKB deficiency	AR
SASH3	scid_cid	1.3	SASH3 deficiency	XL
MAN2B2	scid_cid	1.3	MAN2B2 deficiency	AR
COPG1	scid_cid	1.3	COPG1 deficiency	AR
IKZF2	scid_cid	1.3	HELIOS deficiency	AR;AD
CHUK	scid_cid	1.3	IKKα deficiency	AR
IRF4	scid_cid	1.3	IRF4 multimorphic (IRF4 R95T); Primary antibody deficiency/CID due to IRF4 variants	AD
NFATC1	scid_cid	1.3	NFATC1 deficiency	AR
FOXI3	scid_cid	1.3	FOXI3 haploinsufficiency	AD
PSMB10	scid_cid	1.3	PSMB10-associated OS	AD
""", 'tables/roh.tsv': """\
chrom	start	end	size_mb	variants	pct_hom
11	30000000	49024342	19.02	62	98.39
"""})
