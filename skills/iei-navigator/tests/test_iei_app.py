"""Tests for the browser form (iei_app.py): it must give exactly the command-line result."""
import json
import re
import sys
import tempfile
import threading
import unittest
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL))
import iei_app as app  # noqa: E402
import iei_navigator as nav  # noqa: E402


def form_fields(values):
    f = [("id", values["id"]), ("age", str(values["age"])), ("age_unit", values["age_unit"]),
         ("sex", values["sex"]), ("country", values["country"]), ("consanguinity", values["consanguinity"])]
    f += [("hiv", values.get("hiv", "unknown")), ("malnutrition", values.get("malnutrition", "unknown"))]
    f += [("available", x) for x in values.get("available", [])]
    f += [("feature", x) for x in values["features"]]
    for code, (val, unit) in values["labs"].items():
        f += [(f"lab_{code}", val), (f"unit_{code}", unit)]
    if values.get("demo_vcf"):
        f.append(("demo_vcf", values["demo"]))
    return f


class TestForm(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.runs = Path(tempfile.mkdtemp())
        cls.srv = app.make_server(0, cls.runs)
        cls.base = f"http://127.0.0.1:{cls.srv.server_address[1]}"
        threading.Thread(target=cls.srv.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.srv.shutdown()

    def post(self, fields):
        req = Request(self.base + "/triage", data=urlencode(fields).encode(), method="POST")
        try:
            with urlopen(req) as r:
                return r.status, r.geturl(), r.read().decode()
        except Exception as e:  # HTTPError for 400
            return e.code, "", e.read().decode()

    def post_to(self, path, fields):
        req = Request(self.base + path, data=urlencode(fields).encode(), method="POST")
        try:
            with urlopen(req) as r:
                return r.status, r.geturl(), r.read().decode()
        except Exception as e:  # HTTPError for 400
            return e.code, "", e.read().decode()

    def get(self, path):
        try:
            with urlopen(self.base + path) as r:
                return r.status, r.read().decode()
        except Exception as e:
            return e.code, e.read().decode()

    def hidden_fields(self, page):
        """Every input the step page sends back: hidden fields and the shown fields' values."""
        return re.findall(r"<input type='hidden' name='([^']+)' value='([^']*)'>", page)

    def test_a_case_goes_step_by_step_and_keeps_earlier_answers(self):
        status, page = self.get("/case?id=CASE-T1")
        self.assertEqual(status, 200)
        self.assertIn("name='case_step' value='1'", page)
        self.assertIn("Signs".lower(), page.lower())
        step1 = [("id", "CASE-T1"), ("age", "4"), ("age_unit", "months"), ("sex", "male"), ("country", "Kenya"),
                 ("consanguinity", "unknown"), ("hiv", "unknown"), ("malnutrition", "unknown"), ("case_step", "1"),
                 ("feature", "failure_to_thrive"), ("feature", "persistent_thrush"), ("available", "fbc"),
                 ("step_date", "2026-01-05"), ("treatment", "antifungal"), ("treatment_date", "2026-01-05"),
                 ("treatment_status", "started"), ("treatment", ""), ("treatment_date", ""), ("treatment_status", "started")]
        status, url, body = self.post_to("/case", step1)
        self.assertEqual(status, 200)
        self.assertIn("case=CASE-T1", url)
        run1 = url.split("/run/")[1].split("?")[0]
        r1 = json.loads((self.runs / run1 / "result.json").read_text())
        self.assertIn("fl_subsets", [o["id"] for o in r1["first_line"]])  # infant with SCID signs: subsets in parallel
        self.assertIn("Go to step 2", body)
        self.assertIn(f"src='/files/{run1}/step_report.html'", body)  # a case step opens on its step report
        status, full = self.get(f"/run/{run1}?case=CASE-T1&view=full")
        self.assertIn(f"src='/files/{run1}/report.html'", full)
        status, page_fr = self.get(f"/run/{run1}?case=CASE-T1&lang=fr")
        self.assertIn(f"src='/files/{run1}/step_report.fr.html'", page_fr)
        status, _ = self.get(f"/files/{run1}/step_report.ar.html")
        self.assertEqual(status, 200)
        # Step 2 carries step 1 in hidden fields and asks for the first results only
        status, page = self.get("/case?id=CASE-T1&step=2")
        hidden = self.hidden_fields(page)
        self.assertIn(("feature", "failure_to_thrive"), hidden)
        self.assertIn(("age", "4"), hidden)
        self.assertIn("name='albumin'", page)
        self.assertIn("<option value='antifungal' selected>", page)  # the treatment log is shown at every step
        self.assertIn("name='step_date'", page)
        self.assertNotIn("type='checkbox' name='feature'", page)  # signs are not asked again
        step2 = hidden + [("lab_ALC", "800"), ("unit_ALC", "cells/µL"), ("hiv_test", "negative"),
                          ("albumin", "normal"), ("urine_protein", "negative"), ("step_date", "2026-01-09"),
                          ("treatment", "antifungal"), ("treatment_date", "2026-01-05"), ("treatment_status", "started"),
                          ("treatment", "transfusion"), ("treatment_date", "2026-01-08"), ("treatment_status", "given")]
        step2 = [(k, v) for k, v in step2 if k != "case_step"] + [("case_step", "2")]
        status, url, body = self.post_to("/case", step2)
        self.assertEqual(status, 200)
        self.assertIn("Urgent: refer now", body)  # urgent at step 2: the letter is offered straight away
        run2 = url.split("/run/")[1].split("?")[0]
        r2 = json.loads((self.runs / run2 / "result.json").read_text())
        self.assertEqual(r2["urgency"], "urgent")
        self.assertEqual(r2["patient"]["step"], 2)
        self.assertEqual(r2["previous_step"], 1)  # compared with step 1
        self.assertIn({"kind": "urgency", "from": r1["urgency"], "to": "urgent"}, r2["changes"])
        self.assertEqual(r2["gate"]["status"], "refer")
        self.assertTrue((self.runs / run2 / "previous_result.json").exists())
        self.assertEqual([(t["step"], t["date"]) for t in r2["timeline"]], [(1, "2026-01-05"), (2, "2026-01-09")])
        self.assertEqual([t["treatment"] for t in r2["patient"]["treatments"]], ["antifungal", "transfusion"])
        self.assertIn("BSH2020", r2["sources"])  # transfusion in a child with low lymphocytes: irradiated blood
        self.assertIn("Given: Blood transfusion", (self.runs / run2 / "referral_letter.html").read_text())
        self.assertNotIn("HIV test, to exclude acquired immunodeficiency", [t["test"] for t in r2["next_tests"]])
        case = json.loads((self.runs / "cases" / "CASE-T1.json").read_text())
        self.assertEqual([v["step"] for v in case["visits"]], [1, 2])
        self.assertEqual(case["values"]["features"], ["failure_to_thrive", "persistent_thrush"])
        self.assertEqual(case["values"]["step_dates"], {"1": "2026-01-05", "2": "2026-01-09"})
        status, page = self.get("/cases")
        self.assertIn("CASE-T1", page)

    def test_diagnostic_delay_summary(self):
        base = [("age", "2"), ("age_unit", "months"), ("sex", "female"), ("consanguinity", "yes"), ("hiv", "unexposed"),
                ("malnutrition", "unknown"), ("feature", "failure_to_thrive"), ("feature", "persistent_thrush"),
                ("feature", "chronic_diarrhoea")]
        self.post_to("/case", [("id", "DELAY-1"), ("case_step", "1"), ("step_date", "2026-01-01")] + base)
        self.post_to("/case", [("id", "DELAY-1"), ("case_step", "2"), ("step_date", "2026-01-11"),
                               ("referred_date", "2026-01-14"), ("lab_ALC", "0.5"), ("unit_ALC", "10^9/L")] + base)
        self.post_to("/case", [("id", "DELAY-1"), ("case_step", "4"), ("step_date", "2026-02-20"),
                               ("referred_date", "2026-01-14"), ("lab_ALC", "0.5"), ("unit_ALC", "10^9/L"),
                               ("gene", "RAG1"), ("classification", "pathogenic"), ("zygosity", "homozygous")] + base)
        self.post_to("/case", [("id", "DELAY-2"), ("case_step", "1"), ("step_date", "2026-01-05"), ("age", "30"),
                               ("age_unit", "months"), ("feature", "recurrent_otitis")])
        rows = {r["study_code"]: r for r in app.case_delays(self.runs)}
        d1 = rows["DELAY-1"]
        self.assertEqual((d1["first_visit"], d1["referral_advised"], d1["referred"]), ("2026-01-01", "2026-01-01", "2026-01-14"))
        self.assertEqual((d1["days_to_referral_advice"], d1["days_advice_to_referral"], d1["days_to_referral"]), (0, 13, 13))
        # an infant with a SCID picture is told to refer at the first visit, before any result
        self.assertEqual((d1["genetic_diagnosis"], d1["days_to_genetic_diagnosis"]), ("2026-02-20", 50))
        self.assertEqual(d1["age_at_referral_advice_months"], 2.0)
        self.assertTrue(d1["scid_picture"])
        self.assertIsNone(rows["DELAY-2"]["referral_advised"])
        m = app.delay_medians([rows["DELAY-1"], rows["DELAY-2"]])  # other tests share this folder
        self.assertEqual(m["days_to_referral_advice"], {"n": 1, "median": 0})
        self.assertEqual((m["scid_advised"], m["scid_advised_by_3_months"]), (1, 1))
        status, page = self.get("/summary")
        self.assertEqual(status, 200)
        self.assertIn("DELAY-1", page)
        status, csv_text = self.get("/summary.csv")
        self.assertTrue(csv_text.startswith("study_code,age_first_visit_months"))
        self.assertIn("DELAY-1,2.0,2026-01-01,2026-01-01,0,2.0,2026-01-14,13,13,2026-02-20,50,True,4,urgent", csv_text)
        r = json.loads(next((self.runs / v["run"] / "result.json") for v in
                            json.loads((self.runs / "cases" / "DELAY-1.json").read_text())["visits"] if v["step"] == 2).read_text())
        self.assertEqual(r["patient"]["referred_date"], "2026-01-14")

    def test_a_case_needs_a_safe_study_code(self):
        status, page = self.get("/case?id=Jane%20Doe")
        self.assertEqual(status, 400)
        status, _, page = self.post_to("/case", [("id", "../x"), ("age", "4"), ("case_step", "1")])
        self.assertEqual(status, 400)
        self.assertFalse((self.runs / "x.json").exists())

    def test_every_sign_is_on_the_form_once(self):
        ids = [i for _, g in app.GROUPS for i in g]
        self.assertEqual(len(ids), len(set(ids)))
        self.assertEqual(set(ids), {r["feature_id"] for r in nav.read_csv("features.csv")})

    def test_each_demo_through_the_form_matches_the_command_line(self):
        for demo in sorted(nav.DEMOS):
            status, url, _ = self.post(form_fields(app.demo_values(demo)))
            self.assertEqual(status, 200, demo)
            run = url.rsplit("/", 1)[1]
            via_form = json.loads((self.runs / run / "result.json").read_text())
            out = Path(tempfile.mkdtemp())
            nav.main(["--demo", demo, "--output", str(out)])
            via_cli = json.loads((out / "result.json").read_text())
            for key in ("urgency", "suspected", "alerts", "next_tests", "gene_panel"):
                self.assertEqual(via_form[key], via_cli[key], f"{demo}: {key}")
            self.assertEqual([c["gene"] for c in via_form["candidates"]], [c["gene"] for c in via_cli["candidates"]])
            for f in ("patient.yaml", "report.html", "report.fr.html", "report.ar.html", "reproducibility/checksums.sha256"):
                self.assertTrue((self.runs / run / f).exists(), f)

    def test_wrong_unit_is_refused_not_scored(self):
        v = app.demo_values("scid")
        v["labs"] = {"ALC": ("850", "10^9/L")}
        status, url, _ = self.post(form_fields(v))
        r = json.loads((self.runs / url.rsplit("/", 1)[1] / "result.json").read_text())
        self.assertNotIn("ALC", [f["analyte"] for f in r["lab_flags"]])
        self.assertTrue(any("not a plausible value" in w for w in r["warnings"]))

    def test_age_in_years_and_no_signs(self):
        status, url, _ = self.post([("age", "3"), ("age_unit", "years"), ("consanguinity", "unknown")])
        self.assertEqual(status, 200)
        r = json.loads((self.runs / url.rsplit("/", 1)[1] / "result.json").read_text())
        self.assertEqual(r["patient"]["age_months"], 36)
        self.assertEqual(r["urgency"], "none")

    def test_missing_age_shows_an_error_on_the_form(self):
        status, _, body = self.post([("age", ""), ("feature", "recurrent_otitis")])
        self.assertEqual(status, 400)
        self.assertIn("age", body)

    def test_genetic_result_from_the_form(self):
        fields = form_fields(app.demo_values("scid")) + [("gene", "RAG1"), ("classification", "pathogenic"),
                                                         ("zygosity", "homozygous"), ("gene", ""), ("classification", ""),
                                                         ("zygosity", "")]
        status, url, _ = self.post(fields)
        r = json.loads((self.runs / url.rsplit("/", 1)[1] / "result.json").read_text())
        self.assertEqual(r["genetic_followup"]["outcome"], "confirmed")
        self.assertTrue((self.runs / url.rsplit("/", 1)[1] / "genetic_result.csv").exists())
        status, _, body = self.post(form_fields(app.demo_values("scid")) + [("gene", "RAG1"), ("classification", "maybe"),
                                                                             ("zygosity", "homozygous")])
        self.assertEqual(status, 400)

    def test_only_report_files_are_served(self):
        for path in ("/files/x/../../iei_app.py", "/files/abc/patient.yaml", "/etc/passwd"):
            try:
                urlopen(self.base + path)
                self.fail(path)
            except Exception as e:
                self.assertEqual(e.code, 404, path)


if __name__ == "__main__":
    unittest.main()


class TestSignGroups(unittest.TestCase):
    def test_groups_with_ticked_signs_open_with_a_count_and_the_rest_stay_closed(self):
        page = app.form_page(app.demo_values("scid")).decode("utf-8")
        self.assertIn("<details class='grp' open><summary>Infections <span class='cnt'>(2 ticked)</span>", page)
        self.assertIn("<details class='grp'><summary>Birth, skin, hair and body <span class='cnt'></span>", page)
        self.assertIn("id='signsearch'", page)
        self.assertEqual(page.count("<details class='grp'"), len(app.GROUPS))

    def test_lymphocyte_subsets_have_fields_and_load_from_the_demo(self):
        page = app.form_page(app.demo_values("scid")).decode("utf-8")
        self.assertIn("Lymphocyte subsets by flow cytometry", page)
        for code, value in (("CD3", "30"), ("CD19", "10"), ("NK", "760")):
            self.assertIn(f"name='lab_{code}' value='{value}'", page)

    def test_context_and_available_tests_load_from_the_demo(self):
        page = app.form_page(app.demo_values("scid")).decode("utf-8")
        self.assertIn("<option value='unexposed' selected>", page)
        self.assertIn("<option value='moderate' selected>", page)
        self.assertIn("name='available' value='flow' checked", page)
        self.assertIn("name='available' value='genetic'>", page)

    def test_fever_group_sits_under_infections_in_the_left_column(self):
        page = app.form_page().decode("utf-8")
        left = page.split("<div class='cols'><div>", 1)[1].split("</div><div>", 1)[0]
        self.assertLess(left.index("Infections"), left.index("Fever, inflammation, autoimmunity and blood"))
        self.assertNotIn("Growth, gut and family", left)

    def test_blank_form_has_every_group_closed(self):
        page = app.form_page().decode("utf-8")
        self.assertNotIn("<details class='grp' open>", page)
