"""Tests for the browser form (iei_app.py): it must give exactly the command-line result."""
import json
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
