"""Tests for iei-navigator. Run with `python -m pytest tests/` or `python -m unittest discover tests`."""
import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL))
import iei_navigator as nav  # noqa: E402


def run_demo(name):
    out = Path(tempfile.mkdtemp())
    assert nav.main(["--demo", name, "--output", str(out)]) == 0
    return out, json.loads((out / "result.json").read_text())


def write(tmp, name, text):
    p = Path(tmp) / name
    p.write_text(text)
    return p


class TestOutputContract(unittest.TestCase):
    def test_demo_writes_every_documented_file(self):
        out, _ = run_demo("scid")
        for rel in ["report.md", "report.html", "result.json", "tables/gene_panel.tsv", "tables/candidates.tsv",
                    "reproducibility/commands.sh", "reproducibility/environment.yml",
                    "reproducibility/checksums.sha256", "reproducibility/inputs.sha256", "tables/roh.tsv"]:
            self.assertTrue((out / rel).exists(), rel)
        self.assertIn("not a medical device", (out / "report.md").read_text())


class TestDemoCases(unittest.TestCase):
    def test_scid_infant_is_urgent_with_t_cell_alerts(self):
        _, r = run_demo("scid")
        self.assertEqual(r["urgency"], "urgent")
        self.assertEqual(r["suspected"][0]["category"], "scid_cid")
        text = " ".join(a["alert"] for a in r["alerts"])
        self.assertIn("no live vaccines", text)
        self.assertIn("irradiated", text)
        self.assertEqual(r["candidates"][0]["gene"], "RAG1")

    def test_variant_above_5_percent_is_benign_by_frequency_and_listed_last(self):
        _, r = run_demo("scid")
        dcl = next(c for c in r["candidates"] if c["gene"] == "DCLRE1C")
        self.assertTrue(dcl["benign_by_frequency"])
        self.assertIn("ACMG BA1", dcl["why"])
        self.assertIn("ClinVar: benign", dcl["why"])
        self.assertEqual(r["candidates"][-1]["gene"], "DCLRE1C")

    def test_variant_reasons_start_with_the_kind_of_change(self):
        _, r = run_demo("scid")
        rag1 = r["candidates"][0]
        self.assertEqual(rag1["gene"], "RAG1")
        self.assertTrue(rag1["why"].startswith("high-impact change"))

    def test_scid_tests_include_trec_and_maternal_engraftment_with_their_source(self):
        _, r = run_demo("scid")
        tests = [t["test"] for t in r["next_tests"]]
        for want in ("TREC count", "Maternal T cells"):
            match = [t for t in tests if t.startswith(want)]
            self.assertEqual(len(match), 1, want)
            self.assertEqual(nav.TEST_SOURCES[match[0]], "DVORAK2023")

    def test_every_lab_value_has_its_age_reference_in_the_report(self):
        out, r = run_demo("scid")
        rows = {x["test"]: x for x in r["lab_results"]}
        self.assertEqual(list(rows), ["ALC", "ANC", "PLT", "HB", "IgG", "IgA", "IgM", "CD3", "CD4", "CD8", "CD19", "NK"])
        self.assertEqual((rows["ALC"]["low"], rows["ALC"]["high"], rows["ALC"]["flag"]), (3.9, 9.0, "below 10th centile"))
        self.assertEqual((rows["IgG"]["low"], rows["IgG"]["flag"], rows["IgG"]["source"]), (1.97, "low", "PIZA2026"))
        self.assertEqual(rows["HB"]["source"], "HLH2004")  # 5 months: WHO sets no cut-off under 6 months
        md = (out / "report.md").read_text()
        self.assertIn("## Blood results", md)
        self.assertIn("3.9–9.0 (10th–90th centile)", md)

    def test_subsets_show_in_cells_per_microlitre_and_give_the_scid_pattern(self):
        out, r = run_demo("scid")
        rows = {x["test"]: x for x in r["lab_results"]}
        self.assertEqual((rows["CD3"]["value"], rows["CD3"]["unit"], rows["CD3"]["low"]), (30, "cells/µL", 2500))
        self.assertIn("cd3_typical_scid", [f["rule"] for f in r["lab_flags"]])
        self.assertEqual(r["lymphocyte_pattern"]["pattern"], "T−B−NK+")
        self.assertIn("RAG1", r["lymphocyte_pattern"]["genes"])
        tests = [t["test"] for t in r["next_tests"]]
        self.assertNotIn("Lymphocyte subsets by flow cytometry: CD3, CD4, CD8, CD19, CD16/56", tests)
        self.assertNotIn("B-cell count (CD19)", tests)
        self.assertIn("## Lymphocyte pattern", (out / "report.md").read_text())

    def test_each_b_and_nk_combination_maps_to_its_iuis_genes(self):
        p = {"age_months": 4, "sex": "male", "features": []}
        cases = [(0.01, 0.01, "T−B−NK−", "ADA"), (0.01, 0.5, "T−B−NK+", "RAG1"),
                 (1.0, 0.01, "T−B+NK−", "IL2RG"), (1.0, 0.5, "T−B+NK+", "IL7R")]
        for b, nk, pattern, gene in cases:
            labs = {"CD3": 0.02, "CD19": b, "NK": nk}
            got = nav.lymphocyte_pattern(p, labs, [{"analyte": "CD3"}])
            self.assertEqual(got["pattern"], pattern)
            self.assertIn(gene, got["genes"])
        self.assertIsNone(nav.lymphocyte_pattern(p, {"CD3": 0.02, "CD19": 0.01}, [{"analyte": "CD3"}]))  # NK not measured
        self.assertIsNone(nav.lymphocyte_pattern(p, {"CD3": 3.0, "CD19": 0.01, "NK": 0.01}, []))  # T cells not low

    def test_low_cd3_lifts_the_cap_of_a_normal_lymphocyte_count(self):
        d = Path(tempfile.mkdtemp())
        (d / "p.yaml").write_text("id: T\nage_months: 4\nfeatures:\n  - failure_to_thrive\n  - persistent_thrush\n"
                                  "  - chronic_diarrhoea\n  - sibling_infant_death\n", encoding="utf-8")
        (d / "l.csv").write_text("test,value,unit\nALC,4500,cells/uL\nCD3,40,cells/uL\n", encoding="utf-8")
        r = nav.run(d / "p.yaml", d / "l.csv", None, d / "out", [])
        self.assertEqual(r["urgency"], "urgent")
        self.assertIn("Refer now to paediatric immunology", " ".join(a["alert"] for a in r["alerts"]))
        self.assertEqual(r["suspected"][0]["category"], "scid_cid")

    def _ctx_case(self, extra, labs="ALC,1200,cells/uL\nIgG,1.5,g/L\n"):
        d = Path(tempfile.mkdtemp())
        (d / "p.yaml").write_text("id: T\nage_months: 4\n" + extra + "features:\n  - failure_to_thrive\n"
                                  "  - persistent_thrush\n  - chronic_diarrhoea\n  - sibling_infant_death\n", encoding="utf-8")
        (d / "l.csv").write_text("test,value,unit\n" + labs, encoding="utf-8")
        return nav.run(d / "p.yaml", d / "l.csv" if labs else None, None, d / "out", []), d / "out"

    def test_hiv_infection_caps_scid_keeps_alerts_and_drops_hiv_test_and_hla(self):
        r, out = self._ctx_case("hiv: infected\n")
        scid = next(x for x in r["suspected"] if x["category"] == "scid_cid")
        self.assertEqual(scid["level"], "possible")
        self.assertIn("Give no live vaccines", " ".join(a["alert"] for a in r["alerts"]))
        tests = [t["test"] for t in r["next_tests"]]
        self.assertNotIn("HIV test, to exclude acquired immunodeficiency", tests)
        self.assertNotIn("scid_hla", [c["id"] for c in r["interim_care"]])
        self.assertIn("Child has HIV infection", (out / "report.md").read_text())
        base, _ = self._ctx_case("")
        self.assertEqual(next(x for x in base["suspected"] if x["category"] == "scid_cid")["level"], "strong")

    def test_heu_and_malnutrition_add_sourced_notes_without_changing_scores(self):
        base, _ = self._ctx_case("")
        r, _ = self._ctx_case("hiv: exposed_uninfected\nmalnutrition: severe\n")
        self.assertEqual([(x["category"], x["score"], x["level"]) for x in r["suspected"]],
                         [(x["category"], x["score"], x["level"]) for x in base["suspected"]])
        srcs = " ".join(n["source"] for n in r["notes"])
        self.assertIn("ABURAYA2016", srcs)
        self.assertIn("RYTTER2014", srcs)
        vacc = [t for t in r["next_tests"] if t["test"].startswith("Antibody response to vaccines")]
        self.assertTrue(vacc and "severe malnutrition" in vacc[0]["caveat"])

    def test_step_one_orders_first_line_tests_and_hides_the_later_list(self):
        r, out = self._ctx_case("step: 1\n", labs="")
        ids = [o["id"] for o in r["first_line"]]
        self.assertEqual(ids[:2], ["fl_fbc", "fl_ig"])
        self.assertIn("fl_subsets", ids)  # infant with SCID signs
        self.assertIn("fl_stool", ids)  # chronic diarrhoea
        md = (out / "report.md").read_text()
        self.assertIn("## Order now (first visit)", md)
        self.assertNotIn("## Next tests", md)
        r2, _ = self._ctx_case("step: 1\nhiv_test: negative\n", labs="ALC,4500,cells/uL\n")
        self.assertNotIn("fl_hiv", [o["id"] for o in r2["first_line"]])
        self.assertNotIn("fl_fbc", [o["id"] for o in r2["first_line"]])  # already done

    def test_protein_loss_or_medicines_keep_low_igg_from_counting_as_antibody_deficiency(self):
        d = Path(tempfile.mkdtemp())
        base = ("age_months: 30\nfeatures:\n  - recurrent_otitis\n  - recurrent_pneumonia\n  - recurrent_sinusitis\n"
                "  - antibiotics_no_effect\n")
        (d / "l.csv").write_text("test,value,unit\nIgG,2.0,g/L\nIgA,0.3,g/L\nIgM,0.5,g/L\n", encoding="utf-8")
        level = {}
        for name, extra in (("plain", ""), ("protein", "albumin: low\n"), ("urine", "urine_protein: 3+\n"),
                            ("trace", "urine_protein: trace\n"), ("meds", "medicines: [steroids]\n")):
            (d / "p.yaml").write_text(extra + base, encoding="utf-8")
            r = nav.run(d / "p.yaml", d / "l.csv", None, d / name, [])
            level[name] = next(x["level"] for x in r["suspected"] if x["category"] == "antibody")
            if name == "plain":
                self.assertIn(nav.PROTEIN_LOSS_TEST, [t["test"] for t in r["next_tests"]])
            if name == "protein":
                self.assertIn("ESID2012", " ".join(n["source"] for n in r["notes"]))
        self.assertEqual(level, {"plain": "strong", "protein": "possible", "urine": "possible", "trace": "strong",
                                 "meds": "possible"})

    def test_a_positive_hiv_test_counts_as_hiv_infection(self):
        d = Path(tempfile.mkdtemp())
        (d / "p.yaml").write_text("age_months: 4\nhiv_test: positive\n", encoding="utf-8")
        self.assertEqual(nav.load_patient(d / "p.yaml")["hiv"], "infected")
        for bad in ("albumin: high\n", "urine_protein: 4+\n", "medicines: [aspirin]\n", "step: 7\n"):
            (d / "p.yaml").write_text("age_months: 4\n" + bad, encoding="utf-8")
            with self.assertRaises(ValueError):
                nav.load_patient(d / "p.yaml")

    def _step(self, d, name, step, feats, labs="", prev=None, gene=None):
        (d / f"{name}.yaml").write_text(f"age_months: {feats[0]}\nstep: {step}\nhiv_test: negative\nfeatures:\n"
                                        + "".join(f"  - {f}\n" for f in feats[1:]), encoding="utf-8")
        lp = None
        if labs:
            lp = d / f"{name}.csv"
            lp.write_text("test,value,unit\n" + labs, encoding="utf-8")
        gp = None
        if gene:
            gp = d / f"{name}_g.csv"
            gp.write_text("gene,classification,zygosity\n" + gene + "\n", encoding="utf-8")
        return nav.run(d / f"{name}.yaml", lp, None, d / name, [], (), gp, d / prev / "result.json" if prev else None)

    def test_each_step_ends_with_one_gate(self):
        d = Path(tempfile.mkdtemp())
        ab = [30, "recurrent_otitis", "recurrent_pneumonia", "recurrent_sinusitis", "antibiotics_no_effect"]
        scid = [4, "failure_to_thrive", "persistent_thrush", "chronic_diarrhoea"]
        key = lambda r: r["gate"]["key"]
        self.assertEqual(key(self._step(d, "s1", 1, scid)), "refer")  # SCID picture in an infant: refer at the first visit
        self.assertEqual(key(self._step(d, "a1", 1, ab)), "wait1")
        self.assertEqual(key(self._step(d, "w2", 2, ab)), "wait2")
        self.assertEqual(key(self._step(d, "g2", 2, ab, "ALC,3.0,10^9/L\nIgG,2.0,g/L\nIgA,0.3,g/L\nIgM,0.5,g/L\n")), "go2")
        self.assertEqual(key(self._step(d, "n2", 2, [30, "recurrent_otitis"], "ALC,3.0,10^9/L\nIgG,8,g/L\n")), "stop2")
        self.assertEqual(key(self._step(d, "u2", 2, scid, "ALC,0.8,10^9/L\n")), "refer")
        self.assertEqual(key(self._step(d, "w3", 3, ab, "IgG,2.0,g/L\n")), "wait3")
        self.assertEqual(key(self._step(d, "g3", 3, [30, "recurrent_otitis", "recurrent_pneumonia"],
                                        "ALC,2.0,10^9/L\nCD3,800,cells/uL\nCD19,500,cells/uL\nNK,300,cells/uL\n")), "go3")
        self.assertEqual(key(self._step(d, "s3", 3, [30, "recurrent_otitis"],
                                        "ALC,3.0,10^9/L\nCD3,1800,cells/uL\nCD19,600,cells/uL\nNK,300,cells/uL\n")), "stop3")
        sub = "ALC,0.8,10^9/L\nCD3,30,cells/uL\nCD19,10,cells/uL\nNK,700,cells/uL\n"
        self.assertEqual(key(self._step(d, "w4", 4, scid, sub)), "wait4")
        self.assertEqual(key(self._step(d, "d4", 4, scid, sub, gene="RAG1,pathogenic,homozygous")), "done4")
        self.assertEqual(key(self._step(d, "c4", 4, scid, sub, gene="RAG1,uncertain significance,heterozygous")), "check4")
        self._step(d, "b2", 2, ab, "ALC,3.0,10^9/L\nIgG,2.0,g/L\nIgA,0.3,g/L\nIgM,0.5,g/L\n")
        (d / "b2.yaml").write_text("albumin: low\n" + (d / "b2.yaml").read_text(), encoding="utf-8")
        r = nav.run(d / "b2.yaml", d / "b2.csv", None, d / "b2", [])
        self.assertEqual(r["gate"]["key"], "check2")  # low IgG with low albumin: rule out protein loss first
        (d / "plain.yaml").write_text("age_months: 30\n", encoding="utf-8")
        self.assertIsNone(nav.run(d / "plain.yaml", None, None, d / "plain", [])["gate"])  # one-page mode: no gate

    def test_treatment_log_is_checked_and_dated(self):
        d = Path(tempfile.mkdtemp())
        def case(name, body, labs=""):
            (d / f"{name}.yaml").write_text(body, encoding="utf-8")
            lp = None
            if labs:
                lp = d / f"{name}.csv"
                lp.write_text("test,value,unit\n" + labs, encoding="utf-8")
            return nav.run(d / f"{name}.yaml", lp, None, d / name, [])
        for bad in ("  - aspirin 2026-01-01", "  - immunoglobulin 01/02/2026", "  - immunoglobulin 2999-01-01",
                    "  - immunoglobulin 2026-01-01 doubled"):
            (d / "bad.yaml").write_text("age_months: 30\ntreatments:\n" + bad + "\n", encoding="utf-8")
            with self.assertRaises(ValueError):
                nav.load_patient(d / "bad.yaml")
        ab = "age_months: 30\nstep: 2\nstep_date: 2026-03-10\nfeatures:\n  - recurrent_otitis\ntreatments:\n"
        after = case("after", ab + "  - immunoglobulin 2026-03-01 started\n", "IgG,8,g/L\n")
        self.assertEqual(after["gate"]["key"], "check2_ig")  # a normal IgG after IVIG says nothing
        self.assertIn(nav.IG_AFTER_INFUSION, [n["note"] for n in after["notes"]])
        before = case("before", ab + "  - immunoglobulin 2026-03-11 started\n", "IgG,8,g/L\n")
        self.assertNotIn(nav.IG_AFTER_INFUSION, [n["note"] for n in before["notes"]])  # IgG taken the day before
        none = case("none", ab + "  - immunoglobulin 2026-03-01 started\n")
        self.assertIn(nav.IG_NO_BASELINE, [n["note"] for n in none["notes"]])
        scid = case("scid", "age_months: 4\nstep: 2\nstep_date: 2026-03-10\nfeatures:\n  - failure_to_thrive\n"
                    "  - persistent_thrush\ntreatments:\n  - transfusion 2026-03-02 given\n", "ALC,0.8,10^9/L\n")
        self.assertIn(nav.TRANSFUSION_T_CELL, [n["note"] for n in scid["notes"]])
        md = (d / "scid" / "report.md").read_text()
        self.assertIn("| 2026-03-02 | Given: Blood transfusion (red cells or platelets) |", md)
        igrt = next(c for c in after["interim_care"] if c["id"] == "antibody_igrt")
        self.assertEqual(igrt["logged"][0]["treatment"], "immunoglobulin")
        self.assertIn("[In the treatment log: Started: Immunoglobulin replacement (IVIG or SCIG) 2026-03-01]",
                      (d / "after" / "report.md").read_text())
        plain = case("plain", "age_months: 30\nfeatures:\n  - recurrent_otitis\n")
        self.assertIsNone(plain["timeline"])
        self.assertEqual(plain["patient"]["treatments"], [])

    def test_timeline_keeps_earlier_steps_and_redoes_later_ones(self):
        d = Path(tempfile.mkdtemp())
        scid = [4, "failure_to_thrive", "persistent_thrush", "chronic_diarrhoea"]
        self._step(d, "t1", 1, scid)
        self._step(d, "t2", 2, scid, "ALC,0.8,10^9/L\n", prev="t1")
        r3 = self._step(d, "t3", 3, scid, "ALC,0.8,10^9/L\nCD3,30,cells/uL\nCD19,10,cells/uL\nNK,700,cells/uL\n", prev="t2")
        self.assertEqual([t["step"] for t in r3["timeline"]], [1, 2, 3])
        self.assertEqual(r3["timeline"][1]["flagged"], ["ALC"])
        self.assertEqual(r3["timeline"][2]["pattern"], "T−B−NK+")
        (d / "t3.yaml").write_text((d / "t3.yaml").read_text() + "referred_date: 2026-01-02\n", encoding="utf-8")
        ref = nav.run(d / "t3.yaml", d / "t3.csv", None, d / "t3r", [], (), None, d / "t2" / "result.json")
        self.assertIn("| 2026-01-02 | Referred to paediatric immunology |", (d / "t3r" / "report.md").read_text())
        self.assertEqual(ref["patient"]["referred_date"], "2026-01-02")
        redo = self._step(d, "t2b", 2, scid, "ALC,0.9,10^9/L\n", prev="t3")  # step 2 edited after step 3
        self.assertEqual([t["step"] for t in redo["timeline"]], [1, 2])
        letter = (d / "t3" / "referral_letter.html").read_text()
        self.assertIn("Case timeline", letter)
        self.assertIn("Step 3, Immune tests", letter)

    def test_each_step_has_its_own_report(self):
        d = Path(tempfile.mkdtemp())
        scid = [4, "failure_to_thrive", "persistent_thrush", "chronic_diarrhoea"]
        sub = "ALC,0.8,10^9/L\nIgG,1.2,g/L\nCD3,30,cells/uL\nCD19,10,cells/uL\nNK,700,cells/uL\n"
        self._step(d, "v1", 1, scid)
        self._step(d, "v2", 2, scid, "ALC,0.8,10^9/L\nIgG,1.2,g/L\n", prev="v1")
        self._step(d, "v3", 3, scid, sub, prev="v2")
        self._step(d, "v4", 4, scid, sub, prev="v3", gene="RAG1,pathogenic,homozygous")
        page = {n: (d / f"v{n}" / "step_report.html").read_text() for n in (1, 2, 3, 4)}
        self.assertIn("Step 1/4: First visit", page[1])
        self.assertIn("Order now (first visit)", page[1])  # step 1 tells the GP what to order
        self.assertNotIn("Next tests, cheapest first", page[1])
        self.assertIn("Lymphocytes", page[2]); self.assertNotIn("CD3 T cells", page[2])
        self.assertIn("Next tests, cheapest first", page[2])
        self.assertIn("Measures from earlier steps that still apply: 8", page[2])  # not repeated step after step
        self.assertIn("CD3 T cells", page[3]); self.assertIn("T−B−NK+", page[3]); self.assertNotIn("<td>IgG</td>", page[3])
        self.assertIn("After the genetic result", page[4]); self.assertNotIn("Order now", page[4])
        for n in (1, 2, 3, 4):
            self.assertIn('href="report.html"', page[n])  # one click to the whole report
            self.assertNotIn("Gene panel</h2>", page[n])
            self.assertIn('href="step_report.html"', (d / f"v{n}" / "report.html").read_text())
        (d / "plain.yaml").write_text("age_months: 30\nfeatures:\n  - recurrent_otitis\n", encoding="utf-8")
        nav.run(d / "plain.yaml", None, None, d / "plain", [])
        self.assertFalse((d / "plain" / "step_report.html").exists())  # one-page mode keeps one report

    def test_changes_since_the_previous_step_are_listed(self):
        d = Path(tempfile.mkdtemp())
        scid = [4, "failure_to_thrive", "persistent_thrush", "chronic_diarrhoea"]
        self.assertIsNone(self._step(d, "s1", 1, scid)["changes"])
        r2 = self._step(d, "s2", 2, scid, "ALC,0.8,10^9/L\nPLT,300,10^9/L\n", prev="s1")
        kinds = {c["kind"] for c in r2["changes"]}
        self.assertTrue({"urgency", "result", "normal"} <= kinds, kinds)
        self.assertNotIn("alert", kinds)  # the safety alerts were already given at step 1
        self.assertIn({"kind": "urgency", "from": "high", "to": "urgent"}, r2["changes"])
        self.assertEqual(r2["previous_step"], 1)
        r3 = self._step(d, "s3", 3, scid, "ALC,0.8,10^9/L\nPLT,300,10^9/L\nCD3,30,cells/uL\nCD19,10,cells/uL\nNK,700,cells/uL\n", prev="s2")
        self.assertIn({"kind": "pattern", "pattern": "T−B−NK+"}, r3["changes"])
        same = self._step(d, "s3b", 3, scid, "ALC,0.8,10^9/L\nPLT,300,10^9/L\nCD3,30,cells/uL\nCD19,10,cells/uL\nNK,700,cells/uL\n", prev="s3")
        self.assertEqual(same["changes"], [])
        self.assertIn("Nothing new in urgency", (d / "s3b" / "report.md").read_text())
        md = (d / "s2" / "report.md").read_text()
        self.assertIn("## What changed since step 1", md)
        self.assertIn("Urgency: HIGH → URGENT", md)
        self.assertIn("## End of this step: Refer now", md)

    def test_context_values_are_checked(self):
        d = Path(tempfile.mkdtemp())
        for bad in ("hiv: maybe\n", "malnutrition: mild\n", "available: [fbc, mri]\n"):
            (d / "p.yaml").write_text("age_months: 4\n" + bad, encoding="utf-8")
            with self.assertRaises(ValueError):
                nav.load_patient(d / "p.yaml")

    def test_available_tests_mark_where_each_test_is_done(self):
        out, r = run_demo("scid")
        where = {t["test"]: t.get("where") for t in r["next_tests"]}
        self.assertEqual(where["HIV test, to exclude acquired immunodeficiency"], "here")
        self.assertEqual(where["Targeted SCID/CID gene panel (see gene_panel.tsv)"], "send")
        self.assertIn("(send to a reference lab)", (out / "referral_letter.html").read_text())
        r2, _ = self._ctx_case("")
        self.assertTrue(all("where" not in t for t in r2["next_tests"]))  # not given: no marks

    def test_referral_letter_leaves_sender_blank_and_lists_abnormal_results(self):
        out, r = run_demo("scid")
        html_ = (out / "referral_letter.html").read_text()
        self.assertIn("Referral to paediatric immunology", html_)
        self.assertIn("From (clinician, hospital, phone)", html_)
        self.assertIn('<span class="blank"></span>', html_)
        self.assertIn("CD3 T cells", html_)
        self.assertNotIn("Platelets", html_)  # normal results are left out
        self.assertIn("T−B−NK+", html_)

    def test_haemoglobin_reference_follows_who_2024_by_age_and_sex(self):
        cases = [(12, None, 105), (36, None, 110), (96, None, 115), (156, None, 120), (190, "female", 120), (190, "male", 130)]
        for age, sex, low in cases:
            x = nav.lab_results({"age_months": age, "sex": sex}, {"HB": 100.0})[0]
            self.assertEqual((x["low"], x["source"]), (low, "WHO_HB2024"), (age, sex))
            self.assertEqual(x["flag"], "low" if 100 < low else "")

    def test_scid_referral_cites_the_pidtc_transplant_study(self):
        _, r = run_demo("scid")
        alert = next(a for a in r["alerts"] if a["alert"].startswith("Refer now"))
        self.assertIn("94%", alert["alert"])
        self.assertEqual(alert["source"], "PAI2014")

    def test_msmd_child_gets_bacterial_vaccine_alert_not_scid_alerts(self):
        _, r = run_demo("msmd")
        self.assertEqual(r["suspected"][0]["category"], "msmd")
        text = " ".join(a["alert"] for a in r["alerts"])
        self.assertIn("live bacterial vaccines", text)
        self.assertNotIn("irradiated", text)

    def test_msmd_demo_is_not_confused_with_scid(self):
        out, r = run_demo("msmd")
        levels = {s["category"]: s["level"] for s in r["suspected"]}
        self.assertEqual(r["suspected"][0]["category"], "msmd")
        self.assertEqual(levels["scid_cid"], "possible", "normal lymphocytes cap SCID")
        self.assertTrue(any("before MMR" in n["note"] for n in r["notes"]))
        tests = [t["test"] for t in r["next_tests"]]
        self.assertIn("NBT or DHR test for chronic granulomatous disease", tests, "BCG disease can be CGD")
        self.assertIn("Lymphocyte subsets by flow cytometry: CD3, CD4, CD8, CD19, CD16/56", tests)
        self.assertLessEqual(len(r["gene_panel"]), 30, "one focused panel, not merged")
        report = (out / "report.md").read_text()
        self.assertNotIn("strong", report.split("## Suspected")[1].split("##")[0])
        self.assertIn("closest match", report)

    def test_tests_need_their_trigger(self):
        _, r = run_demo("msmd")  # neutrophils normal (3.0), cord separation not ticked
        tests = [t["test"] for t in r["next_tests"]]
        self.assertNotIn("Repeat neutrophil count two or three times over weeks", tests)
        self.assertNotIn("CD18 expression by flow cytometry if cord separation was delayed", tests)
        tmp = Path(tempfile.mkdtemp())
        y = write(tmp, "p.yaml", "age_months: 2\nfeatures:\n  - delayed_cord_separation\n  - deep_abscesses\n")
        labs, _ = nav.load_labs(write(tmp, "l.csv", "test,value,unit\nANC,0.4,10^9/L\n"))
        res = nav.triage(nav.load_patient(y), labs)
        tests = [t["test"] for t in res["next_tests"]]
        self.assertEqual(res["suspected"][0]["category"], "phagocyte")
        self.assertIn("CD18 expression by flow cytometry if cord separation was delayed", tests)
        self.assertIn("Repeat neutrophil count two or three times over weeks", tests)

    def test_hiv_test_comes_first(self):
        for name in ("scid", "msmd", "antibody"):
            _, r = run_demo(name)
            tests = [t["test"] for t in r["next_tests"]]
            hiv = [i for i, x in enumerate(tests) if x.startswith("HIV test")]
            self.assertEqual(hiv, [0], name)

    def test_no_pattern_never_reassures(self):
        tmp = tempfile.mkdtemp()
        out = Path(tmp) / "o"
        nav.main(["--input", str(write(tmp, "p.yaml", "age_months: 30\nfeatures:\n")), "--output", str(out)])
        report = (out / "report.md").read_text()
        self.assertIn("No pattern matched", report)
        self.assertIn("does not rule out", report)
        self.assertNotIn("unlikely", report.lower())

    def test_antibody_child_has_no_scid_alerts_and_danc_note(self):
        _, r = run_demo("antibody")
        self.assertEqual(r["suspected"][0]["category"], "antibody")
        text = " ".join(a["alert"] for a in r["alerts"])
        self.assertNotIn("irradiated", text)
        self.assertIn("oral polio", text)
        self.assertTrue(any("Duffy-null" in n["note"] for n in r["notes"]))
        tests = [t["test"] for t in r["next_tests"]]
        self.assertEqual(len(tests), len(set(tests)), "next tests must not repeat")
        self.assertNotIn("IgG, IgA, IgM against age-specific ranges", tests, "already measured")


class TestRules(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def triage(self, age, features, labs_csv=None):
        y = write(self.tmp, "p.yaml", f"age_months: {age}\nfeatures:\n" + "".join(f"  - {f}\n" for f in features))
        labs, _ = nav.load_labs(write(self.tmp, "l.csv", labs_csv) if labs_csv else None)
        return nav.triage(nav.load_patient(y), labs)

    def test_no_signs_no_labs_is_none(self):
        self.assertEqual(self.triage(6, [])["urgency"], "none")

    def test_two_warning_signs_is_high(self):
        r = self.triage(36, ["recurrent_otitis", "recurrent_sinusitis"])
        self.assertEqual(r["urgency"], "high")
        self.assertEqual(r["warning_signs"], 2)

    def test_infant_lymphocyte_cutoff_and_unit_conversion(self):
        low = self.triage(4, [], "test,value,unit\nALC,2900,cells/uL\n")
        ok = self.triage(4, [], "test,value,unit\nALC,3.1,10^9/L\n")
        self.assertTrue(any(f["rule"] == "alc_infant" for f in low["lab_flags"]))
        self.assertFalse(ok["lab_flags"])

    def test_infant_cutoff_not_applied_after_24_months(self):
        r = self.triage(30, [], "test,value,unit\nALC,2.5,10^9/L\n")
        self.assertFalse(r["lab_flags"])

    def test_only_most_severe_neutropenia_grade_fires(self):
        r = self.triage(24, [], "test,value,unit\nANC,0.3,10^9/L\n")
        anc = [f for f in r["lab_flags"] if f["analyte"] == "ANC"]
        self.assertEqual([f["rule"] for f in anc], ["anc_severe"])
        self.assertEqual(r["urgency"], "urgent")

    def test_igg_mg_dl_converted_and_age_banded(self):
        r = self.triage(12, [], "test,value,unit\nIgG,350,mg/dL\n")  # 3.5 g/L < 3.88 at 12-23 months
        self.assertTrue(any(f["analyte"] == "IgG" for f in r["lab_flags"]))
        r = self.triage(11, [], "test,value,unit\nIgG,350,mg/dL\n")  # 3.5 g/L >= 3.00 at 6-11 months
        self.assertFalse(any(f["analyte"] == "IgG" for f in r["lab_flags"]))

    def test_unknown_feature_is_reported_not_scored(self):
        r = self.triage(6, ["made_up_sign"])
        self.assertEqual(r["unknown_features"], ["made_up_sign"])
        self.assertEqual(r["urgency"], "none")


class TestNewCategories(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def triage(self, age, features, labs_csv=None):
        y = write(self.tmp, "p.yaml", f"age_months: {age}\nfeatures:\n" + "".join(f"  - {f}\n" for f in features))
        labs, _ = nav.load_labs(write(self.tmp, "l.csv", labs_csv) if labs_csv else None)
        return nav.triage(nav.load_patient(y), labs)

    def top(self, r):
        return r["suspected"][0]["category"]

    def alerts(self, r):
        return " ".join(a["alert"] for a in r["alerts"])

    def test_hlh_demo_is_urgent_with_same_day_referral(self):
        _, r = run_demo("hlh")
        self.assertEqual(r["urgency"], "urgent")
        self.assertEqual(self.top(r), "dysregulation")
        self.assertIn("same day", r["alerts"][0]["alert"])
        self.assertTrue(any(f["rule"] == "bicytopenia" for f in r["lab_flags"]))
        self.assertFalse(any("Duffy" in n["note"] for n in r["notes"]), "no DANC note in a sick child")
        self.assertFalse(any("Fanconi" in t["test"] for t in r["next_tests"]))

    def test_hb_g_dl_converted(self):
        r = self.triage(24, [], "test,value,unit\nHB,8.5,g/dL\nPLT,80,10^9/L\n")
        self.assertTrue(any(f["rule"] == "hb_low" for f in r["lab_flags"]))
        self.assertTrue(any(f["rule"] == "bicytopenia" for f in r["lab_flags"]))

    def test_fmf_demo_is_routine_autoinflammatory(self):
        _, r = run_demo("fmf")
        self.assertEqual(r["urgency"], "routine")
        self.assertEqual(self.top(r), "autoinflammatory")
        self.assertIn("MEFV", " ".join(t["test"] for t in r["next_tests"]))
        self.assertIn("MEFV", r["gene_panel"])

    def test_meningococcal_infection_points_to_complement_and_vaccines(self):
        r = self.triage(60, ["neisserial_infection"])
        self.assertEqual(self.top(r), "complement")
        self.assertEqual(r["urgency"], "high")
        self.assertIn("MenACWY", self.alerts(r))
        self.assertIn("does not contraindicate live vaccines", self.alerts(r))

    def test_hsv_encephalitis_points_to_innate(self):
        r = self.triage(18, ["hsv_encephalitis"])
        self.assertEqual(self.top(r), "innate")
        self.assertEqual(r["urgency"], "high")

    def test_asplenia_alert(self):
        r = self.triage(30, ["asplenia"])
        self.assertIn("LAIV", self.alerts(r))

    def test_bone_marrow_failure(self):
        r = self.triage(84, ["pancytopenia", "fanconi_features"])
        self.assertEqual(self.top(r), "bone_marrow_failure")
        self.assertIn("DEB", " ".join(t["test"] for t in r["next_tests"]))

    def test_lad_or_chediak_higashi_blocks_all_live_vaccines(self):
        for f in ("delayed_cord_separation", "partial_albinism"):
            r = self.triage(2, [f])
            self.assertIn("no live vaccines, bacterial or viral", self.alerts(r), f)

    def test_every_category_reachable_from_features(self):
        with (SKILL / "data" / "features.csv").open() as fh:
            rows = list(csv.DictReader(fh))
        for cat in nav.CATEGORIES:
            self.assertTrue(any(int(r[cat]) >= 2 for r in rows), cat)
            self.assertIn(cat, nav.NEXT_TESTS, cat)


class TestInterimCare(unittest.TestCase):
    def ids(self, demo):
        _, r = run_demo(demo)
        return [c["id"] for c in r["interim_care"]]

    def test_scid_gets_isolation_prophylaxis_and_bcg_action(self):
        ids = self.ids("scid")
        for i in ("general_samples", "scid_isolation", "scid_pjp_ig", "scid_bcg", "scid_cmv"):
            self.assertIn(i, ids)
        self.assertLess(ids.index("general_samples"), ids.index("scid_pjp_ig"), "samples before immunoglobulin")

    def test_msmd_does_not_get_scid_measures(self):
        ids = self.ids("msmd")
        self.assertIn("msmd_treat", ids)
        self.assertFalse([i for i in ids if i.startswith("scid_")])

    def test_fmf_gets_colchicine_and_hlh_gets_specialist_treatment(self):
        self.assertIn("fmf_colchicine", self.ids("fmf"))
        self.assertNotIn("general_infections", self.ids("fmf"))
        self.assertIn("hlh_treat", self.ids("hlh"))

    def test_no_doses_are_given(self):
        import re
        for r in nav.read_csv("interim_care.csv") + [dict(r, care_id=r["followup_id"]) for r in nav.read_csv("genetic_followup.csv")]:
            self.assertIsNone(re.search(r"\d+\s*(mg|ml|mcg|µg|units|IU)\b", r["text"], re.I), r["care_id"])

    def test_section_is_in_every_report(self):
        out, _ = run_demo("scid")
        self.assertIn("While waiting for results", (out / "report.md").read_text())
        self.assertIn("En attendant les résultats", nav.Translator("fr")("While waiting for results"))


class TestGeneticFollowup(unittest.TestCase):
    def follow(self, demo, rows, boy=None):
        # The test sets the synthetic child's sex from a flag, so no free-text value is written to disk.
        y, l, _ = nav.DEMOS[demo]
        patient = nav.load_patient(nav.DEMO / y)
        if boy is not None:
            patient["sex"] = "male" if boy else "female"
        labs, _ = nav.load_labs(nav.DEMO / l)
        res = nav.triage(patient, labs)
        f = write(tempfile.mkdtemp(), "r.csv", "gene,classification,zygosity\n" + "\n".join(rows) + "\n")
        variants, _ = nav.load_genetic_result(f)
        g = nav.genetic_followup(patient, res["suspected"], variants)
        return g["outcome"], [a["id"] for a in g["actions"]]

    def test_homozygous_rag1_in_scid_infant_is_confirmed_and_refers_for_transplant(self):
        out, ids = self.follow("scid", ["RAG1,pathogenic,homozygous"])
        self.assertEqual(out, "confirmed")
        self.assertEqual(ids[:2], ["fu_bcg_siblings", "fu_scid_hsct"], "specific steps come first")
        self.assertIn("fu_parents", ids)

    def test_ada_starts_with_enzyme_not_the_generic_transplant_step(self):
        out, ids = self.follow("scid", ["ADA,likely pathogenic,homozygous"])
        self.assertIn("fu_ada", ids)
        self.assertNotIn("fu_scid_hsct", ids)

    def test_one_hit_in_recessive_gene_is_not_a_diagnosis(self):
        out, ids = self.follow("scid", ["RAG1,pathogenic,heterozygous"])
        self.assertEqual(out, "one_hit")
        self.assertIn("fu_onehit_cnv", ids)
        self.assertNotIn("fu_scid_hsct", ids)

    def test_two_heterozygous_rows_count_as_two_hits(self):
        out, _ = self.follow("scid", ["RAG1,pathogenic,heterozygous", "RAG1,likely_pathogenic,heterozygous"])
        self.assertEqual(out, "confirmed")

    def test_x_linked_variant_in_a_girl_is_carrier_in_a_boy_is_confirmed(self):
        self.assertEqual(self.follow("scid", ["IL2RG,pathogenic,heterozygous"], boy=False)[0], "xl_carrier")
        out, ids = self.follow("scid", ["IL2RG,pathogenic,hemizygous"], boy=True)
        self.assertEqual(out, "confirmed")
        self.assertIn("fu_xl_mother", ids)

    def test_gene_that_does_not_fit_the_picture_is_flagged(self):
        self.assertEqual(self.follow("scid", ["MEFV,pathogenic,homozygous"])[0], "mismatch")

    def test_vus_negative_and_unknown_gene(self):
        out, ids = self.follow("msmd", ["IL12RB1,uncertain significance,homozygous"])
        self.assertEqual(out, "vus")
        self.assertIn("fu_vus_noact", ids)
        out, ids = self.follow("antibody", ["none,negative,"])
        self.assertEqual(out, "negative")
        self.assertIn("fu_neg_exclude", ids)
        self.assertEqual(self.follow("scid", ["NOTAGENE1,pathogenic,homozygous"])[0], "not_iuis")

    def test_ifngr_gets_its_own_step_not_the_generic_msmd_one(self):
        _, ids = self.follow("msmd", ["IFNGR1,pathogenic,homozygous"])
        self.assertIn("fu_ifngr", ids)
        self.assertNotIn("fu_msmd", ids)

    def test_unreadable_row_stops_the_run_instead_of_becoming_negative(self):
        tmp = tempfile.mkdtemp()
        for text in ("gene,classification,zygosity\nRAG1,pathogenic,banana\n", "gene,classification,zygosity\nRAG1,bad,homozygous\n",
                     "gene,classification,zygosity\n"):
            f = write(tmp, "r.csv", text)
            self.assertEqual(nav.main(["--demo", "scid", "--genetic-result", str(f), "--output", tmp + "/o"]), 1, text)

    def test_demo_result_appears_in_every_report_language(self):
        out = Path(tempfile.mkdtemp())
        nav.main(["--demo", "scid", "--genetic-result", str(nav.DEMO / "synthetic_scid_infant_result.csv"),
                  "--lang", "fr,ar", "--output", str(out)])
        r = json.loads((out / "result.json").read_text())
        self.assertEqual(r["genetic_followup"]["outcome"], "confirmed")
        self.assertEqual(r["untranslated"] if "untranslated" in r else {}, {})
        self.assertIn("After the genetic result", (out / "report.md").read_text())
        self.assertIn("Après le résultat génétique", (out / "report.fr.md").read_text())
        self.assertIn("بعد النتيجة الوراثية", (out / "report.ar.md").read_text())


class TestTreatmentAfterResult(unittest.TestCase):
    def follow(self, feats, age, row, boy=True):
        y = write(tempfile.mkdtemp(), "p.yaml", f"age_months: {age}\nfeatures:\n" + "".join(f"  - {f}\n" for f in feats))
        patient = nav.load_patient(y)
        patient["sex"] = "male" if boy else "female"  # set in memory, never written to disk
        f = write(tempfile.mkdtemp(), "r.csv", "gene,classification,zygosity\n" + row + "\n")
        g = nav.genetic_followup(patient, nav.triage(patient, {})["suspected"], nav.load_genetic_result(f)[0])
        return g["outcome"], [a["id"] for a in g["actions"]]

    def test_hereditary_angioedema_gets_hae_care_not_meningococcal_advice(self):
        out, ids = self.follow(["angioedema_no_hives"], 60, "SERPING1,pathogenic,heterozygous")
        self.assertEqual(out, "confirmed")
        self.assertIn("fu_hae", ids)
        self.assertNotIn("fu_complement", ids)

    def test_targeted_treatments_by_gene(self):
        cases = [(["periodic_fever", "neonatal_rash_fever"], 24, "NLRP3,pathogenic,heterozygous", "fu_il1"),
                 (["chronic_mucocutaneous_candidiasis"], 60, "STAT1,pathogenic,heterozygous", "fu_stat_gof"),
                 (["lymphoproliferation_cytopenias"], 60, "FAS,pathogenic,heterozygous", "fu_alps"),
                 (["early_stroke_vasculitis"], 60, "ADA2,pathogenic,homozygous", "fu_dada2"),
                 (["eczema_low_platelets", "recurrent_otitis"], 12, "WAS,pathogenic,hemizygous", "fu_was")]
        for feats, age, row, want in cases:
            out, ids = self.follow(feats, age, row)
            self.assertEqual(out, "confirmed", row)
            self.assertIn(want, ids, row)

    def test_access_note_follows_the_treatment_it_refers_to(self):
        _, ids = self.follow(["periodic_fever", "neonatal_rash_fever"], 24, "NLRP3,pathogenic,heterozygous")
        self.assertLess(ids.index("fu_il1"), ids.index("fu_access"))

    def test_transplant_genes_skip_the_generic_scid_step(self):
        _, ids = self.follow(["severe_viral_infection", "failure_to_thrive", "extensive_warts"], 36, "DOCK8,pathogenic,homozygous")
        self.assertIn("fu_dock8", ids)
        self.assertNotIn("fu_scid_hsct", ids)


class TestCbcCutoffs(unittest.TestCase):
    def flags(self, age, labs):
        y = write(tempfile.mkdtemp(), "p.yaml", f"age_months: {age}\nfeatures:\n")
        lab, _ = nav.load_labs(write(tempfile.mkdtemp(), "l.csv", "test,value,unit\n" + labs))
        return [f["rule"] for f in nav.triage(nav.load_patient(y), lab)["lab_flags"]]

    def test_newborn_haemoglobin_uses_the_hlh2004_neonatal_cut_off(self):
        self.assertIn("hb_neonate", self.flags(0, "HB,95,g/L\n"))
        self.assertNotIn("hb_low", self.flags(2, "HB,95,g/L\n"))
        self.assertIn("bicytopenia", self.flags(0, "HB,95,g/L\nPLT,80,10^9/L\n"))
        self.assertNotIn("bicytopenia", self.flags(2, "HB,95,g/L\nPLT,80,10^9/L\n"))

    def test_infant_neutrophils_of_1_2_are_normal_but_not_at_3_years(self):
        self.assertNotIn("anc_mild", self.flags(6, "ANC,1.2,10^9/L\n"))
        self.assertIn("anc_mild", self.flags(36, "ANC,1.2,10^9/L\n"))

    def test_platelets_follow_the_abpath_lower_limit_of_140(self):
        self.assertNotIn("plt_low", self.flags(24, "PLT,145,10^9/L\n"))
        self.assertIn("plt_low", self.flags(24, "PLT,135,10^9/L\n"))


class TestReferenceData(unittest.TestCase):
    def test_every_source_id_is_documented(self):
        documented = (SKILL / "data" / "sources.md").read_text()
        ids = set()
        for name in ("features.csv", "lab_rules.csv", "ig_reference.csv", "interim_care.csv", "genetic_followup.csv"):
            with (SKILL / "data" / name).open() as fh:
                for row in csv.DictReader(fh):
                    ids.update(row["source_id"].split(";"))
        for sid in ids:
            self.assertIn(f"| {sid} |", documented, sid)

    def test_gene_inheritance_codes_are_valid(self):
        for g in nav.read_genes():
            self.assertTrue(set(g["inheritance"].split(";")) <= {"AR", "AD", "XL", "NR"}, g["gene"])
            self.assertIn(g["category"], nav.CATEGORIES)

    def test_full_iuis_list_is_built_from_the_transcription(self):
        sys.path.insert(0, str(SKILL / "data"))
        import build_gene_list as b
        built = b.build()
        on_disk = nav.read_genes()
        self.assertEqual([r["gene"] for r in built], [r["gene"] for r in on_disk], "rerun data/build_gene_list.py")
        raw = [l.split("|") for l in (SKILL / "data" / "iuis2024_raw.psv").read_text().splitlines()
               if l.strip() and not l.startswith("#")]
        per_table = {}
        for r in raw:
            per_table[r[0]] = per_table.get(r[0], 0) + 1
        # row totals printed in the paper for tables 1, 3, 4, 5, 8 and 9
        for t, n in {"1": 73, "3": 48, "4": 72, "5": 45, "8": 36, "9": 47}.items():
            self.assertEqual(per_table[t], n, f"table {t}")
        self.assertGreaterEqual(len({r["gene"] for r in on_disk}), 500)

    def test_known_iuis_placements(self):
        idx = nav.gene_index()
        cats = lambda g: {r["category"] for r in idx[g]}
        self.assertIn("scid_cid", cats("RAG1"))
        self.assertIn("syndromic_cid", cats("PNP"))
        self.assertIn("scid_cid", cats("ICOS"))
        self.assertEqual(next(r for r in idx["STAT1"] if r["category"] == "msmd")["inheritance"], "AD")
        self.assertEqual(idx["BTK"][0]["inheritance"], "XL")

    def test_old_symbols_resolve_to_current_hgnc(self):
        idx = nav.gene_index()
        for old, new in {"TMEM173": "STING1", "TAZ": "TAFAZZIN", "SKIV2L": "SKIC2", "MKL1": "MRTFA"}.items():
            self.assertEqual(idx[old][0]["gene"], new)
            self.assertIn(new, idx)

    def test_ig_bands_do_not_overlap(self):
        with (SKILL / "data" / "ig_reference.csv").open() as fh:
            rows = list(csv.DictReader(fh))
        for analyte in ("IgG", "IgA", "IgM"):
            bands = sorted((int(r["age_min_months"]), int(r["age_max_months"])) for r in rows if r["analyte"] == analyte)
            for (a0, a1), (b0, _) in zip(bands, bands[1:]):
                self.assertEqual(b0, a1 + 1, analyte)


def vcf_lines(calls):
    """calls: list of (chrom, pos, GT, AD, DP)."""
    head = ["##fileformat=VCFv4.2", "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
    return "\n".join(head + [f"{c}\t{p}\t.\tA\tG\t50\tPASS\t.\tGT:AD:DP\t{gt}:{ad}:{dp}" for c, p, gt, ad, dp in calls]) + "\n"


class TestRunsOfHomozygosity(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def test_homozygous_block_is_found_and_het_background_is_not(self):
        calls = [("chr2", 1_000_000 + i * 50_000, "0/1", "10,10", 20) for i in range(60)]       # 3 Mb het
        calls += [("chr2", 5_000_000 + i * 50_000, "1/1", "0,20", 20) for i in range(60)]       # 3 Mb hom
        roh = nav.find_roh(write(self.tmp, "a.vcf", vcf_lines(calls)))
        self.assertEqual(len(roh["regions"]), 1)
        g = roh["regions"][0]
        self.assertEqual(g["chrom"].replace("chr", ""), "2")
        self.assertGreaterEqual(g["start"], 5_000_000)
        self.assertGreater(g["size_mb"], 1.0)

    def test_short_or_sparse_runs_are_dropped(self):
        calls = [("chr3", 1_000_000 + i * 10_000, "1/1", "0,20", 20) for i in range(60)]        # 0.6 Mb only
        calls += [("chr4", 1_000_000 + i * 200_000, "1/1", "0,20", 20) for i in range(20)]      # 20 variants only
        self.assertEqual(nav.find_roh(write(self.tmp, "b.vcf", vcf_lines(calls)))["regions"], [])

    def test_low_depth_and_sex_chromosomes_are_ignored(self):
        calls = [("chr5", 1_000_000 + i * 50_000, "1/1", "0,5", 5) for i in range(60)]          # depth below 8
        calls += [("chrX", 1_000_000 + i * 50_000, "1/1", "0,20", 20) for i in range(60)]       # not autosomal
        self.assertEqual(nav.find_roh(write(self.tmp, "c.vcf", vcf_lines(calls)))["regions"], [])

    def test_large_gap_splits_a_run(self):
        calls = [("chr6", 1_000_000 + i * 50_000, "1/1", "0,20", 20) for i in range(40)]
        calls += [("chr6", 20_000_000 + i * 50_000, "1/1", "0,20", 20) for i in range(40)]      # 17 Mb gap
        self.assertEqual(len(nav.find_roh(write(self.tmp, "d.vcf", vcf_lines(calls)))["regions"]), 2)

    def test_demo_rag1_sits_in_a_run_and_small_input_is_flagged(self):
        out, r = run_demo("scid")
        self.assertTrue(r["roh"]["regions"])
        self.assertIn("run of homozygosity", r["candidates"][0]["why"])
        self.assertTrue((out / "tables" / "roh.tsv").exists())
        self.assertTrue(any("10,000" in w for w in r["warnings"]))


class TestTranslations(unittest.TestCase):
    LANGS = ("fr", "ar")

    def test_every_demo_is_fully_translated(self):
        for demo in sorted(nav.DEMOS):
            out = Path(tempfile.mkdtemp())
            self.assertEqual(nav.main(["--demo", demo, "--lang", ",".join(self.LANGS), "--output", str(out)]), 0)
            r = json.loads((out / "result.json").read_text())
            self.assertFalse(r.get("untranslated"), f"{demo}: {r.get('untranslated')}")
            for lang in self.LANGS:
                self.assertTrue((out / f"report.{lang}.md").exists())
                self.assertTrue((out / f"report.{lang}.html").exists())
            self.assertIn('dir="rtl"', (out / "report.ar.html").read_text(encoding="utf-8"))

    def test_every_fixed_string_has_a_translation(self):
        texts = [r["label"] for r in nav.read_csv("features.csv")] + [r["flag_label"] for r in nav.read_csv("lab_rules.csv")]
        texts += list(nav.CATEGORIES.values()) + [t for v in nav.NEXT_TESTS.values() for _, t in v] + [nav.DISCLAIMER]
        texts += [r["text"] for r in nav.read_csv("interim_care.csv")] + [nav.INTERIM_NOTE, "While waiting for results"]
        texts += list({r["evidence"] for r in nav.read_csv("interim_care.csv")})
        gf = nav.read_csv("genetic_followup.csv")
        texts += [r["text"] for r in gf] + list({r["evidence"] for r in gf}) + list(nav.VERDICTS.values())
        texts += [nav.FOLLOWUP_NOTE, "After the genetic result", "Genetic result", "Interpretation", "no variant reported"]
        texts += sorted(set(nav.CLASSES.values()) - {"negative"}) + list(nav.ZYGOSITY)
        for lang in self.LANGS:
            T = nav.Translator(lang)
            for t in texts:
                self.assertIn(t, T.strings, f"{lang}: {t}")

    def test_every_alert_and_note_rule_is_translated(self):
        # trigger every alert and note branch, then translate
        tmp = tempfile.mkdtemp()
        cases = [(4, ["failure_to_thrive", "persistent_thrush"], "test,value,unit\nALC,1.0,10^9/L\n"),
                 (36, ["hlh_features", "delayed_cord_separation", "neisserial_infection", "asplenia"], None),
                 (36, ["bcg_complication", "mycobacterial_infection"], "test,value,unit\nANC,1.2,10^9/L\n"),
                 (36, ["recurrent_otitis", "recurrent_sinusitis", "recurrent_pneumonia"], "test,value,unit\nIgG,1.0,g/L\n"),
                 (4, ["failure_to_thrive", "persistent_thrush", "chronic_diarrhoea", "sibling_infant_death"],
                  "test,value,unit\nALC,4.0,10^9/L\n")]
        for age, feats, labs in cases:
            y = write(tmp, "p.yaml", f"age_months: {age}\nconsanguinity: true\nfeatures:\n" + "".join(f"  - {f}\n" for f in feats))
            lab, _ = nav.load_labs(write(tmp, "l.csv", labs) if labs else None)
            r = nav.triage(nav.load_patient(y), lab)
            for lang in self.LANGS:
                T = nav.Translator(lang)
                for x in [a["alert"] for a in r["alerts"]] + [n["note"] for n in r["notes"]] + \
                         [why for s in r["suspected"] for why in s["reasons"]]:
                    T(x)
                self.assertFalse(T.missing, f"{lang}: {T.missing}")

    def test_unknown_language_is_refused(self):
        self.assertEqual(nav.main(["--demo", "scid", "--lang", "de", "--output", tempfile.mkdtemp()]), 1)


class TestReviewPack(unittest.TestCase):
    def test_pack_builds_and_matches_the_code(self):
        sys.path.insert(0, str(SKILL / "review"))
        import make_review_pack as pack
        ids = {r["id"] for r in pack.items()}
        for r in nav.read_csv("lab_rules.csv"):
            self.assertIn(r["rule_id"], ids)
        for k in nav.ROH:
            self.assertIn(f"roh_{k}", ids)
        src = (SKILL / "iei_navigator.py").read_text()
        self.assertIn('"strong" if s >= 6 else "possible" if s >= 3', src, "update CODE_RULES in review pack")
        self.assertIn("min(sus.get(g[\"category\"], 0), 6) // 2", src, "update CODE_RULES in review pack")
        documented = (SKILL / "data" / "sources.md").read_text()
        for r in pack.items():
            for sid in r["source"].split(";"):
                self.assertIn(f"| {sid} |", documented, sid)


class TestReproducibility(unittest.TestCase):
    def test_rerun_is_byte_identical_and_checksums_verify(self):
        import hashlib, os, subprocess
        os.environ["SOURCE_DATE_EPOCH"] = "1796472000"
        try:
            a, ra = run_demo("scid")
            b, rb = run_demo("scid")
        finally:
            del os.environ["SOURCE_DATE_EPOCH"]
        self.assertEqual(ra["date"], "2026-12-05")
        for f in sorted(p for p in a.rglob("*") if p.is_file() and p.name != "commands.sh"):
            rel = f.relative_to(a)
            self.assertEqual(f.read_bytes(), (b / rel).read_bytes(), str(rel))
        for line in (a / "reproducibility" / "checksums.sha256").read_text().splitlines():
            digest, rel = line.split("  ", 1)
            self.assertEqual(hashlib.sha256((a / rel).read_bytes()).hexdigest(), digest, rel)
        self.assertEqual(len(ra["data_sha256"]), 64)


if __name__ == "__main__":
    unittest.main()


class TestLabValuesThatAreNotResults(unittest.TestCase):
    def test_nan_infinite_and_negative_values_are_skipped_with_a_warning(self):
        tmp = tempfile.mkdtemp()
        for value in ("nan", "inf", "-0.5"):
            labs, warnings = nav.load_labs(write(tmp, "l.csv", f"test,value,unit\nALC,{value},10^9/L\n"))
            self.assertEqual(labs, {}, value)
            self.assertEqual(warnings, ["Skipped ALC: value is not a number"], value)
