"""Evidence-guided PRS adaptation for cohort research."""
import argparse
import csv
import gzip
import hashlib
import html
import json
import math
import sys
from collections import defaultdict
from pathlib import Path, PurePosixPath
from statistics import mean, stdev
from types import SimpleNamespace

from adaptation import evaluate, finite, quantile, simulate
from prepare_public_data import PANEL, dosage

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "skills/gwas-prs"))
sys.path.insert(0, str(ROOT / "skills/prs-abstain"))

from gwas_prs import calculate_prs
from prs_abstain import expected_mean
from clawbio.common.report import write_result_json
from clawbio.common.reproducibility import (
    ReproCommand, ReproPath, write_checksums, write_environment_yml, write_portable_commands_sh,
)

TITLE = "PRS-Adapt — Evidence-Guided Polygenic Risk Score Adaptation"
PHASE3_POPULATION = {
    code: group for group, codes in {
        "AFR": "ACB ASW ESN GWD LWK MSL YRI", "AMR": "CLM MXL PEL PUR",
        "EAS": "CDX CHB CHS JPT KHV", "EUR": "CEU FIN GBR IBS TSI",
        "SAS": "BEB GIH ITU PJL STU",
    }.items() for code in codes.split()
}
DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device and does not provide "
    "clinical diagnoses. Consult a healthcare professional before making any medical decisions."
)
COLORS = ("#25665e", "#ad6516", "#5367a0", "#7b4377", "#293944")


def score_one(variants, calls):
    if len(variants) != len(calls):
        raise ValueError("Dosages do not match score rows")
    if any(call not in {"0", "1", "2", "."} for call in calls):
        raise ValueError("Invalid effect-allele dosage")
    if "." in calls:
        return None
    genotypes = {}
    weights = []
    for v, call in zip(variants, calls):
        count = int(call)
        genotypes[v["id"]] = v["effect"] * count + v["other"] * (2 - count)
        weights.append({"rsid": v["id"], "effect_allele": v["effect"], "effect_weight": v["weight"]})
    if len(genotypes) != len(variants):
        raise ValueError("Duplicate score identity")
    return calculate_prs(genotypes, weights)["raw_score"]


def contribution(p, weight):
    if not math.isfinite(p) or not 0 <= p <= 1 or not math.isfinite(weight):
        raise ValueError("Invalid effect allele frequency or weight")
    return expected_mean(SimpleNamespace(variants=[{"weight": weight, "af_reference": p}]))


def read_json(path):
    data = path.read_bytes()
    return json.loads(gzip.decompress(data) if path.suffix == ".gz" else data)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def distribution(values):
    return {"n": len(values), "mean": mean(values), "sd": stdev(values) if len(values) > 1 else None,
            "p05": quantile(values, 0.05), "p25": quantile(values, 0.25),
            "median": quantile(values, 0.5), "p75": quantile(values, 0.75), "p95": quantile(values, 0.95)}


def validate_reference_records(ref):
    samples = ref["samples"]
    variants = ref["variants"]
    seen_populations = {}
    known_phase3 = ref.get("sources", {}).get("panel", {}).get("url") == PANEL
    for ident, population, group in samples:
        if not ident or not population or not group or seen_populations.setdefault(population, group) != group:
            raise ValueError("Invalid or conflicting reference population labels")
        if known_phase3 and PHASE3_POPULATION.get(population) != group:
            raise ValueError("Invalid 1000 Genomes Phase 3 population label")
    if len({v["id"] for v in variants}) != len(variants) or len({(str(v["chr"]), int(v["pos"])) for v in variants}) != len(variants):
        raise ValueError("Duplicate reference variant ID or genomic position")
    for v in variants:
        if {v["effect"], v["other"]} != {v["ref"], v["alt"]} or not {v["effect"], v["other"]} <= set("ACGT") or v["effect"] == v["other"]:
            raise ValueError("Unsupported or incompatible reference alleles")


def score_reference(ref):
    if ref["build"] not in {"GRCh37", "GRCh38"}:
        raise ValueError("Reference genome build must be GRCh37 or GRCh38")
    variants, samples = ref["variants"], ref["samples"]
    if not samples or not variants or len(variants) + len(ref["missing"]) != ref["total"]:
        raise ValueError("Inconsistent reference dataset dimensions or attempted row counts")
    if len({s[0] for s in samples}) != len(samples):
        raise ValueError("Reference participant IDs must be unique")
    if any(len(v["dosages"]) != len(samples) for v in variants):
        raise ValueError("Each reference row must have the same participants")
    validate_reference_records(ref)
    absolute = sum(abs(finite(v["weight"])) for v in variants)
    total_absolute = finite(ref["total_abs_weight"])
    if total_absolute <= 0 or absolute > total_absolute + 1e-9:
        raise ValueError("Invalid scoring weight denominator")
    by_super, by_pop = defaultdict(list), defaultdict(list)
    scored_rows = []
    excluded = 0
    for (name, pop, group), digits in zip(samples, zip(*(v["dosages"] for v in variants))):
        raw = score_one(variants, digits)
        if raw is None:
            excluded += 1
            continue
        by_pop[pop].append(raw)
        by_super[group].append(raw)
        scored_rows.append((name, pop, group, raw))
    if not scored_rows:
        raise ValueError("No complete participant scores")
    phase3 = ref.get("sources", {}).get("panel", {}).get("url") == PANEL
    data = {"score": ref["score"], "build": ref["build"], "participants": len(samples),
            "reference_label": "1000 Genomes Phase 3" if phase3 else "Supplied reference panel",
            "scored": len(scored_rows), "excluded_missing_calls": excluded,
            "population_labels": len({r[1] for r in samples}), "published_rows": ref["total"],
            "matched_rows": len(variants), "missing_rows": len(ref["missing"]),
            "missing_ids": ref["missing"], "missing_reasons": ref.get("missing_reasons", {}),
            "author_excluded_rows": ref.get("author_excluded_rows", 0),
            "author_excluded_abs_weight": ref.get("author_excluded_abs_weight", 0),
            "unresolved_ids": ref.get("unresolved", []),
            "range_bytes": ref.get("range_bytes"), "row_coverage": len(variants) / ref["total"],
            "absolute_weight_coverage": min(1.0, absolute / ref["total_abs_weight"]),
            "ref_effect_rows": sum(v["ref"] == v["effect"] for v in variants),
            "alt_effect_rows": sum(v["alt"] == v["effect"] for v in variants),
            "by_superpopulation": {g: distribution(x) for g, x in sorted(by_super.items())},
            "by_population": {g: distribution(x) for g, x in sorted(by_pop.items())}, "sources": ref["sources"]}
    if data["author_excluded_rows"]:
        data["rows_after_author_exclusions"] = ref["total"] - data["author_excluded_rows"]
        intended_weight = total_absolute - data["author_excluded_abs_weight"]
        if intended_weight <= 0 or intended_weight < absolute - 1e-9:
            raise ValueError("Invalid author-excluded weight denominator")
        data["weight_coverage_after_author_exclusions"] = min(1, absolute / intended_weight)
    return data, scored_rows


def compare_frequencies(ref, target):
    build = target["build"]
    if build not in {"GRCh37", "GRCh38"} or ref["build"] not in {"GRCh37", "GRCh38"}:
        raise ValueError("Target allele frequency build must be GRCh37 or GRCh38")
    published = {v["id"]: v for v in target["variants"]}
    if len(published) != len(target["variants"]):
        raise ValueError("Duplicate target rsIDs")
    if build != ref["build"] and not (
        build == "GRCh38" and ref["build"] == "GRCh37" and target.get("catalog_grch38")
    ):
        raise ValueError("Build pairing needs validated coordinate mapping")
    if any(not 0 <= finite(v["frequency"]) <= 1 for v in target["variants"]):
        raise ValueError("Target frequency must be between zero and one")
    coordinate_map = target.get("catalog_grch38", {})
    group_indexes = defaultdict(list)
    for i, (_, _, group) in enumerate(ref["samples"]):
        group_indexes[group].append(i)
    rows, variants, expectation = [], [], 0.0
    for v in ref["variants"]:
        q = published.get(v["id"])
        if q is None or str(q["chr"]) != str(v["chr"]):
            continue
        if build == ref["build"]:
            position = v["pos"]
        elif build == "GRCh38" and ref["build"] == "GRCh37":
            position = coordinate_map.get(v["id"])
        else:
            raise ValueError("Build pairing needs validated coordinate mapping")
        if position is None or int(q["pos"]) != int(position):
            continue
        if {v["effect"], v["other"]} != {q["effect"], q["other"]}:
            continue
        frequency = finite(q["frequency"])
        aligned = q["effect"] == v["effect"]
        p = frequency if aligned else 1 - frequency
        target_term = contribution(p, v["weight"])
        expectation += target_term
        variants.append(v)
        for group, indexes in sorted(group_indexes.items()):
            calls = [int(v["dosages"][i]) for i in indexes if v["dosages"][i] != "."]
            if not calls:
                raise ValueError(f"No reference calls for {v['id']} in {group}")
            ref_p = sum(calls) / (2 * len(calls))
            ref_term = contribution(ref_p, v["weight"])
            beta = q.get("beta")
            rows.append({"variant": v["id"], "chr": v["chr"], "target_pos": q["pos"],
                         "effect_allele": v["effect"], "published_weight": v["weight"], "reference": group,
                         "target_eaf": p, "reference_eaf": ref_p, "reference_called_n": len(calls),
                         "target_beta_aligned": None if beta is None else finite(beta) * (1 if aligned else -1),
                         "target_p_reported": q.get("p_reported"), "target_expected": target_term,
                         "reference_expected": ref_term, "shift": target_term - ref_term})
    comparisons = {}
    centered = []
    if variants:
        for group, indexes in sorted(group_indexes.items()):
            values = []
            for i in indexes:
                raw = score_one(variants, [v["dosages"][i] for v in variants])
                if raw is None:
                    continue
                value = raw - expectation
                values.append(value)
                centered.append((ref["samples"][i][0], group, raw, value))
            group_rows = [r for r in rows if r["reference"] == group]
            comparisons[group] = {"reference_expected": sum(r["reference_expected"] for r in group_rows),
                                  "target_minus_reference": sum(r["shift"] for r in group_rows),
                                  "centered_reference": distribution(values) if values else None}
    return {"variants": len(variants), "published_rows": ref["total"],
            "row_coverage": len(variants) / ref["total"],
            "absolute_weight_coverage": sum(abs(v["weight"]) for v in variants) / ref["total_abs_weight"],
            "target_expected_partial_score": expectation if variants else None,
            "source": target["source"], "coordinate_source": target.get("coordinate_source"),
            "ascertainment": target["ascertainment"],
            "target_build": build, "target_endpoint": target.get("endpoint"),
            "target_name": target.get("population", "Target cohort"), "comparisons": comparisons}, rows, centered


def table(path, header, records):
    with path.open("w", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)
    return path


def svg(path, title, body, height):
    markup = (f'<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="{html.escape(title)}" '
              f'width="770" height="{height}" viewBox="0 0 770 {height}">')
    markup += '<rect width="100%" height="100%" fill="#f9faf8"/><g font-family="sans-serif" fill="#243138">'
    markup += f'<text x="25" y="35" font-size="21">{html.escape(title)}</text>{body}</g></svg>'
    path.write_text(markup + "\n", encoding="utf-8")
    return path


def score_plot(path, scores):
    cohorts = scores["by_superpopulation"]
    left = min(s["p05"] for s in cohorts.values())
    right = max(s["p95"] for s in cohorts.values())
    span = max(right - left, 1e-8)
    def px(v):
        return 135 + 570 * (v - left) / span
    body = ""
    for i, (group, s) in enumerate(cohorts.items()):
        y = 72 + i * 42
        color = COLORS[i % len(COLORS)]
        body += f'<text x="25" y="{y + 5}" font-size="14">{group} (n={s["n"]})</text>'
        body += f'<line x1="{px(s["p05"]):.2f}" y1="{y}" x2="{px(s["p95"]):.2f}" y2="{y}" stroke="{color}"/>'
        body += f'<rect x="{px(s["p25"]):.2f}" y="{y - 8}" width="{px(s["p75"]) - px(s["p25"]):.2f}" height="16" fill="{color}" opacity=".65"/>'
        body += f'<circle cx="{px(s["median"]):.2f}" cy="{y}" r="4" fill="#1c262c"/>'
    y = 80 + len(cohorts) * 42
    for i in range(6):
        x = 135 + i * 114
        body += f'<text text-anchor="middle" x="{x}" y="{y}" font-size="12">{left+i*span/5:.2f}</text>'
    body += f'<text x="135" y="{y+25}" font-size="13">Matched-variant raw score. Box 25th–75th, line 5th–95th, dot median.</text>'
    return svg(path, f'{scores["score"]} in {scores["reference_label"]}', body, y + 44)


def calibration_plot(path, evaluation, synthetic):
    body = '<path d="M95 345L395 45 M95 45V345H395" fill="none" stroke="#809097"/>'
    for i in range(6):
        pos = 95+i*60
        body += f'<text x="{pos}" y="365" text-anchor="middle">{i/5:g}</text>'
        body += f'<text x="84" y="{350-i*60}" text-anchor="end">{i/5:g}</text>'
    for i, (name, model) in enumerate(evaluation["models"].items()):
        color = COLORS[i]
        body += f'<text x="435" y="{95+i*23}" fill="{color}">{name.replace("_", " ")}</text>'
        points = [(95+300*r["predicted"], 345-300*r["observed"]) for r in model["calibration_bins"]]
        body += f'<polyline points="{" ".join(f"{x:.2f},{y:.2f}" for x,y in points)}" fill="none" stroke="{color}"/>'
        body += "".join(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4" fill="{color}"/>' for x,y in points)
    body += '<text x="150" y="398">Mean predicted probability</text><text x="430" y="190">Y axis: observed fraction</text>'
    return svg(path, "Held-out calibration — simulated outcomes" if synthetic else "Held-out calibration", body, 420)


def report(data):
    a = data["evidence"]
    lines = [f"# {TITLE}", "", "## Published Qatar Biobank evidence", "",
             "Candidate for further evaluation: **PGS000804** for prevalent T2D.",
             "", "| Score | Figure 4 AUC | With age, sex and BMI | Matched subset AUC |",
             "|---|---:|---:|---:|"]
    for row in a["prevalent_t2d"]:
        lines.append(f'| {row["id"]} | {row["auroc"]:.2f} | {row["with_covariates"]:.2f} | {row["age_sex_matched"]:.2f} |')
    lines.extend(["", f'[Elashi et al. Results and Figure 4]({a["primary_source"]["url"]}). '
                  + a["primary_source"]["limitations"],
                  "", a["primary_source"]["analysis_sample"],
                  "The age- and sex-matched supplementary table contains 2,469 cases and 2,469 controls.",
                  a["primary_source"]["method_covariates_note"],
                  "", "Prediabetes and incident T2D evidence is recorded separately in result.json.",
                  "The published comparison guides candidate selection. Local validation remains necessary."])
    if r := data.get("reference"):
        lines += ["", f'## {r["reference_label"]} reference genotypes', "",
                  f'{r["scored"]:,} of {r["participants"]:,} participants scored across {r["population_labels"]} population labels.',
                  f'{r["matched_rows"]}/{r["published_rows"]} rows matched ({r["row_coverage"]:.1%}); '
                  f'{r["absolute_weight_coverage"]:.1%} of absolute weight matched. Build {r["build"]}.',
                  f'{r["missing_rows"]} published rows omitted, including {len(r["unresolved_ids"])} unresolved within the extraction limit. '
                  f'Effect allele matched REF in {r["ref_effect_rows"]} rows and ALT in {r["alt_effect_rows"]}.',
                  f'{r["excluded_missing_calls"]} participants excluded for missing calls at matched sites. '
                  'No missing-genotype imputation was used.',
                  "", "![Reference distributions](population_scores.svg)"]
        if r["reference_label"] == "1000 Genomes Phase 3":
            lines += ["Reference labels describe 1000 Genomes sampling. The panel has no Qatar group or T2D outcomes."]
        if r["author_excluded_rows"]:
            lines += ["", f'{r["author_excluded_rows"]} of the catalog rows are explicitly marked unused by the authors. '
                      f'After removing those only, coverage is {r["matched_rows"]}/{r["rows_after_author_exclusions"]} rows '
                      f'and {r["weight_coverage_after_author_exclusions"]:.2%} of absolute weight.']
        if r["missing_reasons"]:
            lines += ["", "| Omitted row | Reason |", "|---|---|"]
            lines += [f'| {key} | {reason.replace("_", " ")} |' for key, reason in r["missing_reasons"].items()]
    if p := data.get("baseline_pilot"):
        lines += ["", f'PGS000036 pilot matched {p["matched_rows"]}/{p["attempted_rows"]} queried loci '
                  f'using {p["range_bytes"] / 1e6:.1f} MB. Full baseline scoring was outside the demo budget. '
                  'Its Qatar AUC comes from the published study.']
    if t := data.get("target"):
        target_name = t["target_name"]
        lines += ["", f"## {target_name} aggregate evidence and partial-score centering", "",
                  f'Endpoint: {t["target_endpoint"] or "unspecified"}. Ascertainment: {t["ascertainment"]}.',
                  f'{t["variants"]} aligned loci in the supplied target data '
                  f'({t["row_coverage"]:.1%} of rows; {t["absolute_weight_coverage"]:.1%} of absolute score weight).']
        if t["variants"]:
            lines += [f'Expected {target_name} contribution on this subset: **{t["target_expected_partial_score"]:.5f}**.',
                      "Subtract that value from raw scores computed on the identical subset.",
                      "", "| Reference group | Expected subset score | Target minus reference |",
                      "|---|---:|---:|"]
            for name, v in t["comparisons"].items():
                lines.append(f'| {name} | {v["reference_expected"]:.5f} | {v["target_minus_reference"]:+.5f} |')
        lines += ["", "A full target reference needs aligned frequencies over the full score and a representative score "
                  "distribution for variance or percentiles. The selected-locus shift measures a difference in expected raw score.",
                  "Target allele frequencies leave published effect weights fixed."]
    if e := data.get("outcomes"):
        kind = "Simulated outcomes on real public raw scores" if data["simulated"] else "User-supplied outcome evaluation"
        lines += ["", f"## {kind}", "",
                  f'Calibration n={e["calibration_n"]} ({e["calibration_events"]} events). '
                  f'Held-out test n={e["test_n"]} ({e["test_events"]} events).',
                  "", "| Model | AUROC | AUPRC | Brier | Calibration intercept | Calibration slope |",
                  "|---|---:|---:|---:|---:|---:|"]
        for name, m in e["models"].items():
            numbers = ["—" if v is None else f"{v:.4f}" for v in
                       (m["metrics"][k] for k in ("auroc", "auprc", "brier", "calibration_intercept", "calibration_slope"))]
            lines.append("| " + " | ".join([name.replace("_", " "), *numbers]) + " |")
        if data["simulated"]:
            lines += ["", "The frozen source predictor is illustrative. Its inputs are real matched-variant raw scores."]
        if bounds := e["models"].get("intercept_slope", {}).get("delta_vs_original_ci", {}).get("brier"):
            m = e["models"]
            delta = m["intercept_slope"]["metrics"]["brier"] - m["original"]["metrics"]["brier"]
            lines += ["", f"Brier difference, intercept-and-slope versus original: {delta:+.4f} "
                      f"(paired test bootstrap 95% interval {bounds[0]:+.4f} to {bounds[1]:+.4f})."]
        if e["skipped"]:
            lines.extend(f"- {name}: {reason}" for name, reason in e["skipped"].items())
        lines += ["", "Positive monotone updates preserve ranking. Paired bootstrap intervals for AUROC, AUPRC and Brier "
                  "are in result.json and account for held-out sampling conditional on the fitted models.",
                  "", "![Held-out calibration](calibration.svg)"]
    else:
        lines += ["", "## Outcome-linked evaluation", "",
                  "Supply a frozen probability or raw score, binary endpoint and predefined calibration/test split. "
                  "Probability calibration requires a representative cohort or a defensible sampling correction."]
    lines += ["", "Independent Qatar outcome-linked validation remains pending.", "", DISCLAIMER, ""]
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    demos = parser.add_mutually_exclusive_group()
    demos.add_argument("--demo", action="store_true", help="Run the bundled fictional example")
    demos.add_argument("--public-demo", action="store_true", help="Run the validated public-data proof of concept")
    parser.add_argument("--input", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--target-af", type=Path)
    parser.add_argument("--representative", action="store_true", help="Confirm supplied cohort supports probability calibration")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--bootstrap", type=int, default=100)
    args = parser.parse_args(argv)
    if args.bootstrap < 0 or args.bootstrap > 1000:
        parser.error("--bootstrap must be between 0 and 1000")
    if args.public_demo and not (args.reference or (HERE / "examples/reference.json.gz").exists()):
        parser.error("Demo cache missing. Run prepare_public_data.py as described in SKILL.md, then rerun offline.")
    if args.public_demo and (args.input or args.reference or args.target_af):
        parser.error("--public-demo uses its fixed local fixtures. Run without --demo to supply your own data.")
    if args.input and not args.representative:
        parser.error("Probability calibration requires representative sampling. Use --representative only when justified.")
    if args.target_af and not (args.reference or args.public_demo):
        parser.error("--target-af requires --reference or --public-demo")
    if args.demo and (args.input or args.reference or args.target_af or args.representative):
        parser.error("--demo uses only the bundled synthetic fixture.")
    out = args.output.resolve()
    if args.demo:
        run_synthetic_demo(out)
        return
    evidence = HERE / "evidence.json"
    data = {"evidence": read_json(evidence), "simulated": args.public_demo, "integration": ["gwas-prs.calculate_prs", "prs-abstain.expected_mean"]}
    inputs = [evidence]
    output_files = []
    run_args = ["--output", ReproPath(out, anchor="output_dir"), "--bootstrap", str(args.bootstrap)]
    ref_path = args.reference or (HERE / "examples/reference.json.gz" if args.public_demo else None)
    target_path = args.target_af or (HERE / "examples/qatar_t2d.json" if args.public_demo else None)
    if args.public_demo:
        run_args.append("--public-demo")
    if args.reference:
        run_args.extend(["--reference", ReproPath(args.reference)])
    if args.target_af:
        run_args.extend(["--target-af", ReproPath(args.target_af)])
    out.mkdir(parents=True, exist_ok=True)
    if ref_path:
        ref = read_json(ref_path)
        inputs.append(ref_path)
        data["reference"], scored = score_reference(ref)
        output_files.append(score_plot(out / "population_scores.svg", data["reference"]))
        output_files.append(table(out / "reference_scores.tsv", ["id", "population", "superpopulation", "raw"], scored))
        if target_path:
            inputs.append(target_path)
            data["target"], comparisons, centered = compare_frequencies(ref, read_json(target_path))
            headers = list(comparisons[0]) if comparisons else ["variant"]
            output_files.append(table(out / ("qatar_contributions.tsv" if args.public_demo else "target_contributions.tsv"), headers, ([r[h] for h in headers] for r in comparisons)))
            output_files.append(table(out / "centered_subset.tsv", ["id", "reference", "partial_raw", "partial_centered"], centered))
    if args.public_demo:
        pilot_path = HERE / "examples/baseline_pilot.json"
        if pilot_path.exists():
            inputs.append(pilot_path)
            data["baseline_pilot"] = read_json(pilot_path)
        data["outcomes"] = evaluate(simulate([r[-1] for r in scored]), args.bootstrap)
    elif args.input:
        inputs.append(args.input)
        run_args.extend(["--input", ReproPath(args.input), "--representative"])
        with args.input.open(encoding="utf-8-sig", newline="") as source:
            data["outcomes"] = evaluate(list(csv.DictReader(source, delimiter="\t")), args.bootstrap)
    if "outcomes" in data:
        output_files.append(calibration_plot(out / "calibration.svg", data["outcomes"], args.public_demo))
    path = out / "report.md"
    path.write_text(report(data), encoding="utf-8")
    output_files.append(path)
    summary = {"mode": "demo" if args.public_demo else "cohort" if args.input else "evidence",
               "candidate": "PGS000804", "endpoint": "prevalent_t2d",
               "reference_scored": data.get("reference", {}).get("scored", 0)}
    datasets = {f"{i}:{p.name}": sha256(p) for i, p in enumerate(inputs)}
    write_run_bundle(out, summary, data, datasets, output_files, run_args)
    print(f"PRS-Adapt report: {path}")


def run_synthetic_demo(out):
    fixture = HERE / "examples/synthetic.json"
    data = read_json(fixture)
    target = data.pop("target")
    data.update(score="synthetic", total=len(data["variants"]), missing=[], sources={"type": "synthetic"},
                total_abs_weight=sum(abs(v["weight"]) for v in data["variants"]))
    reference, _ = score_reference(data)
    comparison, _, _ = compare_frequencies(data, target)
    metrics = {
        "scored": reference["scored"],
        "aligned_loci": comparison["variants"],
        "target_expected_partial_score": comparison["target_expected_partial_score"],
        "target_minus_reference": comparison["comparisons"]["TOY"]["target_minus_reference"],
    }
    out.mkdir(parents=True, exist_ok=True)
    path = out / "report.md"
    path.write_text(
        "# PRS-Adapt synthetic demo\n\n"
        "Fictional genotypes, weights and frequencies. No outcomes or Qatar data.\n\n"
        f"- Fictional samples scored: {metrics['scored']}\n"
        f"- Aligned target loci: {metrics['aligned_loci']}\n"
        f"- Expected target partial score: {metrics['target_expected_partial_score']:.3f}\n"
        f"- Target minus reference on aligned loci: {metrics['target_minus_reference']:.3f}\n"
        f"\n{DISCLAIMER}\n",
        encoding="utf-8",
    )
    # Hash canonical text so the snapshot survives Git newline conversion.
    fixture_hash = hashlib.sha256(fixture.read_text(encoding="utf-8").encode("utf-8")).hexdigest()
    write_run_bundle(out, {"mode": "synthetic_demo"}, metrics, {fixture.name: fixture_hash},
                     [path], ["--demo", "--output", ReproPath(out, anchor="output_dir")])
    print(f"PRS-Adapt report: {path}")


def write_run_bundle(out, summary, data, datasets, output_files, run_args):
    result = write_result_json(out, "prs-adapt", "0.1.0", summary, data, datasets=datasets)
    payload = json.loads(result.read_text(encoding="utf-8"))
    # Keep repeated offline demo artifacts byte-identical.
    payload.pop("completed_at", None)
    result.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    output_files.append(result)
    replay = ReproCommand(Path("skills/prs-adapt/prs_adapt.py"), run_args)
    # The replay script is Bash, even when the generating machine runs Windows.
    replay.script_path = PurePosixPath(replay.script_path.as_posix())
    output_files.append(write_portable_commands_sh(out, replay, repo_root=ROOT))
    output_files.append(write_environment_yml(out, "clawbio-prs-adapt", ["clawbio", "requests", "pyyaml"]))
    write_checksums(output_files, out, anchor=out)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError) as error:
        raise SystemExit(f"PRS-Adapt: {error}") from None
