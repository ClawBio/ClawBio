#!/usr/bin/env python3
"""MTB WGS skill: interpret M. tuberculosis WGS results.

Modes: TB-Profiler JSON (preferred), VCF (minimal demo screen), reads/BAM (runs tb-profiler).
Research use only. Not a clinical diagnostic.
"""
import argparse, gzip, importlib.util, json, math, os, shutil, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]

_stage_spec = importlib.util.spec_from_file_location("mtb_wgs_stage", HERE / "mtb_wgs_stage.py")
assert _stage_spec is not None and _stage_spec.loader is not None
_mtb_stage = importlib.util.module_from_spec(_stage_spec)
_stage_spec.loader.exec_module(_mtb_stage)

_repro = _mtb_stage.load_reproducibility(REPO_ROOT)
ReproCommand = _repro.ReproCommand
ReproPath = _repro.ReproPath
write_checksums = _repro.write_checksums
write_environment_yml = _repro.write_environment_yml
write_portable_commands_sh = _repro.write_portable_commands_sh

DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions. " "Research-use interpretation. Not a clinical diagnostic. Treatment decisions require "
              "phenotypic DST, clinician review and the current WHO catalogue/guidelines.")

# DEMO TABLE ONLY: H37Rv (NC_000962.3) forward-strand coordinates. Verify against the
# current WHO catalogue before any real use. (pos, ref, alt, gene, change, drug)
DEMO_SITES = [
    (761155, "C", "T", "rpoB", "p.Ser450Leu", "rifampicin"),
    (2155168, "C", "G", "katG", "p.Ser315Thr", "isoniazid"),
    (1673425, "C", "T", "fabG1", "c.-15C>T", "isoniazid"),
    (7570, "C", "T", "gyrA", "p.Ala90Val", "levofloxacin"),
    (7582, "A", "G", "gyrA", "p.Asp94Gly", "levofloxacin"),
    (4247429, "A", "G", "embB", "p.Met306Val", "ethambutol"),
    (1473246, "A", "G", "rrs", "n.1401A>G", "amikacin"),
]
FQ = {"levofloxacin", "moxifloxacin", "ofloxacin", "ciprofloxacin", "fluoroquinolones"}
GROUP_A_BL = {"bedaquiline", "linezolid"}
FIRST_LINE = ["rifampicin", "isoniazid", "ethambutol", "pyrazinamide"]
LOW_CONC_DRUGS = {"pyrazinamide", "ethambutol", "ethionamide", "cycloserine",
                  "bedaquiline", "linezolid", "clofazimine"}


def open_any(p):
    return gzip.open(p, "rt", encoding="utf-8") if str(p).endswith(".gz") else open(p, encoding="utf-8")


def parse_vcf(path):
    hits, n_mid = [], 0
    table = {(s[0], s[1], s[2]): s for s in DEMO_SITES}
    with open_any(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            pos, ref, alts, info = int(f[1]), f[3], f[4].split(","), f[7]
            kv = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            has_af = "AF" in kv
            afs = kv["AF"].split(",") if has_af else []
            dp_raw = kv.get("DP", "0")
            dp = int(dp_raw) if dp_raw != "." else 0
            for i, alt in enumerate(alts):
                if not has_af:
                    af = 1.0
                elif i < len(afs) and afs[i] not in ("", "."):
                    af = float(afs[i])
                else:
                    af = float("nan")
                if math.isfinite(af) and 0.10 <= af <= 0.90:
                    n_mid += 1
                s = table.get((pos, ref, alt))
                if s:
                    hits.append({"gene": s[3], "change": s[4], "drug": s[5],
                                 "freq": af, "depth": dp, "confidence": "demo-table (verify vs catalogue)"})
    return {"source": "vcf", "lineage": "not determined (use TB-Profiler)",
            "variants": hits, "intermediate_freq_snps": n_mid, "qc": {}}


def parse_tbprofiler(path):
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    variants = []
    for v in d.get("dr_variants", []):
        drugs = v.get("drugs") or []
        if not drugs:
            drugs = [{"drug": v.get("drug", "unknown"), "confidence": v.get("confidence", "")}]
        raw_freq = v.get("freq")
        if raw_freq is None:
            raw_freq = v.get("af")
        freq = 1.0 if raw_freq is None else float(raw_freq)
        for dr in drugs:
            variants.append({"gene": v.get("gene_name") or v.get("gene") or "?",
                             "change": v.get("change") or v.get("nucleotide_change") or "?",
                             "drug": dr.get("drug") or "unknown",
                             "freq": freq,
                             "depth": int(v.get("depth", 0) or 0),
                             "confidence": dr.get("confidence") or ""})
    other = [v for v in d.get("other_variants", [])]
    return {"source": "tb-profiler",
            "lineage": d.get("sub_lineage") or d.get("main_lineage") or "unknown",
            "main_lineage": d.get("main_lineage"),
            "tbp_drtype": d.get("drtype"),
            "variants": variants, "other_variants": other[:200],
            "intermediate_freq_snps": None, "qc": d.get("qc", {})}


def _is_valid_af(freq) -> bool:
    """Return True if freq is a finite allele fraction in (0, 1]."""
    return (
        not isinstance(freq, bool)
        and isinstance(freq, (int, float))
        and math.isfinite(freq)
        and 0 < freq <= 1.0
    )


def _is_low_or_invalid_depth(depth) -> bool:
    """Return True if depth is invalid/non-finite or a measured depth below 10x."""
    if isinstance(depth, bool) or not isinstance(depth, (int, float)) or not math.isfinite(depth):
        return True
    return bool(depth and depth < 10)


def classify(variants):
    res = {}
    for v in variants:
        if not _is_valid_af(v.get("freq", 1.0)) or _is_low_or_invalid_depth(v.get("depth", 0)):
            continue  # inconclusive / not present
        res.setdefault(v["drug"].lower(), []).append(v)
    r = set(res)
    rif, inh = "rifampicin" in r, "isoniazid" in r
    fq = bool(r & FQ)
    bl = bool(r & GROUP_A_BL)
    if rif and fq and bl:
        cat = "XDR-TB (WHO 2021)"
    elif rif and fq:
        cat = "pre-XDR-TB (WHO 2021)" if inh else "RR-TB with fluoroquinolone resistance (pre-XDR)"
    elif rif and inh:
        cat = "MDR-TB"
    elif rif:
        cat = "RR-TB (rifampicin-resistant, isoniazid no known variant)"
    elif inh:
        cat = "Hr-TB (isoniazid-resistant, rifampicin no known variant)"
    elif r:
        cat = "Other resistance detected (no RR/Hr pattern)"
    else:
        cat = "No known resistance variant detected"
    return cat, res


def flags(variants, data):
    out = []
    for v in variants:
        freq = v.get("freq", 1.0)
        if not _is_valid_af(freq):
            out.append(f"Inconclusive: {v['gene']} {v['change']} invalid/non-positive AF ({freq}).")
        elif 0.10 <= freq <= 0.90:
            out.append(f"Heteroresistance / mixed population: {v['gene']} {v['change']} at AF {freq:.2f} "
                       f"({v['drug']}). Do not report this drug as susceptible; confirm phenotypically.")
        depth = v.get("depth", 0)
        if _is_low_or_invalid_depth(depth):
            out.append(f"Inconclusive: {v['gene']} {v['change']} depth {depth} (<10 reads).")
        if v["gene"] == "rpoB":
            out.append("rpoB variant present: confirm borderline mutations (L430P, D435Y, H445N/L, I491F) phenotypically.")
    n = data.get("intermediate_freq_snps")
    if n is not None and n > 50:
        out.append(f"{n} intermediate-frequency SNPs genome-wide: possible mixed infection or contamination.")
    return sorted(set(out))


def _finite_float(val):
    if val is None or isinstance(val, bool):
        return None
    try:
        x = float(val)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def qc_flags(qc):
    out = []
    d = _finite_float(qc.get("target_median_depth"))
    if d is not None and d < 30:
        out.append("Median depth <30x at target loci.")
    m = _finite_float(qc.get("percent_reads_mapped"))
    if m is not None and m < 90:
        out.append("<90% reads mapped: check contamination / species.")
    return out


def report(sample, data, cat, res, fl, qcf):
    L = [f"# M. tuberculosis WGS report: {sample}", "",
         f"Generated: {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M UTC')}  ",
         f"Source: {data['source']}  ", f"Lineage: {data['lineage']}", "",
         f"## Resistance category\n**{cat}**", "", "## Resistance-associated variants"]
    if not res:
        L.append("No known resistance variant detected. This is NOT proof of susceptibility.")
    else:
        L += ["| Drug | Gene | Change | AF | Depth | Confidence |", "|---|---|---|---|---|---|"]
        for drug in sorted(res):
            for v in res[drug]:
                L.append(f"| {drug} | {v['gene']} | {v['change']} | {v['freq']:.2f} | {v['depth'] or 'NA'} | {v['confidence'] or 'NA'} |")
    L += ["", "## Drugs with poor genotype-phenotype correlation (phenotypic DST advised)",
          ", ".join(sorted(LOW_CONC_DRUGS)), "", "## Flags"]
    L += [f"- {x}" for x in (fl + qcf)] or ["- none"]
    L += ["", "## Disclaimer", DISCLAIMER]
    return "\n".join(L) + "\n"


def run_tbprofiler(inputs, sample, outdir):
    if not shutil.which("tb-profiler"):
        sys.exit("tb-profiler not found. Install: conda install -c bioconda tb-profiler")
    cmd = ["tb-profiler", "profile", "-p", sample, "--dir", outdir, "--threads", "4"]
    if inputs[0].endswith(".bam"):
        cmd += ["--bam", inputs[0]]
    else:
        cmd += ["-1", inputs[0]] + (["-2", inputs[1]] if len(inputs) > 1 else [])
    subprocess.run(cmd, check=True)
    return cmd, os.path.join(outdir, "results", f"{sample}.results.json")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", nargs="+")
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--output", default="mtb_wgs_out")
    ap.add_argument("--demo", action="store_true")
    a = ap.parse_args(argv)
    os.makedirs(a.output, exist_ok=True)
    cmds = []
    if a.demo:
        a.input = [os.path.join(os.path.dirname(os.path.abspath(__file__)), "demo", "demo.vcf")]
        a.sample = "demo_isolate"
    if not a.input:
        ap.error("provide --input or --demo")
    p = a.input[0].lower()
    if p.endswith((".vcf", ".vcf.gz")):
        data = parse_vcf(a.input[0])
    elif p.endswith(".json"):
        data = parse_tbprofiler(a.input[0])
    else:
        cmd, js = run_tbprofiler(a.input, a.sample, a.output)
        cmds.append(" ".join(cmd))
        data = parse_tbprofiler(js)
    cat, res = classify(data["variants"])
    fl, qcf = flags(data["variants"], data), qc_flags(data.get("qc", {}))
    out_dir = Path(a.output)
    report_path = out_dir / "report.md"
    result_path = out_dir / "result.json"
    html_path = out_dir / "report.html"

    report_path.write_text(report(a.sample, data, cat, res, fl, qcf), encoding="utf-8")
    result_path.write_text(
        json.dumps(
            {
                "sample": a.sample,
                "category": cat,
                "lineage": data["lineage"],
                "resistance": res,
                "flags": fl + qcf,
                "disclaimer": DISCLAIMER,
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    if a.demo:
        cmd_args = ["--demo", "--output", ReproPath(out_dir, anchor="output_dir")]
    else:
        cmd_args = [
            "--input",
            *(ReproPath(p) for p in a.input),
            "--sample",
            a.sample,
            "--output",
            ReproPath(out_dir, anchor="output_dir"),
        ]
    write_portable_commands_sh(
        out_dir,
        ReproCommand(
            script_path=Path("skills/mtb-wgs/mtb_wgs.py"),
            args=cmd_args,
            comment="Reproduce mtb-wgs analysis",
            preflight=[f"# tb-profiler: {c}" for c in cmds],
        ),
        repo_root=REPO_ROOT,
    )
    write_environment_yml(
        out_dir,
        env_name="clawbio-mtb-wgs",
        pip_deps=[],
        conda_deps=["tb-profiler", "samtools", "bcftools"],
        python_version="3.12",
        channels=["conda-forge", "bioconda", "nodefaults"],
    )

    try:
        import importlib.util
        _p = Path(__file__).resolve().parent / "mtb_wgs_html_report.py"
        _spec = importlib.util.spec_from_file_location("mtb_wgs_html_report", _p)
        _m = importlib.util.module_from_spec(_spec)
        _spec.loader.exec_module(_m)
        _m.main(["--result", str(result_path), "--out", str(html_path)])
    except Exception as e:  # the HTML report is optional
        print(f"[mtb-wgs] HTML report skipped: {e}")

    write_checksums(
        [report_path, result_path, html_path],
        out_dir,
        anchor=out_dir,
    )
    print(f"{a.sample}: {cat}\nReport: {report_path}")
    return cat


if __name__ == "__main__":
    main()
