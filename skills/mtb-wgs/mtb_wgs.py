#!/usr/bin/env python3
"""MTB WGS skill: interpret M. tuberculosis WGS results.

Modes: TB-Profiler JSON (preferred), VCF (minimal demo screen), reads/BAM (runs tb-profiler).
Research use only. Not a clinical diagnostic.
"""
import argparse, gzip, json, os, shutil, subprocess, sys
from datetime import datetime, timezone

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
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def parse_vcf(path):
    hits, n_mid = [], 0
    table = {(s[0], s[1], s[2]): s for s in DEMO_SITES}
    with open_any(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            pos, ref, alts, info = int(f[1]), f[3], f[4].split(","), f[7]
            kv = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            afs = kv.get("AF", "1").split(",")
            dp = int(kv.get("DP", 0))
            for i, alt in enumerate(alts):
                af = float(afs[i if i < len(afs) else -1])
                if 0.10 <= af <= 0.90:
                    n_mid += 1
                s = table.get((pos, ref, alt))
                if s:
                    hits.append({"gene": s[3], "change": s[4], "drug": s[5],
                                 "freq": af, "depth": dp, "confidence": "demo-table (verify vs catalogue)"})
    return {"source": "vcf", "lineage": "not determined (use TB-Profiler)",
            "variants": hits, "intermediate_freq_snps": n_mid, "qc": {}}


def parse_tbprofiler(path):
    d = json.load(open(path))
    variants = []
    for v in d.get("dr_variants", []):
        drugs = v.get("drugs") or []
        if not drugs:
            drugs = [{"drug": v.get("drug", "unknown"), "confidence": v.get("confidence", "")}]
        for dr in drugs:
            variants.append({"gene": v.get("gene_name", v.get("gene", "?")),
                             "change": v.get("change", v.get("nucleotide_change", "?")),
                             "drug": dr.get("drug", "unknown"),
                             "freq": float(v.get("freq", v.get("af", 1.0))),
                             "depth": int(v.get("depth", 0) or 0),
                             "confidence": dr.get("confidence", "")})
    other = [v for v in d.get("other_variants", [])]
    return {"source": "tb-profiler",
            "lineage": d.get("sub_lineage") or d.get("main_lineage") or "unknown",
            "main_lineage": d.get("main_lineage"),
            "tbp_drtype": d.get("drtype"),
            "variants": variants, "other_variants": other[:200],
            "intermediate_freq_snps": None, "qc": d.get("qc", {})}


def classify(variants):
    res = {}
    for v in variants:
        if v["depth"] and v["depth"] < 10:
            continue  # inconclusive
        res.setdefault(v["drug"].lower(), []).append(v)
    r = set(res)
    rif, inh = "rifampicin" in r, "isoniazid" in r
    fq = bool(r & FQ)
    bl = bool(r & GROUP_A_BL)
    if rif and inh and fq and bl:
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
        if 0.10 <= v["freq"] <= 0.90:
            out.append(f"Heteroresistance / mixed population: {v['gene']} {v['change']} at AF {v['freq']:.2f} "
                       f"({v['drug']}). Do not report this drug as susceptible; confirm phenotypically.")
        if v["depth"] and v["depth"] < 10:
            out.append(f"Inconclusive: {v['gene']} {v['change']} depth {v['depth']} (<10 reads).")
        if v["gene"] == "rpoB":
            out.append("rpoB variant present: confirm borderline mutations (L430P, D435Y, H445N/L, I491F) phenotypically.")
    n = data.get("intermediate_freq_snps")
    if n is not None and n > 50:
        out.append(f"{n} intermediate-frequency SNPs genome-wide: possible mixed infection or contamination.")
    return sorted(set(out))


def qc_flags(qc):
    out = []
    try:
        if qc.get("target_median_depth") and float(qc["target_median_depth"]) < 30:
            out.append("Median depth <30x at target loci.")
        if qc.get("percent_reads_mapped") and float(qc["percent_reads_mapped"]) < 90:
            out.append("<90% reads mapped: check contamination / species.")
    except (TypeError, ValueError):
        pass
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
    open(os.path.join(a.output, "report.md"), "w").write(report(a.sample, data, cat, res, fl, qcf))
    json.dump({"sample": a.sample, "category": cat, "lineage": data["lineage"], "resistance": res,
               "flags": fl + qcf, "disclaimer": DISCLAIMER},
              open(os.path.join(a.output, "result.json"), "w"), indent=2)
    open(os.path.join(a.output, "commands.sh"), "w").write(
        "#!/usr/bin/env bash\n" + "\n".join(cmds or ["# " + " ".join(sys.argv)]) + "\n")
    shutil.copy(os.path.join(os.path.dirname(os.path.abspath(__file__)), "environment.yml"),
                os.path.join(a.output, "environment.yml"))
    try:
        import importlib.util
        _p = os.path.join(os.path.dirname(os.path.abspath(__file__)), "mtb_wgs_html_report.py")
        _spec = importlib.util.spec_from_file_location("mtb_wgs_html_report", _p)
        _m = importlib.util.module_from_spec(_spec)
        _spec.loader.exec_module(_m)
        _m.main(["--result", os.path.join(a.output, "result.json"), "--out", os.path.join(a.output, "report.html")])
    except Exception as e:  # the HTML report is optional
        print(f"[mtb-wgs] HTML report skipped: {e}")
    print(f"{a.sample}: {cat}\nReport: {os.path.join(a.output, 'report.md')}")
    return cat


if __name__ == "__main__":
    main()
