#!/usr/bin/env python3
"""One command: reads / BAM / VCF / TB-Profiler JSON  ->  report.md + result.json + report.html

Wraps your existing mtb_wgs.py WITHOUT editing it:
  * FASTQ/BAM: stage inputs (space-free, de-interleave), run tb-profiler with quiet JVM, then hand the
    resulting *.results.json to mtb_wgs.py (its existing .json route) for classification + report.md.
  * VCF / JSON / --demo: passed straight to mtb_wgs.py.
  * Finally renders report.html with make_html_report.py.

Examples
  python run_mtb.py --demo --output out_demo
  python run_mtb.py --input "/content/drive/MyDrive/My Folder/S1.fastq.gz" --sample S1 --output /content/out_S1
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mtb_wgs_html_report as make_html_report  # noqa: E402
import mtb_wgs_stage as mtb_stage         # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", nargs="+")
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--output", required=True)
    ap.add_argument("--demo", action="store_true")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mtb-wgs", default=os.path.join(HERE, "mtb_wgs.py"), help="path to mtb_wgs.py")
    a = ap.parse_args(argv)
    out = os.path.abspath(a.output)
    os.makedirs(out, exist_ok=True)
    env = mtb_stage.java_safe_env()
    tbp_json, cmd_lines = None, []

    if a.demo:
        call = [sys.executable, a.mtb_wgs, "--demo", "--output", out]
    else:
        if not a.input:
            ap.error("provide --input or --demo")
        first = a.input[0].lower()
        if first.endswith((".vcf", ".vcf.gz", ".json")):
            call = [sys.executable, a.mtb_wgs, "--input", a.input[0], "--sample", a.sample, "--output", out]
            if first.endswith(".json"):
                tbp_json = a.input[0]
        else:
            cmd, tbp_json = mtb_stage.run_tbprofiler_safe(a.input, a.sample, out, threads=a.threads)
            cmd_lines.append(" ".join(cmd))
            call = [sys.executable, a.mtb_wgs, "--input", tbp_json, "--sample", a.sample, "--output", out]

    print("[run_mtb]", " ".join(call))
    subprocess.run(call, check=True, env=env)

    if cmd_lines:  # keep the real tb-profiler command in commands.sh for reproducibility
        with open(os.path.join(out, "commands.sh"), "a") as fh:
            fh.write("\n# tb-profiler step (run by run_mtb.py)\n" + "\n".join(cmd_lines) + "\n")

    html_args = ["--result", os.path.join(out, "result.json")]
    if tbp_json and os.path.exists(tbp_json):
        html_args += ["--tbprofiler", tbp_json]
    make_html_report.main(html_args)


if __name__ == "__main__":
    main()
