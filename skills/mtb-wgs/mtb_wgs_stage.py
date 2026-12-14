#!/usr/bin/env python3
"""Helpers that make tb-profiler survive real-world Colab / Drive / Windows paths.

Fixes three problems seen in the Colab run:
  1. Spaces in paths ("ClawBio Hackathone") are not quoted by tb-profiler, so
     Trimmomatic receives the path split in two  ->  "Unknown trimmer: ..._TU".
     We copy inputs into a space-free scratch folder and run there.
  2. The JVM prints warnings such as "[0.001s][warning][os,container] Cgroup ..."
     to STDOUT. snpEff writes the annotated VCF to STDOUT, so those lines landed
     at the top of the VCF and `bcftools sort` failed with
     "Input is not detected as bcf or vcf format".  We send JVM logging to stderr.
  3. A single .fastq.gz downloaded from the NCBI SRA browser is usually
     INTERLEAVED paired-end. Passing it as one file treats mates as unrelated
     reads. We detect this and split it into _1 / _2.
"""
import gzip
import importlib.util
import os
import re
import shutil
import subprocess
import sys
import tempfile
import types
from pathlib import Path

JVM_QUIET = "-Xlog:disable -Xlog:all=warning:stderr"


def java_safe_env(base=None):
    """Environment in which every JVM (snpEff, Trimmomatic, GATK) logs to stderr."""
    env = dict(os.environ if base is None else base)
    opts = env.get("JAVA_TOOL_OPTIONS", "")
    if "-Xlog:disable" not in opts:
        env["JAVA_TOOL_OPTIONS"] = (opts + " " + JVM_QUIET).strip()
    return env


# --------------------------------------------------------------------------- FASTQ
def _open(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def _mate_key(header):
    """Return (pair_id, mate) for a FASTQ header, or (None, None)."""
    tok = header.strip().split()
    first = tok[0] if tok else ""
    m = re.match(r"^(@\S+)/([12])$", first)                 # @name/1
    if m:
        return m.group(1), m.group(2)
    m = re.match(r"^(@\S+\.\d+)\.([12])$", first)           # @SRR123.45.1  (SRA style)
    if m:
        return m.group(1), m.group(2)
    if len(tok) > 1:
        m = re.match(r"^([12]):[YN]:", tok[1])              # Casava 1.8: "1:N:0:ACGT"
        if m:
            return first, m.group(1)
    return None, None


def is_interleaved(path, n_pairs=3):
    """True if the first records alternate mate 1 / mate 2 of the same fragment."""
    heads = []
    with _open(path) as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                heads.append(line)
            if len(heads) >= 2 * n_pairs:
                break
    if len(heads) < 2 * n_pairs:
        return False
    for i in range(0, len(heads), 2):
        k1, m1 = _mate_key(heads[i])
        k2, m2 = _mate_key(heads[i + 1])
        if k1 is None or k1 != k2 or (m1, m2) != ("1", "2"):
            return False
    return True


def deinterleave(path, out1, out2):
    """Split an interleaved FASTQ(.gz) into two gzip files. Returns read-pair count."""
    n = 0
    with _open(path) as fh, gzip.open(out1, "wt", compresslevel=3) as o1, \
            gzip.open(out2, "wt", compresslevel=3) as o2:
        while True:
            r1 = [fh.readline() for _ in range(4)]
            if not r1[0]:
                break
            r2 = [fh.readline() for _ in range(4)]
            if not r2[0]:
                raise ValueError("odd number of reads - file is not cleanly interleaved")
            o1.writelines(r1)
            o2.writelines(r2)
            n += 1
    return n


def stage_inputs(inputs, scratch):
    """Copy/convert inputs into `scratch` (a path with no spaces). Returns (paths, notes)."""
    notes, staged = [], []
    for p in inputs:
        low = p.lower()
        base = os.path.basename(p).replace(" ", "_")
        if low.endswith((".fastq.gz", ".fq.gz", ".fastq", ".fq")) and len(inputs) == 1 \
                and is_interleaved(p):
            stem = re.sub(r"\.(fastq|fq)(\.gz)?$", "", base, flags=re.I)
            o1 = os.path.join(scratch, stem + "_1.fastq.gz")
            o2 = os.path.join(scratch, stem + "_2.fastq.gz")
            n = deinterleave(p, o1, o2)
            notes.append(f"Interleaved FASTQ detected -> split into {n:,} read pairs")
            return [o1, o2], notes
        dest = os.path.join(scratch, base)
        shutil.copyfile(p, dest)
        staged.append(dest)
        if low.endswith(".bam") and os.path.exists(p + ".bai"):
            shutil.copyfile(p + ".bai", dest + ".bai")
    return staged, notes


# ------------------------------------------------------------------- tb-profiler run
def run_tbprofiler_safe(inputs, sample, outdir, threads=4, keep_scratch=False):
    """Run `tb-profiler profile` in a space-free scratch dir and copy results to outdir.

    Returns (command_list, path_to_results_json_inside_outdir).
    """
    if not shutil.which("tb-profiler"):
        sys.exit("tb-profiler not found. Install: mamba install -c conda-forge -c bioconda tb-profiler")
    scratch = tempfile.mkdtemp(prefix="mtbwgs_")          # e.g. /tmp/mtbwgs_ab12cd  (no spaces)
    try:
        staged, notes = stage_inputs(list(inputs), scratch)
        for n in notes:
            print("[mtb-wgs]", n)
        work = os.path.join(scratch, "tbp")
        cmd = ["tb-profiler", "profile", "-p", sample, "--dir", work, "--threads", str(threads)]
        if staged[0].lower().endswith(".bam"):
            cmd += ["--bam", staged[0]]
        else:
            cmd += ["-1", staged[0]] + (["-2", staged[1]] if len(staged) > 1 else [])
        print("[mtb-wgs] running:", " ".join(cmd))
        subprocess.run(cmd, check=True, env=java_safe_env())

        res_src = os.path.join(work, "results", f"{sample}.results.json")
        if not os.path.exists(res_src):
            raise FileNotFoundError(f"tb-profiler finished but {res_src} is missing")
        res_dir = os.path.join(outdir, "results")
        os.makedirs(res_dir, exist_ok=True)
        res_dst = os.path.join(res_dir, f"{sample}.results.json")
        shutil.copyfile(res_src, res_dst)
        for sub in ("vcf",):                               # small, useful for audit; BAM is large
            src = os.path.join(work, sub)
            if os.path.isdir(src):
                shutil.copytree(src, os.path.join(outdir, sub), dirs_exist_ok=True)
        return cmd, res_dst
    finally:
        if not keep_scratch:
            shutil.rmtree(scratch, ignore_errors=True)


def load_sibling(name, filename):
    """Load a sibling module in skills/mtb-wgs without mutating sys.path."""
    here = Path(__file__).resolve().parent
    spec = importlib.util.spec_from_file_location(name, here / filename)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def load_reproducibility(repo_root):
    """Import clawbio.common.reproducibility without requiring optional CLI deps (e.g. PyYAML)."""
    repo_root = Path(repo_root)
    if str(repo_root) not in sys.path:
        sys.path.insert(0, str(repo_root))
    try:
        from clawbio.common import reproducibility
        return reproducibility
    except ModuleNotFoundError as exc:
        if exc.name != "yaml":
            raise

    common_dir = repo_root / "clawbio" / "common"
    pkg_cb = types.ModuleType("clawbio")
    pkg_cb.__path__ = [str(repo_root / "clawbio")]
    pkg_common = types.ModuleType("clawbio.common")
    pkg_common.__path__ = [str(common_dir)]
    sys.modules["clawbio"] = pkg_cb
    sys.modules["clawbio.common"] = pkg_common

    for mod_name in ("checksums", "textio", "reproducibility"):
        full_name = f"clawbio.common.{mod_name}"
        spec = importlib.util.spec_from_file_location(full_name, common_dir / f"{mod_name}.py")
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        sys.modules[full_name] = mod
        spec.loader.exec_module(mod)
    return sys.modules["clawbio.common.reproducibility"]
