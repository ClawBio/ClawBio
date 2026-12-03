#!/usr/bin/env python3
"""Readiness check for the single-nucleus BJ-Expression setup.

Two stages, one question each:

  machine   Can this machine run the pipeline? (system, memory, CPUs, disk, tools, network, sign-ins)
  install   Is everything installed as the setup guide says? (pipeline tag, sandboxes, references,
            repaired scripts, wrapper, driver)

Collectors read facts. Pure evaluators judge them, so the same judgement can be made from a saved
profile (--input), for example one an IT team filled in. Nothing is installed, changed or deleted.
The only network traffic is an HTTP HEAD request to each host the setup needs; --offline skips it.
"""
from __future__ import annotations

import argparse
import getpass
import hashlib
import json
import math
import os
import platform
import re
import shlex
import shutil
import socket
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

_PROJECT_ROOT = Path(__file__).resolve().parents[2]
if str(_PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(_PROJECT_ROOT))

from clawbio.common.reproducibility import (  # noqa: E402
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)
from clawbio.common.report import skill_version  # noqa: E402

SKILL_DIR = Path(__file__).resolve().parent
SKILL_VERSION = skill_version(__file__)
GIB = 1024 ** 3

DISCLAIMER = (
    "ClawBio is a research and educational tool. It is not a medical device "
    "and does not provide clinical diagnoses. Consult a healthcare "
    "professional before making any medical decisions."
)

# ---- requirements (the setup guide states the same numbers) ----
MIN_MEMORY_GIB = 64.0      # lets STAR run more than one sample at the same time smoothly
FAIL_MEMORY_GIB = 60.0     # below this the machine is too small; between is "slightly under"
RECOMMENDED_CPUS = 8
DISK_OK_GB = 400.0
DISK_FAIL_GB = 150.0
MEMORY_HEADROOM_PERCENT = 10

PIPELINE_TAG = "2.0.0-sn6"
APPTAINER_VERSION = "1.5.4"
EXPECTED_SANDBOXES = 16
REQUIRED_HOSTS = ["github.com", "api.github.com", "quay.io", "public.ecr.aws", "conda.anaconda.org",
                  "pypi.org", "files.pythonhosted.org"]
LICENCE_HOST = "www.bioskryb.com"
S3_HOST = "s3.us-east-1.amazonaws.com"

R15 = "public.ecr.aws-v2u5x5f1-basejumper-custom_r_nf_rnaseq_0.15.img"
CT04 = "public.ecr.aws-v2u5x5f1-basejumper-rnaseq_celltype_0.4.img"
REPAIR_PREFIXES = {
    "create_master_stats_scrnaseqwf.R": "65269e99",
    "htseq_summarydf_to_matrix.R": "aef6755b",
    "scrnaseq_celltype_refactored_pipeline.R": "8015dc2b",
}
REPAIR_SANDBOXES = {
    "create_master_stats_scrnaseqwf.R": R15,
    "htseq_summarydf_to_matrix.R": R15,
    "scrnaseq_celltype_refactored_pipeline.R": CT04,
}
REPORT_FILES = ["prepare_report.json", "housekeeping_report.json", "celltype_report.json"]
RDS_RELATIVE = "dev-resources/rnaseq_celltype_qbio/db_celltype_qbio.RDS"
INDEX_RELATIVE = "genomes/Homo_sapiens/NCBI/GRCh38/Sequence/star_2711b_sparseD3_rebuild"
INDEX_FILES = ["SA", "SAindex", "Genome", "genomeParameters.txt", "chrName.txt"]
INDEX_PARAMS = {"genomeSAsparseD": "3", "sjdbOverhang": "100"}
CGROUP_MEMORY_FILES = ["/sys/fs/cgroup/memory.max", "/sys/fs/cgroup/memory/memory.limit_in_bytes"]

REQUIRED_TOOLS = ["git", "curl", "python3"]
RECOMMENDED_TOOLS = ["tmux", "uv"]
INFO_TOOLS = ["docker", "apptainer", "java", "nextflow", "micromamba", "gh", "aws", "s5cmd"]
ENV_FLAGS = ["ANTHROPIC_API_KEY", "CCLOUD_API_KEY", "NXF_VER"]

STATUS_RANK = {"fail": 0, "unknown": 1, "warn": 2, "info": 3, "pass": 4}


class SetupCheckError(Exception):
    """A user-facing failure (bad arguments, an output folder that already holds results)."""


# ──────────────────────────────────────────────
# Pure helpers
# ──────────────────────────────────────────────

def _num(value) -> float | None:
    """A real, finite, non-negative number, or None. Booleans and strings are not numbers here."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return float(value) if math.isfinite(value) and value >= 0 else None


def parse_meminfo(text: str) -> dict | None:
    fields: dict[str, float] = {}
    for line in text.splitlines():
        m = re.match(r"^(MemTotal|MemAvailable):\s+(\d+)\s*kB\s*$", line)
        if m:
            fields[m.group(1)] = int(m.group(2)) / (1024 * 1024)
    if "MemTotal" not in fields:
        return None
    return {"total_gib": fields["MemTotal"], "available_gib": fields.get("MemAvailable")}


def effective_memory_gib(total_gib: float, cgroup_values: list[str]) -> float:
    """Total memory, or a lower container limit when there is one ('max' and huge values mean unlimited)."""
    total = float(total_gib)
    for raw in cgroup_values:
        raw = (raw or "").strip()
        if raw.isdigit() and 0 < int(raw) < total * GIB:
            total = int(raw) / GIB
    return total


def classify_memory(gib) -> str:
    v = _num(gib)
    if v is None:
        return "unknown"
    return "pass" if v >= MIN_MEMORY_GIB else "warn" if v >= FAIL_MEMORY_GIB else "fail"


def classify_disk(gb) -> str:
    v = _num(gb)
    if v is None:
        return "unknown"
    return "pass" if v >= DISK_OK_GB else "warn" if v >= DISK_FAIL_GB else "fail"


def sha_prefix(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()[:8]


def effective_memory(profile: dict) -> float | None:
    mem = profile.get("memory") or {}
    total, limit = _num(mem.get("total_gib")), _num(mem.get("limit_gib"))
    if total is None and limit is None:
        return None
    if total is None:
        return limit
    return min(total, limit) if limit is not None else total


def recommend_limits(profile: dict) -> dict | None:
    """What to give the pipeline: every CPU and the memory minus 10 percent headroom, in whole GB."""
    cpus = _num((profile.get("cpu") or {}).get("count"))
    mem = effective_memory(profile)
    if cpus is None or mem is None or cpus < 1:
        return None
    return {"max_cpus": int(cpus), "max_memory": f"{int(mem * (100 - MEMORY_HEADROOM_PERCENT) // 100)}.GB"}


# ──────────────────────────────────────────────
# Evaluation (pure)
# ──────────────────────────────────────────────

def chk(check_id: str, label: str, status: str, level: str, found: str, needed: str = "", fix: str = "") -> dict:
    return {"id": check_id, "label": label, "status": status, "level": level, "found": found,
            "needed": needed, "fix": fix}


def _by_level(ok: bool | None, level: str) -> str:
    """pass/fail for a boolean fact; a recommended failure is only a warning."""
    if ok is None:
        return "unknown"
    return "pass" if ok else ("fail" if level == "required" else "warn")


def evaluate_machine(profile: dict, s3: bool = False, extra_hosts: tuple = ()) -> list[dict]:
    out: list[dict] = []
    osd = profile.get("os") or {}
    system = osd.get("system")
    out.append(chk("os", "Operating system", "unknown" if not system else "pass" if system == "Linux" else "fail",
                   "required", f"{system} {osd.get('kernel', '')}".strip() if system else "unreadable", "Linux",
                   "The setup runs on Linux. Use a Linux machine, such as a Carolina Cloud container."))
    tested = bool(osd.get("gvisor"))
    out.append(chk("platform", "Platform", "info", "info",
                   "Carolina Cloud style container (gVisor): the tested platform" if tested else
                   "Other Linux: unverified (the setup has been tested only on Carolina Cloud containers)",
                   "", "" if tested else "Expect to adapt the container steps (Apptainer sandboxes) to your system."))
    user = profile.get("user") or {}
    out.append(chk("home_writable", "Home folder is writable", _by_level(user.get("home_writable"), "required"),
                   "required", {True: "yes", False: "no", None: "unreadable"}[user.get("home_writable")], "yes",
                   "Everything is installed under your home folder, so it must be writable."))
    mem = effective_memory(profile)
    status = classify_memory(mem)
    fix = {"fail": "Resize the machine to at least 64 GiB of memory in the Carolina Cloud dashboard (or choose a "
                   "larger machine), then run this check again. STAR needs it to run more than one sample at "
                   "the same time.",
           "warn": "Slightly under 64 GiB. Memory reported by a machine is often a little below its nominal size, "
                   "so a 64 GiB machine may show this. If the machine is smaller, resize it.",
           "unknown": "Memory could not be read. Run this check on the machine itself, or send your IT team the "
                      "profile to fill in.", "pass": ""}[status]
    out.append(chk("memory", "Memory", status, "required", f"{mem:.1f} GiB" if mem is not None else "unreadable",
                   "64 GiB or more", fix))
    cpus = _num((profile.get("cpu") or {}).get("count"))
    out.append(chk("cpus", "CPUs", "unknown" if cpus is None else "pass" if cpus >= RECOMMENDED_CPUS else "warn",
                   "recommended", f"{int(cpus)}" if cpus is not None else "unreadable", "8 or more",
                   "" if cpus is not None and cpus >= RECOMMENDED_CPUS else
                   "Fewer CPUs run fewer samples at once and take longer. Add CPUs in the Carolina Cloud dashboard "
                   "if you can."))
    disk = profile.get("disk") or {}
    free = disk.get("home_free_gb")
    status = classify_disk(free)
    out.append(chk("disk_home", "Free disk in your home folder", status, "required",
                   f"{free:.0f} GB" if _num(free) is not None else "unreadable",
                   "400 GB or more (stop below 150 GB)",
                   {"fail": "Too little space. Increase the disk allocation (`ccloud update <name> --disk N` or the "
                            "dashboard), then run this check again.",
                    "warn": "Enough to start, but a project will need more. Increase the disk allocation before a "
                            "large run.",
                    "unknown": "Disk space could not be read.", "pass": ""}[status]))
    root_free = disk.get("root_free_gb")
    out.append(chk("disk_root", "Free space on the OS disk", "info", "info",
                   f"{root_free:.0f} GB" if _num(root_free) is not None else "unreadable", "",
                   "The OS disk is small. Keep all data under your home folder."))
    tools = profile.get("tools") or {}
    for name in REQUIRED_TOOLS + RECOMMENDED_TOOLS + INFO_TOOLS:
        level = "required" if name in REQUIRED_TOOLS else "recommended" if name in RECOMMENDED_TOOLS else "info"
        version = tools.get(name)
        if level == "info":
            note = {"docker": "Not needed: the pipeline runs through Apptainer sandboxes.",
                    "apptainer": "Installed in the 'install the pipeline tools' step.",
                    "java": "Installed in the 'install the pipeline tools' step.",
                    "nextflow": "Installed in the 'install the pipeline tools' step.",
                    "gh": "Optional: the setup needs no GitHub account.", "aws": "Needed only for S3 downloads.",
                    "s5cmd": "Optional: fast transfers to your S3 bucket."}.get(name, "")
            out.append(chk(f"tool:{name}", name, "info", "info", version or "not installed", "", note))
        else:
            out.append(chk(f"tool:{name}", name, "pass" if version else ("fail" if level == "required" else "warn"),
                           level, version or "not installed", "installed",
                           "" if version else f"Install {name}. Ask your IT team or see the setup guide."))
    out.append(chk("mount:s3", "S3 bucket mount (~/ccloud-s3)", "info", "info",
                   "mounted" if (profile.get("mounts") or {}).get("ccloud_s3") else "not mounted", "",
                   "Used to archive results; large transfers should use s5cmd or the AWS CLI."))
    limits = profile.get("limits") or {}
    out.append(chk("limits", "Open files and processes", "info", "info",
                   f"{limits.get('open_files', '?')} files, {limits.get('processes', '?')} processes", "", ""))
    out.append(chk("env", "Environment flags set", "info", "info",
                   ", ".join(f"{k}={'yes' if v else 'no'}" for k, v in (profile.get("env") or {}).items()) or "none",
                   "", "Only whether each is set; values are never read."))
    out.extend(_network_checks(profile, s3, extra_hosts))
    signins = profile.get("signins") or {}
    for name, note in (("gh", "Sign in during setup: `! gh auth login`."),
                       ("aws", "Needed only for S3 downloads: `! aws login`.")):
        v = signins.get(name)
        out.append(chk(f"signin:{name}", f"{name} sign-in", "info", "info",
                       "signed in" if v else "not signed in" if v is False else "not checked", "", note))
    return out


def _network_checks(profile: dict, s3: bool, extra_hosts: tuple) -> list[dict]:
    net = profile.get("network") or {}
    if not net.get("checked"):
        return [chk("network", "Network", "info", "info", "not checked (offline)", "",
                    "Run the check without --offline on the machine to test the hosts the setup needs.")]
    out = [chk("proxy", "Proxy configured", "info", "info", "yes" if net.get("proxy") else "no", "", "")]
    hosts = net.get("hosts") or {}
    wanted = [(h, "required") for h in REQUIRED_HOSTS] + [(LICENCE_HOST, "recommended")]
    if s3:
        wanted.append((S3_HOST, "required"))
    wanted += [(h, "required") for h in extra_hosts]
    for host, level in wanted:
        r = hosts.get(host)
        if r is None:
            out.append(chk(f"host:{host}", host, "unknown", level, "not tested", "reachable over HTTPS",
                           "Run the check again without --offline."))
            continue
        ok = isinstance(r.get("status"), int)
        out.append(chk(f"host:{host}", host, _by_level(ok, level), level,
                       f"HTTP {r['status']}" if ok else f"no answer ({r.get('error') or 'unknown error'})",
                       "reachable over HTTPS",
                       "" if ok else f"Ask your IT team to allow outbound HTTPS (port 443) to {host}, then run "
                                     f"this check again."))
    return out


def evaluate_install(profile: dict) -> list[dict]:
    inst = profile.get("install") or {}
    out: list[dict] = []
    pipe = inst.get("pipeline") or {}
    ok_tag = bool(pipe.get("exists")) and pipe.get("tag") == PIPELINE_TAG
    found = (f"{pipe.get('tag') or 'no tag'} in {pipe.get('path')}" if pipe.get("exists")
             else f"folder not found: {pipe.get('path')}")
    out.append(chk("pipeline_tag", "Pipeline is at its pinned tag", "pass" if ok_tag else "fail", "required", found,
                   PIPELINE_TAG, "" if ok_tag else
                   f"Download and unzip bj-expression-{PIPELINE_TAG}.zip again (setup guide: install the pipeline). "
                   f"Do not use any other tag."))
    clean = pipe.get("clean")
    out.append(chk("pipeline_clean", "Pipeline folder has no edits",
                   "unknown" if clean is None else "pass" if clean else "fail", "required",
                   {True: "clean", False: "has local changes", None: "not checked"}[clean], "clean",
                   "" if clean else "Do not edit the pipeline folder. Unzip a fresh copy."))
    tools = inst.get("tools") or {}
    java = tools.get("java")
    out.append(chk("java", "Java 17", "pass" if java and str(java).startswith("17") else "fail", "required",
                   java or "not found", "17", "Install the pipeline tools again (setup guide: install the pipeline "
                                              "tools)."))
    app = tools.get("apptainer")
    app_status = "fail" if not app else "pass" if app == APPTAINER_VERSION else "warn"
    out.append(chk("apptainer", "Apptainer", app_status, "required", app or "not found", APPTAINER_VERSION,
                   "" if app_status == "pass" else
                   "Install the pipeline tools again." if not app else
                   f"The setup was tested with Apptainer {APPTAINER_VERSION}."))
    sb = inst.get("sandboxes") or {}
    n = sb.get("count")
    out.append(chk("sandboxes", "Container sandboxes", "pass" if n == EXPECTED_SANDBOXES else "fail", "required",
                   f"{n} folders" if n is not None else "not found", f"{EXPECTED_SANDBOXES} folders",
                   "" if n == EXPECTED_SANDBOXES else
                   "Build the container sandboxes (setup guide: build the container sandboxes)."))
    out.append(chk("sandbox_config", "sandbox.config", "pass" if sb.get("config") else "fail", "required",
                   "found" if sb.get("config") else "missing", "present",
                   "" if sb.get("config") else "Build the container sandboxes; the builder writes this file."))
    refs = inst.get("references") or {}
    reports = refs.get("reports") or {}
    missing = [r for r in REPORT_FILES if not reports.get(r)]
    out.append(chk("references_reports", "Reference build reports", "fail" if missing else "pass", "required",
                   "all three found" if not missing else "missing: " + ", ".join(missing), "all three",
                   "" if not missing else "Unpack the references archive again (setup guide: install the references)."))
    out.append(chk("references_rds", "Cell-typing reference", "pass" if refs.get("rds") else "fail", "required",
                   "found" if refs.get("rds") else "missing", "present",
                   "" if refs.get("rds") else "Unpack the references archive again."))
    files = refs.get("index_files") or {}
    params = refs.get("index_params") or {}
    bad = [f for f in INDEX_FILES if not files.get(f)]
    wrong = [f"{k}={params.get(k)}" for k, v in INDEX_PARAMS.items() if params.get(k) != v]
    out.append(chk("star_index", "STAR index (2.7.11b, sparse)", "pass" if not bad and not wrong else "fail",
                   "required",
                   "complete" if not bad and not wrong else "; ".join(
                       (["missing: " + ", ".join(bad)] if bad else []) + (["wrong: " + ", ".join(wrong)] if wrong else [])),
                   "all index files, genomeSAsparseD 3, sjdbOverhang 100",
                   "" if not bad and not wrong else "Unpack the references archive again. A 'finished' line is not "
                                                    "proof that the index is complete."))
    repairs = inst.get("repairs") or {}
    for name, prefix in REPAIR_PREFIXES.items():
        have = repairs.get(name)
        out.append(chk(f"repair:{name}", f"Repaired script {name}", "pass" if have == prefix else "fail", "required",
                       have or "not found", prefix, "" if have == prefix else
                       "Run apply_patches.sh --sandboxes <sandbox folder> from the patches repository. A REFUSED "
                       "message means the image changed upstream."))
    wrapper = inst.get("wrapper") or {}
    w_ok = bool(wrapper.get("exists")) and wrapper.get("clean") is not False
    out.append(chk("wrapper", "bj-expression wrapper (ClawBio)", "pass" if w_ok else "fail", "required",
                   "found and clean" if w_ok else "missing or has local changes", "present and clean",
                   "" if w_ok else "Set up the wrapper worktree again (setup guide: get ClawBio and its skills)."))
    drv = inst.get("driver") or {}
    if not drv.get("exists"):
        out.append(chk("driver", "Batch driver", "info", "info", "not installed (needed only for batch runs)", "",
                       "Install it with the setup guide's driver step if you will run batches."))
    else:
        ok = bool(drv.get("named_driver")) and drv.get("clean") is not False
        out.append(chk("driver", "Batch driver", "pass" if ok else "fail", "required",
                       "installed" if ok else "wrong folder name or has local changes", "folder named `driver`, clean",
                       "" if ok else "Install it again into ~/snRNA-Data/driver (setup guide: install the batch driver); the driver "
                                     "writes its folders next to itself."))
    pids = inst.get("nextflow_running") or []
    out.append(chk("nextflow_running", "No other Nextflow run is active", "warn" if pids else "pass", "recommended",
                   f"process IDs {', '.join(map(str, pids))}" if pids else "none", "none",
                   "Wait for the other run to finish before starting a new one." if pids else ""))
    return out


def evaluate(profile: dict, stage: str = "machine", s3: bool = False, extra_hosts: tuple = ()) -> list[dict]:
    if stage == "install":
        return evaluate_install(profile)
    return evaluate_machine(profile, s3=s3, extra_hosts=extra_hosts)


def verdict_of(checks: list[dict]) -> str:
    required = [c for c in checks if c["level"] == "required"]
    if any(c["status"] == "fail" for c in required):
        return "NO_GO"
    if any(c["status"] == "unknown" for c in required):
        return "INCONCLUSIVE"
    if any(c["status"] in ("warn", "unknown") for c in checks):
        return "GO_WITH_WARNINGS"
    return "GO"


# ──────────────────────────────────────────────
# Collectors (read the machine; change nothing)
# ──────────────────────────────────────────────

def probe_host(target: str, timeout: float = 15.0) -> dict:
    """HEAD request to a host. Any HTTP answer counts as reachable; no data of yours is sent."""
    url = target if "://" in target else f"https://{target}/"
    parts = urllib.parse.urlparse(url)
    result = {"dns": False, "status": None, "error": None}
    try:
        socket.getaddrinfo(parts.hostname, parts.port or (443 if parts.scheme == "https" else 80))
        result["dns"] = True
    except OSError as exc:
        result["error"] = f"DNS: {exc}"
        return result
    try:
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            result["status"] = resp.status
    except urllib.error.HTTPError as exc:
        result["status"] = exc.code
    except (urllib.error.URLError, OSError, ValueError) as exc:
        result["error"] = str(getattr(exc, "reason", exc))
    return result


def _run(cmd: list[str], timeout: float = 10.0) -> subprocess.CompletedProcess | None:
    try:
        return subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired):
        return None


def tool_version(name: str, bin_dirs: list[Path] | None = None) -> str | None:
    path = None
    for d in bin_dirs or []:
        cand = Path(d) / name
        if cand.is_file() and os.access(cand, os.X_OK):
            path = str(cand)
            break
    path = path or shutil.which(name)
    if not path:
        return None
    if name == "python3":
        return platform.python_version()
    if name in ("nextflow", "docker"):
        return "present"  # nextflow --version can try to download; docker's version is not needed
    flag = {"java": "-version", "tmux": "-V", "s5cmd": "version"}.get(name, "--version")
    r = _run([path, flag])
    if r is None:
        return "present"
    m = re.search(r"\d+(?:\.\d+)+[0-9a-z.]*", (r.stdout or "") + " " + (r.stderr or ""))
    return m.group(0).rstrip(".") if m else "present"


def collect_machine(offline: bool = False, home: Path | None = None, s3: bool = False, extra_hosts: tuple = (),
                    tool_bin: Path | None = None) -> dict:
    home = Path(home) if home else Path.home()
    try:
        release = platform.release()
        proc_version = Path("/proc/version").read_text() if Path("/proc/version").exists() else ""
    except OSError:
        release, proc_version = "", ""
    gvisor = "gvisor" in release.lower() or "gvisor" in proc_version.lower()
    container = gvisor or Path("/.dockerenv").exists() or Path("/run/.containerenv").exists()
    try:
        with tempfile.NamedTemporaryFile(dir=home, prefix=".setup-check-"):
            writable = True
    except OSError:
        writable = False
    sudo = None
    if shutil.which("sudo"):
        r = _run(["sudo", "-n", "true"], timeout=5)
        sudo = None if r is None else r.returncode == 0
    mem = None
    try:
        mem = parse_meminfo(Path("/proc/meminfo").read_text())
    except OSError:
        mem = None  # unreadable: memory stays unknown and the check reports it as unknown
    memory = {"total_gib": mem["total_gib"] if mem else None, "available_gib": mem["available_gib"] if mem else None,
              "limit_gib": None}
    if mem:
        cg = []
        for f in CGROUP_MEMORY_FILES:
            try:
                cg.append(Path(f).read_text())
            except OSError:
                continue  # no such limit file on this system (cgroup v1 or v2 differ); try the next
        eff = effective_memory_gib(mem["total_gib"], cg)
        memory["limit_gib"] = eff if eff < mem["total_gib"] else None
    try:
        cpus = len(os.sched_getaffinity(0))
    except AttributeError:
        cpus = os.cpu_count()
    try:
        import resource
        limits = {"open_files": resource.getrlimit(resource.RLIMIT_NOFILE)[0],
                  "processes": resource.getrlimit(resource.RLIMIT_NPROC)[0]}
    except (ImportError, ValueError, OSError):
        limits = {}
    bins = [Path(tool_bin)] if tool_bin else [Path.home() / "envs" / "bj-expression" / "bin"]
    tools = {name: tool_version(name, bins) for name in REQUIRED_TOOLS + RECOMMENDED_TOOLS + INFO_TOOLS}
    proxy = any(os.environ.get(k) for k in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY"))
    profile = {
        "os": {"system": platform.system(), "kernel": release, "container": container, "gvisor": gvisor},
        "user": {"name": getpass.getuser(), "home": str(home), "home_writable": writable, "sudo": sudo},
        "cpu": {"count": cpus},
        "memory": memory,
        "disk": {"home_free_gb": shutil.disk_usage(home).free / 1e9, "root_free_gb": shutil.disk_usage("/").free / 1e9},
        "limits": limits,
        "tools": tools,
        "mounts": {"ccloud_s3": (home / "ccloud-s3").is_dir()},
        "env": {k: bool(os.environ.get(k)) for k in ENV_FLAGS},  # only whether each is set, never the value
        "network": {"checked": False, "proxy": proxy, "hosts": {}},
        "signins": {"gh": None, "aws": None},
    }
    if not offline:
        hosts = REQUIRED_HOSTS + [LICENCE_HOST] + ([S3_HOST] if s3 else []) + list(extra_hosts)
        profile["network"] = {"checked": True, "proxy": proxy, "hosts": {h: probe_host(h) for h in hosts}}
        if tools.get("gh"):
            r = _run(["gh", "auth", "status"], timeout=20)
            profile["signins"]["gh"] = None if r is None else r.returncode == 0
        if tools.get("aws"):
            r = _run(["aws", "sts", "get-caller-identity"], timeout=20)
            profile["signins"]["aws"] = None if r is None else r.returncode == 0
    return profile


def _git_clean(path: Path) -> bool | None:
    r = _run(["git", "-C", str(path), "status", "--porcelain"])
    if r is None or r.returncode != 0:
        return None
    return r.stdout.strip() == ""


def collect_pipeline(path: Path) -> dict:
    path = Path(path)
    if not path.is_dir():
        return {"path": str(path), "exists": False, "tag": None, "clean": None}
    r = _run(["git", "-C", str(path), "describe", "--tags", "--exact-match"])
    tag = r.stdout.strip() if r is not None and r.returncode == 0 else None
    return {"path": str(path), "exists": True, "tag": tag, "clean": _git_clean(path)}


def collect_sandboxes(path: Path) -> dict:
    path = Path(path)
    if not path.is_dir():
        return {"count": None, "config": False}
    return {"count": sum(1 for p in path.iterdir() if p.is_dir() and p.name.endswith(".img")),
            "config": (path / "sandbox.config").is_file()}


def collect_repairs(sandboxes: Path) -> dict:
    out = {}
    for name, image in REPAIR_SANDBOXES.items():
        f = Path(sandboxes) / image / "usr" / "local" / "bin" / name
        out[name] = sha_prefix(f.read_bytes()) if f.is_file() else None
    return out


def collect_references(refs: Path) -> dict:
    refs = Path(refs)
    index = refs / INDEX_RELATIVE
    params = {}
    gp = index / "genomeParameters.txt"
    if gp.is_file():
        for line in gp.read_text().splitlines():
            parts = line.split()
            if len(parts) >= 2 and parts[0] in INDEX_PARAMS:
                params[parts[0]] = parts[1]
    return {"reports": {r: (refs / r).is_file() for r in REPORT_FILES},
            "rds": (refs / RDS_RELATIVE).is_file(),
            "index_files": {f: (index / f).is_file() for f in INDEX_FILES},
            "index_params": params}


def collect_folder(path: Path, check_name: bool = False) -> dict:
    path = Path(path)
    info = {"path": str(path), "exists": path.is_dir(), "clean": _git_clean(path) if path.is_dir() else None}
    if check_name:
        info["named_driver"] = path.name == "driver"
    return info


def running_nextflow_pids(proc_root: str = "/proc") -> list[int]:
    """A `java` process whose arguments name the Nextflow jar (a shell that mentions Nextflow does not count)."""
    pids = []
    try:
        entries = os.listdir(proc_root)
    except OSError:
        return []
    for entry in entries:
        if not entry.isdigit():
            continue
        try:
            raw = Path(proc_root, entry, "cmdline").read_bytes()
        except OSError:
            continue
        args = [a.decode(errors="replace") for a in raw.split(b"\0") if a]
        if args and os.path.basename(args[0]) == "java" and any(
                re.search(r"(^|/)nextflow[^/]*\.jar$", a) or "nextflow.cli.Launcher" in a for a in args[1:]):
            pids.append(int(entry))
    return sorted(pids)


def collect_install(paths: dict) -> dict:
    tool_bin = Path(paths["tool_bin"])
    tools = {"java": tool_version("java", [tool_bin]), "apptainer": tool_version("apptainer", [tool_bin]),
             "bin_dir_exists": tool_bin.is_dir()}
    return {"pipeline": collect_pipeline(paths["pipeline"]), "tools": tools,
            "sandboxes": collect_sandboxes(paths["sandboxes"]), "references": collect_references(paths["genomes"]),
            "repairs": collect_repairs(paths["sandboxes"]), "driver": collect_folder(paths["driver"], True),
            "wrapper": collect_folder(paths["wrapper"]), "nextflow_running": running_nextflow_pids()}


# ──────────────────────────────────────────────
# Report and CLI
# ──────────────────────────────────────────────

VERDICT_TEXT = {
    "GO": "Every requirement checked is met. Continue with the setup guide.",
    "GO_WITH_WARNINGS": "You can continue, but read the warnings: each one can slow or stop a later step.",
    "NO_GO": "Do not continue yet. Fix the FAIL rows (see \"What to do next\"), then run this check again.",
    "INCONCLUSIVE": "A required fact could not be read. Run this check on the machine itself, or have your IT team "
                    "fill in a profile.",
}


def render_report(result: dict) -> str:
    lines = [f"# BJ-Expression setup check: {result['stage']} stage", "",
             f"**Verdict: {result['verdict']}**", "", VERDICT_TEXT[result["verdict"]], "",
             f"Checked: {result['generated_at']}", "", "## Checks", "",
             "| Status | Check | Found | Needed |", "|---|---|---|---|"]
    for c in result["checks"]:
        lines.append(f"| {c['status'].upper()} | {c['label']} | {c['found']} | {c['needed'] or ''} |")
    todo = [c for c in result["checks"] if c["status"] in ("fail", "warn", "unknown") and c["fix"]]
    lines += ["", "## What to do next", ""]
    lines += [f"- **{c['label']}** ({c['status'].upper()}): {c['fix']}" for c in todo] or ["- Nothing."]
    rec = result.get("recommended_limits")
    if rec:
        lines += ["", "## Limits to give the pipeline", "",
                  f"Measured on this machine: `--max-cpus {rec['max_cpus']} --max-memory {rec['max_memory']}` "
                  f"(every CPU, and memory minus {MEMORY_HEADROOM_PERCENT} percent headroom). Use these in "
                  f"single runs; the batch driver detects them itself."]
    lines += ["", "## Notes", "",
              "- Only whether an environment variable is set is recorded, never its value.",
              "- Your home folder is shown as `~` and your user name is not recorded, so this report can be shared.", "",
              f"*{DISCLAIMER}*", ""]
    return "\n".join(lines)


def redact(obj, homes: list[str]):
    """Show home folders as `~` so reports do not carry the user's name or folder layout."""
    homes = sorted({h for h in homes if h and h != "/"}, key=len, reverse=True)
    if isinstance(obj, str):
        for h in homes:
            obj = obj.replace(h, "~")
        return obj
    if isinstance(obj, list):
        return [redact(v, homes) for v in obj]
    if isinstance(obj, dict):
        return {k: redact(v, homes) for k, v in obj.items()}
    return obj


def repro_command(args) -> ReproCommand:
    """The command that repeats this run. It writes to <output>.replay so the original bundle is never touched."""
    argv: list = []
    if args.stage != "machine":
        argv += ["--stage", args.stage]
    if args.demo:
        argv += ["--demo"]
    elif args.input:
        argv += ["--input", ReproPath(args.input)]
    else:
        argv += (["--offline"] if args.offline else []) + (["--s3"] if args.s3 else [])
        for host in args.host:
            argv += ["--host", shlex.quote(host)]
    for flag, value in (("--home", args.home), ("--pipeline-dir", args.pipeline_dir),
                        ("--sandboxes-dir", args.sandboxes_dir), ("--genomes-base", args.genomes_base),
                        ("--driver-dir", args.driver_dir), ("--wrapper-dir", args.wrapper_dir),
                        ("--tool-bin", args.tool_bin)):
        if value:
            argv += [flag, ReproPath(value)]
    if args.strict:
        argv += ["--strict"]
    argv += ["--output", '"$OUTPUT_DIR.replay"']
    return ReproCommand(script_path=Path("skills/bj-expression-setup/bj_expression_setup.py"), args=argv,
                        comment="Repeats this check into <this folder>.replay; it never overwrites this bundle.")


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Readiness check for the single-nucleus BJ-Expression setup.")
    p.add_argument("--stage", choices=["machine", "install"], default="machine",
                   help="machine: can this machine run it? install: is everything installed as the guide says?")
    p.add_argument("--input", type=Path, help="A saved profile (JSON) to judge instead of reading this machine")
    p.add_argument("--output", type=Path, help="Output directory (must not already hold results)")
    p.add_argument("--demo", action="store_true", help="Judge a bundled, deliberately short machine (offline)")
    p.add_argument("--offline", action="store_true", help="Do not contact any host")
    p.add_argument("--s3", action="store_true", help="Also require the S3 host (batch driver downloads)")
    p.add_argument("--host", action="append", default=[], help="An extra host that must be reachable (repeatable)")
    p.add_argument("--strict", action="store_true", help="Exit with status 1 when the verdict is NO_GO or INCONCLUSIVE")
    p.add_argument("--home", type=Path, help="Home folder to check (default: yours)")
    for flag, help_ in (("--pipeline-dir", "the pipeline folder"), ("--sandboxes-dir", "the container sandboxes"),
                        ("--genomes-base", "the references folder"), ("--driver-dir", "the batch driver"),
                        ("--wrapper-dir", "the bj-expression wrapper worktree"),
                        ("--tool-bin", "the folder with java and apptainer")):
        p.add_argument(flag, type=Path, help=f"Install stage: {help_}")
    return p


def default_paths(args) -> dict:
    home = Path(args.home) if args.home else Path.home()
    return {"pipeline": args.pipeline_dir or home / f"bj-expression-{PIPELINE_TAG}",
            "sandboxes": args.sandboxes_dir or home / "bj-expression-sandboxes",
            "genomes": args.genomes_base or home / "GenomeReferences" / "refs",
            "driver": args.driver_dir or home / "snRNA-Data" / "driver",
            "wrapper": args.wrapper_dir or home / "ClawBio-worktrees" / "bj-expression-wrapper",
            "tool_bin": args.tool_bin or home / "envs" / "bj-expression" / "bin"}


def run(args) -> int:
    out = args.output
    if out is None:
        raise SetupCheckError("--output is required")
    if out.exists() and any(out.iterdir()):
        raise SetupCheckError(f"{out} already holds results; choose a new output folder")
    if args.demo:
        profile = json.loads((SKILL_DIR / "examples" / "demo_machine_short.json").read_text())
    elif args.input:
        profile = json.loads(Path(args.input).read_text())
    else:
        profile = collect_machine(offline=args.offline, home=args.home, s3=args.s3, extra_hosts=tuple(args.host),
                                  tool_bin=args.tool_bin)
    if args.stage == "install" and "install" not in profile:
        profile["install"] = collect_install(default_paths(args))
    checks = evaluate(profile, args.stage, s3=args.s3, extra_hosts=tuple(args.host))
    limits = recommend_limits(profile)
    homes = [str(Path.home()), str((Path(args.home) if args.home else Path.home())),
             str((profile.get("user") or {}).get("home") or "")]
    profile = redact(profile, homes)
    if isinstance(profile.get("user"), dict):
        profile["user"]["name"] = "(not recorded)"
    checks = redact(checks, homes)
    result = {"skill": "bj-expression-setup", "version": SKILL_VERSION, "stage": args.stage,
              "verdict": verdict_of(checks), "checks": checks, "recommended_limits": limits,
              "profile": profile, "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
              "disclaimer": DISCLAIMER}
    out.mkdir(parents=True, exist_ok=True)
    (out / "report.md").write_text(render_report(result))
    (out / "result.json").write_text(json.dumps(result, indent=2, default=str) + "\n")
    write_portable_commands_sh(out, repro_command(args), repo_root=_PROJECT_ROOT)
    write_environment_yml(out, "clawbio-bj-expression-setup", pip_deps=[])
    write_checksums([out / "report.md", out / "result.json"], out, anchor=out)
    print(f"Verdict: {result['verdict']}")
    print(f"Report: {out / 'report.md'}")
    return 1 if args.strict and result["verdict"] in ("NO_GO", "INCONCLUSIVE") else 0


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return run(args)
    except SetupCheckError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
