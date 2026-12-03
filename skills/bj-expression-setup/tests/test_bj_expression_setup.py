"""Readiness check for the single-nucleus BJ-Expression setup: pure evaluators, collectors and the CLI."""
from __future__ import annotations

import copy
import http.server
import importlib.util
import json
import math
import subprocess
import sys
import threading
from pathlib import Path

import pytest
from hypothesis import given, settings, strategies as st

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "bj_expression_setup.py"
GIB = 1024 ** 3


def load():
    spec = importlib.util.spec_from_file_location("bj_expression_setup_under_test", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


MOD = load()


def ready_profile() -> dict:
    hosts = {h: {"dns": True, "status": 200, "error": None} for h in MOD.REQUIRED_HOSTS + [MOD.LICENCE_HOST]}
    return {
        "os": {"system": "Linux", "kernel": "4.19.0-gvisor", "container": True, "gvisor": True},
        "user": {"name": "tester", "home": "/home/tester", "home_writable": True, "sudo": True},
        "cpu": {"count": 8},
        "memory": {"total_gib": 72.0, "available_gib": 60.0, "limit_gib": None},
        "disk": {"home_free_gb": 900.0, "root_free_gb": 4.0},
        "limits": {"open_files": 1024, "processes": 4096},
        "tools": {"git": "2.47.3", "curl": "8.0", "python3": "3.12.1", "tmux": "3.5a", "uv": "0.9", "docker": None,
                  "apptainer": None, "java": None, "nextflow": None, "micromamba": None, "gh": "2.1",
                  "aws": None, "s5cmd": None},
        "mounts": {"ccloud_s3": True},
        "env": {"ANTHROPIC_API_KEY": True, "CCLOUD_API_KEY": False, "NXF_VER": False},
        "network": {"checked": True, "proxy": False, "hosts": hosts},
        "signins": {"gh": False, "aws": False},
    }


def by_id(checks, check_id):
    return next(c for c in checks if c["id"] == check_id)


def ready_install() -> dict:
    return {
        "pipeline": {"path": "/p", "exists": True, "tag": "2.0.0-sn6", "clean": True},
        "tools": {"java": "17.0.18", "apptainer": "1.5.4", "bin_dir_exists": True},
        "sandboxes": {"count": 16, "config": True},
        "references": {"reports": {"prepare_report.json": True, "housekeeping_report.json": True,
                                   "celltype_report.json": True}, "rds": True,
                       "index_files": {n: True for n in MOD.INDEX_FILES},
                       "index_params": {"genomeSAsparseD": "3", "sjdbOverhang": "100"}},
        "repairs": {name: prefix for name, prefix in MOD.REPAIR_PREFIXES.items()},
        "driver": {"path": "/d", "exists": True, "named_driver": True, "clean": True},
        "wrapper": {"path": "/w", "exists": True, "clean": True},
        "nextflow_running": [],
    }


# ---------- parsing ----------

def test_meminfo_is_parsed_in_gib():
    text = "MemTotal:       75497472 kB\nMemFree:        1000 kB\nMemAvailable:   37748736 kB\n"
    assert MOD.parse_meminfo(text) == {"total_gib": 72.0, "available_gib": 36.0}


@pytest.mark.parametrize("text", ["", "garbage", "MemTotal: lots kB\n"])
def test_unreadable_meminfo_gives_none_not_a_guess(text):
    assert MOD.parse_meminfo(text) is None


def test_a_container_memory_limit_below_the_total_wins():
    assert MOD.effective_memory_gib(100.0, [str(40 * GIB)]) == 40.0


@pytest.mark.parametrize("value", ["max", "9223372036854771712", "", "abc"])
def test_an_unlimited_or_unreadable_limit_is_ignored(value):
    assert MOD.effective_memory_gib(100.0, [value]) == 100.0


# ---------- thresholds ----------

@pytest.mark.parametrize("gib,expected", [(16, "fail"), (59.9, "fail"), (60, "warn"), (63.9, "warn"),
                                          (64, "pass"), (256, "pass")])
def test_memory_thresholds(gib, expected):
    assert MOD.classify_memory(gib) == expected


@pytest.mark.parametrize("gb,expected", [(50, "fail"), (149.9, "fail"), (150, "warn"), (399.9, "warn"),
                                         (400, "pass"), (2000, "pass")])
def test_disk_thresholds(gb, expected):
    assert MOD.classify_disk(gb) == expected


@pytest.mark.parametrize("bad", [None, float("nan"), float("inf"), float("-inf"), -1, "lots", True])
def test_unreadable_numbers_are_unknown_never_pass(bad):
    assert MOD.classify_memory(bad) == "unknown"
    assert MOD.classify_disk(bad) == "unknown"


RANK = {"fail": 0, "warn": 1, "pass": 2}


@settings(deadline=None, max_examples=200)
@given(st.floats(min_value=0, max_value=4096, allow_nan=False), st.floats(min_value=0, max_value=4096, allow_nan=False))
def test_property_more_memory_or_disk_never_makes_a_result_worse(a, b):
    lo, hi = sorted((a, b))
    assert RANK[MOD.classify_memory(lo)] <= RANK[MOD.classify_memory(hi)]
    assert RANK[MOD.classify_disk(lo)] <= RANK[MOD.classify_disk(hi)]


# ---------- the machine stage ----------

def test_a_ready_machine_is_a_go_with_the_tested_platform_noted():
    checks = MOD.evaluate(ready_profile(), "machine")
    assert MOD.verdict_of(checks) == "GO"
    assert "tested" in by_id(checks, "platform")["found"].lower()


def test_a_short_machine_is_a_no_go_and_the_fix_says_where_to_resize():
    p = ready_profile()
    p["memory"]["total_gib"] = 16.0
    c = by_id(MOD.evaluate(p, "machine"), "memory")
    assert c["status"] == "fail" and "Carolina Cloud dashboard" in c["fix"]
    assert MOD.verdict_of(MOD.evaluate(p, "machine")) == "NO_GO"


def test_memory_just_under_the_minimum_is_a_warning_not_a_stop():
    p = ready_profile()
    p["memory"]["total_gib"] = 62.5
    checks = MOD.evaluate(p, "machine")
    assert by_id(checks, "memory")["status"] == "warn"
    assert MOD.verdict_of(checks) == "GO_WITH_WARNINGS"


def test_few_cpus_is_a_warning():
    p = ready_profile()
    p["cpu"]["count"] = 4
    checks = MOD.evaluate(p, "machine")
    assert by_id(checks, "cpus")["status"] == "warn" and MOD.verdict_of(checks) == "GO_WITH_WARNINGS"


def test_a_missing_required_measurement_makes_the_verdict_inconclusive():
    p = ready_profile()
    p["memory"] = {"total_gib": None, "available_gib": None, "limit_gib": None}
    checks = MOD.evaluate(p, "machine")
    assert by_id(checks, "memory")["status"] == "unknown" and MOD.verdict_of(checks) == "INCONCLUSIVE"


def test_a_container_limit_lower_than_the_machine_total_is_what_counts():
    p = ready_profile()
    p["memory"]["limit_gib"] = 32.0
    assert by_id(MOD.evaluate(p, "machine"), "memory")["status"] == "fail"


def test_disk_below_the_floor_is_a_stop_and_between_is_a_warning():
    p = ready_profile()
    p["disk"]["home_free_gb"] = 100.0
    assert MOD.verdict_of(MOD.evaluate(p, "machine")) == "NO_GO"
    p["disk"]["home_free_gb"] = 200.0
    assert MOD.verdict_of(MOD.evaluate(p, "machine")) == "GO_WITH_WARNINGS"


def test_a_system_other_than_linux_is_a_stop():
    p = ready_profile()
    p["os"]["system"] = "Darwin"
    assert by_id(MOD.evaluate(p, "machine"), "os")["status"] == "fail"


def test_an_unwritable_home_is_a_stop():
    p = ready_profile()
    p["user"]["home_writable"] = False
    assert MOD.verdict_of(MOD.evaluate(p, "machine")) == "NO_GO"


def test_other_linux_is_flagged_as_unverified():
    p = ready_profile()
    p["os"].update({"gvisor": False, "container": False})
    assert "unverified" in by_id(MOD.evaluate(p, "machine"), "platform")["found"].lower()


def test_a_blocked_required_host_is_a_stop_that_tells_it_which_host_to_open():
    p = ready_profile()
    p["network"]["hosts"]["quay.io"] = {"dns": True, "status": None, "error": "timed out"}
    c = by_id(MOD.evaluate(p, "machine"), "host:quay.io")
    assert c["status"] == "fail" and "quay.io" in c["fix"] and "outbound HTTPS" in c["fix"]
    assert MOD.verdict_of(MOD.evaluate(p, "machine")) == "NO_GO"


def test_any_http_answer_counts_as_reachable_even_a_403():
    p = ready_profile()
    p["network"]["hosts"]["quay.io"] = {"dns": True, "status": 403, "error": None}
    assert by_id(MOD.evaluate(p, "machine"), "host:quay.io")["status"] == "pass"


def test_the_s3_host_and_extra_download_hosts_are_required_only_when_asked():
    p = ready_profile()
    assert not any(c["id"] == f"host:{MOD.S3_HOST}" for c in MOD.evaluate(p, "machine"))
    p["network"]["hosts"][MOD.S3_HOST] = {"dns": False, "status": None, "error": "no such host"}
    p["network"]["hosts"]["downloads.example.org"] = {"dns": False, "status": None, "error": "no such host"}
    checks = MOD.evaluate(p, "machine", s3=True, extra_hosts=("downloads.example.org",))
    assert by_id(checks, f"host:{MOD.S3_HOST}")["status"] == "fail"
    assert by_id(checks, "host:downloads.example.org")["status"] == "fail"


def test_an_offline_check_does_not_judge_the_network():
    p = ready_profile()
    p["network"] = {"checked": False, "proxy": False, "hosts": {}}
    checks = MOD.evaluate(p, "machine")
    assert by_id(checks, "network")["status"] == "info" and MOD.verdict_of(checks) == "GO"


def test_sign_ins_and_docker_are_information_only():
    p = ready_profile()
    p["tools"]["docker"] = "27.0"
    checks = MOD.evaluate(p, "machine")
    for check_id in ("signin:gh", "signin:aws", "tool:docker"):
        assert by_id(checks, check_id)["status"] == "info"


def test_a_missing_required_tool_is_a_stop_and_a_missing_tmux_a_warning():
    p = ready_profile()
    p["tools"]["git"] = None
    p["tools"]["tmux"] = None
    checks = MOD.evaluate(p, "machine")
    assert by_id(checks, "tool:git")["status"] == "fail" and by_id(checks, "tool:tmux")["status"] == "warn"


# ---------- the limits to give the pipeline ----------

def test_recommended_limits_follow_the_machine_with_ten_percent_memory_headroom():
    p = ready_profile()
    p["memory"]["total_gib"] = 70.0
    assert MOD.recommend_limits(p) == {"max_cpus": 8, "max_memory": "63.GB"}


def test_recommended_limits_use_the_container_limit_when_lower():
    p = ready_profile()
    p["memory"]["limit_gib"] = 100.0
    p["memory"]["total_gib"] = 200.0
    assert MOD.recommend_limits(p)["max_memory"] == "90.GB"


def test_no_limits_are_recommended_when_the_machine_could_not_be_measured():
    p = ready_profile()
    p["memory"]["total_gib"] = None
    assert MOD.recommend_limits(p) is None


# ---------- the install stage ----------

def test_a_complete_install_is_a_go():
    p = ready_profile()
    p["install"] = ready_install()
    assert MOD.verdict_of(MOD.evaluate(p, "install")) == "GO"


@pytest.mark.parametrize("mutate,check_id", [
    (lambda i: i["pipeline"].update(tag="2.0.0-sn5"), "pipeline_tag"),
    (lambda i: i["pipeline"].update(tag=None), "pipeline_tag"),
    (lambda i: i["pipeline"].update(clean=False), "pipeline_clean"),
    (lambda i: i["pipeline"].update(exists=False), "pipeline_tag"),
    (lambda i: i["tools"].update(java="11.0.2"), "java"),
    (lambda i: i["tools"].update(apptainer=None), "apptainer"),
    (lambda i: i["sandboxes"].update(count=15), "sandboxes"),
    (lambda i: i["sandboxes"].update(config=False), "sandbox_config"),
    (lambda i: i["references"]["reports"].update({"celltype_report.json": False}), "references_reports"),
    (lambda i: i["references"].update(rds=False), "references_rds"),
    (lambda i: i["references"]["index_files"].update({"SA": False}), "star_index"),
    (lambda i: i["references"]["index_params"].update({"genomeSAsparseD": "1"}), "star_index"),
    (lambda i: i["repairs"].update({"htseq_summarydf_to_matrix.R": "deadbeef"}), "repair:htseq_summarydf_to_matrix.R"),
    (lambda i: i["repairs"].update({"htseq_summarydf_to_matrix.R": None}), "repair:htseq_summarydf_to_matrix.R"),
    (lambda i: i["wrapper"].update(exists=False), "wrapper"),
    (lambda i: i["driver"].update(named_driver=False), "driver"),
    (lambda i: i["driver"].update(clean=False), "driver"),
])
def test_each_install_problem_is_a_stop_that_names_what_to_redo(mutate, check_id):
    p = ready_profile()
    p["install"] = copy.deepcopy(ready_install())
    mutate(p["install"])
    checks = MOD.evaluate(p, "install")
    assert by_id(checks, check_id)["status"] == "fail" and by_id(checks, check_id)["fix"]
    assert MOD.verdict_of(checks) == "NO_GO"


def test_a_driver_that_is_not_installed_is_information_not_a_stop():
    p = ready_profile()
    p["install"] = ready_install()
    p["install"]["driver"] = {"path": "/d", "exists": False, "named_driver": False, "clean": False}
    c = by_id(MOD.evaluate(p, "install"), "driver")
    assert c["status"] == "info" and "batch" in c["found"].lower()


def test_a_running_nextflow_is_a_warning_with_the_process_ids():
    p = ready_profile()
    p["install"] = ready_install()
    p["install"]["nextflow_running"] = [4242]
    c = by_id(MOD.evaluate(p, "install"), "nextflow_running")
    assert c["status"] == "warn" and "4242" in c["found"]


# ---------- collectors ----------

class _Handler(http.server.BaseHTTPRequestHandler):
    def do_HEAD(self):
        self.send_response(200 if self.path == "/" else 404)
        self.end_headers()

    def log_message(self, *args):
        pass


@pytest.fixture
def local_server():
    server = http.server.HTTPServer(("127.0.0.1", 0), _Handler)
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    yield server.server_address[1]
    server.shutdown()


def test_a_reachable_host_reports_its_status(local_server):
    r = MOD.probe_host(f"http://127.0.0.1:{local_server}/", timeout=5)
    assert r["status"] == 200 and r["error"] is None


def test_an_http_error_still_counts_as_an_answer(local_server):
    r = MOD.probe_host(f"http://127.0.0.1:{local_server}/missing", timeout=5)
    assert r["status"] == 404 and r["error"] is None


def test_a_closed_port_reports_an_error_and_no_status():
    r = MOD.probe_host("http://127.0.0.1:1/", timeout=2)
    assert r["status"] is None and r["error"]


def test_the_machine_collector_reads_this_machine_without_touching_the_network(tmp_path):
    profile = MOD.collect_machine(offline=True, home=tmp_path)
    assert profile["network"]["checked"] is False
    assert profile["os"]["system"] == "Linux" and profile["cpu"]["count"] >= 1
    assert profile["user"]["home_writable"] is True and profile["disk"]["home_free_gb"] > 0


def test_environment_variable_values_are_never_collected(monkeypatch, tmp_path):
    monkeypatch.setenv("ANTHROPIC_API_KEY", "super-secret-value")
    profile = MOD.collect_machine(offline=True, home=tmp_path)
    assert profile["env"]["ANTHROPIC_API_KEY"] is True
    assert "super-secret-value" not in json.dumps(profile)


def _git(repo: Path, *args: str) -> None:
    subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@example.org", *args],
                   check=True, capture_output=True)


def test_the_pipeline_collector_reads_the_tag_and_whether_the_checkout_is_clean(tmp_path):
    repo = tmp_path / "pipeline"
    repo.mkdir()
    _git(repo, "init", "-q")
    (repo / "main.nf").write_text("x")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "init")
    _git(repo, "tag", "2.0.0-sn6")
    info = MOD.collect_pipeline(repo)
    assert info == {"path": str(repo), "exists": True, "tag": "2.0.0-sn6", "clean": True}
    (repo / "main.nf").write_text("edited")
    assert MOD.collect_pipeline(repo)["clean"] is False
    assert MOD.collect_pipeline(tmp_path / "missing")["exists"] is False


def test_the_install_collector_counts_sandboxes_and_checks_the_repaired_scripts(tmp_path):
    sandboxes = tmp_path / "sandboxes"
    for i in range(3):
        (sandboxes / f"image{i}.img").mkdir(parents=True)
    (sandboxes / "sandbox.config").write_text("x")
    script_dir = sandboxes / MOD.REPAIR_SANDBOXES["create_master_stats_scrnaseqwf.R"] / "usr" / "local" / "bin"
    script_dir.mkdir(parents=True)
    (script_dir / "create_master_stats_scrnaseqwf.R").write_text("repaired")
    info = MOD.collect_sandboxes(sandboxes)
    assert info["count"] == 4, "three plain images plus the sandbox that holds the repaired script"
    assert info["config"] is True
    assert MOD.collect_repairs(sandboxes)["create_master_stats_scrnaseqwf.R"] == MOD.sha_prefix(b"repaired")
    assert MOD.collect_repairs(sandboxes)["htseq_summarydf_to_matrix.R"] is None


def test_the_references_collector_checks_reports_rds_and_index(tmp_path):
    refs = tmp_path / "refs"
    index = refs / MOD.INDEX_RELATIVE
    index.mkdir(parents=True)
    for name in MOD.INDEX_FILES:
        (index / name).write_text("x")
    (index / "genomeParameters.txt").write_text("genomeSAsparseD\t3\nsjdbOverhang\t100\n")
    (refs / "prepare_report.json").write_text("{}")
    info = MOD.collect_references(refs)
    assert info["reports"]["prepare_report.json"] is True and info["reports"]["celltype_report.json"] is False
    assert info["rds"] is False and all(info["index_files"].values())
    assert info["index_params"] == {"genomeSAsparseD": "3", "sjdbOverhang": "100"}


# ---------- the command line, reports and the reproducibility bundle ----------

def run_cli(*args, cwd=None):
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True, cwd=cwd)


def test_demo_runs_offline_writes_the_bundle_and_is_a_no_go_that_teaches(tmp_path):
    out = tmp_path / "out"
    r = run_cli("--demo", "--output", str(out))
    assert r.returncode == 0, r.stdout + r.stderr
    result = json.loads((out / "result.json").read_text())
    assert result["verdict"] == "NO_GO" and result["stage"] == "machine"
    report = (out / "report.md").read_text()
    assert "NO_GO" in report and "Carolina Cloud dashboard" in report
    assert "not a medical device" in report
    for name in ("commands.sh", "environment.yml", "checksums.sha256"):
        assert (out / "reproducibility" / name).is_file()


def test_a_saved_profile_can_be_checked_offline(tmp_path):
    profile = tmp_path / "profile.json"
    profile.write_text(json.dumps(ready_profile()))
    out = tmp_path / "out"
    r = run_cli("--input", str(profile), "--output", str(out))
    assert r.returncode == 0 and json.loads((out / "result.json").read_text())["verdict"] == "GO"


def test_strict_turns_a_no_go_into_a_failing_exit_status(tmp_path):
    profile = tmp_path / "profile.json"
    short = ready_profile()
    short["memory"]["total_gib"] = 8.0
    profile.write_text(json.dumps(short))
    assert run_cli("--input", str(profile), "--output", str(tmp_path / "a")).returncode == 0
    assert run_cli("--input", str(profile), "--output", str(tmp_path / "b"), "--strict").returncode == 1


def test_the_install_stage_reads_the_install_part_of_a_saved_profile(tmp_path):
    p = ready_profile()
    p["install"] = ready_install()
    profile = tmp_path / "profile.json"
    profile.write_text(json.dumps(p))
    out = tmp_path / "out"
    assert run_cli("--stage", "install", "--input", str(profile), "--output", str(out)).returncode == 0
    result = json.loads((out / "result.json").read_text())
    assert result["stage"] == "install" and result["verdict"] == "GO"
    assert result["recommended_limits"] == {"max_cpus": 8, "max_memory": "64.GB"}
    assert "--max-memory 64.GB" in (out / "report.md").read_text()


def test_it_refuses_to_overwrite_an_existing_result(tmp_path):
    out = tmp_path / "out"
    assert run_cli("--demo", "--output", str(out)).returncode == 0
    r = run_cli("--demo", "--output", str(out))
    assert r.returncode != 0 and "already holds" in (r.stdout + r.stderr)


def test_a_live_check_of_this_machine_runs_offline_and_reports_a_verdict(tmp_path):
    out = tmp_path / "out"
    r = run_cli("--offline", "--output", str(out), "--home", str(tmp_path))
    assert r.returncode == 0, r.stdout + r.stderr
    result = json.loads((out / "result.json").read_text())
    assert result["verdict"] in {"GO", "GO_WITH_WARNINGS", "NO_GO", "INCONCLUSIVE"}
    assert result["profile"]["network"]["checked"] is False


def test_the_report_never_contains_secrets_or_the_environment_values(monkeypatch, tmp_path):
    monkeypatch.setenv("ANTHROPIC_API_KEY", "super-secret-value")
    out = tmp_path / "out"
    assert run_cli("--offline", "--output", str(out), "--home", str(tmp_path)).returncode == 0
    for f in (out / "report.md", out / "result.json"):
        assert "super-secret-value" not in f.read_text()


def test_nothing_is_written_outside_the_output_folder(tmp_path):
    work = tmp_path / "cwd"
    work.mkdir()
    out = tmp_path / "out"
    assert run_cli("--demo", "--output", str(out), cwd=work).returncode == 0
    assert list(work.iterdir()) == []


def test_the_bundled_examples_evaluate_as_documented():
    ready = json.loads((SKILL_DIR / "examples" / "demo_machine_ready.json").read_text())
    short = json.loads((SKILL_DIR / "examples" / "demo_machine_short.json").read_text())
    assert MOD.verdict_of(MOD.evaluate(ready, "machine")) == "GO"
    assert MOD.verdict_of(MOD.evaluate(short, "machine")) == "NO_GO"
