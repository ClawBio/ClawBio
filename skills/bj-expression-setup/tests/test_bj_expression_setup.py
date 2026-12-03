"""Readiness check for the single-nucleus BJ-Expression setup: pure evaluators, collectors and the CLI."""
from __future__ import annotations

import copy
import http.server
import importlib.util
import json
import subprocess
import sys
import threading
from pathlib import Path

import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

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
    assert c["status"] == "fail"
    assert c["fix"] == ("Ask your IT team to allow outbound HTTPS (port 443) to quay.io, then run this check "
                        "again.")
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


# ---------- reports carry no user name or home path; the replay script is portable ----------

def test_reports_carry_no_user_name_or_home_path(monkeypatch, tmp_path):
    monkeypatch.setattr(MOD.getpass, "getuser", lambda: "zzuser9")
    out = tmp_path / "out"
    code = MOD.main(["--stage", "install", "--offline", "--output", str(out), "--home", str(tmp_path),
                     "--pipeline-dir", str(tmp_path / "pipe"), "--sandboxes-dir", str(tmp_path / "sb"),
                     "--genomes-base", str(tmp_path / "refs"), "--driver-dir", str(tmp_path / "drv"),
                     "--wrapper-dir", str(tmp_path / "wrap"), "--tool-bin", str(tmp_path / "bin")])
    assert code == 0
    for name in ("report.md", "result.json"):
        text = (out / name).read_text()
        assert "zzuser9" not in text, name
        assert str(tmp_path) not in text, name
    result = json.loads((out / "result.json").read_text())
    assert result["profile"]["user"]["home"] == "~"
    assert any("~/pipe" in c["found"] for c in result["checks"] if c["id"] == "pipeline_tag")


def test_a_saved_profiles_own_home_and_user_name_are_redacted_too(tmp_path):
    p = ready_profile()
    p["user"]["name"] = "someone"
    profile = tmp_path / "profile.json"
    profile.write_text(json.dumps(p))
    out = tmp_path / "out"
    assert run_cli("--input", str(profile), "--output", str(out)).returncode == 0
    text = (out / "result.json").read_text()
    assert "someone" not in text and "/home/tester" not in text


def test_the_replay_script_is_portable_and_never_overwrites_the_bundle(tmp_path):
    profile = tmp_path / "profile.json"
    profile.write_text(json.dumps(ready_profile()))
    out = tmp_path / "out"
    assert run_cli("--input", str(profile), "--output", str(out)).returncode == 0
    script = (out / "reproducibility" / "commands.sh").read_text()
    repo_root = str(SKILL_DIR.parents[1])
    assert "CLAWBIO_ROOT" in script and repo_root not in script
    assert "--output" in script and '"$OUTPUT_DIR.replay"' in script
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    r = subprocess.run(["bash", str(out / "reproducibility" / "commands.sh")], capture_output=True, text=True,
                       cwd=elsewhere, env={**__import__("os").environ, "CLAWBIO_ROOT": repo_root})
    assert r.returncode == 0, r.stdout + r.stderr
    assert json.loads((tmp_path / "out.replay" / "result.json").read_text())["verdict"] == "GO"
    assert (out / "result.json").is_file(), "the original bundle is untouched"


def test_the_replay_script_repeats_the_flags_that_were_used(tmp_path):
    out = tmp_path / "out"
    assert run_cli("--offline", "--s3", "--host", "downloads.example.org", "--stage", "machine",
                   "--home", str(tmp_path), "--output", str(out)).returncode == 0
    script = (out / "reproducibility" / "commands.sh").read_text()
    for needle in ("--offline", "--s3", "--host", "downloads.example.org"):
        assert needle in script


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("bj-expression-setup", tmp_path) == snapshot({'report.md': """\
# BJ-Expression setup check: machine stage

**Verdict: NO_GO**

Do not continue yet. Fix the FAIL rows (see "What to do next"), then run this check again.

Checked: <TIMESTAMP>

## Checks

| Status | Check | Found | Needed |
|---|---|---|---|
| PASS | Operating system | Linux 4.19.0-gvisor | Linux |
| INFO | Platform | Carolina Cloud style container (gVisor): the tested platform |  |
| PASS | Home folder is writable | yes | yes |
| FAIL | Memory | 16.0 GiB | 64 GiB or more |
| WARN | CPUs | 4 | 8 or more |
| FAIL | Free disk in your home folder | 120 GB | 400 GB or more (stop below 150 GB) |
| INFO | Free space on the OS disk | 4 GB |  |
| PASS | git | 2.47.3 | installed |
| PASS | curl | 8.0 | installed |
| PASS | python3 | 3.12.1 | installed |
| WARN | tmux | not installed | installed |
| PASS | uv | 0.9 | installed |
| INFO | docker | not installed |  |
| INFO | apptainer | not installed |  |
| INFO | java | not installed |  |
| INFO | nextflow | not installed |  |
| INFO | micromamba | not installed |  |
| INFO | gh | 2.1 |  |
| INFO | aws | not installed |  |
| INFO | s5cmd | not installed |  |
| INFO | S3 bucket mount (~/ccloud-s3) | mounted |  |
| INFO | Open files and processes | 1024 files, 4096 processes |  |
| INFO | Environment flags set | ANTHROPIC_API_KEY=yes, CCLOUD_API_KEY=no, NXF_VER=no |  |
| INFO | Proxy configured | no |  |
| PASS | github.com | HTTP 200 | reachable over HTTPS |
| PASS | api.github.com | HTTP 200 | reachable over HTTPS |
| FAIL | quay.io | no answer (timed out) | reachable over HTTPS |
| PASS | public.ecr.aws | HTTP 200 | reachable over HTTPS |
| PASS | conda.anaconda.org | HTTP 200 | reachable over HTTPS |
| PASS | pypi.org | HTTP 200 | reachable over HTTPS |
| PASS | files.pythonhosted.org | HTTP 200 | reachable over HTTPS |
| PASS | www.bioskryb.com | HTTP 200 | reachable over HTTPS |
| INFO | gh sign-in | not signed in |  |
| INFO | aws sign-in | not signed in |  |

## What to do next

- **Memory** (FAIL): Resize the machine to at least 64 GiB of memory in the Carolina Cloud dashboard (or choose a larger machine), then run this check again. STAR needs it to run more than one sample at the same time.
- **CPUs** (WARN): Fewer CPUs run fewer samples at once and take longer. Add CPUs in the Carolina Cloud dashboard if you can.
- **Free disk in your home folder** (FAIL): Too little space. Increase the disk allocation (`ccloud update <name> --disk N` or the dashboard), then run this check again.
- **tmux** (WARN): Install tmux. Ask your IT team or see the setup guide.
- **quay.io** (FAIL): Ask your IT team to allow outbound HTTPS (port 443) to quay.io, then run this check again.

## Limits to give the pipeline

Measured on this machine: `--max-cpus 4 --max-memory 14.GB` (every CPU, and memory minus 10 percent headroom). Use these in single runs; the batch driver detects them itself.

## Notes

- Only whether an environment variable is set is recorded, never its value.
- Your home folder is shown as `~` and your user name is not recorded, so this report can be shared.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "bj-expression-setup",
  "version": "0.1.0",
  "stage": "machine",
  "verdict": "NO_GO",
  "checks": [
    {
      "id": "os",
      "label": "Operating system",
      "status": "pass",
      "level": "required",
      "found": "Linux 4.19.0-gvisor",
      "needed": "Linux",
      "fix": "The setup runs on Linux. Use a Linux machine, such as a Carolina Cloud container."
    },
    {
      "id": "platform",
      "label": "Platform",
      "status": "info",
      "level": "info",
      "found": "Carolina Cloud style container (gVisor): the tested platform",
      "needed": "",
      "fix": ""
    },
    {
      "id": "home_writable",
      "label": "Home folder is writable",
      "status": "pass",
      "level": "required",
      "found": "yes",
      "needed": "yes",
      "fix": "Everything is installed under your home folder, so it must be writable."
    },
    {
      "id": "memory",
      "label": "Memory",
      "status": "fail",
      "level": "required",
      "found": "16.0 GiB",
      "needed": "64 GiB or more",
      "fix": "Resize the machine to at least 64 GiB of memory in the Carolina Cloud dashboard (or choose a larger machine), then run this check again. STAR needs it to run more than one sample at the same time."
    },
    {
      "id": "cpus",
      "label": "CPUs",
      "status": "warn",
      "level": "recommended",
      "found": "4",
      "needed": "8 or more",
      "fix": "Fewer CPUs run fewer samples at once and take longer. Add CPUs in the Carolina Cloud dashboard if you can."
    },
    {
      "id": "disk_home",
      "label": "Free disk in your home folder",
      "status": "fail",
      "level": "required",
      "found": "120 GB",
      "needed": "400 GB or more (stop below 150 GB)",
      "fix": "Too little space. Increase the disk allocation (`ccloud update <name> --disk N` or the dashboard), then run this check again."
    },
    {
      "id": "disk_root",
      "label": "Free space on the OS disk",
      "status": "info",
      "level": "info",
      "found": "4 GB",
      "needed": "",
      "fix": "The OS disk is small. Keep all data under your home folder."
    },
    {
      "id": "tool:git",
      "label": "git",
      "status": "pass",
      "level": "required",
      "found": "2.47.3",
      "needed": "installed",
      "fix": ""
    },
    {
      "id": "tool:curl",
      "label": "curl",
      "status": "pass",
      "level": "required",
      "found": "8.0",
      "needed": "installed",
      "fix": ""
    },
    {
      "id": "tool:python3",
      "label": "python3",
      "status": "pass",
      "level": "required",
      "found": "3.12.1",
      "needed": "installed",
      "fix": ""
    },
    {
      "id": "tool:tmux",
      "label": "tmux",
      "status": "warn",
      "level": "recommended",
      "found": "not installed",
      "needed": "installed",
      "fix": "Install tmux. Ask your IT team or see the setup guide."
    },
    {
      "id": "tool:uv",
      "label": "uv",
      "status": "pass",
      "level": "recommended",
      "found": "0.9",
      "needed": "installed",
      "fix": ""
    },
    {
      "id": "tool:docker",
      "label": "docker",
      "status": "info",
      "level": "info",
      "found": "not installed",
      "needed": "",
      "fix": "Not needed: the pipeline runs through Apptainer sandboxes."
    },
    {
      "id": "tool:apptainer",
      "label": "apptainer",
      "status": "info",
      "level": "info",
      "found": "not installed",
      "needed": "",
      "fix": "Installed in the 'install the pipeline tools' step."
    },
    {
      "id": "tool:java",
      "label": "java",
      "status": "info",
      "level": "info",
      "found": "not installed",
      "needed": "",
      "fix": "Installed in the 'install the pipeline tools' step."
    },
    {
      "id": "tool:nextflow",
      "label": "nextflow",
      "status": "info",
      "level": "info",
      "found": "not installed",
      "needed": "",
      "fix": "Installed in the 'install the pipeline tools' step."
    },
    {
      "id": "tool:micromamba",
      "label": "micromamba",
      "status": "info",
      "level": "info",
      "found": "not installed",
      "needed": "",
      "fix": ""
    },
    {
      "id": "tool:gh",
      "label": "gh",
      "status": "info",
      "level": "info",
      "found": "2.1",
      "needed": "",
      "fix": "Optional: the setup needs no GitHub account."
    },
    {
      "id": "tool:aws",
      "label": "aws",
      "status": "info",
      "level": "info",
      "found": "not installed",
      "needed": "",
      "fix": "Needed only for S3 downloads."
    },
    {
      "id": "tool:s5cmd",
      "label": "s5cmd",
      "status": "info",
      "level": "info",
      "found": "not installed",
      "needed": "",
      "fix": "Optional: fast transfers to your S3 bucket."
    },
    {
      "id": "mount:s3",
      "label": "S3 bucket mount (~/ccloud-s3)",
      "status": "info",
      "level": "info",
      "found": "mounted",
      "needed": "",
      "fix": "Used to archive results; large transfers should use s5cmd or the AWS CLI."
    },
    {
      "id": "limits",
      "label": "Open files and processes",
      "status": "info",
      "level": "info",
      "found": "1024 files, 4096 processes",
      "needed": "",
      "fix": ""
    },
    {
      "id": "env",
      "label": "Environment flags set",
      "status": "info",
      "level": "info",
      "found": "ANTHROPIC_API_KEY=yes, CCLOUD_API_KEY=no, NXF_VER=no",
      "needed": "",
      "fix": "Only whether each is set; values are never read."
    },
    {
      "id": "proxy",
      "label": "Proxy configured",
      "status": "info",
      "level": "info",
      "found": "no",
      "needed": "",
      "fix": ""
    },
    {
      "id": "host:github.com",
      "label": "github.com",
      "status": "pass",
      "level": "required",
      "found": "HTTP 200",
      "needed": "reachable over HTTPS",
      "fix": ""
    },
    {
      "id": "host:api.github.com",
      "label": "api.github.com",
      "status": "pass",
      "level": "required",
      "found": "HTTP 200",
      "needed": "reachable over HTTPS",
      "fix": ""
    },
    {
      "id": "host:quay.io",
      "label": "quay.io",
      "status": "fail",
      "level": "required",
      "found": "no answer (timed out)",
      "needed": "reachable over HTTPS",
      "fix": "Ask your IT team to allow outbound HTTPS (port 443) to quay.io, then run this check again."
    },
    {
      "id": "host:public.ecr.aws",
      "label": "public.ecr.aws",
      "status": "pass",
      "level": "required",
      "found": "HTTP 200",
      "needed": "reachable over HTTPS",
      "fix": ""
    },
    {
      "id": "host:conda.anaconda.org",
      "label": "conda.anaconda.org",
      "status": "pass",
      "level": "required",
      "found": "HTTP 200",
      "needed": "reachable over HTTPS",
      "fix": ""
    },
    {
      "id": "host:pypi.org",
      "label": "pypi.org",
      "status": "pass",
      "level": "required",
      "found": "HTTP 200",
      "needed": "reachable over HTTPS",
      "fix": ""
    },
    {
      "id": "host:files.pythonhosted.org",
      "label": "files.pythonhosted.org",
      "status": "pass",
      "level": "required",
      "found": "HTTP 200",
      "needed": "reachable over HTTPS",
      "fix": ""
    },
    {
      "id": "host:www.bioskryb.com",
      "label": "www.bioskryb.com",
      "status": "pass",
      "level": "recommended",
      "found": "HTTP 200",
      "needed": "reachable over HTTPS",
      "fix": ""
    },
    {
      "id": "signin:gh",
      "label": "gh sign-in",
      "status": "info",
      "level": "info",
      "found": "not signed in",
      "needed": "",
      "fix": "Sign in during setup: `! gh auth login`."
    },
    {
      "id": "signin:aws",
      "label": "aws sign-in",
      "status": "info",
      "level": "info",
      "found": "not signed in",
      "needed": "",
      "fix": "Needed only for S3 downloads: `! aws login`."
    }
  ],
  "recommended_limits": {
    "max_cpus": 4,
    "max_memory": "14.GB"
  },
  "profile": {
    "os": {
      "system": "Linux",
      "kernel": "4.19.0-gvisor",
      "container": true,
      "gvisor": true
    },
    "user": {
      "name": "(not recorded)",
      "home": "~",
      "home_writable": true,
      "sudo": true
    },
    "cpu": {
      "count": 4
    },
    "memory": {
      "total_gib": 16.0,
      "available_gib": 10.0,
      "limit_gib": null
    },
    "disk": {
      "home_free_gb": 120.0,
      "root_free_gb": 4.0
    },
    "limits": {
      "open_files": 1024,
      "processes": 4096
    },
    "tools": {
      "git": "2.47.3",
      "curl": "8.0",
      "python3": "3.12.1",
      "tmux": null,
      "uv": "0.9",
      "docker": null,
      "apptainer": null,
      "java": null,
      "nextflow": null,
      "micromamba": null,
      "gh": "2.1",
      "aws": null,
      "s5cmd": null
    },
    "mounts": {
      "ccloud_s3": true
    },
    "env": {
      "ANTHROPIC_API_KEY": true,
      "CCLOUD_API_KEY": false,
      "NXF_VER": false
    },
    "network": {
      "checked": true,
      "proxy": false,
      "hosts": {
        "github.com": {
          "dns": true,
          "status": 200,
          "error": null
        },
        "api.github.com": {
          "dns": true,
          "status": 200,
          "error": null
        },
        "quay.io": {
          "dns": true,
          "status": null,
          "error": "timed out"
        },
        "public.ecr.aws": {
          "dns": true,
          "status": 200,
          "error": null
        },
        "conda.anaconda.org": {
          "dns": true,
          "status": 200,
          "error": null
        },
        "pypi.org": {
          "dns": true,
          "status": 200,
          "error": null
        },
        "files.pythonhosted.org": {
          "dns": true,
          "status": 200,
          "error": null
        },
        "www.bioskryb.com": {
          "dns": true,
          "status": 200,
          "error": null
        }
      }
    },
    "signins": {
      "gh": false,
      "aws": false
    }
  },
  "generated_at": "<TIMESTAMP>",
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}
"""})
