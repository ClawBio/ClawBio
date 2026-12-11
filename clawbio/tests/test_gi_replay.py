"""Exercise the actual GI CLIs and replay scripts against a loopback service."""

import json
import shutil
import subprocess
import sys
import threading
from datetime import datetime, timedelta
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path

import pytest

from clawbio.common.tests.replay import assert_replay

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture
def service(monkeypatch):
    requests = []

    class Handler(BaseHTTPRequestHandler):
        def reply(self, data, status=200):
            self.send_response(status)
            self.end_headers()
            self.wfile.write(json.dumps({
                "data": data, "meta": {"request_id": "offline"},
            }).encode())

        def do_POST(self):
            body = json.loads(self.rfile.read(int(self.headers["Content-Length"])))
            requests.append((self.path, body))
            if self.headers.get("Prefer") == "respond-async":
                self.reply({"job_id": "offline"}, 202)
            else:
                self.reply({"model": "offline"})

        def do_GET(self):
            assert self.path == "/v1/tasks/jobs/offline"
            self.reply({"model": "offline"})

    monkeypatch.setenv("NO_PROXY", "127.0.0.1")
    monkeypatch.setenv("GI_API_KEY", "offline-replay-key")
    # A lost --base-url must never fall through to the hosted service.
    monkeypatch.setenv("GI_BASE_URL", "http://127.0.0.1:1")
    with HTTPServer(("127.0.0.1", 0), Handler) as server:
        thread = threading.Thread(target=server.serve_forever, args=(0.02,), daemon=True)
        thread.start()
        try:
            yield f"http://127.0.0.1:{server.server_port}", requests
        finally:
            server.shutdown()
            thread.join()


@pytest.mark.parametrize("task", ["annotation", "chromatin", "enhancer", "expression", "promoter", "splice"])
def test_demo_replay(task, service, tmp_path):
    url, requests = service
    output = tmp_path / "demo output"
    script = ROOT / "skills" / f"gi-{task}" / f"gi_{task}.py"
    subprocess.run([sys.executable, str(script), "--demo", "--output", str(output),
                    "--api-key", "offline-cli-key", "--base-url", url], check=True, timeout=30)
    result = json.loads((output / "result.json").read_text())
    assert result["skill"] == f"gi-{task}"
    assert result["api_base_url"] == url
    assert result["summary"]["model"] == "offline"
    assert result["full_response"]["meta"]["request_id"] == "offline"
    assert datetime.fromisoformat(result["completed_at"]).utcoffset() == timedelta(0)
    assert "Inference time**: unavailable" in (output / "report.md").read_text()
    assert_replay(output)
    assert len(requests) == 2
    assert requests[0] == requests[1]
    assert requests[0][0] == f"/v1/tasks/{task}/predict"
    command = (output / "reproducibility/commands.sh").read_text()
    assert "--demo" in command and "--input" not in command
    for folder in (output, tmp_path / "demo output original"):
        for path in folder.rglob("*"):
            if path.is_file():
                assert b"offline-cli-key" not in path.read_bytes()
                assert b"offline-replay-key" not in path.read_bytes()


def test_file_replay(service, tmp_path):
    url, requests = service
    skill = ROOT / "skills/gi-expression"
    output = tmp_path / "file output"
    fasta = tmp_path / "input $name's copy.fa"
    shutil.copyfile(skill / "example_data/expression_hbb_k562.fa", fasta)
    description = "-control"
    subprocess.run([sys.executable, str(skill / "gi_expression.py"), "--input", fasta.name,
                    "--output", output.name, "--model", "offline 'model' $HOME",
                    f"--description={description}", "--tss-index", "4599", "--base-url", url],
                   cwd=tmp_path, check=True, timeout=30)
    assert_replay(output)
    assert len(requests) == 2
    assert requests[0] == requests[1]
    assert requests[1][1]["options"]["description"] == description
    assert requests[1][1]["tss_index"] == 4599
    assert requests[1][1]["model"] == "offline 'model' $HOME"
    assert str(tmp_path) not in (output / "report.md").read_text()


@pytest.mark.parametrize("suffix", ["/?key=private-value", "/private-value"])
def test_private_endpoint_requires_runtime_configuration(service, tmp_path, monkeypatch, suffix):
    url, _ = service
    output = tmp_path / "private"
    script = ROOT / "skills/gi-promoter/gi_promoter.py"
    endpoint = url + suffix
    subprocess.run([sys.executable, str(script), "--demo", "--output", output,
                    "--base-url", endpoint], check=True, timeout=30)
    for path in output.rglob("*"):
        if path.is_file():
            assert b"private-value" not in path.read_bytes()
    monkeypatch.delenv("GI_BASE_URL")
    monkeypatch.setenv("CLAWBIO_ROOT", str(ROOT))
    failed = subprocess.run(["bash", output / "reproducibility/commands.sh"],
                            cwd=tmp_path, capture_output=True, text=True, timeout=10)
    assert failed.returncode != 0
    assert "GI_BASE_URL" in failed.stderr
    monkeypatch.setenv("GI_BASE_URL", endpoint)
    assert_replay(output)


def test_checkout_input_replays_from_clawbio_root(service, tmp_path):
    url, requests = service
    skill = ROOT / "skills/gi-expression"
    output = tmp_path / "checkout input"
    subprocess.run([sys.executable, str(skill / "gi_expression.py"), "--input",
                    "example_data/expression_hbb_k562.fa", "--output", output,
                    "--base-url", url], cwd=skill, check=True, timeout=30)
    command = (output / "reproducibility/commands.sh").read_text()
    assert str(ROOT) not in command
    assert "--input" in command and "--demo" not in command
    assert_replay(output)
    assert len(requests) == 2
    assert requests[0] == requests[1]
