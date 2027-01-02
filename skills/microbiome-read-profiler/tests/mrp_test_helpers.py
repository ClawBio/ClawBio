"""Helpers shared by the microbiome-read-profiler tests (registered by conftest.py as
`mrp_test_helpers`; the repo-root conftest.py would shadow a plain `from conftest import`)."""
from __future__ import annotations

import gzip
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parents[1]
SCRIPT = SKILL_DIR / "microbiome_read_profiler.py"
GENERATOR = SKILL_DIR / "microbiome_read_profiler_make_demo.py"
FIXTURES = SKILL_DIR / "tests" / "fixtures"
DEMO = SKILL_DIR / "demo"
ENVELOPE_KEYS = {"skill", "version", "completed_at", "input_checksum", "datasets", "summary", "data"}


def load_module(name: str, path: Path):
    if name in sys.modules:
        return sys.modules[name]
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


def write_fastq(path: Path, records: list[tuple[str, str]], gz: bool | None = None, qual_chars: str = "I") -> Path:
    """Write (read_id_line_without_@, sequence) records; quality cycles through `qual_chars`
    (default all 'I', i.e. one placeholder character)."""
    def qual(n: int) -> str:
        return "".join(qual_chars[i % len(qual_chars)] for i in range(n))
    text = "".join(f"@{rid}\n{seq}\n+\n{qual(len(seq))}\n" for rid, seq in records)
    data = text.encode()
    gz = path.name.endswith(".gz") if gz is None else gz
    if gz:
        with gzip.GzipFile(path, "wb", mtime=0) as fh:
            fh.write(data)
    else:
        path.write_bytes(data)
    return path


def pair_records(n: int, length: int = 100, prefix: str = "r") -> tuple[list, list]:
    r1 = [(f"{prefix}{i}/1", "ACGT" * (length // 4)) for i in range(n)]
    r2 = [(f"{prefix}{i}/2", "TGCA" * (length // 4)) for i in range(n)]
    return r1, r2


def _read_records(path: Path) -> list[list[str]]:
    raw = Path(path).read_bytes()
    text = (gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw).decode()
    lines = text.splitlines()
    return [lines[i:i + 4] for i in range(0, len(lines) - len(lines) % 4, 4)]


class FakeRunner:
    """Stands in for claw-metagenomics' run_command. Records every call.

    fastp: copies each input to its output as plain FASTQ; with `fastp_trim=(n, L)` the first n
    records of every file are cut to L bases (both mates alike), and `fastp_json` is copied to -j.
    """

    def __init__(self, kreport: Path = FIXTURES / "synthetic.kreport",
                 bracken: Path | None = FIXTURES / "synthetic.bracken",
                 bracken_fails: bool = False, kraken2_fails: bool = False,
                 fastp_json: Path = FIXTURES / "synthetic_fastp.json",
                 fastp_trim: tuple[int, int] | None = None, fastp_fails: bool = False,
                 fastp_writes_reads: bool = True):
        self.kreport, self.bracken, self.bracken_fails = kreport, bracken, bracken_fails
        self.kraken2_fails = kraken2_fails
        self.fastp_json, self.fastp_trim, self.fastp_fails = fastp_json, fastp_trim, fastp_fails
        self.fastp_writes_reads = fastp_writes_reads  # False: exit 0 + JSON, but no trimmed FASTQ
        self.calls: list[dict] = []

    def _fastp(self, cmd):
        if self.fastp_fails:
            raise RuntimeError("fastp failed with exit code 255.")
        pairs = [("-i", "-o"), ("-I", "-O")]
        for src_flag, dst_flag in pairs:
            if src_flag not in cmd or not self.fastp_writes_reads:
                continue
            recs = _read_records(Path(cmd[cmd.index(src_flag) + 1]))
            out = []
            for i, (h, seq, plus, q) in enumerate(recs):
                if self.fastp_trim and i < self.fastp_trim[0]:
                    seq, q = seq[: self.fastp_trim[1]], q[: self.fastp_trim[1]]
                out.append(f"{h}\n{seq}\n{plus}\n{q}\n")
            Path(cmd[cmd.index(dst_flag) + 1]).write_text("".join(out))
        shutil.copy(self.fastp_json, cmd[cmd.index("-j") + 1])
        Path(cmd[cmd.index("-h") + 1]).write_text("<html>synthetic</html>")

    def __call__(self, cmd, description, cwd=None, env=None, critical=True):
        self.calls.append({"cmd": list(cmd), "description": description})
        if cmd[0] == "fastp":
            self._fastp(cmd)
        elif cmd[0] == "kraken2":
            if self.kraken2_fails:
                raise RuntimeError("Kraken2 classification failed with exit code 1.")
            shutil.copy(self.kreport, cmd[cmd.index("--report") + 1])
        elif cmd[0] == "bracken":
            if self.bracken_fails:
                raise RuntimeError("Bracken re-estimation failed with exit code 1.")
            if self.bracken is not None:
                shutil.copy(self.bracken, cmd[cmd.index("-o") + 1])
                shutil.copy(self.kreport, cmd[cmd.index("-w") + 1])
        return subprocess.CompletedProcess(cmd, 0, "", "")
