"""FASTQ discovery, pairing, integrity scanning and de-interleaving for microbiome-read-profiler.

Pure Python, no external tools. Every file is read to the end: a truncated or corrupt file is
reported with a reason code and is never profiled partially.
"""
from __future__ import annotations

import gzip
import re
import zlib
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO, Iterator

FASTQ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
GZIP_MAGIC = b"\x1f\x8b"
# Mate suffixes: <id>_R1 / <id>_R2, <id>_1 / <id>_2, Illumina <id>_R1_001 / <id>_R2_001.
MATE_RE = re.compile(r"^(?P<id>.+?)_(?:R)?(?P<mate>[12])(?:_001)?$")
INTERLEAVE_PROBE_RECORDS = 2000  # records read from the start of a file to decide "interleaved"
# Records per file whose quality strings are checked for placeholder scores (one character only,
# as in SRA Lite / normalized-quality downloads). Science-critic review r1, ruling 6 (6).
QUALITY_PROBE_RECORDS = 10_000

# Reason codes (counted in result.json by code, never by message text).
TRUNCATED_GZIP = "truncated_gzip"
CORRUPT_GZIP = "corrupt_gzip"
TRUNCATED_FASTQ = "truncated_fastq"
MALFORMED_FASTQ = "malformed_fastq"
EMPTY_FASTQ = "empty_fastq"
MATE_MISSING = "mate_missing"
MATE_COUNT_MISMATCH = "mate_count_mismatch"
MATE_ID_MISMATCH = "mate_id_mismatch"
DUPLICATE_SAMPLE_ID = "duplicate_sample_id"

REASON_TEXT = {
    TRUNCATED_GZIP: "truncated gzip stream (file ends before the end-of-stream marker); not profiled, "
                    "the readable part is never profiled silently",
    CORRUPT_GZIP: "corrupt gzip data; not profiled",
    TRUNCATED_FASTQ: "FASTQ ends inside a record (incomplete last record); not profiled",
    MALFORMED_FASTQ: "malformed FASTQ record (header, '+' line or sequence/quality length); not profiled",
    EMPTY_FASTQ: "FASTQ file has no reads",
    MATE_MISSING: "mate file not found (an _1/_R1 file needs its _2/_R2 partner); not treated as single-end",
    MATE_COUNT_MISMATCH: "mates have different read counts",
    MATE_ID_MISMATCH: "mate read IDs do not match",
    DUPLICATE_SAMPLE_ID: "two sets of files give the same sample ID",
}


class FastqError(Exception):
    def __init__(self, reason: str, detail: str = "", records: int = 0):
        super().__init__(detail or reason)
        self.reason, self.detail, self.records = reason, detail, records


@dataclass
class SampleFiles:
    sample_id: str
    layout: str                 # "paired" | "single_file" (interleaved or single-end, decided by scan)
    files: list[Path]
    problem: str | None = None  # reason code when the files cannot be used


@dataclass
class ScanResult:
    ok: bool
    records: int = 0            # complete records read (pairs for paired / interleaved scans)
    reason: str | None = None
    detail: str = ""
    lengths: dict[int, int] = field(default_factory=dict)


# ----------------------------------------------------------------- naming and discovery

def strip_extension(name: str) -> str | None:
    """File name without its FASTQ extension, or None if it is not a FASTQ name."""
    low = name.lower()
    for ext in FASTQ_EXTENSIONS:
        if low.endswith(ext):
            return name[: -len(ext)]
    return None


def list_fastq(path: Path) -> list[Path]:
    """FASTQ files at the top level of a directory (or the file itself), sorted; dotfiles skipped."""
    path = Path(path)
    if path.is_file():
        return [path] if strip_extension(path.name) is not None else []
    return sorted(p for p in path.iterdir()
                  if p.is_file() and not p.name.startswith(".") and strip_extension(p.name) is not None)


def discover(paths: list[Path]) -> list[SampleFiles]:
    """Group FASTQ files into samples. Output is sorted by sample ID, independent of input order."""
    mates: dict[str, dict[str, list[Path]]] = {}
    singles: dict[str, list[Path]] = {}
    for p in sorted(Path(x) for x in paths):
        stem = strip_extension(p.name)
        m = MATE_RE.match(stem)
        if m:
            mates.setdefault(m["id"], {"1": [], "2": []})[m["mate"]].append(p)
        else:
            singles.setdefault(stem, []).append(p)

    samples: list[SampleFiles] = []
    for sid, m in mates.items():
        r1, r2 = m["1"], m["2"]
        if len(r1) == 1 and len(r2) == 1:
            samples.append(SampleFiles(sid, "paired", [r1[0], r2[0]]))
        elif len(r1) > 1 or len(r2) > 1:
            samples.append(SampleFiles(sid, "paired", r1 + r2, DUPLICATE_SAMPLE_ID))
        else:
            samples.append(SampleFiles(sid, "paired", r1 + r2, MATE_MISSING))
    for sid, files in singles.items():
        problem = DUPLICATE_SAMPLE_ID if len(files) > 1 or sid in mates else None
        samples.append(SampleFiles(sid, "single_file", files, problem))
    ids = Counter(s.sample_id for s in samples)
    for s in samples:
        if ids[s.sample_id] > 1:
            s.problem = DUPLICATE_SAMPLE_ID
    return sorted(samples, key=lambda s: (s.sample_id, s.layout, [str(f) for f in s.files]))


# ----------------------------------------------------------------- reading

def is_gzip(path: Path) -> bool:
    with Path(path).open("rb") as fh:
        return fh.read(2) == GZIP_MAGIC


def open_fastq(path: Path) -> BinaryIO:
    """Binary handle; gzip detected from the magic bytes, not the extension."""
    return gzip.open(path, "rb") if is_gzip(path) else Path(path).open("rb")


def normalise_read_id(header: bytes) -> str:
    """First token of the header without '@' and without a trailing /1 or /2."""
    token = header.rstrip(b"\r\n").split(None, 1)[0] if header.strip() else b""
    token = token[1:] if token.startswith(b"@") else token
    if token.endswith((b"/1", b"/2")):
        token = token[:-2]
    return token.decode(errors="replace")


def iter_records(path: Path) -> Iterator[tuple[bytes, bytes, bytes, bytes]]:
    """Yield (header, seq, plus, qual) lines (with line endings). Raises FastqError."""
    n = 0
    try:
        with open_fastq(path) as fh:
            while True:
                header = fh.readline()
                if not header:
                    return
                seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
                if header.strip() == b"" and not seq:
                    return  # trailing blank line
                if not header.startswith(b"@"):
                    # checked before completeness: a FASTA, VCF or text file is not a broken download
                    raise FastqError(MALFORMED_FASTQ, f"record {n + 1} is not a FASTQ record "
                                                      "(header does not start with '@')", n)
                if not qual:
                    raise FastqError(TRUNCATED_FASTQ, f"incomplete record after {n} records", n)
                if not qual.endswith(b"\n") and len(qual) != len(seq.rstrip(b"\r\n")):
                    # last line cut short (a complete final record without a newline is accepted)
                    raise FastqError(TRUNCATED_FASTQ, f"incomplete record after {n} records", n)
                if (not header.startswith(b"@") or not plus.startswith(b"+")
                        or len(seq.rstrip(b"\r\n")) != len(qual.rstrip(b"\r\n"))):
                    raise FastqError(MALFORMED_FASTQ, f"record {n + 1} is malformed", n)
                n += 1
                yield header, seq, plus, qual
    except EOFError as exc:
        raise FastqError(TRUNCATED_GZIP, f"{exc}; {n} complete records readable", n) from exc
    except (gzip.BadGzipFile, zlib.error) as exc:
        raise FastqError(CORRUPT_GZIP, f"{exc}; {n} complete records readable", n) from exc


def _seq_len(seq: bytes) -> int:
    return len(seq.rstrip(b"\r\n"))


def scan_file(path: Path) -> ScanResult:
    """Read a single FASTQ to the end: record count and read-length distribution."""
    lengths: Counter = Counter()
    n = 0
    try:
        for _h, seq, _p, _q in iter_records(path):
            n += 1
            lengths[_seq_len(seq)] += 1
    except FastqError as e:
        return ScanResult(False, e.records, e.reason, e.detail, dict(lengths))
    if n == 0:
        return ScanResult(False, 0, EMPTY_FASTQ, "no records")
    return ScanResult(True, n, lengths=dict(lengths))


def scan_pair(r1: Path, r2: Path) -> ScanResult:
    """Read both mates in lock-step: equal counts and matching read IDs."""
    lengths: Counter = Counter()
    n = 0
    it1, it2 = iter_records(r1), iter_records(r2)
    try:
        while True:
            a = next(it1, None)
            b = next(it2, None)
            if a is None and b is None:
                break
            if a is None or b is None:
                return ScanResult(False, n, MATE_COUNT_MISMATCH,
                                  f"{'R1' if a is None else 'R2'} ends after {n} reads", dict(lengths))
            if normalise_read_id(a[0]) != normalise_read_id(b[0]):
                return ScanResult(False, n, MATE_ID_MISMATCH, f"read {n + 1}: IDs differ", dict(lengths))
            n += 1
            lengths[_seq_len(a[1])] += 1
            lengths[_seq_len(b[1])] += 1
    except FastqError as e:
        return ScanResult(False, n, e.reason, e.detail, dict(lengths))
    if n == 0:
        return ScanResult(False, 0, EMPTY_FASTQ, "no records")
    return ScanResult(True, n, lengths=dict(lengths))


def detect_interleaved(path: Path, probe: int = INTERLEAVE_PROBE_RECORDS) -> bool:
    """True when records 1,2 / 3,4 / ... share a read ID and consecutive pairs differ.

    Decided on the first `probe` records; `scan_interleaved` then checks the whole file.
    Errors while probing (e.g. truncation) are left to the full scan.
    """
    ids: list[str] = []
    try:
        for rec in iter_records(path):
            ids.append(normalise_read_id(rec[0]))
            if len(ids) >= probe:
                break
    except FastqError:
        pass  # a broken file is reported by the full scan (scan_interleaved); decide on the records read so far
    usable = len(ids) - len(ids) % 2
    if usable < 2:
        return False
    for i in range(0, usable, 2):
        if ids[i] != ids[i + 1]:
            return False
        if i + 2 < usable and ids[i] == ids[i + 2]:
            return False
    return True


def scan_interleaved(path: Path) -> ScanResult:
    """Read an interleaved file to the end: pairs with matching IDs, even record count."""
    lengths: Counter = Counter()
    pairs = 0
    pending: bytes | None = None
    try:
        for header, seq, _p, _q in iter_records(path):
            lengths[_seq_len(seq)] += 1
            rid = normalise_read_id(header)
            if pending is None:
                pending = rid
            else:
                if rid != pending:
                    return ScanResult(False, pairs, MATE_ID_MISMATCH, f"pair {pairs + 1}: IDs differ",
                                      dict(lengths))
                pairs += 1
                pending = None
    except FastqError as e:
        return ScanResult(False, pairs, e.reason, e.detail, dict(lengths))
    if pending is not None:
        return ScanResult(False, pairs, MATE_COUNT_MISMATCH, "odd number of records in an interleaved file",
                          dict(lengths))
    if pairs == 0:
        return ScanResult(False, 0, EMPTY_FASTQ, "no records")
    return ScanResult(True, pairs, lengths=dict(lengths))


def deinterleave(path: Path, out1: Path, out2: Path) -> int:
    """Write mates 1 and 2 of an interleaved file to two plain FASTQ files, records verbatim."""
    n = 0
    with Path(out1).open("wb") as f1, Path(out2).open("wb") as f2:
        for i, rec in enumerate(iter_records(path)):
            (f1 if i % 2 == 0 else f2).write(b"".join(rec))
            n += i % 2
    return n


def interleave(r1: Path, r2: Path, out: Path) -> int:
    """Inverse of `deinterleave` (used by tests and for checks)."""
    n = 0
    with Path(out).open("wb") as fo:
        for a, b in zip(iter_records(r1), iter_records(r2)):
            fo.write(b"".join(a) + b"".join(b))
            n += 1
    return n


def quality_is_placeholder(paths: list[Path], probe: int = QUALITY_PROBE_RECORDS) -> bool:
    """True when every quality character in the first `probe` records of every file is the same
    character (placeholder scores: quality filtering is then not meaningful)."""
    chars: set[int] = set()
    for path in paths:
        try:
            for i, (_h, _s, _p, qual) in enumerate(iter_records(path)):
                chars.update(qual.rstrip(b"\r\n"))
                if len(chars) > 1:
                    return False
                if i + 1 >= probe:
                    break
        except FastqError:
            pass  # a broken file is reported by the full scan; use the records read before the error
    return len(chars) == 1


def quality_characters(paths: list[Path], probe: int = QUALITY_PROBE_RECORDS) -> str:
    """Distinct quality characters in the first `probe` records of every file, sorted by ASCII code
    ('' when no record could be read). One character = placeholder scores; a few = binned scores."""
    chars: set[int] = set()
    for path in paths:
        try:
            for i, (_h, _s, _p, qual) in enumerate(iter_records(path)):
                chars.update(qual.rstrip(b"\r\n"))
                if i + 1 >= probe:
                    break
        except FastqError:
            pass  # a broken file is reported by the full scan; use the records read before the error
    return bytes(sorted(chars)).decode("ascii", errors="replace")


def first_read_name(path: Path) -> bytes | None:
    """Header line of the first record (with '@'), or None when there is none."""
    try:
        for header, _s, _p, _q in iter_records(path):
            return header.rstrip(b"\r\n")
    except FastqError:
        return None
    return None


def length_counts(paths: list[Path]) -> dict[int, int]:
    """Read-length distribution over every record of every file (e.g. reads after trimming)."""
    lengths: Counter = Counter()
    for path in paths:
        for _h, seq, _p, _q in iter_records(path):
            lengths[_seq_len(seq)] += 1
    return dict(lengths)


def modal_length(lengths: dict[int, int]) -> int | None:
    """Most common read length; ties go to the shorter length. None when there are no reads."""
    if not lengths:
        return None
    return min(lengths, key=lambda L: (-lengths[L], L))
