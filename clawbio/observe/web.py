"""Local web page for `clawbio observe --web`, and the self-contained HTML export.

The server binds to the loopback interface only: the audit log can carry file
paths and commands, and nothing here is meant to leave the machine.
"""

from __future__ import annotations

import json
import re
import sys
import threading
import time
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, urlsplit

from clawbio.observe.model import TraceStore

INDEX_HTML = Path(__file__).with_name("static") / "index.html"
LOOPBACK_HOSTS = frozenset({"127.0.0.1", "localhost", "::1"})
POLL_INTERVAL_S = 0.5
KEEPALIVE_S = 15.0
DEFAULT_LIMIT = 50

# An absolute POSIX path (not the second slash of "://", not "1/2", not the "/" of a
# closing tag) or a Windows drive path; it must end at a word boundary of sorts.
_END = r"(?=[\s'\",;:)\]}|<]|$)"
_POSIX_PATH = r"(?<![\w.:/\\])/(?:[^\s/'\"<>|]+/)*[^\s/'\"<>|]*" + _END
_WINDOWS_PATH = r"\b[A-Za-z]:\\(?:[^\s\\/'\"<>|]+\\)*[^\s\\/'\"<>|]*" + _END
_PATH_RE = re.compile(f"{_WINDOWS_PATH}|{_POSIX_PATH}")


def strip_paths(value: Any) -> Any:
    """Reduce every absolute path inside strings to its last part, recursively."""
    if isinstance(value, str):
        return _PATH_RE.sub(_last_part, value)
    if isinstance(value, list):
        return [strip_paths(v) for v in value]
    if isinstance(value, dict):
        return {k: strip_paths(v) for k, v in value.items()}
    return value


def _last_part(match: re.Match) -> str:
    text = match.group(0)
    parts = [p for p in re.split(r"[\\/]", text) if p]
    return parts[-1] if parts else text


def filter_snapshot(snapshot: dict, level: int | None) -> dict:
    """Below level 2 drop tool nodes, re-parenting their children (the page does level 0 itself)."""
    if level is None or level >= 2:
        return snapshot
    runs = []
    for run in snapshot.get("runs", []):
        nodes = run.get("nodes", [])
        parent_of = {n["id"]: n.get("parent") for n in nodes}
        hidden = {n["id"] for n in nodes if n.get("kind") == "tool"}
        kept = []
        for node in nodes:
            if node["id"] in hidden:
                continue
            node = dict(node)
            parent = node.get("parent")
            while parent in hidden:
                parent = parent_of.get(parent)
            node["parent"] = parent
            node["children"] = [c for c in node.get("children", []) if c not in hidden]
            kept.append(node)
        runs.append({**run, "nodes": kept})
    return {**snapshot, "runs": runs}


def export_html(snapshot: dict, keep_paths: bool = False) -> str:
    """The page with the snapshot embedded, so it opens offline from a single file."""
    data = snapshot if keep_paths else strip_paths(snapshot)
    payload = json.dumps(data, default=str).replace("<", "\\u003c")
    page = INDEX_HTML.read_text(encoding="utf-8")
    script = f"<script>window.__CLAWBIO_TRACE__ = {payload};</script>\n"
    marker = "</head>"
    index = page.find(marker)
    if index < 0:
        return script + page
    return page[:index] + script + page[index:]


# --- server ---------------------------------------------------------------------


def _check_host(host: str) -> None:
    if host not in LOOPBACK_HOSTS:
        raise ValueError(f"clawbio observe only listens on the loopback interface, not {host!r}")


class _Server(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = True

    def __init__(self, address: tuple[str, int], store: TraceStore) -> None:
        super().__init__(address, _Handler)
        self.store = store
        self.lock = threading.Lock()
        self.stopping = threading.Event()
        # Counts the changes the store has reported. ``store.poll()`` is True only for the caller
        # that reads the new lines, so each stream compares this count with the one it last sent:
        # otherwise one open page takes the change and the others never hear of it.
        self.version = 0

    def _poll_locked(self) -> None:
        if self.store.poll():
            self.version += 1

    def snapshot(self, level: int | None = None, limit: int = DEFAULT_LIMIT, trace: str | None = None) -> dict:
        return self.versioned_snapshot(level, limit, trace)[1]

    def versioned_snapshot(
        self, level: int | None = None, limit: int = DEFAULT_LIMIT, trace: str | None = None,
    ) -> tuple[int, dict]:
        with self.lock:
            self._poll_locked()
            version = self.version
            snap = self.store.snapshot(limit=limit, trace=trace)
        return version, filter_snapshot(snap, level)

    def poll(self) -> int:
        """Read new log lines; returns the change count, which grows when anything changed."""
        with self.lock:
            self._poll_locked()
            return self.version

    def shutdown(self) -> None:
        self.stopping.set()
        super().shutdown()


def _int_param(params: dict, key: str, default: int | None, lo: int, hi: int) -> int | None:
    raw = params.get(key, [None])[0]
    if raw is None:
        return default
    try:
        value = int(raw)
    except ValueError:
        return default
    return value if lo <= value <= hi else default


class _Handler(BaseHTTPRequestHandler):
    server: _Server
    server_version = "clawbio-observe"
    sys_version = ""

    def log_message(self, format: str, *args: Any) -> None:  # noqa: A002 - stdlib signature
        pass

    def do_GET(self) -> None:  # noqa: N802 - stdlib name
        parsed = urlsplit(self.path)
        if parsed.path == "/":
            self._send(200, "text/html; charset=utf-8", INDEX_HTML.read_bytes())
        elif parsed.path == "/api/snapshot":
            params = parse_qs(parsed.query)
            level = _int_param(params, "level", None, 0, 3)
            limit = _int_param(params, "limit", DEFAULT_LIMIT, 0, 100_000)
            trace = params.get("trace", [None])[0] or None
            body = json.dumps(self.server.snapshot(level, limit, trace), default=str).encode("utf-8")
            self._send(200, "application/json; charset=utf-8", body)
        elif parsed.path == "/api/stream":
            self._stream(parse_qs(parsed.query))
        else:
            self._send(404, "text/plain; charset=utf-8", b"not found\n")

    def _send(self, status: int, content_type: str, body: bytes) -> None:
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _stream(self, params: dict) -> None:
        limit = _int_param(params, "limit", DEFAULT_LIMIT, 0, 100_000)
        trace = params.get("trace", [None])[0] or None
        self.send_response(200)
        self.send_header("Content-Type", "text/event-stream; charset=utf-8")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Connection", "keep-alive")
        self.end_headers()
        try:
            sent = self._send_snapshot(limit, trace)
            last_write = time.monotonic()
            while not self.server.stopping.is_set():
                time.sleep(POLL_INTERVAL_S)
                if self.server.poll() != sent:
                    sent = self._send_snapshot(limit, trace)
                    last_write = time.monotonic()
                elif time.monotonic() - last_write >= KEEPALIVE_S:
                    self.wfile.write(b": keep-alive\n\n")
                    self.wfile.flush()
                    last_write = time.monotonic()
        except (BrokenPipeError, ConnectionResetError, OSError):
            return

    def _send_snapshot(self, limit: int, trace: str | None) -> int:
        """Send the current snapshot; returns the change count it shows."""
        version, snap = self.server.versioned_snapshot(None, limit, trace)
        body = json.dumps(snap, default=str)
        self.wfile.write(f"event: snapshot\ndata: {body}\n\n".encode("utf-8"))
        self.wfile.flush()
        return version


def make_server(store: TraceStore, port: int = 8765, host: str = "127.0.0.1") -> ThreadingHTTPServer:
    """Bound, not yet serving. ``port=0`` picks a free port (tests)."""
    _check_host(host)
    return _Server((host, port), store)


def serve(store: TraceStore, port: int = 8765, open_browser: bool = True, host: str = "127.0.0.1") -> int:
    """Serve until Ctrl-C. Returns the exit code for the CLI."""
    _check_host(host)
    server = make_server(store, port=port, host=host)
    url = f"http://{host}:{server.server_address[1]}/"
    print(f"clawbio observe: watching {store.audit_path}", file=sys.stderr)
    print(f"clawbio observe: open {url}  (Ctrl-C to stop)", file=sys.stderr)
    if open_browser:
        try:
            webbrowser.open(url)
        except Exception:  # a headless box without a browser is not an error
            pass
    try:
        server.serve_forever(poll_interval=0.25)
    except KeyboardInterrupt:
        pass
    finally:
        server.stopping.set()
        server.server_close()
    return 0
