"""Records what a skill's Python process does: the script, the packages it
imported, and every external command it starts.

`clawbio run` starts the skill with ``instrumented_env()``: TRACEPARENT names
the run's span and PYTHONPATH starts with ``_boot/``, whose sitecustomize calls
``install()``. Nothing here may change what the skill does: every hook is
wrapped so a failure in the probe is swallowed, and CLAWBIO_OBSERVE=0 turns it
all off.
"""

from __future__ import annotations

import atexit
import importlib.metadata
import json
import os
import platform
import shlex
import subprocess
import sys
import threading
from pathlib import Path

BOOT_DIR = Path(__file__).resolve().parent / "_boot"
_CHECKOUT = Path(__file__).resolve().parents[2]

_state: dict = {}
_lock = threading.Lock()


def _enabled() -> bool:
    return os.environ.get("CLAWBIO_OBSERVE", "").strip() != "0"


def instrumented_env(base: dict[str, str] | None = None) -> dict[str, str]:
    """Environment for a skill process: TRACEPARENT for the current span and the
    boot folder first on PYTHONPATH. A plain copy when CLAWBIO_OBSERVE=0."""
    if not _enabled():
        return dict(os.environ if base is None else base)
    from clawbio.common import audit

    env = audit.child_env(base)
    rest = env.get("PYTHONPATH")
    env["PYTHONPATH"] = os.pathsep.join([str(BOOT_DIR), rest] if rest else [str(BOOT_DIR)])
    return env


def _script_path() -> str:
    script = sys.argv[0] if sys.argv and sys.argv[0] else "<stdin>"
    if script.startswith("-"):
        return script
    path = Path(script).resolve()
    try:
        return path.relative_to(_CHECKOUT).as_posix()
    except ValueError:
        return path.name


def _steps_wanted(script: str) -> bool:
    """Automatic steps are for ClawBio's own scripts: a ``.py`` file inside this checkout, or inside a
    folder named in CLAWBIO_OBSERVE_STEP_ROOTS (os.pathsep-separated). A tool's own Python script
    (Bracken's est_abundance.py) keeps its ``python <script>`` span but gets no steps: tracing it gave
    thousands of rows per sample and slowed the run."""
    if os.environ.get("CLAWBIO_OBSERVE_STEPS", "").strip() == "0" or not script.endswith(".py"):
        return False
    try:
        path = Path(script).resolve()
    except OSError:
        return False
    roots = [_CHECKOUT] + [Path(r) for r in os.environ.get("CLAWBIO_OBSERVE_STEP_ROOTS", "").split(os.pathsep) if r]
    for root in roots:
        try:
            path.relative_to(Path(root).resolve())
            return True
        except (ValueError, OSError):
            continue
    return False


def install() -> None:
    """Start the ``python <script>`` span and patch Popen. No-op without a valid TRACEPARENT."""
    if not _enabled() or _state or not os.environ.get("TRACEPARENT"):
        return
    from opentelemetry import context as otel_context
    from opentelemetry import trace
    from opentelemetry.trace.propagation.tracecontext import TraceContextTextMapPropagator

    import clawbio
    from clawbio.common import audit

    parent = TraceContextTextMapPropagator().extract({
        "traceparent": os.environ["TRACEPARENT"],
        "tracestate": os.environ.get("TRACESTATE", ""),
    })
    if not trace.get_current_span(parent).get_span_context().is_valid:
        return

    provider = audit._provider()
    tracer = provider.get_tracer(__name__)
    script = _script_path()
    span = tracer.start_span(
        f"python {Path(script).name}",
        context=parent,
        attributes={
            "openinference.span.kind": "CHAIN",
            "code.filepath": script,
            "process.runtime.name": sys.implementation.name,
            "process.runtime.version": platform.python_version(),
            "clawbio.version": getattr(clawbio, "__version__", ""),
        },
        record_exception=False,
        set_status_on_exception=False,
    )
    _state.update(
        provider=provider,
        tracer=tracer,
        span=span,
        open_tools={},
        baseline=set(sys.modules),
        exit_code=None,
        error_type=None,
    )
    otel_context.attach(trace.set_span_in_context(span))
    audit._TRACER.set(tracer)  # an explicit tool_call in the skill nests under this span
    _patch_popen()
    _patch_exit()
    if sys.argv and _steps_wanted(sys.argv[0]):
        try:
            global _IGNORED_FILE_ROOTS
            _IGNORED_FILE_ROOTS = _ignored_file_roots()
            steps = _AutoSteps(sys.argv[0])
            steps.start()
            _state["steps"] = steps
        except Exception:
            pass
    atexit.register(_finish)


# Popen -----------------------------------------------------------------------


def _argv(args, shell: bool) -> list[str]:
    if isinstance(args, (str, bytes, os.PathLike)):
        text = os.fsdecode(args)
        return shlex.split(text) if shell else [text]
    return [os.fsdecode(a) if isinstance(a, (str, bytes, os.PathLike)) else str(a) for a in args]


def _patch_popen() -> None:
    original_init = subprocess.Popen.__init__
    original_wait = subprocess.Popen.wait
    original_poll = subprocess.Popen.poll

    def __init__(self, args, *pos, **kw):
        from clawbio.common import audit

        span = None
        if not audit.is_untraced():
            try:
                span = _start_tool(args, kw)
            except Exception:
                span = None
        try:
            original_init(self, args, *pos, **kw)
        except BaseException as exc:
            if span is not None:
                _end_tool(span, error_type=type(exc).__name__)
            raise
        if span is not None:
            self._clawbio_span = span

    def wait(self, *a, **kw):
        result = original_wait(self, *a, **kw)
        _settle(self)
        return result

    def poll(self, *a, **kw):
        result = original_poll(self, *a, **kw)
        _settle(self)
        return result

    subprocess.Popen.__init__ = __init__
    subprocess.Popen.wait = wait
    subprocess.Popen.poll = poll


def _start_tool(args, kw):
    from opentelemetry import trace
    from opentelemetry.trace.propagation.tracecontext import TraceContextTextMapPropagator

    from clawbio.common import audit
    from clawbio.common.tool_versions import container_invocation, tool_name, tool_version

    argv = _argv(args, bool(kw.get("shell")))
    name = tool_name(argv)
    attributes = {
        "openinference.span.kind": "TOOL",
        "tool.name": name,
        "input.value": audit._hide(" ".join(argv), "OPENINFERENCE_HIDE_INPUTS"),
    }
    container = container_invocation(argv)
    if container is not None:
        attributes["clawbio.tool.container"] = container[0]
    elif argv and (version := tool_version(argv[0])):
        attributes["clawbio.tool.version"] = version

    # A worker thread has no current span: hang its commands under the script.
    context = None
    if not trace.get_current_span().get_span_context().is_valid:
        context = trace.set_span_in_context(_state["span"])
    span = _state["tracer"].start_span(
        f"execute_tool {name}", context=context, attributes=attributes,
        record_exception=False, set_status_on_exception=False,
    )
    env = dict(kw["env"]) if kw.get("env") is not None else dict(os.environ)
    carrier: dict[str, str] = {}
    TraceContextTextMapPropagator().inject(carrier, context=trace.set_span_in_context(span))
    env["TRACEPARENT"] = carrier["traceparent"]
    kw["env"] = env
    with _lock:
        _state["open_tools"][id(span)] = span
    return span


def _end_tool(span, *, exit_code: int | None = None, error_type: str | None = None, unfinished: bool = False):
    from opentelemetry.trace import StatusCode

    with _lock:
        if _state["open_tools"].pop(id(span), None) is None:
            return  # ended already
    if exit_code is not None:
        span.set_attribute("exit_code", exit_code)
        if exit_code != 0:
            error_type = error_type or "NonZeroExit"
    if unfinished:
        span.set_attribute("clawbio.tool.unfinished", True)
    if error_type:
        span.set_attribute("error.type", error_type)
        span.set_status(StatusCode.ERROR)
    elif not unfinished:
        span.set_status(StatusCode.OK)
    span.end()


def _settle(proc) -> None:
    try:
        span = getattr(proc, "_clawbio_span", None)
        if span is not None and proc.returncode is not None:
            _end_tool(span, exit_code=proc.returncode)
    except Exception:
        pass


# Exit ---------------------------------------------------------------------------


def _patch_exit() -> None:
    original_exit = sys.exit
    original_hook = sys.excepthook

    def exit(code=None):
        _state["exit_code"] = code
        original_exit(code)

    def excepthook(kind, value, tb):
        _state["error_type"] = kind.__name__
        original_hook(kind, value, tb)

    sys.exit = exit
    sys.excepthook = excepthook


def _imported_packages() -> dict[str, str]:
    tops = {name.split(".", 1)[0] for name in set(sys.modules) - _state["baseline"]}
    tops -= set(sys.stdlib_module_names)
    dists = importlib.metadata.packages_distributions()
    packages: dict[str, str] = {}
    for top in sorted(tops):
        for dist in dists.get(top, ()):
            if dist.lower().startswith(("opentelemetry", "clawbio")):
                continue
            try:
                packages[dist] = importlib.metadata.version(dist)
            except importlib.metadata.PackageNotFoundError:
                continue
    return packages


def _finish() -> None:
    try:
        from opentelemetry.trace import StatusCode

        if _state.get("steps") is not None:
            try:
                _state["steps"].stop()
            except Exception:
                pass
        with _lock:
            leftovers = list(_state["open_tools"].values())
        for tool in leftovers:
            _end_tool(tool, unfinished=True)
        span = _state["span"]
        try:
            span.set_attribute("clawbio.python.packages", json.dumps(_imported_packages(), sort_keys=True))
        except Exception:
            pass
        code = _state["exit_code"]
        if isinstance(code, int):
            span.set_attribute("process.exit_code", code)
        failed = bool(code) if code is not None and not isinstance(code, int) else (code or 0) != 0
        if _state["error_type"]:
            span.set_attribute("error.type", _state["error_type"])
            failed = True
        span.set_status(StatusCode.ERROR if failed else StatusCode.OK)
        span.end()
        _state["provider"].shutdown()
    except Exception:
        pass


# Automatic steps ------------------------------------------------------------
#
# Each function the skill's entry point calls becomes a ``step <label>`` span,
# so a skill shows its phases without any edit to its code. The entry point is
# the script's top level, or a function it defines called main/run/cli. Only
# calls into the skill's own folder or into the clawbio package count; library
# calls (argparse, json, pandas) are skipped. Calls inside one loop of the entry
# point are one step ("Call diplotype + call phenotype ×13"). Files a step opens
# are its inputs (read) and outputs (written), by name only. sys.monitoring
# (Python 3.12+) keeps this cheap: code outside those folders is switched off
# after its first call. CLAWBIO_OBSERVE_STEPS=0 turns automatic steps off.

_ENTRY_NAMES = {"main", "_main", "run", "cli", "entry", "entrypoint"}
_LOOP_JUMPS = {"JUMP_BACKWARD", "JUMP_BACKWARD_NO_INTERRUPT"}
_MAX_IO_NAMES = 25


def _label(qualname: str) -> str:
    """``lookup_drugs`` → "Lookup drugs"; ``Report.__init__`` → "Report"."""
    parts = [p for p in qualname.split(".") if p != "<locals>"]
    if len(parts) > 1 and parts[-1] == "__init__":
        parts = parts[:-1]
    words = " ".join(p.strip("_").replace("_", " ") for p in parts).split()
    text = " ".join(words) or qualname
    return text[0].upper() + text[1:]


class _AutoSteps:
    def __init__(self, script: str):
        import dis

        self._dis = dis
        self.script = os.path.realpath(script)
        self.roots = (os.path.dirname(self.script) + os.sep, str(_CHECKOUT / "clawbio") + os.sep)
        self.skip = (str(Path(__file__).resolve().parent) + os.sep,)
        self.main_thread = threading.get_ident()
        self.drivers: list = []          # frames whose direct calls are steps
        self.calls: dict[int, dict] = {}  # id(frame) of a running direct call -> its group
        self.group: dict | None = None
        self.loops: dict = {}
        self.regions: dict = {}
        self.busy = False
        self.pace = 0.0
        self.tool_id = None

    # where code lives --------------------------------------------------------

    def _region(self, filename: str) -> str:
        region = self.regions.get(filename)
        if region is None:
            path = os.path.realpath(filename) if not filename.startswith("<") else filename
            if path == self.script:
                region = "script"
            elif path.startswith(self.skip):
                region = "other"
            elif path.startswith(self.roots):
                region = "skill"
            else:
                region = "other"
            self.regions[filename] = region
        return region

    def _loop_of(self, code, offset: int):
        loops = self.loops.get(code)
        if loops is None:
            # A loop jumps from the end of its body back up to its header. The
            # clean-up code of `with` and `try` also jumps backwards, but from
            # the end of the function to a later line: not a loop.
            instructions = list(self._dis.get_instructions(code))
            line_at = {i.offset: i.positions.lineno for i in instructions}
            loops = [
                (i.argval, i.offset) for i in instructions
                if i.opname in _LOOP_JUMPS and (i.positions.lineno or 0) >= (line_at.get(i.argval) or 0)
            ]
            self.loops[code] = loops
        inside = [loop for loop in loops if loop[0] <= offset <= loop[1]]
        return min(inside) if inside else None

    # sys.monitoring callbacks ---------------------------------------------------

    def on_start(self, code, offset):
        if self.busy or threading.get_ident() != self.main_thread:
            return None
        region = self._region(code.co_filename)
        if region == "other":
            return sys.monitoring.DISABLE
        frame = sys._getframe(1)
        if code.co_name.startswith("<") and code.co_name != "<module>":
            return None  # a generator expression or lambda: its calls count, not itself
        if code.co_name == "<module>":
            if region == "script" and not self.drivers:
                self.drivers.append(frame)
            return None
        if not code.co_flags & 0x1:  # not CO_OPTIMIZED: a class body being defined, not a function call
            return None
        if code.co_name.startswith("_") and not code.co_name.startswith("__"):
            return None  # a private helper (_load_module, _open_observer) is plumbing, not a step
        caller = frame.f_back
        if caller is None:
            return None
        self.busy = True
        try:
            driver = self.drivers[-1] if self.drivers else None
            if driver is None:
                return None
            if region == "script" and caller is self.drivers[0] and code.co_name in _ENTRY_NAMES:
                self._close()
                self.drivers.append(frame)
                return None
            key = None
            if caller is driver:
                loop = self._loop_of(driver.f_code, caller.f_lasti)
                key = ("loop", id(driver), loop) if loop else ("call", id(frame))
            elif caller.f_code.co_name in ("<genexpr>", "<lambda>") and caller.f_back is driver:
                key = ("loop", id(driver), id(caller.f_code))
            if key is None:
                return None
            if self.group is None or self.group["key"] != key:
                self._close()
                self._open(key, code)
            group = self.group
            group["names"].setdefault(code.co_qualname, 0)
            group["names"][code.co_qualname] += 1
            self.calls[id(frame)] = group
        except Exception:
            pass
        finally:
            self.busy = False
        return None

    def on_return(self, code, offset, value):
        if self.busy or threading.get_ident() != self.main_thread:
            return None
        if self._region(code.co_filename) == "other":
            return sys.monitoring.DISABLE
        self._ended(sys._getframe(1), None)
        return None

    def on_unwind(self, code, offset, exc):
        if self.busy or threading.get_ident() != self.main_thread:
            return None
        if self._region(code.co_filename) != "other":
            self._ended(sys._getframe(1), exc)
        return None

    def _ended(self, frame, exc) -> None:
        self.busy = True
        try:
            group = self.calls.pop(id(frame), None)
            if group is not None:
                if exc is not None:
                    group["error"] = type(exc).__name__
                if group["key"][0] == "call":
                    self._close()
            elif self.drivers and frame is self.drivers[-1]:
                self._close()
                self.drivers.pop()
        except Exception:
            pass
        finally:
            self.busy = False

    # step spans -------------------------------------------------------------------

    def _open(self, key, code) -> None:
        from opentelemetry import context as otel_context
        from opentelemetry import trace

        label = _label(code.co_qualname)
        try:
            filepath = Path(code.co_filename).resolve().relative_to(_CHECKOUT).as_posix()
        except ValueError:
            filepath = Path(code.co_filename).name
        span = _state["tracer"].start_span(
            f"step {label}",
            attributes={
                "openinference.span.kind": "CHAIN",
                "clawbio.step": label,
                "clawbio.step.auto": True,
                "code.function": code.co_qualname,
                "code.filepath": filepath,
                "code.lineno": code.co_firstlineno,
            },
            record_exception=False,
            set_status_on_exception=False,
        )
        token = otel_context.attach(trace.set_span_in_context(span))
        self.group = {"key": key, "span": span, "token": token, "names": {},
                      "inputs": [], "outputs": [], "error": None}

    def _close(self) -> None:
        group, self.group = self.group, None
        if group is None:
            return
        import time

        from opentelemetry import context as otel_context
        from opentelemetry.trace import StatusCode

        from clawbio.common import audit

        span = group["span"]
        names = list(group["names"])
        if group["key"][0] == "loop" and names:
            count = group["names"][names[0]]
            labels = [_label(n) for n in names[:3]]
            label = " + ".join([labels[0]] + [lab[0].lower() + lab[1:] for lab in labels[1:]])
            if len(names) > 3:
                label += " + …"
            if count > 1:
                label += f" ×{count}"
                span.set_attribute("clawbio.step.loop_count", count)
            span.update_name(f"step {label}")
            span.set_attribute("clawbio.step", label)
        for key, items, flag in (("clawbio.step.inputs", group["inputs"], "OPENINFERENCE_HIDE_INPUTS"),
                                 ("clawbio.step.outputs", group["outputs"], "OPENINFERENCE_HIDE_OUTPUTS")):
            if items:
                span.set_attribute(key, audit._hide(json.dumps(items), flag))
        if self.pace:
            span.set_attribute("clawbio.demo_pace_s", self.pace)
            time.sleep(self.pace)
        if group["error"]:
            span.set_attribute("error.type", group["error"])
            span.set_status(StatusCode.ERROR)
        else:
            span.set_status(StatusCode.OK)
        try:
            otel_context.detach(group["token"])
        except Exception:
            pass
        span.end()

    # files ------------------------------------------------------------------------

    def saw_file(self, file, mode, *, written: bool | None = None, relative_to_dir: bool = False) -> None:
        group = self.group
        if group is None or self.busy or threading.get_ident() != self.main_thread:
            return
        if isinstance(file, int):
            return
        text = os.fsdecode(file)
        if relative_to_dir:
            # os.open(name, dir_fd=...): only the name is known; judge by it alone.
            path = os.path.basename(text)
            if path in _CLAWBIO_METADATA or path.endswith(".py"):
                return
        else:
            path = os.path.realpath(text)
            if not self._is_data_file(path):
                return
        name = os.path.basename(path)
        if written is None:
            written = any(c in str(mode) for c in "wax+")
        bucket = group["outputs"] if written else group["inputs"]
        if name and name not in bucket and len(bucket) < _MAX_IO_NAMES:
            bucket.append(name)

    def saw_rename(self, src, dst) -> None:
        group = self.group
        if group is None or self.busy or isinstance(src, int) or isinstance(dst, int):
            return
        old = os.path.basename(os.fsdecode(src))
        new = os.path.basename(os.fsdecode(dst))
        outputs = group["outputs"]
        if old in outputs:
            outputs[outputs.index(old)] = new
            if outputs.count(new) > 1:
                outputs.reverse(); outputs.remove(new); outputs.reverse()

    def _is_data_file(self, path: str) -> bool:
        """A file the skill works on, not one a library or ClawBio itself reads
        for its own use (caches, fonts, time zones, SKILL.md, the catalog)."""
        if path.endswith(".py") or path.startswith(_IGNORED_FILE_ROOTS):
            return False
        if os.path.basename(path) in _CLAWBIO_METADATA:
            return False
        home = os.path.expanduser("~") + os.sep
        if path.startswith(home):
            first = path[len(home):].split(os.sep, 1)[0]
            if first.startswith(".") or first == "Library":
                return False
        skills = str(_CHECKOUT / "skills") + os.sep
        if path.startswith(skills) and not path.startswith(self.roots[0]):
            return False  # another skill's folder
        return True

    # lifecycle --------------------------------------------------------------------

    def start(self) -> None:
        from clawbio.common import audit

        monitoring = sys.monitoring
        for tool_id in (3, 4):
            try:
                monitoring.use_tool_id(tool_id, "clawbio-observe")
            except ValueError:
                continue
            self.tool_id = tool_id
            break
        if self.tool_id is None:
            return
        self.pace = audit._demo_pace()
        events = monitoring.events
        monitoring.register_callback(self.tool_id, events.PY_START, self.on_start)
        monitoring.register_callback(self.tool_id, events.PY_RETURN, self.on_return)
        monitoring.register_callback(self.tool_id, events.PY_UNWIND, self.on_unwind)
        monitoring.set_events(self.tool_id, events.PY_START | events.PY_RETURN | events.PY_UNWIND)
        _patch_open(self)

    def stop(self) -> None:
        if self.tool_id is None:
            return
        try:
            sys.monitoring.set_events(self.tool_id, 0)
            sys.monitoring.free_tool_id(self.tool_id)
        except Exception:
            pass
        self.busy = True
        try:
            self._close()
        finally:
            self.busy = False


def _ignored_file_roots() -> tuple[str, ...]:
    import site
    import sysconfig

    roots = {sys.prefix, sys.base_prefix, sys.exec_prefix, os.path.expanduser("~/.clawbio"), *_SYSTEM_ROOTS}
    roots.update(p for p in sysconfig.get_paths().values() if p)
    try:
        roots.update(site.getsitepackages())
    except Exception:
        pass
    log = os.environ.get("CLAWBIO_AUDIT_LOG")
    if log:
        roots.add(os.path.dirname(os.path.realpath(os.path.expanduser(log))))
    return tuple(os.path.realpath(r) + os.sep for r in roots if r)


_IGNORED_FILE_ROOTS: tuple[str, ...] = ()
_CLAWBIO_METADATA = {"SKILL.md", "INTENTS.json", "catalog.json"}
_SYSTEM_ROOTS = ("/usr", "/System", "/Library", "/etc", "/private/etc", "/dev", "/proc", "/sys", "/var/db")


def _patch_open(steps: _AutoSteps) -> None:
    import builtins
    import io

    original = io.open

    def open(file, mode="r", *args, **kwargs):
        handle = original(file, mode, *args, **kwargs)
        try:
            steps.saw_file(file, mode)
        except Exception:
            pass
        return handle

    builtins.open = open
    io.open = open

    # Some skills write through os.open (e.g. symlink-safe writers with dir_fd).
    original_os_open = os.open
    write_flags = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_APPEND | os.O_TRUNC

    def os_open(path, flags, mode=0o777, *, dir_fd=None):
        fd = original_os_open(path, flags, mode, dir_fd=dir_fd)
        try:
            if not flags & getattr(os, "O_DIRECTORY", 0):
                steps.saw_file(path, "", written=bool(flags & write_flags), relative_to_dir=dir_fd is not None)
        except Exception:
            pass
        return fd

    os.open = os_open

    # Atomic writers write a temporary file and rename it: report the final name.
    for name in ("replace", "rename"):
        original_move = getattr(os, name)

        def move(src, dst, *args, _original=original_move, **kwargs):
            result = _original(src, dst, *args, **kwargs)
            try:
                steps.saw_rename(src, dst)
            except Exception:
                pass
            return result

        setattr(os, name, move)
