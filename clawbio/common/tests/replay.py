"""Exercise a generated bundle in a disposable pytest directory."""

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import yaml
from hypothesis import strategies as st


# macOS can reject unassigned code points during fixture creation.
replay_filenames = st.text(
    st.characters(
        exclude_categories=("Cs", "Cn") if sys.platform == "darwin" else ("Cs",),
        exclude_characters="\x00/",
    ),
    min_size=1,
    max_size=30,
).filter(lambda name: name not in (".", ".."))


def _verified_outputs(output: Path) -> dict[str, str]:
    manifest = output / "reproducibility/checksums.sha256"
    files = {p.relative_to(output).as_posix(): p for p in output.rglob("*")
             if p.is_file() and p != manifest}
    required = {"report.md", "result.json", "reproducibility/commands.sh",
                "reproducibility/environment.yml"}
    assert required <= files.keys(), f"Missing outputs: {required - files.keys()}"
    recipe = yaml.safe_load(files["reproducibility/environment.yml"].read_text())
    deps = recipe.get("dependencies") if isinstance(recipe, dict) else None
    assert isinstance(deps, list) and deps, "Expected a nonempty list of environment dependencies"
    expected = {}
    for line in manifest.read_text().splitlines():
        digest, name = line.split("  ", 1)
        assert name not in expected, f"Duplicate checksum: {name}"
        expected[name] = digest
    assert files.keys() == expected.keys(), f"Manifest mismatch: {files.keys() ^ expected.keys()}"
    for name, path in files.items():
        with path.open("rb") as stream:
            assert hashlib.file_digest(stream, "sha256").hexdigest() == expected[name], name
    result = json.loads((output / "result.json").read_text())
    result.pop("completed_at", None)
    expected["result.json"] = json.dumps(result, sort_keys=True)
    return expected


def assert_replay(output: Path, *, python: Path = Path(sys.executable)) -> None:
    """Replay a fresh test run, keeping the original beside it for comparison.

    Pass an isolated interpreter for a dependency check. By default this tests
    command portability and deterministic outputs in the current environment.
    """
    output = output.resolve()
    before = _verified_outputs(output)
    original = output.with_name(output.name + " original")
    output.rename(original)
    script = Path("reproducibility/commands.sh")
    (output / script.parent).mkdir(parents=True)
    shutil.copy2(original / script, output / script)
    cwd = output.with_name(output.name + " unrelated cwd")
    cwd.mkdir()
    env = dict(os.environ, PYTHON=str(python), PYTHONNOUSERSITE="1",
               CLAWBIO_ROOT=str(Path(__file__).resolve().parents[3]),
               PATH=str(python.parent) + os.pathsep + os.environ["PATH"])
    for key in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV"):
        env.pop(key, None)
    # Resolve PATH first. Windows CreateProcess otherwise prefers System32's WSL launcher.
    bash = shutil.which("bash")
    assert bash, "Replaying commands.sh requires Bash"
    run = subprocess.run([bash, str(output / script)], cwd=cwd, env=env,
                         capture_output=True, text=True, timeout=120)
    assert run.returncode == 0, run.stdout + run.stderr
    after = _verified_outputs(output)
    assert before.keys() == after.keys(), f"Replay changed files: {before.keys() ^ after.keys()}"
    for name in before:
        assert before[name] == after[name], f"Replay changed {name}"
