"""Tests for clawbio.common.reproducibility."""

import json
import subprocess
from pathlib import Path
from unittest.mock import patch, MagicMock

import pytest
from hypothesis import example, given, settings
from hypothesis import strategies as st

from clawbio.common.checksums import sha256_file
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    ReproShellArg,
    write_checksums,
    write_environment_yml,
    write_commands_sh,
    write_conda_lock,
    write_ro_crate,
    write_portable_commands_sh,
)


# ---------------------------------------------------------------------------
# TestWriteChecksums
# ---------------------------------------------------------------------------


class TestWriteChecksums:
    def test_creates_checksums_file(self, tmp_path):
        """write_checksums creates reproducibility/checksums.sha256."""
        f = tmp_path / "out.csv"
        f.write_bytes(b"data")
        write_checksums([f], tmp_path)
        assert (tmp_path / "reproducibility" / "checksums.sha256").exists()

    def test_returns_path(self, tmp_path):
        """Returns the path of the written checksums file."""
        f = tmp_path / "out.csv"
        f.write_bytes(b"data")
        result = write_checksums([f], tmp_path)
        assert result == tmp_path / "reproducibility" / "checksums.sha256"

    def test_creates_reproducibility_dir_if_missing(self, tmp_path):
        """reproducibility/ is created automatically."""
        f = tmp_path / "out.csv"
        f.write_bytes(b"data")
        assert not (tmp_path / "reproducibility").exists()
        write_checksums([f], tmp_path)
        assert (tmp_path / "reproducibility").exists()

    def test_format_filename_only_by_default(self, tmp_path):
        """Default (no anchor): line is '<hash>  <filename>'."""
        f = tmp_path / "masks.tif"
        f.write_bytes(b"pixels")
        write_checksums([f], tmp_path)
        line = (tmp_path / "reproducibility" / "checksums.sha256").read_text().splitlines()[0]
        assert line == f"{sha256_file(f)}  {f.name}"

    def test_format_relative_path_with_anchor(self, tmp_path):
        """With anchor, line uses path relative to anchor."""
        sub = tmp_path / "figures"
        sub.mkdir()
        f = sub / "plot.png"
        f.write_bytes(b"png")
        write_checksums([f], tmp_path, anchor=tmp_path)
        line = (tmp_path / "reproducibility" / "checksums.sha256").read_text().splitlines()[0]
        assert line == f"{sha256_file(f)}  figures/plot.png"

    def test_multiple_files_produce_multiple_lines(self, tmp_path):
        """Each file gets its own line."""
        paths = []
        for name in ("a.tif", "b.csv", "c.npy"):
            p = tmp_path / name
            p.write_bytes(name.encode())
            paths.append(p)
        write_checksums(paths, tmp_path)
        lines = (tmp_path / "reproducibility" / "checksums.sha256").read_text().splitlines()
        assert len(lines) == 3

    def test_skips_missing_files(self, tmp_path):
        """Files that don't exist are silently skipped."""
        real = tmp_path / "real.csv"
        real.write_bytes(b"x")
        ghost = tmp_path / "ghost.tif"
        write_checksums([real, ghost], tmp_path)
        text = (tmp_path / "reproducibility" / "checksums.sha256").read_text()
        assert "real.csv" in text
        assert "ghost.tif" not in text

    def test_digest_matches_sha256_file(self, tmp_path):
        """Digest written matches sha256_file from commons."""
        f = tmp_path / "verify.bin"
        f.write_bytes(b"clawbio")
        write_checksums([f], tmp_path)
        written = (tmp_path / "reproducibility" / "checksums.sha256").read_text().strip()
        assert written.split("  ")[0] == sha256_file(f)

    def test_empty_list_produces_empty_file(self, tmp_path):
        """Empty path list writes an empty checksums file without error."""
        write_checksums([], tmp_path)
        assert (tmp_path / "reproducibility" / "checksums.sha256").read_text() == ""


# ---------------------------------------------------------------------------
# TestWriteEnvironmentYml
# ---------------------------------------------------------------------------


class TestWriteEnvironmentYml:
    def test_creates_environment_yml(self, tmp_path):
        """write_environment_yml creates reproducibility/environment.yml."""
        write_environment_yml(tmp_path, "clawbio-test", ["numpy", "scipy"])
        assert (tmp_path / "reproducibility" / "environment.yml").exists()

    def test_returns_path(self, tmp_path):
        """Returns the path of the written environment.yml."""
        result = write_environment_yml(tmp_path, "clawbio-test", ["numpy"])
        assert result == tmp_path / "reproducibility" / "environment.yml"

    def test_creates_reproducibility_dir_if_missing(self, tmp_path):
        """reproducibility/ is created automatically."""
        assert not (tmp_path / "reproducibility").exists()
        write_environment_yml(tmp_path, "clawbio-test", ["numpy"])
        assert (tmp_path / "reproducibility").exists()

    def test_name_appears_in_file(self, tmp_path):
        """The env name is written as 'name: <env_name>'."""
        write_environment_yml(tmp_path, "clawbio-cell-detection", ["numpy"])
        text = (tmp_path / "reproducibility" / "environment.yml").read_text()
        assert "name: clawbio-cell-detection" in text

    def test_pip_deps_appear_in_file(self, tmp_path):
        """Each pip dependency appears in the file."""
        write_environment_yml(tmp_path, "clawbio-test", ["cellpose>=4.0", "tifffile"])
        text = (tmp_path / "reproducibility" / "environment.yml").read_text()
        assert "cellpose>=4.0" in text
        assert "tifffile" in text

    def test_channels_present(self, tmp_path):
        """Standard conda channels are included."""
        write_environment_yml(tmp_path, "clawbio-test", ["numpy"])
        text = (tmp_path / "reproducibility" / "environment.yml").read_text()
        assert "conda-forge" in text

    def test_custom_channels_in_order(self, tmp_path):
        """An explicit channels list is rendered in order (e.g. for bioconda deps)."""
        import yaml
        write_environment_yml(
            tmp_path, "clawbio-test", pip_deps=[], conda_deps=["nextflow=24.10.1"],
            channels=["conda-forge", "bioconda"],
        )
        text = (tmp_path / "reproducibility" / "environment.yml").read_text()
        parsed = yaml.safe_load(text)
        assert parsed["channels"] == ["conda-forge", "bioconda"]

    def test_default_channels_unchanged_when_omitted(self, tmp_path):
        """Omitting channels keeps the conda-forge default (backward compatible)."""
        import yaml
        write_environment_yml(tmp_path, "clawbio-test", ["numpy"])
        parsed = yaml.safe_load((tmp_path / "reproducibility" / "environment.yml").read_text())
        assert parsed["channels"] == ["conda-forge"]

    def test_conda_deps_separate_from_pip(self, tmp_path):
        """conda_deps kwarg lists packages outside the pip block."""
        write_environment_yml(tmp_path, "clawbio-test", ["cellpose>=4.0"],
                              conda_deps=["numpy"])
        text = (tmp_path / "reproducibility" / "environment.yml").read_text()
        assert "numpy" in text

    def test_empty_pip_deps_produces_valid_yaml(self, tmp_path):
        """Empty pip_deps must not emit 'pip: null' — should omit the pip block."""
        import yaml
        write_environment_yml(tmp_path, "clawbio-test", pip_deps=[])
        text = (tmp_path / "reproducibility" / "environment.yml").read_text()
        parsed = yaml.safe_load(text)
        deps = parsed["dependencies"]
        for item in deps:
            if isinstance(item, dict):
                assert item.get("pip") is not None, "pip key must not be null"

    def test_python_version_not_duplicated_when_in_conda_deps(self, tmp_path):
        """python= in conda_deps must not produce a duplicate python= line."""
        write_environment_yml(tmp_path, "clawbio-test", ["cellpose"],
                              conda_deps=["python=3.11", "numpy"],
                              python_version="3.11")
        text = (tmp_path / "reproducibility" / "environment.yml").read_text()
        assert text.count("python=3.11") == 1


# ---------------------------------------------------------------------------
# TestWriteCommandsSh
# ---------------------------------------------------------------------------


class TestWriteCommandsSh:
    def test_creates_commands_sh(self, tmp_path):
        """write_commands_sh creates reproducibility/commands.sh."""
        write_commands_sh(tmp_path, "python skill.py --demo")
        assert (tmp_path / "reproducibility" / "commands.sh").exists()

    def test_returns_path(self, tmp_path):
        """Returns the path of the written commands.sh."""
        result = write_commands_sh(tmp_path, "python skill.py --demo")
        assert result == tmp_path / "reproducibility" / "commands.sh"

    def test_creates_reproducibility_dir_if_missing(self, tmp_path):
        """reproducibility/ is created automatically."""
        assert not (tmp_path / "reproducibility").exists()
        write_commands_sh(tmp_path, "python skill.py")
        assert (tmp_path / "reproducibility").exists()

    def test_command_appears_in_file(self, tmp_path):
        """The command string appears verbatim in the file."""
        cmd = "python skills/cell-detection/cell_detection.py --demo --output /tmp/out"
        write_commands_sh(tmp_path, cmd)
        text = (tmp_path / "reproducibility" / "commands.sh").read_text()
        assert cmd in text

    def test_has_shebang(self, tmp_path):
        """File starts with a bash shebang."""
        write_commands_sh(tmp_path, "python skill.py")
        text = (tmp_path / "reproducibility" / "commands.sh").read_text()
        assert text.startswith("#!/")

    def test_is_executable_bash(self, tmp_path):
        """Shebang targets bash or env bash."""
        write_commands_sh(tmp_path, "python skill.py")
        first_line = (tmp_path / "reproducibility" / "commands.sh").read_text().splitlines()[0]
        assert "bash" in first_line

    def test_multiline_command(self, tmp_path):
        """Multi-line commands are written intact."""
        cmd = "python skill.py \\\n  --input data.csv \\\n  --output /tmp/out"
        write_commands_sh(tmp_path, cmd)
        text = (tmp_path / "reproducibility" / "commands.sh").read_text()
        assert cmd in text

    def test_file_is_executable(self, tmp_path):
        """commands.sh must have the executable bit set."""
        import stat
        write_commands_sh(tmp_path, "python skill.py")
        mode = (tmp_path / "reproducibility" / "commands.sh").stat().st_mode
        assert mode & stat.S_IXUSR, "owner execute bit not set"


class TestCommandsShMode:
    """A bundle everyone can replay: commands.sh must be 0755 under the usual
    umask, not mkstemp's 0600 with +x ORed on top (0711)."""

    def test_write_commands_sh_is_0755_under_default_umask(self, tmp_path):
        import os
        old = os.umask(0o022)
        try:
            path = write_commands_sh(tmp_path, "python skill.py")
        finally:
            os.umask(old)
        assert path.stat().st_mode & 0o777 == 0o755

    def test_write_portable_commands_sh_is_0755_under_default_umask(self, tmp_path):
        import os
        command = ReproCommand(script_path=Path("skills/example/example.py"), args=["--demo"])
        old = os.umask(0o022)
        try:
            path = write_portable_commands_sh(tmp_path, command, repo_root=tmp_path)
        finally:
            os.umask(old)
        assert path.stat().st_mode & 0o777 == 0o755

    def test_rewrite_keeps_the_mode_of_an_existing_script(self, tmp_path):
        write_commands_sh(tmp_path, "python skill.py")
        path = tmp_path / "reproducibility" / "commands.sh"
        path.chmod(0o700)
        write_commands_sh(tmp_path, "python skill.py --again")
        assert path.stat().st_mode & 0o777 == 0o700


class TestWritePortableCommandsSh:
    @staticmethod
    def _checkout(root: Path) -> Path:
        """A minimal ClawBio checkout whose skill script prints its arguments."""
        script = root / "skills" / "example" / "example.py"
        script.parent.mkdir(parents=True)
        script.write_text("import json, sys\nprint(json.dumps(sys.argv[1:]))\n")
        return root

    @staticmethod
    def _replay(commands_sh: Path, cwd: Path, **env: str) -> subprocess.CompletedProcess:
        import os
        import sys

        full_env = {k: v for k, v in os.environ.items() if k != "CLAWBIO_ROOT"}
        full_env["PYTHON"] = sys.executable
        full_env.update(env)
        return subprocess.run(
            ["bash", str(commands_sh)], cwd=cwd, env=full_env, capture_output=True, text=True
        )

    def test_portable_commands_do_not_record_the_checkout_path(self, tmp_path):
        """Bundles are shared; the generating machine's checkout path must not be in them."""
        repo = self._checkout(tmp_path / "private_user_dir" / "ClawBio")
        out = tmp_path / "out"
        command = ReproCommand(
            script_path=Path("skills/example/example.py"),
            args=["--input", ReproPath(repo / "skills" / "example" / "demo.csv", anchor="repo_root")],
        )

        text = write_portable_commands_sh(out, command, repo_root=repo).read_text()

        assert "private_user_dir" not in text
        assert '"$CLAWBIO_ROOT/skills/example/demo.csv"' in text

    def test_auto_anchored_path_inside_the_checkout_is_rendered_from_clawbio_root(self, tmp_path):
        repo = self._checkout(tmp_path / "private_user_dir" / "ClawBio")
        command = ReproCommand(
            script_path=Path("skills/example/example.py"),
            args=["--input", ReproPath(repo / "skills" / "example" / "demo.csv")],
        )

        text = write_portable_commands_sh(tmp_path / "out", command, repo_root=repo).read_text()

        assert "private_user_dir" not in text
        assert '"$CLAWBIO_ROOT/skills/example/demo.csv"' in text

    def test_replay_finds_the_checkout_from_the_current_directory(self, tmp_path):
        repo = self._checkout(tmp_path / "ClawBio")
        out = tmp_path / "elsewhere" / "out"
        command = ReproCommand(script_path=Path("skills/example/example.py"), args=["--demo"])
        commands_sh = write_portable_commands_sh(out, command, repo_root=repo)

        result = self._replay(commands_sh, cwd=repo / "skills")

        assert result.returncode == 0, result.stderr
        assert json.loads(result.stdout) == ["--demo"]

    def test_replay_finds_the_checkout_above_the_bundle(self, tmp_path):
        repo = self._checkout(tmp_path / "ClawBio")
        out = repo / "output" / "run1"
        command = ReproCommand(script_path=Path("skills/example/example.py"), args=["--demo"])
        commands_sh = write_portable_commands_sh(out, command, repo_root=repo)

        result = self._replay(commands_sh, cwd=tmp_path)

        assert result.returncode == 0, result.stderr

    def test_replay_honours_clawbio_root(self, tmp_path):
        repo = self._checkout(tmp_path / "ClawBio")
        out = tmp_path / "elsewhere" / "out"
        command = ReproCommand(script_path=Path("skills/example/example.py"), args=["--demo"])
        commands_sh = write_portable_commands_sh(out, command, repo_root=repo)

        result = self._replay(commands_sh, cwd=tmp_path, CLAWBIO_ROOT=str(repo))

        assert result.returncode == 0, result.stderr

    def test_replay_outside_a_checkout_fails_with_a_hint(self, tmp_path):
        repo = self._checkout(tmp_path / "ClawBio")
        out = tmp_path / "elsewhere" / "out"
        command = ReproCommand(script_path=Path("skills/example/example.py"), args=["--demo"])
        commands_sh = write_portable_commands_sh(out, command, repo_root=repo)

        result = self._replay(commands_sh, cwd=out)

        assert result.returncode == 1
        assert "CLAWBIO_ROOT" in result.stderr

    def test_replay_rejects_a_clawbio_root_that_is_not_a_checkout(self, tmp_path):
        repo = self._checkout(tmp_path / "ClawBio")
        command = ReproCommand(script_path=Path("skills/example/example.py"), args=["--demo"])
        commands_sh = write_portable_commands_sh(tmp_path / "out", command, repo_root=repo)

        result = self._replay(commands_sh, cwd=repo, CLAWBIO_ROOT=str(tmp_path / "missing"))

        assert result.returncode == 1
        assert "CLAWBIO_ROOT" in result.stderr

    def test_portable_commands_keep_existing_root_and_output_exports(self, tmp_path):
        command = ReproCommand(
            script_path=Path("skills/example/example.py"),
            args=["--demo"],
        )

        text = write_portable_commands_sh(tmp_path, command, repo_root=tmp_path).read_text()

        assert 'SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"' in text
        assert 'OUTPUT_DIR="$(dirname "$SCRIPT_DIR")"' in text
        assert '"${PYTHON:-python3}" "$CLAWBIO_ROOT/skills/example/example.py" --demo' in text

    @settings(max_examples=30, deadline=None)
    @given(st.lists(st.text(st.characters(exclude_categories=("Cs",), exclude_characters="\x00"),
                            max_size=24), min_size=1, max_size=5))
    @example(["--batch-key", "batch group", "--empty", ""])
    @example(["--query", "a; b & $HOME *", "it's \"quoted\"", "α β"])
    @example(["a\rb", "a\r\nb"])
    @example(["\U00062207", "\U00018cd6", "\U00018d1f"])
    def test_literal_arguments_round_trip_through_bash(self, tmp_path_factory, args):
        root = tmp_path_factory.mktemp("replay")
        repo = self._checkout(root / "ClawBio")
        command = ReproCommand(Path("skills/example/example.py"), args)
        script = write_portable_commands_sh(root / "out", command, repo_root=repo)
        result = self._replay(script, cwd=root, CLAWBIO_ROOT=str(repo))

        assert result.returncode == 0, result.stderr
        assert b"\r" not in script.read_bytes()
        assert json.loads(result.stdout) == args

    def test_only_explicit_shell_arguments_expand(self, tmp_path):
        repo = self._checkout(tmp_path / "ClawBio")
        out = tmp_path / "demo output"
        command = ReproCommand(
            Path("skills/example/example.py"),
            ["--input", ReproShellArg('"$INPUT_FILE"'), "--label", "$INPUT_FILE",
             "--output", ReproPath(out, anchor="output_dir")],
        )
        script = write_portable_commands_sh(out, command, repo_root=repo)
        result = self._replay(script, cwd=tmp_path, CLAWBIO_ROOT=str(repo), INPUT_FILE="file one.csv")

        assert result.returncode == 0, result.stderr
        assert json.loads(result.stdout) == [
            "--input", "file one.csv", "--label", "$INPUT_FILE", "--output", str(out),
        ]


# ---------------------------------------------------------------------------
# TestWriteCondaLock
# ---------------------------------------------------------------------------


class TestWriteCondaLock:
    def test_calls_conda_lock_with_correct_args(self, tmp_path):
        """write_conda_lock calls conda-lock with correct arguments."""
        repro_dir = tmp_path / "reproducibility"
        repro_dir.mkdir()
        (repro_dir / "environment.yml").write_text("name: test\n")

        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0)
            write_conda_lock(tmp_path)

        mock_run.assert_called_once_with(
            ["conda-lock", "lock", "-f", "environment.yml"],
            cwd=repro_dir,
            check=True,
        )

    def test_returns_lockfile_path(self, tmp_path):
        """write_conda_lock returns the path to conda-lock.yml."""
        repro_dir = tmp_path / "reproducibility"
        repro_dir.mkdir()
        (repro_dir / "environment.yml").write_text("name: test\n")

        with patch("subprocess.run") as mock_run:
            mock_run.return_value = MagicMock(returncode=0)
            result = write_conda_lock(tmp_path)

        assert result == repro_dir / "conda-lock.yml"

    def test_raises_if_environment_yml_missing(self, tmp_path):
        """write_conda_lock raises FileNotFoundError if environment.yml is missing."""
        repro_dir = tmp_path / "reproducibility"
        repro_dir.mkdir()

        with pytest.raises(FileNotFoundError):
            write_conda_lock(tmp_path)

    def test_raises_clear_error_if_conda_lock_not_installed(self, tmp_path):
        """write_conda_lock raises FileNotFoundError with install instructions if conda-lock binary is missing."""
        repro_dir = tmp_path / "reproducibility"
        repro_dir.mkdir()
        (repro_dir / "environment.yml").write_text("name: test\n")

        with patch("subprocess.run") as mock_run:
            mock_run.side_effect = FileNotFoundError("conda-lock")
            with pytest.raises(FileNotFoundError, match="pip install conda-lock"):
                write_conda_lock(tmp_path)

    def test_propagates_called_process_error(self, tmp_path):
        """write_conda_lock propagates CalledProcessError from subprocess.run."""
        repro_dir = tmp_path / "reproducibility"
        repro_dir.mkdir()
        (repro_dir / "environment.yml").write_text("name: test\n")

        with patch("subprocess.run") as mock_run:
            mock_run.side_effect = subprocess.CalledProcessError(1, "conda-lock")
            with pytest.raises(subprocess.CalledProcessError):
                write_conda_lock(tmp_path)


# ---------------------------------------------------------------------------
# TestWriteRoCrate
# ---------------------------------------------------------------------------


class TestWriteRoCrate:
    def test_creates_metadata_file(self, tmp_path):
        out = write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="0.1.0",
            script_path="skills/test-skill/test_skill.py",
        )
        assert out == tmp_path / "ro-crate-metadata.json"
        assert out.exists()

    def test_metadata_is_valid_json(self, tmp_path):
        write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="0.1.0",
            script_path="skills/test-skill/test_skill.py",
        )
        data = json.loads((tmp_path / "ro-crate-metadata.json").read_text())
        assert "@context" in data
        assert "@graph" in data

    def test_root_dataset_contains_skill_version(self, tmp_path):
        write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="1.2.3",
            script_path="skills/test-skill/test_skill.py",
        )
        graph = json.loads((tmp_path / "ro-crate-metadata.json").read_text())["@graph"]
        root = next(e for e in graph if e.get("@id") == "./")
        assert root.get("version") == "1.2.3"

    def test_create_action_present(self, tmp_path):
        write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="0.1.0",
            script_path="skills/test-skill/test_skill.py",
        )
        graph = json.loads((tmp_path / "ro-crate-metadata.json").read_text())["@graph"]
        actions = [e for e in graph if e.get("@type") == "CreateAction"]
        assert len(actions) == 1
        assert actions[0]["instrument"]["@id"] == "skills/test-skill/test_skill.py"

    def test_params_included_as_property_values(self, tmp_path):
        write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="0.1.0",
            script_path="skills/test-skill/test_skill.py",
            params={"input": "sample.vcf", "threshold": "0.05"},
        )
        graph = json.loads((tmp_path / "ro-crate-metadata.json").read_text())["@graph"]
        pv = [e for e in graph if e.get("@type") == "PropertyValue"]
        names = {e["name"] for e in pv}
        assert {"input", "threshold"} == names

    def test_output_files_registered_as_has_part(self, tmp_path):
        (tmp_path / "report.md").write_text("# Report")
        (tmp_path / "figure.png").write_bytes(b"PNG")
        write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="0.1.0",
            script_path="skills/test-skill/test_skill.py",
        )
        graph = json.loads((tmp_path / "ro-crate-metadata.json").read_text())["@graph"]
        root = next(e for e in graph if e.get("@id") == "./")
        has_part_ids = {e["@id"] for e in root.get("hasPart", [])}
        assert "report.md" in has_part_ids
        assert "figure.png" in has_part_ids

    def test_description_propagated(self, tmp_path):
        write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="0.1.0",
            script_path="skills/test-skill/test_skill.py",
            description="Demo run for testing",
        )
        graph = json.loads((tmp_path / "ro-crate-metadata.json").read_text())["@graph"]
        root = next(e for e in graph if e.get("@id") == "./")
        assert root.get("description") == "Demo run for testing"

    def test_completed_at_override(self, tmp_path):
        ts = "2026-01-01T00:00:00+00:00"
        write_ro_crate(
            tmp_path,
            skill_name="test-skill",
            skill_version="0.1.0",
            script_path="skills/test-skill/test_skill.py",
            completed_at=ts,
        )
        graph = json.loads((tmp_path / "ro-crate-metadata.json").read_text())["@graph"]
        action = next(e for e in graph if e.get("@type") == "CreateAction")
        assert action["endTime"] == ts


# ---------------------------------------------------------------------------
# TestBuildPortableCommandsSh
# ---------------------------------------------------------------------------


class TestBuildPortableCommandsSh:
    def test_shell_var_reference_is_double_quoted(self):
        """${SHELL_VAR} tokens must be wrapped in double quotes so bash word-splitting
        doesn't break the command when the variable expands to a path with spaces."""
        from clawbio.common.portable_commands import build_portable_commands_sh

        content = build_portable_commands_sh(
            skill_name="nfcore-rnaseq-wrapper",
            script_name="nfcore_rnaseq_wrapper.py",
            args={"--input": "${SCRIPT_DIR}/samplesheet.valid.csv"},
        )
        assert '"${SCRIPT_DIR}/samplesheet.valid.csv"' in content

    def test_plain_path_with_spaces_is_single_quoted(self):
        """A plain user path with spaces must be single-quoted by shlex.quote."""
        from clawbio.common.portable_commands import build_portable_commands_sh

        content = build_portable_commands_sh(
            skill_name="nfcore-rnaseq-wrapper",
            script_name="nfcore_rnaseq_wrapper.py",
            args={"--output": "/tmp/my output dir"},
        )
        assert "'/tmp/my output dir'" in content


def test_replay_keeps_identical_commands_sh(tmp_path, monkeypatch):
    """Windows can deny replacement while Git Bash is reading the script."""
    cmd = ReproCommand(script_path=Path("skills/x/x.py"), args=["--demo"])
    path = write_portable_commands_sh(tmp_path, cmd)
    original = path.read_bytes()

    def deny_replace(src, dst):
        raise PermissionError("commands.sh is open for replay")

    with monkeypatch.context() as mp:
        mp.setattr("os.replace", deny_replace)
        assert write_portable_commands_sh(tmp_path, cmd) == path
        cmd.args = ["--help"]
        with pytest.raises(PermissionError):
            write_portable_commands_sh(tmp_path, cmd)
    assert path.read_bytes() == original


def test_replay_does_not_reuse_a_linked_script(tmp_path):
    """Making the replay executable must not affect another file."""
    cmd = ReproCommand(script_path=Path("skills/x/x.py"), args=["--demo"])
    path = write_portable_commands_sh(tmp_path, cmd)
    other = tmp_path / "other.sh"
    other.hardlink_to(path)
    write_portable_commands_sh(tmp_path, cmd)
    assert not path.samefile(other)
    assert path.read_bytes() == other.read_bytes()


def test_changed_commands_sh_is_replaced_atomically(tmp_path):
    """A changed script must not overwrite the inode the shell is reading."""
    cmd = ReproCommand(script_path=Path("skills/x/x.py"), args=["--demo"])
    path = write_portable_commands_sh(tmp_path, cmd)
    original_inode = path.stat().st_ino
    cmd.args = ["--help"]
    write_portable_commands_sh(tmp_path, cmd)
    assert path.stat().st_ino != original_inode, "commands.sh was rewritten in place"
    assert "--help" in path.read_text(encoding="utf-8")


def test_commands_sh_does_not_depend_on_bare_python_on_path(tmp_path):
    """`python` is absent or points at Python 2 on plenty of machines; the skills
    that previously recorded sys.executable must not regress to a bare `python`."""
    from clawbio.common.reproducibility import ReproCommand, write_portable_commands_sh

    text = write_portable_commands_sh(
        tmp_path, ReproCommand(script_path=Path("skills/x/x.py"), args=["--demo"]),
        repo_root=tmp_path).read_text()
    assert "python3" in text
    assert not any(line.startswith("python ") for line in text.splitlines())


def test_default_python_version_matches_requires_python():
    """A recipe that names a Python the package will not install into builds an
    environment where the replay cannot run. The default has to track
    pyproject.toml rather than being remembered."""
    import inspect
    import re
    import tomllib

    from clawbio.common.reproducibility import write_environment_yml

    root = Path(__file__).resolve().parents[3]
    requires = tomllib.loads((root / "pyproject.toml").read_text())["project"]["requires-python"]
    floor = re.search(r"(\d+\.\d+)", requires).group(1)

    default = inspect.signature(write_environment_yml).parameters["python_version"].default
    assert tuple(map(int, default.split("."))) >= tuple(map(int, floor.split("."))), (
        f"default python_version={default!r} is below requires-python {requires!r}")
