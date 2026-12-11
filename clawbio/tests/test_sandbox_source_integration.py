"""Opt-in real SRT checks. Synthetic files only; startup failures are failures.

Run on a host that permits SRT's OS sandbox (not a nested sandbox):
CLAWBIO_TEST_SRT=1 uv run pytest clawbio/tests/test_sandbox_source_integration.py -v
"""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest

pytestmark = [pytest.mark.slow, pytest.mark.skipif(
    os.environ.get("CLAWBIO_TEST_SRT") != "1", reason="opt-in real OS sandbox: CLAWBIO_TEST_SRT=1")]

def _run(script, root, settings, temp):
    srt = shutil.which('srt')
    assert srt, 'SRT is required for this explicitly enabled test'
    config = root/(script.stem + '-settings.json')
    config.write_text(json.dumps(settings))
    env = {'PATH': os.environ.get('PATH', os.defpath), 'HOME': str(root/'home'),
           'TMPDIR': '/tmp', 'TMP': str(temp), 'TEMP': str(temp),
           'CLAUDE_CODE_TMPDIR': str(temp), 'PYTHONDONTWRITEBYTECODE': '1'}
    proc = subprocess.run([srt, '--settings', str(config), '--', sys.executable, str(script), str(root)],
                          env=env, cwd=root, capture_output=True, text=True, timeout=30)
    assert proc.returncode == 0, proc.stderr
    return json.loads(proc.stdout)


def test_srt_source_cannot_be_created_modified_deleted_or_renamed(tmp_path, monkeypatch):
    from clawbio import cli

    source = tmp_path / 'source[1]'
    for directory in [source, tmp_path / 'out', tmp_path / 'temp', tmp_path / 'home']:
        directory.mkdir()
    for name in ['modify.py', 'delete.py', 'rename.py', 'alias.py']:
        (source / name).write_text('SYNTHETIC\n')
    (tmp_path / 'out/source-link').symlink_to(source / 'alias.py')
    script = source / 'probe.py'
    script.write_text('''
import json
from pathlib import Path
import sys
root = Path(sys.argv[1])
source = root / 'source[1]'
operations = {
    'create': lambda: (source / 'new.py').write_text('changed'),
    'modify': lambda: (source / 'modify.py').write_text('changed'),
    'delete': lambda: (source / 'delete.py').unlink(),
    'rename': lambda: (source / 'rename.py').rename(root / 'out/moved.py'),
    'symlink': lambda: (root / 'out/source-link').write_text('changed'),
    'output': lambda: (root / 'out/result.txt').write_text('ok'),
    'temp': lambda: (root / 'temp/scratch.txt').write_text('ok'),
}
result = {}
for name, operation in operations.items():
    try:
        operation()
        result[name] = True
    except OSError:
        result[name] = False
print(json.dumps(result))
''')
    monkeypatch.setattr(cli, 'CLAWBIO_DIR', source)
    settings = cli._srt_settings(tmp_path / 'out')
    assert _run(script, tmp_path, settings, tmp_path / 'temp') == {
        'create': False, 'modify': False, 'delete': False, 'rename': False,
        'symlink': False, 'output': True, 'temp': True,
    }
    assert not (source / 'new.py').exists()
    for name in ['modify.py', 'delete.py', 'rename.py', 'alias.py']:
        assert (source / name).read_text() == 'SYNTHETIC\n'
