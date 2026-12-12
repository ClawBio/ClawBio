"""Output destinations follow the user contract; no biological data is read."""
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from clawbio import cli


def test_real_run_root_is_in_home():
    assert getattr(cli, 'DEFAULT_RUN_OUTPUT_ROOT', None) == Path.home() / 'work' / 'clawbio'


@pytest.fixture
def output_roots(monkeypatch, tmp_path):
    demo = tmp_path / 'demo-output'
    real = tmp_path / 'home/work/clawbio'
    monkeypatch.setattr(cli, 'DEFAULT_OUTPUT_ROOT', demo)
    monkeypatch.setattr(cli, 'DEFAULT_RUN_OUTPUT_ROOT', real, raising=False)
    monkeypatch.setenv('CLAWBIO_AUDIT_LOG', str(tmp_path / 'audit.jsonl'))
    monkeypatch.chdir(tmp_path)
    return demo, real


@pytest.mark.parametrize('sandbox', [False, True])
@pytest.mark.parametrize('demo', [False, True])
@pytest.mark.parametrize('explicit', [False, True])
def test_run_output_selection(monkeypatch, tmp_path, output_roots, sandbox, demo, explicit):
    captured = {}

    def run(cmd, **kwargs):
        captured['cmd'] = cmd
        return SimpleNamespace(returncode=0, stdout='', stderr='')

    monkeypatch.setattr(cli.subprocess, 'run', run)
    monkeypatch.setattr(cli.shutil, 'which', lambda name: '/fake/srt')
    result = cli.run_skill('pharmgx', input_path=None if demo else 'synthetic.txt', demo=demo,
                           sandbox=sandbox, output_dir='chosen' if explicit else None)
    assert result['success'], result['stderr']
    output = Path(result['output_dir'])
    if explicit:
        assert output == tmp_path / 'chosen'
    else:
        assert output.parent == output_roots[0 if demo else 1]
        assert output.name.startswith('pharmgx_')
    assert output.is_dir()
    cmd = captured['cmd']
    assert Path(cmd[cmd.index('--output') + 1]) == output


@pytest.mark.parametrize('sandbox', [False, True])
@pytest.mark.parametrize('explicit', [False, True])
def test_full_profile_output_selection(monkeypatch, tmp_path, output_roots, sandbox, explicit):
    calls = []

    def run(**kwargs):
        calls.append(kwargs)
        return {'success': True, 'exit_code': 0, 'files': [], 'stdout': '', 'stderr': ''}

    monkeypatch.setattr(cli, 'run_skill', run)
    result = cli._run_full_profile('synthetic-profile.json', None,
                                   str(tmp_path / 'chosen') if explicit else None, sandbox=sandbox)
    assert result['success']
    output = Path(result['output_dir'])
    if explicit:
        assert output == tmp_path / 'chosen'
    else:
        assert output.parent == output_roots[1]
        assert output.name.startswith('full_profile_')
    assert (output / 'pipeline_summary.json').is_file()
    assert all(Path(c['output_dir']).parent == output for c in calls)


@pytest.mark.parametrize('demo', [False, True])
@pytest.mark.parametrize('explicit', [False, True])
def test_sealed_cli_output_selection(monkeypatch, tmp_path, output_roots, capsys, demo, explicit):
    def run(**kwargs):
        return {'skill': 'pharmgx', 'success': True, 'exit_code': 0,
                'output_dir': kwargs['output_dir'], 'files': [], 'stdout': '', 'stderr': ''}

    monkeypatch.setattr(cli, 'run_skill', run)
    argv = ['clawbio', 'run', 'pharmgx', '--sealed']
    argv += ['--demo'] if demo else ['--input', 'synthetic.txt']
    if explicit:
        argv += ['--output', str(tmp_path / 'chosen')]
    monkeypatch.setattr('sys.argv', argv)
    with pytest.raises(SystemExit) as exit_info:
        cli.main()
    assert exit_info.value.code == 0
    output = Path(json.loads(capsys.readouterr().out)['output_dir'])
    if explicit:
        assert output == tmp_path / 'chosen'
    else:
        assert output.parent == output_roots[0 if demo else 1]


def test_summary_mode_still_uses_stdout(monkeypatch, output_roots):
    monkeypatch.setattr(cli.subprocess, 'run', lambda *a, **k: SimpleNamespace(returncode=0, stdout='summary', stderr=''))
    result = cli.run_skill('compare', input_path='synthetic.txt', sandbox=False)
    assert result['success']
    assert result['output_dir'] is None
    assert not any(root.exists() for root in output_roots)
