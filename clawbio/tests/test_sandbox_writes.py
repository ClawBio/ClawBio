"""Synthetic checks for the contract: sandbox workers cannot modify source."""
import pytest

from clawbio import cli


@pytest.mark.parametrize('target', ['root', 'child', 'ancestor', 'symlink'])
@pytest.mark.parametrize('full_profile', [False, True])
def test_source_output_refused_before_any_directory_or_worker(monkeypatch, tmp_path, target, full_profile):
    repo = tmp_path / 'source'
    repo.mkdir()
    alias = tmp_path / 'alias'
    alias.symlink_to(repo, target_is_directory=True)
    output = {'root': repo, 'child': repo / 'new/results',
              'ancestor': tmp_path, 'symlink': alias / 'new/results'}[target]
    monkeypatch.setattr(cli, 'CLAWBIO_DIR', repo)
    monkeypatch.setattr(cli, '_ensure_output_directory', lambda *a: pytest.fail('created output'))
    monkeypatch.setattr(cli, 'upload_profile', lambda *a: pytest.fail('created profile'))
    monkeypatch.setattr(cli.subprocess, 'run', lambda *a, **k: pytest.fail('launched process'))
    if full_profile:
        result = cli._run_full_profile(None, 'synthetic.txt', str(output), sandbox=True)
    else:
        result = cli._run_skill('pharmgx', None, str(output), True, None, 30, None, sandbox=True)
    assert not result['success']
    assert 'source checkout' in result['stderr']
    assert not (repo / 'new').exists()


def test_default_source_output_is_refused(monkeypatch, tmp_path):
    repo = tmp_path / 'source'
    repo.mkdir()
    monkeypatch.setattr(cli, 'CLAWBIO_DIR', repo)
    monkeypatch.setattr(cli, 'DEFAULT_OUTPUT_ROOT', repo / 'output')
    result = cli._run_skill('pharmgx', None, None, True, None, 30, None, sandbox=True)
    assert not result['success']
    assert 'source checkout' in result['stderr']
    assert not (repo / 'output').exists()


@pytest.mark.parametrize('target', ['root', 'child', 'ancestor', 'symlink'])
def test_settings_reject_source_output(monkeypatch, tmp_path, target):
    repo = tmp_path / 'source'
    repo.mkdir()
    alias = tmp_path / 'alias'
    alias.symlink_to(repo, target_is_directory=True)
    output = {'root': repo, 'child': repo / 'new/results',
              'ancestor': tmp_path, 'symlink': alias / 'new/results'}[target]
    monkeypatch.setattr(cli, 'CLAWBIO_DIR', repo)
    with pytest.raises(ValueError, match='source checkout'):
        cli._srt_settings(output)


def test_settings_keep_source_explicitly_read_only(monkeypatch, tmp_path):
    repo = tmp_path / 'source[1]'
    monkeypatch.setattr(cli, 'CLAWBIO_DIR', repo)
    fs = cli._srt_settings(tmp_path / 'out')['filesystem']
    assert {'path': str(repo.resolve()), 'literal': True} in fs['denyWrite']
    assert str(tmp_path / 'out') in fs['allowWrite']


def test_unsandboxed_source_output_remains_allowed(monkeypatch, tmp_path):
    from types import SimpleNamespace
    repo = tmp_path / 'source'
    repo.mkdir()
    output = repo / 'out'
    monkeypatch.setattr(cli, 'CLAWBIO_DIR', repo)
    monkeypatch.setattr(cli.subprocess, 'run', lambda *a, **k: SimpleNamespace(returncode=0, stdout='', stderr=''))
    result = cli._run_skill('pharmgx', None, str(output), True, None, 30, None, sandbox=False)
    assert result['success']
    assert output.is_dir()
