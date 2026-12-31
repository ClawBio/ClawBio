#!/usr/bin/env python3
"""ClawBio CLI entry shim.

The implementation now lives in the installable :mod:`clawbio.cli` module so it
ships inside the ``pip install clawbio`` wheel. This thin wrapper keeps the
``python clawbio.py ...`` developer workflow working and keeps the public
``run_skill`` / ``list_skills`` callables importable from
the repository root (e.g. ``spec_from_file_location`` in the test suite).

Installed users get the same behaviour via the ``clawbio`` console command,
which is wired to :func:`clawbio.cli.main`.
"""

_CLI_EXPORTS = ("list_skills", "main", "run_skill")
__all__ = list(_CLI_EXPORTS)


def __getattr__(name: str):
    if name in _CLI_EXPORTS:
        from clawbio import cli

        return getattr(cli, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


if __name__ == "__main__":
    from clawbio import cli

    cli.main()
