"""ClawBio: Bioinformatics AI Agent shared library."""

__version__ = "0.7.1"

_RUNNER_EXPORTS = ("run_skill", "list_skills")
__all__ = ["__version__", *_RUNNER_EXPORTS]


def __getattr__(name: str):
    # Importing common helpers in a replay must not trigger CLI skill discovery.
    if name in _RUNNER_EXPORTS:
        from . import runner

        return getattr(runner, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
