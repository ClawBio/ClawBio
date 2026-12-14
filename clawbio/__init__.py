"""ClawBio: Bioinformatics AI Agent shared library."""

__version__ = "0.7.1"

__all__ = ["__version__", "run_skill", "list_skills", "upload_profile"]


def __getattr__(name: str):
    # Importing common helpers in a replay must not trigger CLI skill discovery.
    if name in {"run_skill", "list_skills", "upload_profile"}:
        from . import runner

        return getattr(runner, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
