"""pytest configuration."""

import sys
from pathlib import Path

import pytest

# Put the skill's own dir on sys.path so tests can import sibling modules
# (the fork uses a flat layout, no package path).
SKILL_DIR = Path(__file__).resolve().parent.parent
if str(SKILL_DIR) not in sys.path:
    sys.path.insert(0, str(SKILL_DIR))


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    import os
    run_live = os.environ.get("RUN_LIVE_TESTS") == "1"
    if run_live:
        return
    skip_live = pytest.mark.skip(reason="live test (set RUN_LIVE_TESTS=1; needs plink 1.9 + network)")
    for item in items:
        if "network" in item.keywords and Path(__file__).parent in item.path.parents:
            item.add_marker(skip_live)
