"""pytest configuration."""

from pathlib import Path

import pytest


def pytest_collection_modifyitems(config: pytest.Config, items: list[pytest.Item]) -> None:
    import os
    run_live = os.environ.get("RUN_LIVE_TESTS") == "1"
    if run_live:
        return
    skip_live = pytest.mark.skip(reason="live test (set RUN_LIVE_TESTS=1)")
    for item in items:
        if "network" in item.keywords and Path(__file__).parent in item.path.parents:
            item.add_marker(skip_live)
