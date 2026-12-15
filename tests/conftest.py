"""Marks slow test files, so that agent runs can skip them (CLAUDE.md, "Every session").

A file counts as slow if its measured run time in tests/test_times.json is above
SLOW_SECONDS, or if it sets `pytestmark = pytest.mark.slow` itself. The full suite,
slow files included, runs in CI on every push (.github/workflows/tests.yml).

    python -m pytest -m "not slow"     # the fast set, for agent runs
    python -m pytest                   # everything
"""

import json
import pathlib

import pytest

HERE = pathlib.Path(__file__).resolve().parent
TIMES_FILE = HERE / "test_times.json"
SLOW_SECONDS = 20.0
TIMES = json.loads(TIMES_FILE.read_text()) if TIMES_FILE.is_file() else {}


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: takes long; skipped in agent runs, run in CI")


def pytest_collection_modifyitems(config, items):
    for item in items:
        name = "tests/" + pathlib.Path(str(item.fspath)).name
        if TIMES.get(name, 0.0) > SLOW_SECONDS:
            item.add_marker(pytest.mark.slow)
