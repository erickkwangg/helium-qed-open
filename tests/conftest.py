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


@pytest.fixture(autouse=True, scope="module")
def _keep_global_precision():
    """Restore mpmath's and python-flint's working precision after each test file. CI runs many files in one
    process; a test that set mpmath.mp.dps = 20 and left it there made two tests of a later file fail
    (JOURNAL.md, R3c run 7). Settings inside one file are kept as they were."""
    import mpmath
    mp_prec = mpmath.mp.prec
    try:
        import flint
        flint_prec = flint.ctx.prec
    except ImportError:
        flint = None
    yield
    mpmath.mp.prec = mp_prec
    if flint is not None:
        flint.ctx.prec = flint_prec


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: takes long; skipped in agent runs, run in CI")


def pytest_collection_modifyitems(config, items):
    for item in items:
        name = "tests/" + pathlib.Path(str(item.fspath)).name
        if TIMES.get(name, 0.0) > SLOW_SECONDS:
            item.add_marker(pytest.mark.slow)
