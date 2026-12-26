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


W3C_DIR = (HERE.parent / "helium" / "checks" / "w3c").resolve()


def _clear_w3c_value_caches():
    """Empty the value caches of W3c's modules that are loaded: he_pl1_ver.clear_value_caches() (he_pl2's integral,
    quad_I and contracted, he_pl3_sub's, he_ea's, he_pl1_hb's and he_pl1_fast's caches) and every lru_cache defined in
    a module of helium/checks/w3c. Only values are dropped; they are recomputed on demand."""
    import sys
    hv = sys.modules.get("he_pl1_ver")
    if hv is not None and hasattr(hv, "clear_value_caches"):
        hv.clear_value_caches()
    for name, mod in list(sys.modules.items()):
        path = getattr(mod, "__file__", None)
        if not path or pathlib.Path(path).resolve().parent != W3C_DIR:
            continue
        for obj in list(vars(mod).values()):
            if getattr(obj, "__module__", None) == name and callable(getattr(obj, "cache_clear", None)):
                obj.cache_clear()


@pytest.fixture(autouse=True, scope="module")
def _w3c_fresh_value_caches(request):
    """Start each tests/test_w3c_*.py file with empty W3c value caches. Those caches are keyed without the working
    precision, so in one CI process values cached at 40 digits by an earlier file were reused at 50 digits by a later
    one: tests/test_w3c_pl1_ver.py in W3c run 28 (helium/checks/w3c/NOTES.md section 39) and
    tests/test_w3c_2p_ver.py::test_s_source_by_div_phi at 059a617 (8.6e-40 against its bound 3.7e-40; W3c run 79,
    NOTES.md section 94). Other files are not touched."""
    if pathlib.Path(str(request.fspath)).name.startswith("test_w3c_"):
        _clear_w3c_value_caches()
    yield


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: takes long; skipped in agent runs, run in CI")


def pytest_collection_modifyitems(config, items):
    for item in items:
        name = "tests/" + pathlib.Path(str(item.fspath)).name
        if TIMES.get(name, 0.0) > SLOW_SECONDS:
            item.add_marker(pytest.mark.slow)
