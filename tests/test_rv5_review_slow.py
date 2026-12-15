"""Slow tests for RV5 (reviews/RV5/): the exact kernel derivation and full re-runs of the scripts against their
committed outputs. Exploratory (D-013)."""
import contextlib
import io
import os
import subprocess
import sys

import pytest

pytestmark = pytest.mark.slow

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RV5 = os.path.join(ROOT, "reviews", "RV5")
sys.path.insert(0, RV5)


def test_kernel_expansion_and_classes_exact():
    import rv5_kernel as K
    K.FAILS.clear()
    with contextlib.redirect_stdout(io.StringIO()):
        K.part_a()
        K.part_b()
        K.part_c()
    assert K.FAILS == []


def _rerun(script, files):
    """Run a script that rewrites its own json; compare stdout with the committed output, then restore the files."""
    saved = {f: open(os.path.join(RV5, f), "rb").read() for f in files}
    try:
        r = subprocess.run([sys.executable, os.path.join(RV5, script)], capture_output=True, text=True, timeout=1500, cwd=ROOT)
    finally:
        for f, b in saved.items():
            open(os.path.join(RV5, f), "wb").write(b)
    assert r.returncode == 0, r.stderr[-2000:]
    return r.stdout


@pytest.mark.parametrize("script, out, js", [
    ("rv5_double_counting.py", "rv5_double_counting_output.txt", "rv5_double_counting.json"),
    ("rv5_ions.py", "rv5_ions_output.txt", "rv5_ions.json"),
    ("rv5_overlap.py", "rv5_overlap_output.txt", "rv5_overlap.json"),
    ("rv5_killtests.py", "rv5_killtests_output.txt", "rv5_killtests.json"),
])
def test_outputs_regenerate(script, out, js):
    fresh = _rerun(script, [js])
    committed = open(os.path.join(RV5, out)).read()
    assert fresh.split() == committed.split()


def test_kernel_full_run():
    fresh = _rerun("rv5_kernel.py", ["rv5_kernel.json"])
    assert "failed checks: 0" in fresh
    committed = open(os.path.join(RV5, "rv5_kernel_output.txt")).read()
    strip = lambda t: [ln for ln in t.splitlines() if not ln.startswith("done in")]      # noqa: E731
    assert strip(fresh) == strip(committed)
