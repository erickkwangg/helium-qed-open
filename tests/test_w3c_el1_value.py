"""W3c run 33: rule HE-E1 applied (he_el1.py; NOTES.md sections 44 and 45). Fast: the stored rows only."""
import io
import json
import os
import sys
from contextlib import redirect_stdout

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el1  # noqa: E402
import he_el2  # noqa: E402


def test_stored_rows_cover_the_grid():
    W = set(he_el2.weights())
    for s in he_el1.SETS:
        d = json.load(open(os.path.join(W3C, "he_el1_rows", f"el1_{s}.json")))
        assert set(d["rows"]) == W
        assert d["omega_psi"] == he_el1.PSI[s]
        assert set(d["k0"]) == {"TA", "TQ", "Pver_N", "Pver_exact"}
        assert d["check"]["max_diff"] < 1e-40


def test_rule_reproduces_stored_output():
    """he_el1.py run again on the stored rows prints what he_el1_output.txt holds."""
    buf = io.StringIO()
    with redirect_stdout(buf), mp.workdps(30):
        he_el1.helium()
    stored = open(os.path.join(W3C, "he_el1_output.txt"), encoding="utf-8").read()
    new = [line for line in buf.getvalue().split("\n") if line.strip()]
    assert new and all(line in stored for line in new)
