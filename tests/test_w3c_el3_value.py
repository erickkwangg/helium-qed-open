"""W3c run 21: rule HE-E3 applied (he_el3.py; NOTES.md sections 31 and 32). Fast: the stored rows only."""
import io
import json
import os
import sys
from contextlib import redirect_stdout

import mpmath as mp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el3  # noqa: E402

NAMES = ("densex_o6_w7", "densex_o5_w7", "ext_o5_w7", "densex_o5_w5", "densex_o5_w6")


def test_stored_rows_cover_the_grid():
    W = set(he_el3.weights())
    for n in NAMES:
        d = json.load(open(os.path.join(he_el3.ROWS, f"{n}.json")))
        assert {r["k"] for r in d["rows"]} == W
        assert max(float(r["rad"]) for r in d["rows"]) < 1e-30
        assert len(d["R_N(0)/10"]) == 2


def test_rule_reproduces_stored_output():
    """he_el3.py run again on the stored rows prints what he_el3_output.txt holds."""
    buf = io.StringIO()
    with redirect_stdout(buf), mp.workdps(40):
        he_el3.helium()
    stored = open(os.path.join(W3C, "he_el3_output.txt"), encoding="utf-8").read()
    new = [line for line in buf.getvalue().split("\n") if line.strip()]
    assert new and all(line in stored for line in new)
