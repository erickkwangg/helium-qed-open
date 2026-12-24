"""W3c run 15: rule HE-E2's estimate of E_L2(2³S), re-formed from the stored rows (NOTES.md sections 23 and 25).

The rows were computed once by he_el2_rows.py (runs 14 and 15) and are stored in helium/checks/w3c/he_el2_rows/. These
tests check that every stored basis has exactly the 36 nodes of the grid G(12), that guards g1 and g4 hold on them, and
that he_el2.py, run again on them, prints the same numbers as the committed he_el2_output.txt (to 1e-9 relative, one
unit in the last printed digit, which a rounding flip needs (run 24), or NOISE absolute (run 25)). They
form no new number. About 20 s, most of it the constants of psi at omega_psi 5, 6 and 7.
"""
import contextlib
import io
import json
import os
import re
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el2  # noqa: E402

pytestmark = pytest.mark.slow

NAMES = ["halfx_w5", "halfx2_w5", "half_w5", "half_w6", "half_w7", "half_x1r1_w5"]
N_EXPECTED = {"halfx_w5": 848, "halfx2_w5": 976, "half_w5": 720, "half_w6": 776, "half_w7": 848, "half_x1r1_w5": 732}
NUM = re.compile(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?")


@pytest.mark.parametrize("name", NAMES)
def test_stored_rows(name):
    """Each basis: the 36 nodes of G(12), its N, guard g1 (P_N(0) against the exact identity) and guard g4 (radii)."""
    d, rows, radmax = he_el2.load(name)
    assert set(rows) == set(he_el2.weights())
    assert len(d["rows"]) == 36
    assert d["N"] == N_EXPECTED[name]
    assert radmax < 1e-30
    assert abs(float(d["P_N(0)"][0]) - float(d["P0_exact"])) < 1e-3


def test_value_reproduces_committed_output():
    """he_el2.helium() on the stored rows prints what he_el2_output.txt holds, number by number."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        he_el2.helium()
    new = buf.getvalue().strip().split("\n")
    old = open(os.path.join(W3C, "he_el2_output.txt"), encoding="utf-8").read().strip().split("\n")
    old = old[-len(new):]                     # the file may carry a header above the script's own lines
    assert len(new) == len(old)
    for a, b in zip(new, old):
        assert NUM.sub("#", a) == NUM.sub("#", b)
        for sx, sy in zip(NUM.findall(a), NUM.findall(b)):
            x, y = float(sx), float(sy)
            assert abs(x - y) <= max(1e-9 * max(abs(x), abs(y)), 1.01 * last_unit(sy), NOISE) + 1e-30, (a, b)


# W3c run 25: on the GitHub Actions runner of run 25 the tail-fit numbers of one route line (half7: T, T_a, T_b, I2) and
# the value line moved by up to 7.4e-7 from the stored output (E_L2 335.7900406 against 335.790041), more than one unit
# in their 8th digit. They come from rule HE-E2's float64 least-squares fits, whose rounding depends on the machine. So the
# test allows 5e-6 absolute: far below the value's printed 3 decimals (335.790) and its u (0.361), and far above the
# noise seen (1e-7 in CI at dbde8fe, 7.4e-7 here). Any real change of the rule or of the rows moves these numbers by more.
NOISE = 5e-6


def last_unit(s):
    """One unit in the last printed digit of the number string s (W3c run 24: CI at dbde8fe saw T_b 3.3965702 against
    the stored 3.3965701, a rounding flip from noise of a few 1e-9 in rule HE-E2's float fits, which 1e-9 relative
    alone does not allow for numbers printed to 8 digits)."""
    mant, _, exp = s.lower().partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** (int(exp or 0) - dec)


def test_quadrature_cache_covers_all_rows():
    """The committed cache holds the quadratures of every basis of the rule (runs 14 and 15)."""
    import gzip
    with gzip.open(os.path.join(W3C, "he_el2_rows", "quad_cache.json.gz"), "rt") as f:
        n = len(json.load(f))
    assert n == 13410               # 6 339 (run 14) + 2 098 (half, omega_psi 6 and 7) + 4 973 (x1/r1 route)
