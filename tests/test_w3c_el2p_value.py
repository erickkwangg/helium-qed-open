"""W3c run 49: rule HE2P-E2's estimate of E_L2(2³P), re-formed from the stored rows (NOTES.md sections 59 and 62).

The rows were computed once per basis by he_el2p_rows.py (runs 45, 47, 48 and 49) and are stored in
helium/checks/w3c/he_el2p_rows/. he_el2p.py formed the value from them once, in run 49, and its output is committed as
he_el2p_output.txt. These tests run he_el2p.helium() again on the stored rows and check that it prints the same numbers
(to 1e-9 relative, or one unit in the last printed digit, which a rounding flip needs), that every guard passes, and
that the claim's value and u (claim P-177: the value to 3 decimals, u to 3 digits) are the estimator's; and that run 49's
guard (e) at the node the rule's text names (he_el2p_guard_e_output.txt) passed on every basis it ran on. The estimator
works in mpmath at 40 digits, with no float64 fit, so its numbers should not depend on the machine. They form no new
number. Under a second.
"""
import contextlib
import io
import os
import re
import sys

import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el2p  # noqa: E402

NUM = re.compile(r"[-+]?\d+(?:\.\d+)?(?:e[-+]?\d+)?")
CLAIM_VALUE, CLAIM_U = "319.302", "1.81"      # claim P-177, as printed in its row of CLAIMS.md


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    yield
    mp.mp.dps = dps


def last_unit(s):
    """One unit in the last printed digit of the number string s (as in tests/test_w3c_el2_value.py)."""
    mant, _, exp = s.lower().partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 10.0 ** (int(exp or 0) - dec)


def run():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        out = he_el2p.helium()
    return buf.getvalue().strip().split("\n"), out


def test_value_reproduces_committed_output():
    """he_el2p.helium() on the stored rows prints what he_el2p_output.txt holds, number by number."""
    new, _ = run()
    old = open(os.path.join(W3C, "he_el2p_output.txt"), encoding="utf-8").read().strip().split("\n")
    old = old[-len(new):]                     # the file may carry a header above the script's own lines
    assert len(new) == len(old)
    for a, b in zip(new, old):
        assert NUM.sub("#", a) == NUM.sub("#", b)
        for sx, sy in zip(NUM.findall(a), NUM.findall(b)):
            x, y = float(sx), float(sy)
            assert abs(x - y) <= max(1e-9 * max(abs(x), abs(y)), 1.01 * last_unit(sy)) + 1e-30, (a, b)


def test_guards_and_claim():
    """Every guard of the four bases passes, and the claim's rounded value and u are the estimator's."""
    _, (I2, u, ok) = run()
    assert ok
    pref = 4 / (3 * mp.pi)
    assert abs(pref * I2 - mp.mpf(CLAIM_VALUE)) <= mp.mpf("0.0005")
    assert abs(pref * sum(u.values()) - mp.mpf(CLAIM_U)) <= mp.mpf("0.005")
    assert all(v > 0 for v in u.values())


def test_guard_e_at_the_texts_node():
    """Run 49's guard (e) at the node the rule's text names, the top node of P2 (k ≈ 979; he_el2p_guard_e.py and its
    committed output): on every basis run, the guard is inside its limit and the recomputed row equals the stored one."""
    lines = [s for s in open(os.path.join(W3C, "he_el2p_guard_e_output.txt"), encoding="utf-8")
             if s.split(":")[0] in he_el2p.BASES]
    assert {"r2_w5", "r2_w6", "r2_w7"} <= {s.split(":")[0] for s in lines}
    for s in lines:
        assert "(k = 978.99464693)" in s and "-> True;" in s and "equals the stored one: True;" in s
        assert abs(float(s.split("): ")[1].split(" ")[0])) < float(he_el2p.GUARD_LIMITS["(e)"])
