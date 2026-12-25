"""W3c run 53: the inventory of the integrals that the subtracted form's T+ sources sigma = E b - <H F|X> would need in the
odd channels ³Fᵒ and ³Dᵒ of 2³P (helium/checks/w3c/he_2p_sub_inventory.py, NOTES.md section 66). On a small basis with a
steep rung, the only monomials below the shared integral table's range (i, j, k >= -1) are r2^-2 and r^-2, each with the
other two indices >= -1 (closed forms: he_pl3_sub.rm2_exact and he_pl2.r2_exact); never r1^-2, two low indices, or an
index below -2. About 3 s."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import he_2p_sub_inventory as inv  # noqa: E402

ALLOWED = {("ok", "ok", "ok"), ("ok", "-2", "ok"), ("ok", "ok", "-2")}


@pytest.mark.parametrize("channel", ["Fo", "Do"])
def test_only_r2_and_r_to_the_minus_two_below_the_table(channel):
    r = inv.inventory(channel, p_omega=1, steep=("10",))
    assert r["n_terms"] > 1000
    assert set(r["patterns"]) <= ALLOWED
    # both low patterns do occur, also on the steep basis functions
    for pat in (("ok", "-2", "ok"), ("ok", "ok", "-2")):
        assert r["patterns"][pat] > 0 and r["steep_low"][pat] > 0
    assert all(min(idx) == -2 and sorted(idx)[1] >= -1 for idx in r["low"])


def test_pattern_labels():
    assert inv._pattern((-1, 0, 3)) == ("ok", "ok", "ok")
    assert inv._pattern((0, -2, 1)) == ("ok", "-2", "ok")
    assert inv._pattern((-3, -2, 0)) == ("-3", "-2", "ok")
