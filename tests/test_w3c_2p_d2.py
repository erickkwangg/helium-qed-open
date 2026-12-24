"""W3c run 44: YPP18 appendix B's printed D_2 for a P state, component average (helium/checks/w3c/he_2p_d2.py, NOTES.md
section 57). The exact non-interacting check and the delta terms; the helium values (which need H3's quadrature for Q62 and
Q18, about 30 s per state) are in he_2p_d2_output.txt and are not recomputed here."""
import math
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_2p_b2 as b2  # noqa: E402
import he_2p_d2 as d2  # noqa: E402


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = dps


@pytest.mark.parametrize("Z", [1, 2])
def test_noninteracting_determinant(Z):
    """The 1s(Z) 2p(Z) determinant with the e-e terms dropped: the formula gives D(1s) + D(2p) = Z^6 (9 - 10 ln 2 - 4 ln Z)
    - Z^6/48, <r1^-3>_reg = (1/2)(-4 Z^3 ln 2Z + Z^3/24), the ln-eps coefficient of <r1^-3> is d0, and the gradient terms
    have no singular part."""
    o = d2.noninteracting(Z)
    assert abs(o["D2"] - o["pred"]) < 1e-12 * max(1.0, abs(o["pred"]))
    assert abs(o["r3"] - o["r3_pred"]) < 1e-12 * max(1.0, abs(o["r3_pred"]))
    assert abs(o["xp"]["K/N"] - o["d0"]) < 1e-12 * o["d0"]
    for key in ("grad1 c2", "grad1 c1", "grad2 c2", "grad2 c1"):
        assert abs(o["xp"][key]) < 1e-12


def test_delta_terms_shared_omega2():
    """On the shared omega 2 state: d0 = <4 pi delta^3(r1)> equals half of he_2p_b2's d exactly (both exact rationals), and
    d1, dp are positive and finite."""
    st, x = b2.state(2)
    d0, d1, dp = d2.deltas(st.basis, x)
    assert 2 * d0 == b2.constants(st.basis, x)["d"]
    assert float(d1) > 0 and float(dp) > 0 and math.isfinite(float(dp))
