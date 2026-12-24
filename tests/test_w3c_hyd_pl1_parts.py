"""W3c run 29: the per-part split of B_1 and C_1 on a hydrogen-like 1s state (helium/checks/w3c/hyd_pl1_parts.py;
NOTES.md section 40). The whole file is slow: the SymPy integrals take about 30 s per Z, the rows about 80 s.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import hyd_pl1 as H  # noqa: E402
import hyd_pl1_parts as HPP  # noqa: E402

pytestmark = pytest.mark.slow


@pytest.fixture(autouse=True, scope="module")
def _restore_precision():
    dps = mp.mp.dps
    yield
    mp.mp.dps = dps


@pytest.mark.parametrize("Z", [1, 2])
def test_exact_parts_of_a1(Z):
    """A_Q = A_A = -Z^4 (SymPy), so each part carries half of YPP18's A_1 = -2 Z^4 for one electron."""
    ex = HPP.exact_parts(Z)
    import sympy as sp
    assert ex["AQ"] == -Z ** 4 and ex["AA"] == -Z ** 4 and ex["Q"] == sp.Rational(-Z ** 2, 4)


def test_split_source_vector_adds_up():
    """y_Q + y_A equals hyd_pl1's y for p dphi on run 3's smallest ladder (60 digits)."""
    mp.mp.dps = H.DPS
    zetas = H.ladder(*H.LADDERS[0])
    _, _, _, _, y = H.build(zetas, 1)
    lnr = mp.mpf(3) / 2 - mp.euler - mp.log(2)
    yq, ya = HPP.split_y(zetas, 1, lnr)
    assert max(abs(yq[i] + ya[i] - y[i]) / abs(y[i]) for i in range(len(zetas))) < mp.mpf(10) ** -55


def test_rows_split_b_and_c():
    """On n = 96 to k = 10^7: B = (0, 2, -1) B_1 and C = (2, -1, 0) C_1 for (T_A, T_Q, P_ver), and the D's add up to
    appendix A's projected D_1 (section 9) within the fits' spread."""
    _, out = HPP.main(1)
    B1, C1 = mp.sqrt(2), mp.mpf(1)
    for X, (b, c) in {"A": (0, 2), "Q": (2, -1), "ver": (-1, 0)}.items():
        p, q = out[(X, 4, 7)]
        assert abs(p["B"] / B1 - b) < 1e-6
        assert abs(q["C"] / C1 - c) < 1e-3
    dsum = sum(out[(X, 4, 7)][1]["D"] for X in ("A", "Q", "ver"))
    assert abs(dsum - H.exact(1)["D1_projected"]) < 2e-3
