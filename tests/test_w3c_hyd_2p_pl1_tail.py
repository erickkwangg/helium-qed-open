"""W3c run 75: one-electron P_L1(k) of 2p by a radial reduction (helium/checks/w3c/hyd_2p_pl1_tail.py; NOTES.md
section 90). One electron only: no helium number."""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import hyd_2p_pl1_tail as t  # noqa: E402
import hyd_pl1  # noqa: E402

r = t.r


@pytest.mark.parametrize("Z", [1, 2])
def test_dphi_2p_solves_its_equation(Z):
    g, E4, residual, overlap = t.dphi_2p(Z)
    Zs = sp.Integer(Z)
    assert residual == {}                                   # (E - H) dphi = (H4 - E4) phi identically
    assert overlap == 0                                     # <phi|dphi> = 0
    assert E4 == -7 * Zs ** 4 / 384                         # textbook kinetic correction of 2p (no Darwin term on l = 1)
    coeffs = t.split(g * sp.exp(-Zs * r / 2), Zs / 2)
    assert coeffs[(-1, 0)] == Zs / 2 and coeffs[(0, 1)] == -Zs ** 2 / 3 and coeffs[(1, 0)] == -Zs ** 3 / 48
    # a control: the ansatz without its 1/r term leaves a residual
    f = sp.exp(-Zs * r / 2)
    src = -t.lap(t.lap(f, 1), 1) / 8 - E4 * f
    bad = t.split(t.h2.a_op((g - Zs / (2 * r)) * f, 1, Zs, -Zs ** 2 / 8) - src, Zs / 2)
    assert bad != {}


def test_exact_constants():
    for Z in (1, 2):
        Zs = sp.Integer(Z)
        c = t.exact_constants("2p", Z)
        assert sp.simplify(c["A1"] + 7 * Zs ** 4 / 48) == 0
        assert sp.simplify(c["D1"] - Zs ** 6 / 64) == 0
        assert c["p2"] == Zs ** 2 / 4
        c1 = t.exact_constants("1s", Z)
        ex = hyd_pl1.exact(Z)
        assert abs(float(c1["A1"]) - float(ex["A1"])) < 1e-12 and c1["p2"] == Zs ** 2
        assert abs(float(c1["D1"]) - float(ex["D1_projected"])) < 1e-12


def test_printed_d1_on_2p():
    # YPP18 appendix A's printed D1 reduced to one electron (he_d1.py's transcription) on hydrogen 2p: its four other
    # terms cancel and the p pi delta p term with its printed coefficient (Z/2) is all of D1, = Z^6/64 (section 12)
    for Z in (1, 2):
        Zs = sp.Integer(Z)
        d = t.printed_d1_2p(Z)
        assert d["total"] == Zs ** 6 / 64 == t.exact_constants("2p", Z)["D1"]
        assert d["T5"] == Zs ** 6 / 64 and d["T1"] + d["T2"] + d["T3"] + d["T4"] == 0
        assert d["T1"] != 0 and d["T3"] != 0                # the cancellation is not term by term
        assert d["p_4pi_delta_p"] == Zs ** 5 / 8            # 4pi |grad phi_m(0)|^2 with section 12's Z^5/32pi


def test_1s_rows_equal_hyd_pl1():
    with mp.workdps(60):
        lad = hyd_pl1.LADDERS[0]                            # (48, 0.03, 1.5)
        new = t.Rows("1s", 2, lad)
        old = hyd_pl1.Rows(2, lad)
        for ks in ("7", "4321.5"):
            a = t.to_mp(new.kp(ks))
            b = mp.mpf(ks) * old.pl1(mp.mpf(ks))
            assert abs(a - b) < mp.mpf("1e-50") * abs(b)


def test_2p_rows_tend_to_the_constants():
    with mp.workdps(60):
        Z = 2
        c = t.consts_mp("2p", Z)
        R = t.Rows("2p", Z, (120, "0.002", "1.15"))
        p2 = t.to_mp(R.p2_basis())
        assert abs(p2 - 1) < mp.mpf("1e-20")                # <p^2> = Z^2/4 from both channels and their weights
        k = mp.mpf(10) ** 6
        kp = t.to_mp(R.kp(t.kstr(k)))
        assert abs(kp - c["A1"]) < mp.mpf("2e-6")           # k P_L1 tends to A1 = -7/3
        y = k ** mp.mpf("1.5") * (kp - c["A1"] - c["D1"] / k)
        assert abs(y + mp.mpf("1.0108")) < mp.mpf("2e-3")   # run 75's main rows: y(1e6) = -1.010 831; a wrong D1 by
        #                                                     1e-3 would move y by 1
