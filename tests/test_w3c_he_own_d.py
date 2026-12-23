"""W3c run 9: tests of helium/checks/w3c/he_own_d.py, psi's own large-k constant D of P_L2 for two electrons
(NOTES.md section 17). Estimates by quadrature; no integral over k, no value of E_L2.

  * the closed angular average m_s(t) and m_s(t) - 1 against mpmath, at small t, mid t and near t = 1;
  * a product state phi(r1) phi(r2) with the electron-electron terms and the Breit part switched off: D = 2 D(phi) of
    hyd_own_d.py (run 8's exact one-electron D), through the same code path as helium;
  * helium 2³S, psi at omega 3: <psi|R> = 0, A2(psi) = run 6's, the two singular coefficients equal -4 pi sum Int g^2 and
    4 pi Z sum Int g^2 (B's and C's), the halves r1 < r2 and r2 < r1 agree, the grid does not matter, and
    D(psi) - D2 lies inside the spread of run 7's three half-ladder fits (13.239, 12.965, 12.690).
"""
import os
import sys
from fractions import Fraction

import mpmath as mp
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_own_d as H  # noqa: E402


def _m_exact(n, t):
    with mp.workdps(40):
        t = mp.mpf(t)
        return mp.atanh(t) / t if n == 0 else ((1 + t) ** n - (1 - t) ** n) / (2 * t * n)


@pytest.mark.parametrize("n", [-2, -1, 0, 1, 2, 3, 5, 9])
def test_angular_average_against_mpmath(n):
    ts = np.array([1e-6, 1e-3, 0.1, 0.24, 0.26, 0.49, 0.51, 0.9, 0.999])
    m = H.m_s(n, ts)
    m1 = H.m_s_minus1(n, ts)
    for t, a, b in zip(ts, m, m1):
        ex = _m_exact(n, t)
        assert abs(a - float(ex)) <= 1e-14 * abs(float(ex))
        if ex != 1:
            assert abs(b - float(ex - 1)) <= 1e-12 * abs(float(ex - 1)) + 1e-300


def test_product_state_gives_twice_the_one_electron_d():
    out, d1 = H.product_case(verbose=False)
    assert abs(out["D(psi)"] / 2 - d1) < 1e-10
    assert abs(out["c2 check"]) < 1e-12 and abs(out["c1 check"]) < 1e-12
    out, d1 = H.product_case(ls=(1, Fraction(1, 2)), cs=(Fraction(5, 2), Fraction(3, 2)), Z=2, verbose=False)
    assert abs(out["D(psi)"] / 2 - d1) < 1e-9


@pytest.fixture(scope="module")
def omega3():
    return H.helium_case(3, verbose=False)


def test_helium_omega3_checks(omega3):
    o = omega3
    assert abs(o["psiR/N"]) < 1e-12
    assert abs(o["A2(psi)"] - 42.9773866907557) < 1e-9            # run 6, he_d2_output.txt
    assert abs(o["c2 check"]) < 1e-12 and abs(o["c1 check"]) < 1e-12
    a1, a2 = o["halves"]
    assert abs(a1 - a2) < 1e-9 * abs(a1)


def test_helium_omega3_meets_run7s_fits(omega3):
    d2 = H.d2_formula()[3]
    fits = H.half_rows()[3]["fits"]
    diff = omega3["D(psi)"] - d2
    assert min(fits) <= diff <= max(fits)
    assert abs(diff - 12.878239) < 1e-5


def test_grid_does_not_matter_at_omega3():
    import he_pl2 as P
    mp.mp.dps = P.DPS
    basis, xs, E = P.solve_psi(3)
    psi, L1, u, w = P.psi_functions(basis, xs)
    a, uw, wv, R = H.vectors(psi, Fraction(mp.nstr(E, 60)), 2)
    prep = H.prepare(H.dot(a, wv))
    ref = H.fp_region(prep)[0]
    for kw in (dict(nt=12, tdepth=3), dict(nt=24, nr=24), dict(rdepth=10, nr=20)):
        assert abs(H.fp_region(prep, **kw)[0] - ref) < 1e-11 * abs(ref)
