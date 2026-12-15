"""Tests for N2 run 5 (helium/derivation/n2/n2_l3first_cross.py): E_L3's cross part at first order in the e-e
interaction for 2^3S. Exploratory (DEVIATIONS.md D-007); the pseudo-state value is an ESTIMATE.
"""

import pathlib
import re
import sys

import mpmath as mp
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))

import n2_l3first_cross as l3  # noqa: E402

OUT = ROOT / "helium" / "derivation" / "n2" / "n2_l3first_cross_output.txt"


@pytest.fixture(autouse=True)
def _working_precision():
    """Run every test here at the precision the module sets when it is first imported (50 digits). mpmath's
    precision is global, and other test files change it without restoring it (for example to 20 digits), so these
    tests failed whenever such a file ran first in the same process (CI run 49491295826, 2026-12-15)."""
    old = mp.mp.dps
    mp.mp.dps = 50
    yield
    mp.mp.dps = old


def test_angular_algebra():
    """a_1 = 1/3, a_2 = 2/15; the tensor contraction identity; eq:14's k-hat average reduces to
    (1/15)(3 Q.Q' + 5 A.A') with no scalar part (RBL22 eq:a:3 -> eq:a:4), for generic tensors."""
    a1, a2, ok_tt, ok_red = l3.angular_checks()
    assert (a1, a2) == (l3.sp.Rational(1, 3), l3.sp.Rational(2, 15))
    assert ok_tt and ok_red


def test_F_target_derivation():
    """SymPy: the double commutator with f(r1 - r2) is -e^(-ik.r) d_i d_j f; its (d - kk)-averaged k^2 coefficient
    for f = 1/r, times 3/2, is -1/(5r), the a != b part of YPP18's F_3."""
    ok, coef = l3.check_F_cross()
    assert ok and coef == l3.sp.Rational(-1, 5)


def test_pole_formulas_against_brute_force():
    """R(k) and int_0^K R dk for vertex (two poles, including the equal-pole limit that run 5 first got with the wrong
    sign) and pwf (one pole) terms, against direct evaluation of k P - G k^2 - F k - A and quadrature."""
    V = [(mp.mpf("0.7"), mp.mpf("0.3"), mp.mpf("2.5")), (mp.mpf("-1.3"), mp.mpf("1.1"), mp.mpf("1.1")),
         (mp.mpf("0.4"), mp.mpf(0), mp.mpf("0.9"))]
    P = [(mp.mpf("0.25"), mp.mpf("1.7"), "L"), (mp.mpf("-0.6"), mp.mpf("0.2"), "R")]
    G = sum(c for (c, a, _) in P)
    F = sum(c for (c, a, b) in V) - sum(c * a for (c, a, _) in P)
    A = -sum(c * (a + b) for (c, a, b) in V) + sum(c * a**2 for (c, a, _) in P)

    def kP(k):
        return sum(c * k**3 / ((k + a) * (k + b)) for (c, a, b) in V) + sum(c * k**3 / (k + a) for (c, a, _) in P)
    for k in (mp.mpf("0.5"), mp.mpf(3), mp.mpf(40)):
        assert abs(l3.Rk(V, P, k) - (kP(k) - G * k**2 - F * k - A)) < mp.mpf(10) ** -40
    K = mp.mpf(30)
    num = mp.quad(lambda k: l3.Rk(V, P, k), [0, 1, 5, K])
    assert abs(l3.intR(V, P, K) - num) < mp.mpf(10) ** -25


def test_exact_F_and_bethe_log_analogue():
    """A small basis: the k^1 coefficient of the cross part equals -(1/5)<1/r12>_0 = -137/3645 exactly (YPP18's F_3
    cross part); the same code with X = Y = p gives run 1's alpha^5 l1_cross (1.711 041 52e-4)."""
    r = l3.compute(-2, 6, 2, mp.mpf(1) / 3, mp.mpf(2) / 15)
    assert abs(r["F"] + mp.mpf(137) / 3645) < mp.mpf(10) ** -40
    assert r["normerr"] < mp.mpf(10) ** -40
    assert abs(r["l1"] - mp.mpf("1.711041519428e-4")) < mp.mpf(10) ** -10


def test_ee_part_of_target_D():
    """<p1 T p1>_0 = F1 + F2 for 2^3S: F2 = -1/486 and F1 = Q18_0 (H2's exact leading value), by quadrature."""
    F1, F2 = l3.ptp_ee()
    assert abs(F2 + mp.mpf(1) / 486) < mp.mpf(10) ** -25
    q18 = l3.cp.leading_values()["S"][__import__("n2_groups").S["Q18"]]
    assert abs(F1 - mp.mpf(l3.sp.N(q18, 40))) < mp.mpf(10) ** -20


def test_committed_output():
    """The committed run: the F derivation line; F exact in every basis; the target D; the central value and its u as
    recorded (E_L3,cross = +0.0292, u 0.0013)."""
    text = OUT.read_text()
    assert "a test function: True; its k^2 coefficient, (d - kk)-averaged, times 3/2, for f = 1/r: -1/5/r" in text
    diffs = [float(x) for x in re.findall(r"diff (\S+)\), A =", text)]
    assert diffs and all(abs(d) < 1e-40 for d in diffs)
    m = re.search(r"E\. Result \(ESTIMATE\): E_L3,cross = (\S+) .*?u = max \|variant - central\| = (\S+)", text)
    assert m
    cen, u = float(m.group(1)), float(m.group(2))
    assert abs(cen - 0.0292) < 1e-4 and u < 0.002
    tgt = float(re.search(r"\(vii\) target D .*? = (\S+)\n", text).group(1))
    assert abs(tgt + 0.0636384) < 1e-6
