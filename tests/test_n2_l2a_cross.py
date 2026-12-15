"""Tests for N2 run 6 (helium/derivation/n2/n2_l2a_cross.py): E_L2's one-body-current cross term at first order in the
e-e interaction for 2^3S. Exploratory (DEVIATIONS.md D-007); the pseudo-state value is an ESTIMATE.
"""

import pathlib
import re
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))

import n2_l2a_cross as l2a  # noqa: E402

OUT = ROOT / "helium" / "derivation" / "n2" / "n2_l2a_cross_output.txt"


@pytest.fixture(autouse=True)
def _working_precision():
    """Run every test here at the precision the module sets when it is first imported (50 digits). mpmath's
    precision is global, and other test files change it without restoring it (for example to 20 digits), so these
    tests failed whenever such a file ran first in the same process (CI run 49491295826, 2026-12-15)."""
    old = mp.mp.dps
    mp.mp.dps = 50
    yield
    mp.mp.dps = old


def test_source_and_angular_factor():
    """a_1 = 1/3; the p p^2 source built by the term-list algebra, d/dr[-(R'' + 2R'/r)], equals the hydrogenic form
    2 (eps + 1/r) R' - 2 R/r^2 for 1s and 2s."""
    assert l2a.angular_a1() == sp.Rational(1, 3)
    assert l2a.check_source() < mp.mpf(10) ** -40


def test_exact_D_target():
    """D_target = -2 int (d1 lap1 psi0)(d2 (1/r12)) psi0 for 2^3S in exact arithmetic is -703/162 + ln(3^9/2^8)."""
    D = l2a.d_exact()
    assert sp.simplify(D - (sp.Rational(-703, 162) + sp.log(sp.Rational(19683, 256)))) == 0
    assert abs(float(D) - 0.0028269806939185744) < 1e-17


def test_pole_formulas_against_brute_force():
    """R(k) = k P - A and int_0^K R dk for vertex terms c k/((k + a)(k + b)) (distinct, equal and one zero pole) and pwf
    terms c k/(k + a) (including a = 0), against direct evaluation and quadrature; and the subtracted integrals
    (a ln a - b ln b)/(b - a) and a ln a against quadrature of k P - A - D theta(k - 1)/k."""
    V = [(mp.mpf("0.7"), mp.mpf("0.3"), mp.mpf("2.5")), (mp.mpf("-1.3"), mp.mpf("1.1"), mp.mpf("1.1")),
         (mp.mpf("0.4"), mp.mpf(0), mp.mpf("0.9"))]
    P = [(mp.mpf("0.25"), mp.mpf("1.7"), "L"), (mp.mpf("-0.6"), mp.mpf("0.2"), "R"), (mp.mpf("0.3"), mp.mpf(0), "R")]
    A = sum(c for (c, _, _) in P)

    def kP(k):
        return sum(c * k / ((k + a) * (k + b)) for (c, a, b) in V) + sum(c * k / (k + a) for (c, a, _) in P)
    for k in (mp.mpf("0.5"), mp.mpf(3), mp.mpf(40)):
        assert abs(l2a.Rk1(V, P, k) - (kP(k) - A)) < mp.mpf(10) ** -40
    K = mp.mpf(30)
    num = mp.quad(lambda k: l2a.Rk1(V, P, k), [0, 1, 5, K])
    assert abs(l2a.intR1(V, P, K) - num) < mp.mpf(10) ** -25
    # subtracted integrals, one term at a time
    for (a, b) in ((mp.mpf("0.3"), mp.mpf("2.5")), (mp.mpf("1.1"), mp.mpf("1.1")), (mp.mpf(0), mp.mpf("0.9"))):
        f = lambda k: k / ((k + a) * (k + b))
        g = lambda k: -((a + b) * k + a * b) / (k * (k + a) * (k + b))     # f - 1/k without cancellation
        q = mp.quad(f, [0, 1]) + mp.quad(g, [1, 10, mp.inf])
        assert abs(l2a.Lv1(a, b) - q) < mp.mpf(10) ** -20
    for a in (mp.mpf("1.7"), mp.mpf("0.2")):
        q = mp.quad(lambda k: -a / (k + a), [0, 1]) + mp.quad(lambda k: a**2 / (k * (k + a)), [1, 10, mp.inf])
        assert abs(l2a.xlogx(a) - q) < mp.mpf(10) ** -20
    # method (I) is the K -> infinity limit of method (II) for the pseudo-state function itself
    mo = l2a.moments(V, P)
    Kb = mp.mpf(10) ** 12
    assert abs(l2a.intR1(V, P, Kb) - mo["D"] * mp.log(Kb) - mo["I"]) < mp.mpf(10) ** -9


def test_small_basis():
    """A 21-function p basis: direct and Galerkin weights of p p^2 agree; <2p|p|2s> = 0 and the doubly degenerate
    vertex term vanishes; A is converged to 1e-9; the pseudo-state D approaches the exact target; the alpha^5 analogue
    reproduces run 1's l1_cross; moving the singular source to the other vertex gives the same k P(k)."""
    r = l2a.compute(-2, 6, 2, mp.mpf(1) / 3)
    ch, mo = r["ch"], r["mo"]
    assert ch["gal_err"] < mp.mpf(10) ** -30
    assert ch["ndeg"] == 1 and ch["ydeg"] < mp.mpf(10) ** -30 and mo["degc"] < mp.mpf(10) ** -30
    assert abs(mo["A"] - mp.mpf("0.0164636548912")) < mp.mpf(10) ** -9
    assert abs(mo["D"] - mp.mpf("0.0028269806939185744")) < mp.mpf(2) * mp.mpf(10) ** -6
    assert abs(r["l1"] - mp.mpf("1.711041519428e-4")) < mp.mpf(10) ** -10
    # exchange/Hermiticity: <p1 p1^2 G p2> = <p1 G p2 p2^2>; with the singular source moved to the other vertex the
    # pseudo-state function k P(k) is the same (A, D, I equal; pwf_L and pwf_R swap)
    V2, P2 = l2a.poles1(ch, "p", "P3", mp.mpf(1) / 3, mp.mpf(-2))
    mo2 = l2a.moments(V2, P2)
    for key in ("A", "D", "I", "Iv"):
        assert abs(mo[key] - mo2[key]) < mp.mpf(10) ** -35
    assert abs(mo["Il"] - mo2["Ir"]) < mp.mpf(10) ** -35 and abs(mo["Ir"] - mo2["Il"]) < mp.mpf(10) ** -35
    for k in (mp.mpf(1), mp.mpf(37)):
        assert abs(l2a.Rk1(r["V"], r["P"], k) - l2a.Rk1(V2, P2, k)) < mp.mpf(10) ** -40


def test_committed_output():
    """The committed run: the source check; D_target exact and by quadrature; the Galerkin check in every basis; the
    pseudo-state D of the largest basis equals the target to 1e-9; the central value and u as recorded
    (E_L2,1b,cross = +0.001 317, u < 1e-4)."""
    text = OUT.read_text()
    assert "against 2(eps + 1/r)R' - 2R/r^2: max diff 0.0" in text
    assert "-703/162 + log(19683/256) (exact, SymPy)" in text
    gal = [float(x) for x in re.findall(r"direct vs Galerkin weights of p p\^2: max rel\. diff (\S+);", text)]
    assert len(gal) == 5 and all(g < 1e-30 for g in gal)
    m = re.search(r"E\. Result \(ESTIMATE\): E_L2,1b,cross = (\S+) \(method I, largest basis .*?: its pseudo-state D"
                  r" equals D_target to (\S+)\)", text)
    assert m
    cen, dd = float(m.group(1)), float(m.group(2))
    assert abs(cen - 0.001317) < 2e-6 and dd < 1e-9
    u = float(re.search(r"u = max\(twice the basis change, spread between methods\) = (\S+)\.", text).group(1))
    assert u < 1e-4
