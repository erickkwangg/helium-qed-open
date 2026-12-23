"""W3c run 5: tests of helium/checks/w3c/he_pl2.py (P_L2(k) of helium 2³S, the current correction).

The derivations the code rests on, in SymPy (no hand algebra), and checks of the code against exact values:
  * the quadrature for the non-standard integrals against the exact table of task S7, steep exponents included;
  * the k = 0 identity  -i <delta_j . R> = 1/2 sum_a <[R^a, [R^a, H4]]> = (5/4) <p1^2 + p2^2> + 2 <1/r>,  derived here
    in SymPy, and met by the code's vector a in the direction of R psi to 25 digits, kinetic and Breit parts separately;
  * the algebra of tau sigma / r^3 and of div1 used to build a.
"""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import he_pl2  # noqa: E402


# ------------------------------------------------------------------------------------------- derivations (SymPy)

def test_double_commutator_with_R_of_H4():
    """[R^a, F(p1, p2)] = i (d/dp1^a + d/dp2^a) F for F polynomial in the momenta with position-dependent
    coefficients that commute with R; so sum_a [R^a, [R^a, F]] = -(d/dp1 + d/dp2)^2 F (sum over a).
    For F = -(p1^4 + p2^4)/8 - 1/2 p1^i B^ij p2^j this is (5/2)(p1^2 + p2^2) + 4/r, with B = delta/r + r r / r^3."""
    p1 = sp.symbols("p1x p1y p1z")
    p2 = sp.symbols("p2x p2y p2z")
    rv = sp.symbols("rx ry rz", real=True)
    r = sp.sqrt(sum(c ** 2 for c in rv))
    B = [[(1 if i == j else 0) / r + rv[i] * rv[j] / r ** 3 for j in range(3)] for i in range(3)]
    sq1 = sum(c ** 2 for c in p1)
    sq2 = sum(c ** 2 for c in p2)
    F = -(sq1 ** 2 + sq2 ** 2) / 8 - sp.Rational(1, 2) * sum(p1[i] * B[i][j] * p2[j] for i in range(3) for j in range(3))
    dd = 0
    for a in range(3):
        dd += -(sp.diff(F, p1[a], 2) + 2 * sp.diff(F, p1[a], p2[a]) + sp.diff(F, p2[a], 2))
    assert sp.simplify(dd - (sp.Rational(5, 2) * (sq1 + sq2) + 4 / r)) == 0


def test_k0_value_of_PL2_from_the_commutator():
    """P_L2(0) = <delta_j . (E - H)^-1 P> with P psi = i (H - E) R psi gives -i <delta_j . R> = <[H4, R] . R>,
    and for real psi and a real operator A, <[A, R^a] R^a> = <A R R> - <R A R> = 1/2 <[R^a, [R^a, A]]>.
    Checked here on 2x2 real symmetric matrices standing for A and R^a (the identity is pure algebra)."""
    a11, a12, a22, r11, r12, r22, s1, s2 = sp.symbols("a11 a12 a22 r11 r12 r22 s1 s2", real=True)
    A = sp.Matrix([[a11, a12], [a12, a22]])
    R = sp.Matrix([[r11, r12], [r12, r22]])
    psi = sp.Matrix([s1, s2])
    lhs = (psi.T * (A * R - R * A) * R * psi)[0, 0]
    rhs = sp.Rational(1, 2) * (psi.T * (R * (R * A - A * R) - (R * A - A * R) * R) * psi)[0, 0]
    assert sp.expand(lhs - rhs) == 0


def test_tau_sigma_split():
    """tau = A (r1^2 - d) + B (d - r2^2), sigma = u (r1^2 - d) + w (d - r2^2), Dl = r1^2 - r2^2:
    tau sigma = 1/4 [(A+B)(u+w) Dl^2 + ((A+B)(u-w) + (A-B)(u+w)) Dl r^2 + (A-B)(u-w) r^4]."""
    A, B, u, w, r1, r2, r = sp.symbols("A B u w r1 r2 r")
    d = (r1 ** 2 + r2 ** 2 - r ** 2) / 2
    Dl = r1 ** 2 - r2 ** 2
    tau = A * (r1 ** 2 - d) + B * (d - r2 ** 2)
    sigma = u * (r1 ** 2 - d) + w * (d - r2 ** 2)
    split = ((A + B) * (u + w) * Dl ** 2 + ((A + B) * (u - w) + (A - B) * (u + w)) * Dl * r ** 2
             + (A - B) * (u - w) * r ** 4) / 4
    assert sp.expand(tau * sigma - split) == 0


def test_div1_and_lap1_formulas_in_cartesian_coordinates():
    """div1 (x1 A + x2 B) and lap1 g for functions of (r1, r2, r), against Cartesian SymPy at a point."""
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    v1, v2 = sp.Matrix(X[:3]), sp.Matrix(X[3:])
    R1 = sp.sqrt(v1.dot(v1))
    R2 = sp.sqrt(v2.dot(v2))
    RR = sp.sqrt((v1 - v2).dot(v1 - v2))
    s1, s2, s = sp.symbols("s1 s2 s", positive=True)
    Af = s1 ** 2 * s2 * s ** 3 * sp.exp(-2 * s1 - s2 / 3)
    Bf = s1 * s2 ** 2 * s * sp.exp(-s1 / 2 - 3 * s2)
    sub = {s1: R1, s2: R2, s: RR}
    V = v1 * Af.subs(sub) + v2 * Bf.subs(sub)
    div_cart = sum(sp.diff(V[i], X[i]) for i in range(3))
    d = (s1 ** 2 + s2 ** 2 - s ** 2) / 2
    div_form = (3 * Af + s1 * sp.diff(Af, s1) + (s1 ** 2 - d) * sp.diff(Af, s) / s
                + d * sp.diff(Bf, s1) / s1 + (d - s2 ** 2) * sp.diff(Bf, s) / s)
    g = Af
    lap_cart = sum(sp.diff(g.subs(sub), X[i], 2) for i in range(3))
    C1 = (s1 ** 2 - s2 ** 2 + s ** 2) / (2 * s1 * s)
    lap_form = (sp.diff(g, s1, 2) + 2 * sp.diff(g, s1) / s1 + sp.diff(g, s, 2) + 2 * sp.diff(g, s) / s
                + 2 * C1 * sp.diff(g, s1, s))
    pt = {X[0]: sp.Rational(3, 10), X[1]: sp.Rational(-1, 5), X[2]: sp.Rational(7, 10),
          X[3]: sp.Rational(1, 2), X[4]: sp.Rational(2, 5), X[5]: sp.Rational(-3, 10)}
    vals = {s1: R1.subs(pt), s2: R2.subs(pt), s: RR.subs(pt)}
    assert abs(sp.N(div_cart.subs(pt) - div_form.subs(vals), 30)) < 1e-25
    assert abs(sp.N(lap_cart.subs(pt) - lap_form.subs(vals), 30)) < 1e-25


# ------------------------------------------------------------------------------------------- the code

def test_quadrature_matches_the_exact_table():
    from fractions import Fraction
    import flint
    mp.mp.dps = he_pl2.DPS
    Q = flint.fmpq
    worst = mp.mpf(0)
    for A, B, cases in [("33/10", "33/10", [(-1, -1, -1), (2, 1, -1), (4, 0, 1)]),
                        ("5", "8/5", [(0, 0, -1), (-1, 3, 0), (6, 3, -1)]),
                        ("5125/2", "8/5", [(6, 3, -1), (4, 0, 1)]),
                        ("8/5", "2565/2", [(0, 7, 3), (1, 5, 2)])]:
        T = he_pl2._table(Q(Fraction(A).numerator, Fraction(A).denominator), Q(Fraction(B).numerator, Fraction(B).denominator))
        for (i, j, k) in cases:
            for e in (0, 2):
                ex = T.value(i, j, k) if e == 0 else T.value(i + 4, j, k) - 2 * T.value(i + 2, j + 2, k) + T.value(i, j + 4, k)
                worst = max(worst, abs(he_pl2.quad_I(i, j, k, e, A, B) / he_pl2._mpf(ex) - 1))
    assert worst < 1e-16


def test_exact_kernel_r12_minus_3_matches_the_quadrature():
    """k3_exact (rational, by the ordered integrals W) against the 80-digit quadrature, steep exponents included."""
    mp.mp.dps = he_pl2.DPS
    worst = mp.mpf(0)
    for A, B, cases in [("33/10", "33/10", [(-1, -1), (2, -1)]), ("5", "8/5", [(0, 0)]),
                        ("5125/2", "8/5", [(1, 5)]), ("8/5", "2565/2", [(-1, 3)])]:
        for i, j in cases:
            ex = he_pl2._mpf(he_pl2.k3_exact(i, j, A, B))
            worst = max(worst, abs(he_pl2.quad_I(i, j, -3, 2, A, B) / ex - 1))
    assert worst < 1e-30


def test_exact_r12_minus_2_integrals_match_the_quadrature():
    """r2_exact (a rational plus rationals times ln A, ln B) against the 80-digit quadrature, steep and near-equal exponents."""
    mp.mp.dps = he_pl2.DPS
    worst = mp.mpf(0)
    for A, B, cases in [("33/10", "33/10", [(-1, -1), (2, 1)]), ("5", "8/5", [(0, 0), (-1, 3)]),
                        ("5125/2", "8/5", [(2, -1)]), ("41/10", "33/10", [(1, 5)])]:
        for i, j in cases:
            worst = max(worst, abs(he_pl2.quad_I(i, j, -2, 0, A, B) / he_pl2.r2_exact(i, j, A, B) - 1))
    assert worst < 1e-30


def test_quadrature_of_a_logarithmic_case_with_equal_exponents():
    """I(0, 0, -2; a, a) / pi^2 = 4 * 3! / a^4 * Int_-1^1 x (1 - x) (-ln|t|) dt, x = (1 + t)/2, and with equal exponents the
    t integral is elementary: 2 * (1/4) * Int_0^1 (1 - t^2)(-ln t) dt = (1/2)(1 - 1/9). Tests the quadrature of the
    logarithm at t = 0 (the formula itself is the n -> 0 limit of the one the table test covers)."""
    mp.mp.dps = he_pl2.DPS
    a = mp.mpf(33) / 10
    t_int = 2 * (mp.mpf(1) / 4) * (1 - mp.mpf(1) / 9)          # Int_-1^1 (1 - t^2)/4 (-ln|t|) dt
    exact = 4 * 6 / a ** 4 * t_int
    assert abs(he_pl2.quad_I(0, 0, -2, 0, "33/10", "33/10") / exact - 1) < 1e-25


def test_vector_a_meets_the_k0_identity_on_R_psi():
    """With rho the coefficients of R psi on the basis (exact: the basis holds psi's primitives in both orders),
    -a . rho / <psi|psi> = (5/4) <p1^2 + p2^2> (kinetic part) and 2 <1/r> (Breit part), for any real psi;
    <p1^2 + p2^2> = 2 (E - <V>) holds exactly for the variational psi."""
    import po
    mp.mp.dps = he_pl2.DPS
    fb = po.po_set(2, "5/2", "4/5") + po.po_set(2, "4/5", "5/2")
    s = he_pl2.PL2(2, fb)
    g = s.guards()
    idx = {(f.a, f.b, f.c, f.alpha, f.beta): n for n, f in enumerate(fb)}
    tk = tb = mp.mpf(0)
    for prim, xv in zip(s.basis_psi, s.x):
        for sgn, h in ((1, prim), (-1, prim.swapped())):
            n = idx[(h.a, h.b, h.c, h.alpha, h.beta)]
            tk += sgn * he_pl2._mpf(xv) * s.a_kin[n]
            tb += sgn * he_pl2._mpf(xv) * s.a_br[n]
    p2 = 2 * (s.E - (-4 * g["inv_r1"] + g["inv_r"]))
    assert abs(-tk / s.norm - mp.mpf(5) / 4 * p2) < mp.mpf(10) ** -25
    assert abs(-tb / s.norm - 2 * g["inv_r"]) < mp.mpf(10) ** -25
    assert abs(-(tk + tb) / s.norm - g["P0_exact"]) < mp.mpf(10) ** -25
