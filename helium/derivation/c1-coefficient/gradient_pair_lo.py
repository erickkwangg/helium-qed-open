"""H2: leading-order values of two-electron gradient operators p1^i K^ij(r1, r2) p2^j (exploratory, D-003).

Q24 = p1^i (r^i r^j + delta^ij r^2) / (r1 r^3) p2^j (PYP21 Table 4, arXiv:2103.01037v2), r = r1 - r2.
At leading order <Q24>(Z) = Z^4 Q24_0 + ...; c1^(7,1) needs Q24_0 (coefficient 4/(3 pi), c1_first_order.py).
For a real state, <psi| p1^i K^ij p2^j |psi> = int (d_1i psi) K^ij (d_2j psi) d^6r  (p = -i grad; (-i)^* (-i) = 1).

Method (exact, SymPy):
  1. Cartesian orbitals: 1s, 2s and the three real 2p orbitals; psi_a = [a(1) b(2) - b(1) a(2)]/sqrt 2.
  2. The integrand G = sum over the M states / their number of (d_1i psi) K^ij (d_2j psi) is rotationally
     invariant, so it is evaluated at r1 = (r1, 0, 0), r2 = (r2 c, r2 s, 0) and s^2 = 1 - c^2 is
     eliminated; then c = (r1^2 + r2^2 - r^2)/(2 r1 r2).
  3. int d^6r = 8 pi^2 int r1 r2 r dr1 dr2 dr over the triangle |r1 - r2| < r < r1 + r2; done exactly by
     hydrogenic_lo.triangle_integral (which returns (1/4) of that integral without the 8 pi^2).
Checks: K = delta^ij gives <p1.p2>, compared with a one-electron route (exchange term
-|<a|grad|b>|^2 per component, SymPy); normalization <1> = 1 through the same pipeline; and a floating-point
quadrature of the same invariant integrand over (r1, r2, cos theta) (separate integration code).
"""

import pathlib
import sys

import sympy as sp
from sympy import Rational as R, exp, sqrt, pi

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hydrogenic_lo as h  # noqa: E402

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
R1s, R2s, c, sn = sp.symbols("R1s R2s c sn", positive=True)
r1, r2, r = h.r1, h.r2, h.r


def _norm(v):
    return sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2)


V1, V2 = (x1, y1, z1), (x2, y2, z2)
N1, N2 = _norm(V1), _norm(V2)


def orbital(name, v, n):
    """Real hydrogenic orbitals (Z = 1) in Cartesian coordinates."""
    if name == "1s":
        return h.R10(n) / sqrt(4 * pi)
    if name == "2s":
        return h.R20(n) / sqrt(4 * pi)
    idx = {"2px": 0, "2py": 1, "2pz": 2}[name]
    return h.R21(n) * sqrt(R(3) / (4 * pi)) * v[idx] / n


def states(state):
    if state == "3S":
        return [("1s", "2s")]
    return [("1s", "2px"), ("1s", "2py"), ("1s", "2pz")]


def invariant_integrand(state, kernel):
    """M-averaged (d_1i psi) K^ij (d_2j psi) at r1 = (R1s, 0, 0), r2 = (R2s c, R2s sn, 0), with sn^2 = 1 - c^2.

    kernel = None gives |psi|^2 instead (normalization check through the same pipeline).
    """
    rv = [V1[i] - V2[i] for i in range(3)]
    K = kernel(rv, V1, V2) if kernel else None
    tot = 0
    sts = states(state)
    for a, b in sts:
        psi = (orbital(a, V1, N1) * orbital(b, V2, N2) - orbital(b, V1, N1) * orbital(a, V2, N2)) / sqrt(2)
        if K is None:
            tot += psi**2
            continue
        g1 = [sp.diff(psi, v) for v in V1]
        g2 = [sp.diff(psi, v) for v in V2]
        tot += sum(g1[i] * K[i][j] * g2[j] for i in range(3) for j in range(3))
    tot = tot / len(sts)
    sub = {x1: R1s, y1: 0, z1: 0, x2: R2s * c, y2: R2s * sn, z2: 0}
    e = sp.expand(sp.simplify(tot.subs(sub)))
    e = sp.expand(e.subs(sn**2, 1 - c**2))
    if e.has(sn):
        e = sp.expand(sp.simplify(e.subs(sn, sqrt(1 - c**2))))
    if e.has(sn):
        raise ValueError("odd power of sin theta left")
    return e


def to_triangle(e):
    """Replace c by the triangle variables; returns f(r1, r2, r) for hydrogenic_lo.triangle_integral."""
    return sp.expand(e.subs({c: (r1**2 + r2**2 - r**2) / (2 * r1 * r2)}).subs({R1s: r1, R2s: r2}))


def expectation(state, kernel):
    """int G d^6r = 8 pi^2 * 4 * triangle_integral(G) exactly."""
    f = to_triangle(invariant_integrand(state, kernel))
    return sp.nsimplify(sp.simplify(32 * pi**2 * h.triangle_integral(f)))


def k_q24(rv, v1, v2):
    rr2 = sum(t * t for t in rv)
    rn = sqrt(rr2)
    n1 = _norm(v1)
    return [[(rv[i] * rv[j] + (rr2 if i == j else 0)) / (n1 * rn**3) for j in range(3)] for i in range(3)]


def k_unit(rv, v1, v2):
    return [[1 if i == j else 0 for j in range(3)] for i in range(3)]


def p1p2_one_electron_route(state):
    """<p1.p2> = int grad_1 psi . grad_2 psi = -sum_i (int a d_i b)^2 (the direct term vanishes: int a grad a = 0).

    For 1s2s every int a d_i b vanishes (parity). For 1s2p_alpha only i = alpha contributes, and
    int a d_z b = -int b d_z a = -(1/sqrt 3) int R21 R10' r^2 dr (angular integral of cos^2 = 4 pi/3), so
    <p1.p2> = -(1/3) (int R21 R10' r^2 dr)^2 for each M. One-electron radial integral, SymPy.
    """
    if state == "3S":
        return sp.Integer(0)
    x = sp.symbols("x", positive=True)
    m = sp.integrate(h.R21(x) * sp.diff(h.R10(x), x) * x**2, (x, 0, sp.oo))
    return sp.nsimplify(sp.simplify(-m**2 / 3))


def quadrature_check(state, kernel, nodes=48):
    """Floating-point int d^6r G over the triangle (r1, r2, r) with composite Gauss-Legendre (an estimate).

    Separate integration code from triangle_integral: 8 pi^2 int r1 r2 r G dr over |r1 - r2| < r < r1 + r2,
    with the r2 panels split at r2 = r1 (where the lower limit |r1 - r2| has its kink).
    """
    import numpy as np
    f = to_triangle(invariant_integrand(state, kernel))
    F = sp.lambdify((r1, r2, r), f * r1 * r2 * r, "numpy")
    xg, wg = np.polynomial.legendre.leggauss(nodes)
    xg, wg = (xg + 1) / 2, wg / 2
    edges = [0.0, 0.5, 1.5, 3.0, 6.0, 12.0, 24.0, 48.0]

    def panel_nodes(ed):
        return (np.concatenate([a + (b - a) * xg for a, b in zip(ed[:-1], ed[1:])]),
                np.concatenate([(b - a) * wg for a, b in zip(ed[:-1], ed[1:])]))

    x1, w1 = panel_nodes(edges)
    tot = 0.0
    for a, wa in zip(x1, w1):
        x2, w2 = panel_nodes(sorted(set(edges + [a])))
        lo, hi = np.abs(a - x2), a + x2
        for t, wt in zip(xg, wg):
            tot += wa * wt * np.sum(w2 * (hi - lo) * F(a, x2, lo + (hi - lo) * t))
    return 8 * np.pi**2 * tot


def main():
    print("H2: leading-order values of p1^i K^ij p2^j for 1s2s 3S and 1s2p 3P (M-averaged), exact. Exploratory (D-003).")
    print("Q24 = p1^i (r^i r^j + delta^ij r^2)/(r1 r^3) p2^j (PYP21 Table 4); <Q24>(Z) = Z^4 Q24_0 + O(Z^3).")
    for state in ("3S", "3P"):
        print(f"== {state} ==")
        print(f"  <1> through the same pipeline (normalization): {expectation(state, None)}")
        p1p2 = expectation(state, k_unit)
        p1p2_ref = p1p2_one_electron_route(state)
        print(f"  <p1.p2> (K = delta): {p1p2};  one-electron route: {p1p2_ref};  equal: {sp.simplify(p1p2 - p1p2_ref) == 0}")
        q24 = expectation(state, k_q24)
        print(f"  Q24_0 = {sp.sstr(q24)} = {sp.N(q24, 15)}")
        for n in (32, 48):
            print(f"    floating-point quadrature, {n} nodes per panel (estimate): {quadrature_check(state, k_q24, n):.12f}")
    print("For 3S, Q24_0 = 0 because the angular average of r1hat^i K^ij r2hat^j over the angle between r1 and r2")
    print("vanishes at every r1, r2 for two s electrons (gradients of s waves are radial); NOTES.md section 4b.")


if __name__ == "__main__":
    main()
