"""H2: first-order 1/Z correction of the contact density, delta_1, by exact Dalgarno-Lewis functions.

Run 1 result: delta_1 = -0.2114836 (2^3S) and -0.0859509 (2^3P), Drake's printed values to all six digits.
Also (dl_function, first_order_one_body): smooth one-body operators a(r), s and p waves; a = 1/r reproduces
the exact Hellmann-Feynman value, and a = 1/r^2 gives the first-order coefficient of Q11.

Exploratory (D-003). Target: Q1 = 4 pi <delta^3(r1)> = Z^3 (q0 + q1/Z + ...). YPP23 (arXiv:2211.17062v1,
helike_ma7_4.tex line 562, quoting Drake, Can. J. Phys. 66, 586 (1988)) gives the 1/Z coefficient
of <delta^3(r1) + delta^3(r2)> as delta_1 = -0.211484 (2^3S) and -0.085951 (2^3P), in units Z^3/pi
(the H2 notes check this normalization: c1^(7,2)/c0^(7,2) = delta_1/delta_0 with delta_0 = 9/8 and 1).
So q1 = 2 delta_1 here (Q1 = 2 pi <delta(r1) + delta(r2)> = 2 Z^3 (delta_0 + delta_1/Z) at this order).

Method (Z-scaled units, H = h1 + h2 + lambda/r12, lambda = 1/Z):
  A = a(r1) + a(r2), a = 2 pi delta^3(r), so <A> = Q1.
  First-order RSPT: A_1 = -2 <f| V |psi0>, f = R (A - A_0) psi0, R = Q (H0 - E0)^-1 Q.
  For psi0 = [phi_al(1) phi_be(2) - phi_be(1) phi_al(2)]/sqrt(2) (al = 1s, be = 2s or 2p),
  f = [u_al(1) phi_be(2) + phi_al(1) u_be(2) - (1 <-> 2)]/sqrt(2), with one-body Dalgarno-Lewis functions
  (h - e_n) u_n = (a - <a>_n) phi_n, u_n orthogonal to phi_n (and to its degenerate partners; delta^3
  does not connect 2s and 2p). For 2p, a phi_2p = 0, so u_2p = 0. Then
  A_1 = -2 (T1 - T2 + T3 - T4), with
  T1 = <u_al phi_be | V | phi_al phi_be>, T2 = <u_al phi_be | V | phi_be phi_al>,
  T3 = <phi_al u_be | V | phi_al phi_be>, T4 = <phi_al u_be | V | phi_be phi_al>.
  The u_n are found exactly (SymPy) by reduction of order (dl_function_s); their 1/r term carries the
  delta-function source, -(1/2) lap (c/r) = 2 pi c delta^3, so c = R_n(0).
  The radial Slater integrals T1..T4 use composite Gauss-Legendre quadrature (an estimate, checked by
  three node counts and by reproducing <1/r12> = 137/729 and 1481/6561 with the same routine).
"""

import pathlib
import sys

import numpy as np
import sympy as sp
from sympy import Rational as R, exp, log, sqrt

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hydrogenic_lo as h  # noqa: E402

r = sp.symbols("r", positive=True)


def _laplace(expr, beta):
    """Exact int_0^inf expr * exp(-beta r) dr for expr = sum of c r^k and c r^k ln r (k >= 0).

    int r^k e^(-beta r) = k!/beta^(k+1); int r^k ln r e^(-beta r) = k!/beta^(k+1) (H_k - gamma - ln beta).
    """
    lg = sp.Symbol("lg")
    e = sp.expand(sp.expand_log(sp.expand(expr), force=True)).subs(log(r), lg)
    total = 0
    for term in sp.Add.make_args(e):
        c, k = term.as_independent(r, lg)[0], None
        rest = term / c
        j = 1 if rest.has(lg) else 0
        rest = rest / lg**j
        k = sp.degree(rest, r) if rest != 1 else 0
        if sp.simplify(rest - r**k) != 0 or k < 0:
            raise ValueError(f"unexpected term {term}")
        base = sp.factorial(k) / beta ** (k + 1)
        total += c * base * ((sp.harmonic(k) - sp.EulerGamma - log(beta)) if j else 1)
    return sp.simplify(total)


def dl_function_s(n, Rn, eps):
    """Exact radial DL function U for (h - eps) U = (2 pi delta^3 - abar) Rn, s wave, U orthogonal to Rn.

    Reduction of order. For r > 0 the source is -abar Rn, proportional to the state itself. With
    W = r U and W1 = r Rn (a homogeneous solution), W = W1 v turns -(1/2) W'' - W/r - eps W = -abar W1
    into (W1^2 v')' = 2 abar W1^2. Decay at infinity fixes the constant (int_0^inf W1^2 = 1), so
    v' = -2 abar (int_r^inf W1^2) / W1^2, a rational function for hydrogenic s states; v follows by
    partial fractions. The free multiple of Rn is fixed by orthogonality. Verified exactly below: the
    radial equation for r > 0, the source term R_n(0)/r at the origin, and orthogonality.
    """
    Rn_r = Rn(r)
    R0 = Rn(sp.Integer(0))
    abar = R0**2 / 2  # 2 pi |phi(0)|^2 = 2 pi R(0)^2/(4 pi)
    beta = sp.Rational(2, n)
    P = sp.expand(sp.powsimp((r * Rn_r) ** 2 * exp(beta * r)))  # W1^2 = P(r) exp(-beta r)
    if P.has(exp):
        raise ValueError("W1^2 is not a polynomial times exp(-beta r)")
    # int_r^inf s^k e^(-beta s) ds = e^(-beta r) sum_j k!/j! r^j / beta^(k-j+1)
    tail = 0
    for k in range(sp.degree(P, r) + 1):
        pk = P.coeff(r, k)
        tail += pk * sum(sp.factorial(k) / sp.factorial(j) * r**j / beta ** (k - j + 1) for j in range(k + 1))
    vp = sp.cancel(-2 * abar * tail / P)
    v = sp.integrate(sp.apart(vp, r), r)
    c = sp.Symbol("c")
    lg = sp.Symbol("lg")
    rad = sp.expand(Rn_r * exp(r / n))  # Rn = rad(r) exp(-r/n), rad a polynomial
    # U = W1 v / r = rad v exp(-r/n); cancel the node poles of v against rad with ln r frozen
    upoly = sp.expand(sp.cancel(sp.expand(rad * v).subs(log(r), lg))).subs(lg, log(r)) + c * rad
    ortho = _laplace(sp.expand(upoly * rad * r**2), beta)
    upoly = sp.expand(upoly.subs(c, sp.solve(ortho, c)[0]))
    U = upoly * exp(-r / n)
    # checks (exact)
    res = sp.expand((-R(1, 2) * (sp.diff(U, r, 2) + 2 / r * sp.diff(U, r)) - U / r - eps * U + abar * Rn_r)
                    * exp(r / n))
    res = sp.expand(sp.expand_log(res, force=True))
    assert sp.simplify(res) == 0, res
    assert sp.simplify(_laplace(sp.expand(U * Rn_r * r**2 * exp(beta * r)), beta)) == 0
    assert sp.limit(sp.expand(U * r * exp(r / n)), r, 0) == R0
    return U, abar


def dl_function(n, l, Rn, eps, a):
    """Exact radial DL function U for (h_l - eps) U = (a - <a>_n) Rn, U orthogonal to Rn, a = a(r) smooth for r > 0.

    Same reduction of order as dl_function_s, now with a general source and angular momentum l:
    (W1^2 v')' = -2 (a - abar) W1^2, so v' = 2 (int_r^inf (a - abar) W1^2) / W1^2. It is regular at r = 0
    because int_0^inf (a - abar) W1^2 = 0 by the definition of abar = <a>_n. Requires (a - abar) W1^2 to be a
    polynomial times exp(-2r/n) (true for a = r^k with k >= -2l - 2). Verified exactly: the radial equation
    and orthogonality. Returns (U, abar).
    """
    Rn_r = Rn(r)
    beta = sp.Rational(2, n)
    P = sp.expand(sp.powsimp((r * Rn_r) ** 2 * exp(beta * r)))
    abar = _laplace(sp.expand(a * P), beta)
    S = sp.expand((a - abar) * P)
    if not S.is_polynomial(r):
        raise ValueError(f"(a - <a>) W1^2 is not a polynomial times exp: {S}")
    tail = 0
    for k in range(sp.degree(S, r) + 1):
        sk = S.coeff(r, k)
        tail += sk * sum(sp.factorial(k) / sp.factorial(j) * r**j / beta ** (k - j + 1) for j in range(k + 1))
    v = sp.integrate(sp.apart(sp.cancel(2 * tail / P), r), r)
    c, lg = sp.Symbol("c"), sp.Symbol("lg")
    rad = sp.expand(Rn_r * exp(r / n))
    upoly = sp.expand(sp.cancel(sp.expand(rad * v).subs(log(r), lg))).subs(lg, log(r)) + c * rad
    ortho = _laplace(sp.expand(upoly * rad * r**2), beta)
    upoly = sp.expand(upoly.subs(c, sp.solve(ortho, c)[0]))
    U = upoly * exp(-r / n)
    res = sp.expand((-R(1, 2) * (sp.diff(U, r, 2) + 2 / r * sp.diff(U, r)) + R(l * (l + 1), 2) / r**2 * U
                     - U / r - eps * U - (a - abar) * Rn_r) * exp(r / n))
    assert sp.simplify(sp.expand(sp.expand_log(res, force=True))) == 0, res
    assert sp.simplify(_laplace(sp.expand(U * Rn_r * r**2 * exp(beta * r)), beta)) == 0
    return U, abar


PANELS = [0.0, 0.25, 1.0, 2.5, 5.0, 10.0, 20.0, 35.0, 60.0]


def _gl(nodes):
    x, w = np.polynomial.legendre.leggauss(nodes)
    return (x + 1) / 2, w / 2


def _panel_nodes(edges, nodes):
    x, w = _gl(nodes)
    xs, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        xs.append(a + (b - a) * x)
        ws.append((b - a) * w)
    return np.concatenate(xs), np.concatenate(ws)


def slater(fa, fb, l, nodes=32):
    """int int fa(r1) fb(r2) r<^l / r>^(l+1) r1^2 r2^2 dr1 dr2 by composite Gauss-Legendre (an estimate).

    fa, fb are SymPy expressions in r (radial functions, possibly with 1/r and ln r). The r2 integral
    is split at r1; panels to r = 60 (every product decays at least as exp(-r)).
    """
    Fa = sp.lambdify(r, fa, "numpy")
    Fb = sp.lambdify(r, fb, "numpy")
    x1, w1 = _panel_nodes(PANELS, nodes)
    total = 0.0
    for a, wa in zip(x1, w1):
        edges = sorted(set([0.0, a] + [q for q in PANELS if q > a]))
        x2, w2 = _panel_nodes(edges, nodes)
        ker = np.where(x2 < a, x2**l / a ** (l + 1), a**l / x2 ** (l + 1))
        total += wa * Fa(a) * a**2 * np.sum(w2 * Fb(x2) * x2**2 * ker)
    return total


def delta1(state, nodes=32):
    """q1 = 1/Z coefficient of Q1 for state "S" (1s2s 3S) or "P" (1s2p 3P, M-averaged); returns (q1, (u_1s, u_b))."""
    u_a, _ = dl_function_s(1, h.R10, R(-1, 2))
    if state == "S":
        b = h.R20
        u_b, _ = dl_function_s(2, h.R20, R(-1, 8))
        lx, ang = 0, 1
    else:
        b = h.R21
        u_b = sp.Integer(0)
        lx, ang = 1, R(1, 3)
    A, Bf = h.R10(r), b(r)
    # radial parts; the 1/(4 pi) of each Y00 and the M average give the same factors as for 1/r12:
    # direct terms l = 0, exchange terms l = lx with angular factor ang (Gaunt, s-p: 1/3)
    T1 = slater(u_a * A, Bf * Bf, 0, nodes)
    T2 = slater(u_a * Bf, Bf * A, lx, nodes) * float(ang)
    T3 = slater(A * A, u_b * Bf, 0, nodes) if u_b != 0 else 0.0
    T4 = slater(A * Bf, u_b * A, lx, nodes) * float(ang) if u_b != 0 else 0.0
    q1 = -2 * (T1 - T2 + T3 - T4)
    return q1, (u_a, u_b)


def first_order_one_body(state, a, nodes=40):
    """1/Z coefficient of <a(r1) + a(r2)> (Z-scaled) for a smooth one-body a(r); u_2p is nonzero here."""
    u_a, _ = dl_function(1, 0, h.R10, R(-1, 2), a)
    if state == "S":
        b, (u_b, _), lx, ang = h.R20, dl_function(2, 0, h.R20, R(-1, 8), a), 0, 1.0
    else:
        b, (u_b, _), lx, ang = h.R21, dl_function(2, 1, h.R21, R(-1, 8), a), 1, 1 / 3
    A, Bf = h.R10(r), b(r)
    T1 = slater(u_a * A, Bf * Bf, 0, nodes)
    T2 = slater(u_a * Bf, Bf * A, lx, nodes) * ang
    T3 = slater(A * A, u_b * Bf, 0, nodes)
    T4 = slater(A * Bf, u_b * A, lx, nodes) * ang
    return -2 * (T1 - T2 + T3 - T4)


def main():
    print("H2: first-order 1/Z coefficient of Q1 = 4 pi <delta^3(r1)> by Dalgarno-Lewis (exploratory, D-003)")
    print("Exact DL functions (U(r) times exp(+r/n); the radial equation, the source R_n(0)/r and orthogonality")
    print("are verified exactly in dl_function_s):")
    u1s, ab1 = dl_function_s(1, h.R10, R(-1, 2))
    u2s, ab2 = dl_function_s(2, h.R20, R(-1, 8))
    print(f"  u_1s: {sp.sstr(sp.collect(sp.expand(u1s * exp(r)), r))}   (abar = {ab1})")
    print(f"  u_2s: {sp.sstr(sp.collect(sp.expand(u2s * exp(r / 2)), r))}   (abar = {ab2})")
    A, B, P = h.R10(r), h.R20(r), h.R21(r)
    jk_s = slater(A * A, B * B, 0) - slater(A * B, B * A, 0)
    jk_p = slater(A * A, P * P, 0) - slater(A * P, P * A, 1) / 3
    print(f"Quadrature check: <1/r12> = {jk_s:.14f} (exact 137/729 = {137 / 729:.14f}),"
          f" {jk_p:.14f} (exact 1481/6561 = {1481 / 6561:.14f})")
    print()
    print("delta_1 = q1/2 (1/Z coefficient of <delta(r1) + delta(r2)> in units Z^3/pi); estimate from composite")
    print("Gauss-Legendre with 24, 40 and 56 nodes per panel; u = |q1(56) - q1(40)|/2 is its quadrature uncertainty.")
    for st, label, drake, c172 in (("S", "2^3S", "-0.211484", "0.067317"), ("P", "2^3P", "-0.085951", "0.027359")):
        qs = [delta1(st, n)[0] for n in (24, 40, 56)]
        d1 = qs[-1] / 2
        u = abs(qs[-1] - qs[-2]) / 2
        print(f"  {label}: q1 = {qs[0]:.12f}, {qs[1]:.12f}, {qs[2]:.12f}")
        print(f"        delta_1 = {d1:.10f} (u = {u:.1e});  YPP23 line 562 (Drake 1988): {drake}")
        print(f"        c1^(7,2) = -delta_1/pi = {-d1 / np.pi:.10f};  YPP23 Table 2: {c172}")
    print()
    print("Other one-body operators, per electron: <a(r1)> = Z^k (a0 + a1/Z + ...), a1 = half the 1/Z coefficient")
    print("of <a(r1) + a(r2)>; p-wave DL functions are used here (u_2p is not zero). Same quadrature (estimate).")
    print("  a = 1/r (Q53): Hellmann-Feynman (dE/dZ = -<1/r1 + 1/r2>) gives a1 = -e1/2 exactly, e1 = <1/r12>_0.")
    for st, label, e1 in (("S", "2^3S", R(137, 729)), ("P", "2^3P", R(1481, 6561))):
        a1 = [first_order_one_body(st, 1 / r, n) / 2 for n in (40, 56)]
        print(f"    {label}: a1 = {a1[0]:.14f} (40 nodes), {a1[1]:.14f} (56);  -e1/2 = {sp.sstr(-e1 / 2)}"
              f" = {float(-e1 / 2):.14f}")
    print("  a = 1/r^2 (Q11): new; no independent check beyond the exact DL checks and the two lines above.")
    for st, label in (("S", "2^3S"), ("P", "2^3P")):
        a1 = [first_order_one_body(st, 1 / r**2, n) / 2 for n in (40, 56)]
        print(f"    {label}: a1 = {a1[0]:.12f} (40 nodes), {a1[1]:.12f} (56 nodes)")


if __name__ == "__main__":
    main()
