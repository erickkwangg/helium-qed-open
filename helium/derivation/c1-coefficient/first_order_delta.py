"""H2: first-order 1/Z correction of the contact density, delta_1, by exact Dalgarno-Lewis functions.

STATUS (run 1): WORK IN PROGRESS, not run to completion, no output committed. The 1s function is solved
and verified; the 2s function is not (NOTES.md section 6). Nothing here is a result yet.

Exploratory (D-003). Target: Q1 = 4 pi <delta^3(r1)> = Z^3 (q0 + q1/Z + ...). YPP23 (arXiv:2211.17062v1,
helike_ma7_4.tex lines 561-563, quoting Drake, Can. J. Phys. 66, 586 (1988)) gives the 1/Z coefficient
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
  The u_n are found exactly (SymPy) from the ansatz exp(-r/n)[R_n(0)/r + B ln r + polynomial]: the 1/r term
  carries the delta-function source, -(1/2) lap (c/r) = 2 pi c delta^3, so c = R_n(0).
  The radial Slater integrals T1..T4 are done in mpmath (tanh-sinh, 30 digits): an estimate, with the
  quadrature error checked by repeating at 40 digits.
"""

import pathlib
import sys

import mpmath as mp
import sympy as sp
from sympy import Rational as R, exp, log, sqrt

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import hydrogenic_lo as h  # noqa: E402

r = sp.symbols("r", positive=True)


def dl_function_s(n, Rn, eps):
    """Exact radial DL function U for (h - eps) U = (2 pi delta^3 - abar) Rn, s wave, U orthogonal to Rn.

    Ansatz U = exp(-r/n) [R_n(0)/r + B ln r + c0 + c1 r + ... + c4 r^4]. Works for 1s (run 1: solved and
    verified in a few seconds). For 2s this ansatz has no solution, and a larger one (ln r times a
    polynomial) made SymPy too slow; see NOTES.md section 6 for the planned method.
    """
    Rn_r = Rn(r)
    R0 = sp.limit(Rn_r, r, 0)
    abar = 2 * R0**2 / 4  # 2 pi |phi(0)|^2 = 2 pi R(0)^2/(4 pi)
    B = sp.Symbol("B")
    cs = sp.symbols("c0:5")
    poly = sum(c * r**k for k, c in enumerate(cs))
    U = exp(-r / n) * (R0 / r + B * log(r) + poly)
    lhs = -R(1, 2) * (sp.diff(U, r, 2) + 2 / r * sp.diff(U, r)) - U / r - eps * U
    res = sp.expand(sp.simplify((lhs + abar * Rn_r) * exp(r / n)))
    lg = sp.Symbol("lg")
    res = sp.expand(res.subs(log(r), lg))
    eqs = []
    for k in range(-3, 8):
        for j in (0, 1):
            eqs.append(sp.expand(res.coeff(lg, j) * r**3).coeff(r, k + 3))
    sol = sp.solve([e for e in eqs if e != 0], [B, *cs], dict=True)
    if not sol:
        raise RuntimeError(f"no DL solution for n = {n} with this ansatz")
    U = U.subs(sol[0])
    free = [c for c in (B, *cs) if U.has(c)]
    # remaining freedom = homogeneous solution (a multiple of Rn): fix by orthogonality
    if free:
        ortho = sp.integrate(sp.expand(U * Rn_r * r**2), (r, 0, sp.oo))
        s2 = sp.solve(ortho, free[0], dict=True)
        U = U.subs(s2[0])
        for c in free[1:]:
            U = U.subs(c, 0)
    # verify the ODE and orthogonality exactly
    chk = sp.simplify((-R(1, 2) * (sp.diff(U, r, 2) + 2 / r * sp.diff(U, r)) - U / r - eps * U + abar * Rn_r))
    assert chk == 0, chk
    assert sp.simplify(sp.integrate(sp.expand(U * Rn_r * r**2), (r, 0, sp.oo))) == 0
    assert sp.limit(U * r, r, 0) == R0
    return sp.simplify(U), abar


def slater(fa, fb, l, dps):
    """int int fa(r1) fb(r2) r<^l / r>^(l+1) r1^2 r2^2 dr1 dr2 by mpmath (fa, fb sympy in r)."""
    mp.mp.dps = dps
    Fa = sp.lambdify(r, fa * r**2, "mpmath")
    Fb = sp.lambdify(r, fb * r**2, "mpmath")

    def inner(x):
        lo = mp.quad(lambda y: Fb(y) * y**l, [0, x]) / x ** (l + 1)
        hi = mp.quad(lambda y: Fb(y) / y ** (l + 1), [x, mp.inf]) * x**l
        return Fa(x) * (lo + hi)

    return mp.quad(inner, [0, 1, 4, 12, mp.inf])


def delta1(state, dps=30):
    a = lambda v: h.R10(v)  # noqa: E731
    u_a, _ = dl_function_s(1, h.R10, R(-1, 2))
    if state == "S":
        b = h.R20
        u_b, _ = dl_function_s(2, h.R20, R(-1, 8))
        lx, ang = 0, 1
    else:
        b = h.R21
        u_b = sp.Integer(0)
        lx, ang = 1, R(1, 3)
    A, Bf = a(r), b(r)
    # radial parts; the 1/(4 pi) of each Y00 and the M average give the same factors as for 1/r12:
    # direct terms l = 0, exchange terms l = lx with angular factor ang (Gaunt, s-p: 1/3)
    T1 = slater(u_a * A, Bf * Bf, 0, dps)
    T2 = slater(u_a * Bf, Bf * A, lx, dps) * ang
    T3 = slater(A * A, u_b * Bf, 0, dps) if u_b != 0 else mp.mpf(0)
    T4 = slater(A * Bf, u_b * A, lx, dps) * ang if u_b != 0 else mp.mpf(0)
    q1 = -2 * (T1 - T2 + T3 - T4)
    return q1, (u_a, u_b)


if __name__ == "__main__":
    u1s, abar = dl_function_s(1, h.R10, R(-1, 2))
    print("H2 (work in progress): exact DL function of 1s for a = 2 pi delta^3(r), abar =", abar)
    print("u_1s(r) =", sp.sstr(u1s))
    print("2s and the Slater integrals T1-T4: next run (NOTES.md section 6).")
