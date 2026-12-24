"""W3c (blind checker), run 42: the large-k constant D of P_L2(k) for a P state, the state's own, by section 17's finite-part
route written for a vector state (NOTES.md section 55). Model states only: run 42 formed no helium number (NOTES.md section 0).

For Phi^j = r1^j V1 + r2^j V2 (he_2p_dj.state_functions' V; V1 = phi, V2 = -phi~ for pstate.py's states), summed over the
component j and the current's index i (the rank-2 tensors of he_2p_dj.py):

    D(Phi) = FP sum_ij <a^ij|(H - E)|c^ij> / N + 2 gamma C(Phi),   gamma = gamma_E - (3/2) ln 2,   N = sum_j <Phi^j|Phi^j>,
    a^ij = -D^i Phi^j = -1/2 (grad1^i lap1 + grad2^i lap2) Phi^j + 1/2 B^ik v^kj,   v^kj = grad^k Phi^j,   c = -v,
    w^ij = (H - E) c^ij = -grad^i R^j + Z (r1^i / r1^3 + r2^i / r2^3) Phi^j,   R^j = (H - E) Phi^j,
    C(Phi) = 2 pi Z [Int r2^2 (d1 V2)^2 |_(r1 = 0) d3r2 + Int r1^2 (d2 V1)^2 |_(r2 = 0) d3r1] / N,

E = <H>, FP the finite part of the integral over r1 > eps and r2 > eps (1/eps and ln eps terms dropped), as in
he_own_d.py, whose quadrature (closed angular average, Gauss-Legendre in (r1, r2), the nuclear 1/r1^2 and 1/r1 parts
subtracted exactly) is used unchanged on the contracted scalar. A^ij B^ij needs only r_a . r_b in {r1^2, d, r2^2}.

Why the 2³S form carries over (argued, as sections 16 and 17 argued it; checked below only through the coefficients and on
the model rows): the formal 1/k expansion of k (E - H - k)^-1 makes sum_ij <a|(H - E)|c> the 1/k coefficient for any state;
its divergences at a nucleus come from the s wave of the electron there, whose slope is d1 V2 at r1 = 0 (the p wave
r1^j V1 is smooth, and the r1-linear part of r2^j V2 through r = r2 - r2^.r1 is p wave), so the 1/eps and ln eps
coefficients, and the universal constant gamma that the one Coulomb exchange adds with the ln eps term, are those of
section 16 with g^2 -> |slope|^2 summed over j; s-p cross terms vanish in the angular average at this order. So
C(Phi) = C_2 (1 + rho) with section 52's rho, and B(Phi) = B_2 (1 + rho) as run 40 found on the model rows.

Checks (`checks`, tests/test_w3c_2p_own_d.py):
  (X) the tensors pointwise against Cartesian derivatives (SymPy, 40 digits) at random points, on a state with an r12 factor:
      the four contractions a.w, a.v, Phi.R, Phi.Phi; this checks the tensor algebra, the Breit term and the commutator form
      of w (SymPy applies H - E to c directly);
  (A) A_2 = sum <a|v>/N against he_2p_dj's route (-d_entry of the state's own grad tensor / N, by parts, exact integrals);
  (C) the integrals of the singular coefficients against -4 pi S and 4 pi Z S, S = sum |slope|^2 (the 1/eps of the
      kinetic part, which sets B, and the ln eps of V a.c, which sets C), and C(Phi) against he_2p_b2's C_2 (1 + rho);
  (R) <Phi|R>/N = 0 (E = <H>), and the halves r1 < r2 and r2 < r1 of every integral agree;
  (S) the whole route, exactly: the non-interacting 1s(Z) 2p(Z) determinant (no e-e term, no Breit part, an eigenstate of
      H0), whose P_L2 is the one-electron P_L2 of 1s and of 2p with the two Pauli-blocked transitions removed, so that
      D(Phi) = D(1s) + D(2p) + a Pauli term; D(1s) from hyd_own_d.py (run 8), the rest from one-electron integrals in SymPy.
Then the model states of run 40 (he_2p_prod_b.py): D(Phi), and run 40's stored rows (and run 42's omega 6 trial of the
control state, he_2p_own_d_rows_output.txt, made by he_2p_prod_b.rows) read with it,
D_eff(k) - D(Phi) = k (k P - A_2 - B/sqrt k) - C ln k - D(Phi), which must fall like k^(-1/2) where the basis follows P_L2.
Everything here is an estimate (double-precision quadrature, finite ladders); nothing is proved. No helium number.

Run:  python helium/checks/w3c/he_2p_own_d.py            (checks and the model states; output he_2p_own_d_output.txt)
"""
import math
import os
import random
import re
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import he_pl2 as P  # noqa: E402
import he_own_d as OD  # noqa: E402
from he_d2 import fprod  # noqa: E402
from pe import mul  # noqa: E402

Q = flint.fmpq
fm = OD.fm
KEYS = ((1, 1), (1, 2), (2, 1), (2, 2))
R11 = {(2, 0, 0): Q(1)}
R22 = {(0, 2, 0): Q(1)}
XX = {(1, 1): R11, (1, 2): P.DOT, (2, 1): P.DOT, (2, 2): R22}          # r_a . r_b
XX2 = {(a, b, c, d): mul(XX[(a, c)], XX[(b, d)]) for (a, b) in KEYS for (c, d) in KEYS}
RX = {1: P.P1, 2: P.P2}                                                 # r . r1 = r1^2 - d, r . r2 = d - r2^2


# ---------------------------------------------------------------------------------------------------------------------
# vectors {1: f, 2: f} = r1^j f1 + r2^j f2 and tensors {0: f, (a, b): f} = delta^ij f0 + sum_ab r_a^i r_b^j f_ab

def vadd(V, W, c=1):
    return {b: P.clean(P.fadd(V[b], W[b], c)) for b in (1, 2)}


def vscale(V, c):
    return {b: P.fscale(V[b], c) for b in (1, 2)}


def tadd(T, U, c=1):
    return {k: P.clean(P.fadd(T.get(k, {}), U.get(k, {}), c)) for k in (0,) + KEYS}


def tscale(T, c):
    return {k: P.fscale(v, c) for k, v in T.items()}


def vgrad(V, e):
    """grad_e^i V^j (e = 1, 2): delta^ij V_e + sum_b r_b^j grad_e^i V_b (the first index is the derivative's)."""
    gr = OD.grad1 if e == 1 else OD.grad2
    T = {0: V[e]}
    for b in (1, 2):
        al, be = gr(V[b])
        T[(1, b)] = al
        T[(2, b)] = be
    return T


def vlap(V, e):
    """lap_e V^j = sum_b r_b^j lap_e V_b + 2 grad_e^j V_e."""
    lap = P.lap1 if e == 1 else OD.lap2
    g = (OD.grad1 if e == 1 else OD.grad2)(V[e])
    return {b: P.clean(P.fadd(P.clean(lap(V[b])), g[b - 1], 2)) for b in (1, 2)}


def breit(T):
    """B^ik T^kj = T^ij / r + r^i sigma^j / r^3, sigma^j = r^k T^kj = r^j T0 + sum_ab (r . r_a) r_b^j T_ab, r = r1 - r2."""
    sig = {1: P.fadd(T[0], P.fadd(P.fmulmono(T[(1, 1)], RX[1]), P.fmulmono(T[(2, 1)], RX[2]))),
           2: P.fadd(P.fscale(T[0], -1), P.fadd(P.fmulmono(T[(1, 2)], RX[1]), P.fmulmono(T[(2, 2)], RX[2])))}
    out = {k: fm(v, 0, 0, -1) for k, v in T.items()}
    for b in (1, 2):
        s3 = fm(sig[b], 0, 0, -3)
        out[(1, b)] = P.fadd(out[(1, b)], s3)
        out[(2, b)] = P.fadd(out[(2, b)], s3, -1)
    return {k: P.clean(v) for k, v in out.items()}


def vdot(V, W):
    """sum_j V^j W^j as a function."""
    out = {}
    for a in (1, 2):
        for b in (1, 2):
            out = P.fadd(out, P.fmulmono(fprod(V[a], W[b]), XX[(a, b)]))
    return P.clean(out)


def tdot(T, U):
    """sum_ij T^ij U^ij = 3 T0 U0 + T0 sum (r_c . r_d) U_cd + U0 sum (r_a . r_b) T_ab + sum (r_a . r_c)(r_b . r_d) T_ab U_cd."""
    out = P.fscale(fprod(T[0], U[0]), 3)
    for k in KEYS:
        out = P.fadd(out, P.fmulmono(P.fadd(fprod(T[0], U[k]), fprod(U[0], T[k])), XX[k]))
    for (a, b) in KEYS:
        for (c, d) in KEYS:
            if T[(a, b)] and U[(c, d)]:
                out = P.fadd(out, P.fmulmono(fprod(T[(a, b)], U[(c, d)]), XX2[(a, b, c, d)]))
    return P.clean(out)


def _q(E):
    if isinstance(E, type(Q(1))):
        return E
    fr = Fraction(E) if not isinstance(E, Fraction) else E
    return Q(fr.numerator, fr.denominator)


def tensors(V, E, Z, ee=True, breit_on=True):
    """a, v, w (tensors) and R (vector) for Phi^j = r1^j V1 + r2^j V2 (not necessarily an eigenstate; E as given)."""
    Eq = _q(E)
    L1, L2 = vlap(V, 1), vlap(V, 2)
    v = tadd(vgrad(V, 1), vgrad(V, 2))
    a = tscale(tadd(vgrad(L1, 1), vgrad(L2, 2)), Q(-1, 2))
    if breit_on:
        a = tadd(a, breit(v), Q(1, 2))
    R = vscale(vadd(L1, L2), Q(-1, 2))
    R = vadd(R, {b: fm(V[b], -1, 0, 0) for b in (1, 2)}, -Z)
    R = vadd(R, {b: fm(V[b], 0, -1, 0) for b in (1, 2)}, -Z)
    if ee:
        R = vadd(R, {b: fm(V[b], 0, 0, -1) for b in (1, 2)})
    R = vadd(R, V, -Eq)
    w = tscale(tadd(vgrad(R, 1), vgrad(R, 2)), -1)
    nuc = {0: {}, (1, 1): fm(V[1], -3, 0, 0), (1, 2): fm(V[2], -3, 0, 0), (2, 1): fm(V[1], 0, -3, 0),
           (2, 2): fm(V[2], 0, -3, 0)}
    w = tadd(w, nuc, Z)
    return a, v, w, R


def slope_sq(V):
    """Int r2^2 (d1 V2)^2 at r1 = 0 d3r2 + Int r1^2 (d2 V1)^2 at r2 = 0 d3r1 (the s-wave slopes at the two nuclei, squared
    and summed over j), as an exact rational times pi (returned as a float of the full integral)."""
    def at0(f, first):
        out = {}
        for (fa, fb), m in f.items():
            for (p, q, s), v in m.items():
                if v == 0:
                    continue
                own, other = (p, q) if first else (q, p)
                if own < 0:
                    raise ValueError("slope singular at the nucleus")
                if own == 0:
                    key = (other + s, fb if first else fa)
                    out[key] = out.get(key, Q(0)) + v
        return out
    tot = Q(0)
    for g in (at0(P.fd1(V[2]), True), at0(P.fd2(V[1]), False)):
        for (n1, b1), c1 in g.items():
            for (n2, b2), c2 in g.items():
                n = n1 + n2 + 4
                tot += c1 * c2 * Q(math.factorial(n)) / (b1 + b2) ** (n + 1)
    return tot


def d_own_p(V, E, Z=2, ee=True, breit_on=True, verbose=True, **kw):
    """D(Phi) and its checks (a dict of floats)."""
    t0 = time.time()
    a, v, w, R = tensors(V, E, Z, ee=ee, breit_on=breit_on)
    S_aw, S_av = tdot(a, w), tdot(a, v)
    t1 = time.time()
    N, _, _, hN = OD.fp_integral(vdot(V, V), **kw)
    psiR = OD.fp_integral(vdot(V, R), **kw)[0]
    av, _, _, hav = OD.fp_integral(S_av, **kw)
    fp, ic2, ic1, halves = OD.fp_integral(S_aw, **kw)
    ssq = slope_sq(V)
    gg = 4 * math.pi * float(ssq)
    C = 2 * math.pi * Z * gg / N
    D = fp / N + 2 * OD.GAMMA * C
    out = {"N": N, "psiR/N": psiR / N, "A2": av / N, "FP/N": fp / N, "C": C, "D": D,
           "c2 check": ic2 / (-4 * math.pi * gg) - 1 if gg else ic2, "c1 check": ic1 / (4 * math.pi * Z * gg) - 1 if gg else ic1,
           "halves FP": halves, "halves A2": hav, "halves N": hN, "slope_sq/pi": ssq,
           "monomials": sum(len(m) for m in S_aw.values()), "build s": t1 - t0, "quad s": time.time() - t1}
    if verbose:
        for k_, v_ in out.items():
            print(f"    {k_:12s} {v_}", flush=True)
    return out


# ---------------------------------------------------------------------------------------------------------------------
# (X) the tensors pointwise against Cartesian derivatives

def eval_fn(f, r1, r2, r):
    tot = mp.mpf(0)
    for (A, B), m in f.items():
        ex = mp.exp(-P._mpf(A) * r1 - P._mpf(B) * r2)
        for (p, q, s), v in m.items():
            tot += P._mpf(v) * r1 ** p * r2 ** q * r ** s * ex
    return tot


def cartesian_check(prims, E, Z=2, points=2, seed=1, dps=40):
    """prims: [(i, j, k, A, B, x)] for Phi^j = sum x [r1^j r1^i r2^j' r^k e^(-A r1 - B r2) - (1 <-> 2)] (pstate's form, the
    swapped term with r2^j). Returns the largest relative difference of a.w, a.v, Phi.R, Phi.Phi at random points."""
    import sympy as sp
    X1 = sp.symbols("x1 y1 z1", real=True)
    X2 = sp.symbols("x2 y2 z2", real=True)
    r1 = sp.sqrt(sum(c ** 2 for c in X1))
    r2 = sp.sqrt(sum(c ** 2 for c in X2))
    r = sp.sqrt(sum((c - d) ** 2 for c, d in zip(X1, X2)))
    Ef = Fraction(E)
    Es = sp.Rational(Ef.numerator, Ef.denominator)
    phi = sum(sp.Rational(str(x)) * r1 ** i * r2 ** j * r ** k * sp.exp(-sp.Rational(str(A)) * r1 - sp.Rational(str(B)) * r2)
              for i, j, k, A, B, x in prims)
    phit = phi.subs({**{c: sp.Symbol("t" + str(n)) for n, c in enumerate(X1)}}, simultaneous=True)
    phit = phit.subs({c: d for c, d in zip(X2, X1)}, simultaneous=True)
    phit = phit.subs({sp.Symbol("t" + str(n)): d for n, d in enumerate(X2)}, simultaneous=True)
    Phi = [X1[j] * phi - X2[j] * phit for j in range(3)]

    def lap(f, X):
        return sum(sp.diff(f, c, 2) for c in X)
    V = -Z / r1 - Z / r2 + 1 / r
    rv = [X1[i] - X2[i] for i in range(3)]
    v = [[sp.diff(Phi[j], X1[i]) + sp.diff(Phi[j], X2[i]) for j in range(3)] for i in range(3)]
    L1 = [lap(Phi[j], X1) for j in range(3)]
    L2 = [lap(Phi[j], X2) for j in range(3)]
    a = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            kin = -sp.Rational(1, 2) * (sp.diff(L1[j], X1[i]) + sp.diff(L2[j], X2[i]))
            br = sum(((1 if i == k else 0) / r + rv[i] * rv[k] / r ** 3) * v[k][j] for k in range(3)) / 2
            a[i][j] = kin + br
    Rj = [-(L1[j] + L2[j]) / 2 + (V - Es) * Phi[j] for j in range(3)]
    c = [[-v[i][j] for j in range(3)] for i in range(3)]
    w = [[-(lap(c[i][j], X1) + lap(c[i][j], X2)) / 2 + (V - Es) * c[i][j] for j in range(3)] for i in range(3)]
    exprs = {"a.w": sum(a[i][j] * w[i][j] for i in range(3) for j in range(3)),
             "a.v": sum(a[i][j] * v[i][j] for i in range(3) for j in range(3)),
             "Phi.R": sum(Phi[j] * Rj[j] for j in range(3)), "Phi.Phi": sum(Phi[j] ** 2 for j in range(3))}
    # the same from the function dicts
    from solver import Primitive
    import he_2p_dj as dj
    pb = [Primitive(i, j, k, _q(Fraction(str(A))), _q(Fraction(str(B)))) for i, j, k, A, B, _ in prims]
    xs = [_q(Fraction(str(x))) for *_, x in prims]
    _, _, Vd = dj.state_functions(pb, xs)
    at, vt, wt, Rt = tensors(Vd, _q(Ef), Z)
    funcs = {"a.w": tdot(at, wt), "a.v": tdot(at, vt), "Phi.R": vdot(Vd, Rt), "Phi.Phi": vdot(Vd, Vd)}
    rnd = random.Random(seed)
    worst = {k: 0.0 for k in exprs}
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        for _ in range(points):
            pt1 = [sp.Rational(rnd.randint(-900, 900), 1000) for _ in range(3)]
            pt2 = [sp.Rational(rnd.randint(-900, 900), 1000) for _ in range(3)]
            subs = dict(zip(X1 + X2, pt1 + pt2))
            rr1 = mp.sqrt(sum(mp.mpf(int(p.p)) / int(p.q) * mp.mpf(int(p.p)) / int(p.q) for p in pt1))
            rr2 = mp.sqrt(sum(mp.mpf(int(p.p)) / int(p.q) * mp.mpf(int(p.p)) / int(p.q) for p in pt2))
            rr = mp.sqrt(sum((mp.mpf(int(p.p)) / int(p.q) - mp.mpf(int(q.p)) / int(q.q)) ** 2 for p, q in zip(pt1, pt2)))
            for k, ex in exprs.items():
                ref = mp.mpf(str(sp.N(ex.subs(subs), dps + 5)))
                got = eval_fn(funcs[k], rr1, rr2, rr)
                worst[k] = max(worst[k], float(abs(got - ref) / abs(ref)))
    finally:
        mp.mp.dps = old
    return worst


# ---------------------------------------------------------------------------------------------------------------------
# (S) an exact check of the whole route: the non-interacting 1s2p state, against one-electron parts and Pauli blocking

def _one_e():
    import sympy as sp
    X = sp.symbols("x y z", real=True)
    R = sp.Symbol("R", positive=True)

    def d(f, v):
        """d/dv of {beta: poly(x, y, z, R)} meaning sum poly e^(-beta R)."""
        return {b: sp.expand(sp.diff(Pp, v) + (v / R) * (sp.diff(Pp, R) - b * Pp)) for b, Pp in f.items()}

    def add(f, g, c=1):
        out = dict(f)
        for b, Pp in g.items():
            out[b] = sp.expand(out.get(b, 0) + c * Pp)
        return out

    def lap(f):
        out = {}
        for v in X:
            out = add(out, d(d(f, v), v))
        return out

    def prod(f, g):
        out = {}
        for b1, P1_ in f.items():
            for b2, P2_ in g.items():
                out[b1 + b2] = sp.expand(out.get(b1 + b2, 0) + P1_ * P2_)
        return out

    def dfac(n):
        return sp.factorial2(n) if n > 0 else 1

    def integral(f):
        """Int f d3r, exactly: angular averages of x^a y^b z^c in closed form, then Gamma functions; each monomial must
        converge on its own (asserted)."""
        tot = 0
        for b, Pp in f.items():
            for term in sp.Add.make_args(sp.expand(Pp)):
                pw = term.as_powers_dict()
                ea, eb, ec, n = (int(pw.get(s, 0)) for s in X + (R,))
                coef = term / (X[0] ** ea * X[1] ** eb * X[2] ** ec * R ** n)
                assert not coef.free_symbols, term
                if ea % 2 or eb % 2 or ec % 2:
                    continue
                ang = 4 * sp.pi * dfac(ea - 1) * dfac(eb - 1) * dfac(ec - 1) / dfac(ea + eb + ec + 1)
                m = n + ea + eb + ec + 2
                assert m > -1, term
                tot += coef * ang * sp.gamma(m + 1) / b ** (m + 1)
        return sp.nsimplify(sp.simplify(tot))
    return X, R, d, add, lap, prod, integral


def noninteracting_check(Z=2):
    """Phi^j = r1^j e^(-Z r1/2 - Z r2) - (1 <-> 2), the 1s(Z) 2p(Z) determinant, with no electron-electron term and no Breit
    part, E = -Z^2/2 - Z^2/8 (an eigenstate of H0). Its P_L2 is a sum of one-electron parts with the two Pauli-blocked
    transitions removed (second quantization: sum over occupied s, unoccupied r of alpha_rs gamma_rs / (eps_s - eps_r - k)),
    so its D is D(1s) + D(2p) - (Delta/3) sum_ij [alpha^i_(p_j s) gamma^i_(p_j s) - alpha^i_(s p_j) gamma^i_(s p_j)]
    (normalized orbitals, Delta = eps_2p - eps_1s), with alpha = -1/2 grad lap and gamma = -grad (a = alpha Phi, c = gamma Phi):
    D(1s) from hyd_own_d.py (run 8, exact), D(2p) = sum_ij <alpha^i p_j|(h - eps)|gamma^i p_j> / sum_j <p_j|p_j> (finite: no
    s wave at the nucleus) and the four matrix elements, all exact in SymPy here. Returns (two-electron D, prediction, parts)."""
    import sympy as sp
    import hyd_own_d as H
    X, R, d, add, lap, prod, integral = _one_e()
    Zs = sp.Integer(Z)
    s = {Zs: sp.Integer(1)}
    p = [{Zs / 2: X[j]} for j in range(3)]
    eps_s, eps_p = -Zs ** 2 / 2, -Zs ** 2 / 8

    def alpha(f, i):
        return {b: -Pp / 2 for b, Pp in d(lap(f), X[i]).items()}

    def gamma(f, i):
        return {b: -Pp for b, Pp in d(f, X[i]).items()}

    def h_minus(f, eps):
        out = {b: -Pp / 2 for b, Pp in lap(f).items()}
        return add(out, {b: (-Zs / R - eps) * Pp for b, Pp in f.items()})
    n_s = integral(prod(s, s))
    n_p = integral(prod(p[0], p[0]))
    d2p = sum(integral(prod(alpha(p[j], i), h_minus(gamma(p[j], i), eps_p))) for i in range(3) for j in range(3)) / (3 * n_p)
    pauli = 0
    for i in range(3):
        for j in range(3):
            a_ps = integral(prod(p[j], alpha(s, i)))
            g_ps = integral(prod(p[j], gamma(s, i)))
            a_sp = integral(prod(s, alpha(p[j], i)))
            g_sp = integral(prod(s, gamma(p[j], i)))
            pauli += a_ps * g_ps - a_sp * g_sp
    pauli = sp.nsimplify(-(eps_p - eps_s) * pauli / (3 * n_s * n_p))
    d1s = H.d_own([1], [Zs], Zs)
    pred = sp.N(d1s + d2p + pauli, 30)
    pb, x, V, _ = model_state((f"{Fraction(Z, 2)}:{Z}:1",))
    out = d_own_p(V, Fraction(-5 * Z * Z, 8), Z, ee=False, breit_on=False, verbose=False)
    return out, pred, dict(d1s=sp.N(d1s, 20), d2p=sp.simplify(d2p), pauli=pauli)


# ---------------------------------------------------------------------------------------------------------------------
# the model states of run 40 (he_2p_prod_b.py)

MODEL = [("3/5:2:1",), ("3/5:3/2:1",), ("3/5:5/2:1",), ("3/5:3/2:1", "2:5/2:20"), ("3/5:3/2:1", "2:5/2:10")]


def model_state(terms):
    import he_2p_prod_b as pr
    import he_2p_dj as dj
    pb, x = pr.terms_state(pr.parse_terms(",".join(terms)))
    _, _, V = dj.state_functions(pb, x)
    return pb, x, V, pr.energy(pb, x)


def a2_dj(pb, x):
    """A_2 by he_2p_dj's route: -d_entry(grad Phi)/N (kinetic part by parts, exact integrals; he_2p_prod_b.rows' A_2)."""
    import he_2p_dj as dj
    import he_2p_b2 as b2
    mp.mp.dps = P.DPS
    dj.set_state(pb, x)
    T, _, _ = dj.state_functions(pb, x)
    return -dj.d_entry(T) / P._mpf(b2.norm_n(pb, x))


ROWS_FILES = (os.path.join(HERE, "he_2p_prod_b_output.txt"), os.path.join(HERE, "he_2p_own_d_rows_output.txt"))


def stored_rows(paths=ROWS_FILES):
    """Run 40's trials and run 42's (if its file exists): [{cmd, terms, rows {k: kP}, A2, B2, C2}] (he_2p_prod_b.reread's
    parsing)."""
    blocks = []
    lines = []
    for path in paths:
        if os.path.exists(path):
            lines += open(path, encoding="utf-8").read().split("\n")
    for line in lines:
        if line.startswith("# python") and "guard" not in line:
            cmd = line.split("he_2p_prod_b.py ")[1].split("   (")[0]
            t = cmd.split()
            terms = tuple(t[1].split(",")) if t[0] == "terms" else (f"{t[0]}:{t[1]}:1",)
            blocks.append(dict(cmd=cmd, terms=terms, rows={}))
            continue
        if not blocks:
            continue
        o = blocks[-1]
        m = re.search(r"B_2 = ([-\d.e]+), C_2 = ([-\d.e]+);.*A_2 = -<delta_j \. P>/N = ([-\d.e]+)", line)
        if m:
            o["B2"], o["C2"], o["A2"] = (mp.mpf(v) for v in m.groups())
        m = re.match(r"\s+k =\s+(\d+): k P_L2 = \[([-\d.e]+) ", line)
        if m:
            o["rows"][m.group(1)] = mp.mpf(m.group(2))
    return blocks


def read_rows(res):
    """Run 40's rows with each state's own A_2, B = B_2 (1 + rho), C = C(Phi) and D(Phi): the remainder
    y(k) = sqrt(k) [D_eff(k) - D(Phi)] (the next terms, E + F ln k on a basis that follows P_L2), and fits of D_eff on three
    k at a time with D free, D_eff = D + (E + F ln k)/sqrt k, against D(Phi)."""
    import he_2p_b2 as b2
    for o in stored_rows():
        r = res[o["terms"]]
        co = r["co"]
        B = co["B2"] * (1 + co["rho_m"])
        C = mp.mpf(r["out"]["C"])
        D = mp.mpf(r["out"]["D"])
        names = list(o["rows"])
        de = {n: mp.mpf(n) * (o["rows"][n] - o["A2"] - B / mp.sqrt(mp.mpf(n))) - C * mp.log(mp.mpf(n)) for n in names}
        print(f"  [{o['cmd']}]  D(Phi) = {mp.nstr(D, 8)}")
        print("    k:                    " + "".join(f"{n:>10s}" for n in names))
        print("    D_eff(k):             " + "".join(f"{mp.nstr(de[n], 6):>10s}" for n in names))
        print("    D_eff - D(Phi):       " + "".join(f"{mp.nstr(de[n] - D, 5):>10s}" for n in names))
        print("    sqrt k (D_eff - D):   " + "".join(f"{mp.nstr(mp.sqrt(mp.mpf(n)) * (de[n] - D), 5):>10s}" for n in names))
        fits = []
        for lo in range(len(names) - 2):
            sel = names[lo:lo + 3]
            A = mp.matrix([[1, 1 / mp.sqrt(mp.mpf(n)), mp.log(mp.mpf(n)) / mp.sqrt(mp.mpf(n))] for n in sel])
            y = mp.matrix([de[n] for n in sel])
            sol = mp.lu_solve(A, y)
            fits.append((sel, sol[0]))
        print("    D from D + (E + F ln k)/sqrt k on three k: "
              + ", ".join(f"{s[0]}-{s[-1]}: {mp.nstr(d, 6)}" for s, d in fits))


HEADER = """W3c run 42: a P state's own large-k constant D of P_L2 (he_2p_own_d.py, NOTES.md section 55). Model states only: run 42
formed no helium number (NOTES.md section 0). D(Phi) = FP sum_ij <a^ij|(H - E)|c^ij>/N + 2 gamma C(Phi), gamma = gamma_E -
(3/2) ln 2 (run 8's one-electron constant, carried over as for 2³S); the integral by he_own_d.py's closed angular average and
Gauss-Legendre in (r1, r2), the nuclear 1/r1^2 and 1/r1 parts subtracted exactly (its default grid). Estimates (double
precision); no integral over k, no QED number.
Made by  python helium/checks/w3c/he_2p_own_d.py
"""


def main():
    import he_2p_b2 as b2
    print(HEADER, flush=True)
    t0 = time.time()
    st = [(0, 0, 0, "3/5", "2", "1"), (0, 0, 1, "2", "5/2", "1/3")]
    Ex = Fraction(-2)
    print("(X) the tensors against Cartesian derivatives (SymPy at 40 digits), state r1^j e^(-3/5 r1 - 2 r2) + (1/3) r1^j r e^(-2 r1"
          " - 5/2 r2) - (1 <-> 2), E = -2, two random points: largest relative difference of", flush=True)
    worst = cartesian_check(st, Ex)
    print("    " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()) + f"  ({time.time() - t0:.0f} s)", flush=True)
    print("(S) the non-interacting 1s(Z) 2p(Z) state (no e-e term, no Breit part, E = -5Z^2/8): this file's D against D(1s) + D(2p)"
          " + the Pauli term from one-electron integrals (SymPy, exact; D(1s) from hyd_own_d.py):", flush=True)
    for Zc in (1, 2):
        out, pred, parts = noninteracting_check(Zc)
        print(f"    Z = {Zc}: D(Phi) = {out['D']:.12f}, one-electron route {mp.nstr(mp.mpf(str(pred)), 16)} (D(1s) "
              f"{parts['d1s']:.12f}, D(2p) = {parts['d2p']}, Pauli term {parts['pauli']}): difference "
              f"{out['D'] - float(pred):.1e}; <Phi|R>/N {out['psiR/N']:.1e}, singular coefficients {out['c2 check']:.1e}, "
              f"{out['c1 check']:.1e}", flush=True)
    print("    (the Pauli term vanishes identically: alpha and gamma are antisymmetric, so alpha_sp gamma_sp = alpha_ps gamma_ps; it"
          " moves A_2 only)", flush=True)
    res = {}
    for terms in MODEL:
        pb, x, V, E = model_state(terms)
        co = b2.constants(pb, x)
        print(f"model state {','.join(terms)} (run 40): E = <H> = {mp.nstr(P._mpf(E), 15)}, rho = {mp.nstr(co['rho_m'], 10)}",
              flush=True)
        out = d_own_p(V, E, 2, verbose=False)
        a2r = a2_dj(pb, x)
        cref = co["C2"] * (1 + co["rho_m"])
        print(f"    N = {out['N']:.12f} (he_2p_b2: pi^2 times {mp.nstr(P._mpf(co['N']), 12)} = "
              f"{float(P._mpf(co['N'])) * math.pi ** 2:.12f});  <Phi|R>/N = {out['psiR/N']:.1e}")
        print(f"    (A) A_2 = {out['A2']:.12f}, he_2p_dj's route {mp.nstr(a2r, 13)}: difference {out['A2'] - float(a2r):.1e}")
        print(f"    (C) C(Phi) = {out['C']:.12f}, C_2 (1 + rho) = {mp.nstr(cref, 13)}: difference {out['C'] - float(cref):.1e};"
              f" singular coefficients: c2 {out['c2 check']:.1e}, c1 {out['c1 check']:.1e}")
        print(f"    (R) halves of FP: {out['halves FP'][0]:.10f}, {out['halves FP'][1]:.10f}; of A_2 N: {out['halves A2'][0]:.10f}, "
              f"{out['halves A2'][1]:.10f}")
        print(f"    FP/N = {out['FP/N']:.10f}, 2 gamma C = {2 * OD.GAMMA * out['C']:.10f}:  D(Phi) = {out['D']:.8f}   "
              f"({out['monomials']} monomials; build {out['build s']:.1f} s, quadrature {out['quad s']:.1f} s)", flush=True)
        res[terms] = dict(out=out, co=co)
    print()
    print("Run 40's stored rows (he_2p_prod_b_output.txt; run 42's omega 6 trial in he_2p_own_d_rows_output.txt) read with each")
    print("state's own constants: A_2 as stored, B = B_2 (1 + rho),")
    print("C = C(Phi), D = D(Phi) (this file); D_eff(k) = k (k P - A_2 - B/sqrt k) - C ln k.")
    read_rows(res)
    print(f"({time.time() - t0:.0f} s in all)")
    return res


if __name__ == "__main__":
    main()
