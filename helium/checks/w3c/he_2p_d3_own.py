"""W3c (blind checker), run 64: a P state's own large-k constants A3, B3, C3, D3 of P_L3 by finite parts, section 30's
route written for a vector state in Cartesian tensors (NOTES.md section 77). Run 64 was blind to the lead (section 0).
Every number is an estimate (exact algebra, then a double-precision quadrature on a finite trial function); nothing is
proved. No integral over k and no value of E_L3; no QED number.

For Phi^m = r1^m V1 + r2^m V2 (he_2p_dj.state_functions' V), summed over every Cartesian index and divided by
N = sum_m <Phi^m|Phi^m> (the average over M of a P state's scalar pairings), with the phases -i of p dropped (they cancel):

    X^ijm = (sum_a r_a^j d_a^i Phi^m)^(2 in ij)                    T+ Phi (he_pl3.py's T+, symmetric traceless in ij),
    Y^jm  = sum_a [2 r_a^2 d_a^j Phi^m - r_a^j (r_a . d_a) Phi^m]   W+ Phi,     v^jm = sum_a d_a^j Phi^m   P Phi,
    a_X = (E - H) X, a_Y = (E - H) Y, a_v = (E - H) v,   H = -(lap1 + lap2)/2 - Z/r1 - Z/r2 + lam/r on every component,

and, as for 2³S (he_d3_own.py; P_L3 = G3 k + F3 + R(k)/10, R = 3 <a_X|G|a_X> - 2 <a_Y|G|a_v>, G = (E - H - k)^-1):

    A3 = -(3 ||a_X||^2 - 2 <a_Y|a_v>) / (10 N)                    (convergent),
    D3 = (1/10) FP [3 <a_X|(H - E) a_X> - 2 <(H - E) a_Y|a_v>] / N + kappa_X Lam_X + kappa_Y Lam_Y,
    B3 = CB_X P1_X + CB_Y P1_Y,   C3 = -(Lam_X + Lam_Y)/2,

P1 the 1/eps and Lam the ln eps coefficients of the normalized pairings (X: the T part, Y: the W part), FP over r1 > eps
and r2 > eps (he_d3_own.fp_integral, unchanged), and the per-part constants of section 30 (hyd_s_pl3_parts.py:
kappa_X = kappa + 3/40, CB_X = 2 sqrt2/3 for the l = 2 excitation of the s electron at a nucleus, kappa_Y = kappa - 3/10,
CB_Y = sqrt2 for the l = 1 one). Carrying them over to a P state is an assumption: at a nucleus the electron there is in
an s wave as in 2³S, and the T and W parts excite it to l = 2 and l = 1 as there; the p electron's parts are regular.
The one-constant forms (5 sqrt2/7) P1 and kappa Lam are printed too.

Tensors (exact function dicts of he_pl2): vectors {1: f1, 2: f2} = r1^j f1 + r2^j f2 and rank-2 tensors
{0: f0, (a, b): f_ab} = delta^ij f0 + sum r_a^i r_b^j f_ab, both from he_2p_own_d.py (run 42), and here rank-3 tensors

    {"S": {1: T1, 2: T2}, "P": U, "Q": W} = sum_b r_b^m T_b^ij + delta^im U^j + delta^jm W^i,

a form closed under the Laplacians, the potentials, the transpose in ij and the trace in ij. Contractions reduce to
r_a . r_b in {r1^2, d, r2^2}.

Checks (`checks`; tests/test_w3c_2p_d3_own.py):
  (X) the contractions X.X, Y.v, a_X.a_X, a_Y.a_v, a_X.(H - E) a_X and ((H - E) a_Y).a_v pointwise against SymPy, which
      applies T+, W+, P and H to Phi^m in Cartesian coordinates directly, on a P state with an r12 factor and the e-e term;
  (G) G3 = -(3 ||X||^2 - 2 <Y|v>)/(10 N) - <L^2>/4 (<L^2> = 2) by the same pairings, against he_2p_g3's exact G3_def of the
      shared state (another route: the channel decomposition and exact integrals);
  (P) the poles: the 1/eps^2 and 1/eps^3 coefficients vanish, the halves r1 < r2 and r2 < r1 agree, and on the
      non-interacting 1s2p state (Z = 2, lam = 0, an eigenstate of H0) B3 and C3 equal appendix C's 2 sqrt2 Z^2 <4 pi
      sum delta> = 8 sqrt2 Z^5 and -2 Z^3 <4 pi sum delta> = -8 Z^6 (exact for an eigenstate, as on 2³S's product state).

Run:  python helium/checks/w3c/he_2p_d3_own.py checks            (X and P; G on omega 2)
      python helium/checks/w3c/he_2p_d3_own.py OMEGA ...         (the shared 2³P states; output he_2p_d3_own_output.txt)
"""
import json
import math
import os
import random
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import flint  # noqa: E402
import mpmath as mp  # noqa: E402
import he_2p_b2 as b2  # noqa: E402  (sets the paths to helium/wavefunctions and R3c's code)
import he_2p_dj as dj  # noqa: E402
import he_2p_own_d as od  # noqa: E402
import he_own_d as OD  # noqa: E402
import he_pl2 as P  # noqa: E402
import he_d3_own as d3  # noqa: E402
from he_d2 import fprod  # noqa: E402

Q = flint.fmpq
KEYS = od.KEYS
XX = od.XX
OUT = os.path.join(HERE, "he_2p_d3_own_output.txt")
JSON = os.path.join(HERE, "he_2p_d3_own.json")
SHARED_JSON = os.path.join(HERE, "he_2p_own_d_shared.json")


# ---------------------------------------------------------------------------------------------------------------------
# rank-2 tensors (he_2p_own_d's form): Laplacian, H, left and right contractions with r_b, transpose, trace

def tzero():
    return {0: {}, **{k: {} for k in KEYS}}


def tlap(T, e):
    """lap_e of delta^ij f0 + sum r_c^i r_a^j f_ca."""
    lap = P.lap1 if e == 1 else OD.lap2
    gr = OD.grad1 if e == 1 else OD.grad2
    out = {0: lap(T.get(0, {})) if T.get(0) else {}}
    for k in KEYS:
        out[k] = {}
    for (c, a) in KEYS:
        f = T.get((c, a), {})
        if not f:
            continue
        out[(c, a)] = P.fadd(out[(c, a)], lap(f))
        g1, g2 = gr(f)
        if c == e:                       # 2 r_a^j d_e^i f
            out[(1, a)] = P.fadd(out[(1, a)], g1, 2)
            out[(2, a)] = P.fadd(out[(2, a)], g2, 2)
        if a == e:                       # 2 r_c^i d_e^j f
            out[(c, 1)] = P.fadd(out[(c, 1)], g1, 2)
            out[(c, 2)] = P.fadd(out[(c, 2)], g2, 2)
        if c == e and a == e:            # lap_e (r_e^i r_e^j) = 2 delta^ij
            out[0] = P.fadd(out[0], f, 2)
    return {k: P.clean(v) for k, v in out.items()}


class Ham:
    def __init__(self, Z, lam=1):
        self.V = {(-1, 0, 0): -od._q(Fraction(Z)), (0, -1, 0): -od._q(Fraction(Z))}
        if lam:
            self.V[(0, 0, -1)] = od._q(Fraction(lam))

    def pot(self, f):
        return P.clean(P.fmulmono(f, self.V)) if f else {}

    def tensor(self, T):
        L = od.tadd(tlap(T, 1), tlap(T, 2))
        return od.tadd(od.tscale(L, Q(-1, 2)), {k: self.pot(v) for k, v in T.items()})

    def vector(self, U):
        L = od.vadd(od.vlap(U, 1), od.vlap(U, 2))
        return od.vadd(od.vscale(L, Q(-1, 2)), {b: self.pot(U[b]) for b in (1, 2)})

    def rank3(self, X):
        L = r3add(r3lap(X, 1), r3lap(X, 2))
        return r3add(r3scale(L, Q(-1, 2)), {"S": {b: {k: self.pot(v) for k, v in X["S"][b].items()} for b in (1, 2)},
                                            "P": {b: self.pot(X["P"][b]) for b in (1, 2)},
                                            "Q": {b: self.pot(X["Q"][b]) for b in (1, 2)}})


def lcon(b, T):
    """sum_i r_b^i T^ij as a vector in j."""
    out = {1: {}, 2: {}}
    out[b] = P.fadd(out[b], T.get(0, {}))
    for (c, a) in KEYS:
        f = T.get((c, a), {})
        if f:
            out[a] = P.fadd(out[a], P.fmulmono(f, XX[(b, c)]))
    return {k: P.clean(v) for k, v in out.items()}


def rcon(b, T):
    """sum_j T^ij r_b^j as a vector in i."""
    out = {1: {}, 2: {}}
    out[b] = P.fadd(out[b], T.get(0, {}))
    for (c, a) in KEYS:
        f = T.get((c, a), {})
        if f:
            out[c] = P.fadd(out[c], P.fmulmono(f, XX[(a, b)]))
    return {k: P.clean(v) for k, v in out.items()}


def ttrans(T):
    return {0: T.get(0, {}), **{(c, a): T.get((a, c), {}) for (c, a) in KEYS}}


def ttrace(T):
    out = P.fscale(T.get(0, {}), 3) if T.get(0) else {}
    for k in KEYS:
        if T.get(k):
            out = P.fadd(out, P.fmulmono(T[k], XX[k]))
    return P.clean(out)


# ---------------------------------------------------------------------------------------------------------------------
# rank-3 tensors {"S": {1: T, 2: T}, "P": U, "Q": W} = sum_b r_b^m T_b^ij + delta^im U^j + delta^jm W^i

def r3add(X, Y, c=1):
    return {"S": {b: od.tadd(X["S"][b], Y["S"][b], c) for b in (1, 2)},
            "P": od.vadd(X["P"], Y["P"], c), "Q": od.vadd(X["Q"], Y["Q"], c)}


def r3scale(X, c):
    return {"S": {b: od.tscale(X["S"][b], c) for b in (1, 2)}, "P": od.vscale(X["P"], c), "Q": od.vscale(X["Q"], c)}


def r3zero():
    return {"S": {1: tzero(), 2: tzero()}, "P": {1: {}, 2: {}}, "Q": {1: {}, 2: {}}}


def r3lap(X, e):
    """lap_e X: lap_e (r_b^m T_b) = r_b^m lap_e T_b + 2 delta_be d_e^m T_e; lap_e (delta^im U^j) = delta^im (lap_e U)^j."""
    gr = OD.grad1 if e == 1 else OD.grad2
    out = r3zero()
    for b in (1, 2):
        out["S"][b] = tlap(X["S"][b], e)
    T = X["S"][e]
    # d_e^m T^ij, times 2: delta^ij d_e^m f0 + sum [delta_ce delta^mi r_a^j + delta_ae delta^mj r_c^i] f_ca
    #                     + sum r_c^i r_a^j d_e^m f_ca
    if T.get(0):
        g1, g2 = gr(T[0])
        out["S"][1][0] = P.fadd(out["S"][1][0], g1, 2)
        out["S"][2][0] = P.fadd(out["S"][2][0], g2, 2)
    for (c, a) in KEYS:
        f = T.get((c, a), {})
        if not f:
            continue
        if c == e:
            out["P"][a] = P.fadd(out["P"][a], f, 2)
        if a == e:
            out["Q"][c] = P.fadd(out["Q"][c], f, 2)
        g1, g2 = gr(f)
        out["S"][1][(c, a)] = P.fadd(out["S"][1][(c, a)], g1, 2)
        out["S"][2][(c, a)] = P.fadd(out["S"][2][(c, a)], g2, 2)
    out["P"] = od.vadd(out["P"], od.vlap(X["P"], e))
    out["Q"] = od.vadd(out["Q"], od.vlap(X["Q"], e))
    out["S"] = {b: {k: P.clean(v) for k, v in out["S"][b].items()} for b in (1, 2)}
    return out


def r3dot(X, Y):
    """sum_ijm X^ijm Y^ijm as a function."""
    out = {}
    for b in (1, 2):
        for b2_ in (1, 2):
            t = od.tdot(X["S"][b], Y["S"][b2_])
            if t:
                out = P.fadd(out, P.fmulmono(t, XX[(b, b2_)]))
    for b in (1, 2):
        # r_b^m T_b^ij delta^im U'^j = sum_ij r_b^i T^ij U'^j;  r_b^m T_b^ij delta^jm W'^i = sum_ij T^ij r_b^j W'^i
        out = P.fadd(out, od.vdot(lcon(b, X["S"][b]), Y["P"]))
        out = P.fadd(out, od.vdot(rcon(b, X["S"][b]), Y["Q"]))
        out = P.fadd(out, od.vdot(lcon(b, Y["S"][b]), X["P"]))
        out = P.fadd(out, od.vdot(rcon(b, Y["S"][b]), X["Q"]))
    out = P.fadd(out, od.vdot(X["P"], Y["P"]), 3)
    out = P.fadd(out, od.vdot(X["Q"], Y["Q"]), 3)
    out = P.fadd(out, od.vdot(X["P"], Y["Q"]))
    out = P.fadd(out, od.vdot(X["Q"], Y["P"]))
    return P.clean(out)


def r3sym_traceless(Y):
    """(Y^ijm)^(2 in ij) = (Y^ijm + Y^jim)/2 - delta^ij Y^kkm / 3."""
    S = {b: od.tscale(od.tadd(Y["S"][b], ttrans(Y["S"][b])), Q(1, 2)) for b in (1, 2)}
    PQ = od.vscale(od.vadd(Y["P"], Y["Q"]), Q(1, 2))
    tr = {b: P.clean(P.fadd(P.fadd(ttrace(Y["S"][b]), Y["P"][b]), Y["Q"][b])) for b in (1, 2)}
    for b in (1, 2):
        S[b][0] = P.clean(P.fadd(S[b][0], tr[b], Q(-1, 3)))
    return {"S": S, "P": PQ, "Q": dict(PQ)}


# ---------------------------------------------------------------------------------------------------------------------
# the sources

def sources(V):
    """X = T+ Phi (rank 3), Y = W+ Phi and v = P Phi (rank 2; first index the operator's, second Phi's)."""
    Y3 = r3zero()
    Y3["P"] = {1: dict(V[1]), 2: dict(V[2])}                 # delta^im Phi^j
    W = tzero()
    v = tzero()
    for a in (1, 2):
        G = od.vgrad(V, a)                                    # d_a^i Phi^m = delta^im V_a + sum_b r_b^m (r_c^i G_cb)
        v = od.tadd(v, G)
        # sum_b r_b^m sum_c r_c^i r_a^j G_(c, b): into S_b at (c, a)
        for (c, b) in KEYS:
            if G.get((c, b)):
                Y3["S"][b][(c, a)] = P.clean(P.fadd(Y3["S"][b][(c, a)], G[(c, b)]))
        ra2 = (2, 0, 0) if a == 1 else (0, 2, 0)
        W = od.tadd(W, {k: OD.fm(f, *ra2) for k, f in G.items()}, 2)
        U = lcon(a, G)                                        # (r_a . d_a) Phi^m, a vector in m
        W = od.tadd(W, {0: {}, **{(c, b): (U[b] if c == a else {}) for (c, b) in KEYS}}, -1)
    return r3sym_traceless(Y3), W, v


def integrands(V, E, Z, lam=1):
    Hm = Ham(Z, lam)
    Eq = od._q(E)
    X, Y, v = sources(V)
    aX = r3add(r3scale(X, Eq), Hm.rank3(X), -1)
    waX = r3add(Hm.rank3(aX), r3scale(aX, Eq), -1)
    aY = od.tadd(od.tscale(Y, Eq), Hm.tensor(Y), -1)
    av = od.tadd(od.tscale(v, Eq), Hm.tensor(v), -1)
    waY = od.tadd(Hm.tensor(aY), od.tscale(aY, Eq), -1)
    out = {"norm": od.vdot(V, V), "XX": r3dot(X, X), "Yv": od.tdot(Y, v),
           "XaX": r3dot(X, aX), "YaV": od.tdot(Y, av)}
    out["A3X"] = P.clean(P.fscale(r3dot(aX, aX), Q(-3, 10)))
    out["A3Y"] = P.clean(P.fscale(od.tdot(aY, av), Q(2, 10)))
    out["D3X"] = P.clean(P.fscale(r3dot(aX, waX), Q(3, 10)))
    out["D3Y"] = P.clean(P.fscale(od.tdot(waY, av), Q(-2, 10)))
    return out, (X, Y, v, aX, waX, aY, av, waY)


GRIDS = d3.GRIDS


def _flt(q):
    """fmpq -> float by Python's exact integer division (he_d3_own.prepare's float(p)/float(q) overflows once p or q
    passes 1e308, which the omega 5 pairings reach; run 64)."""
    return int(q.p) / int(q.q)


def prepare(S):
    out = []
    for (fa, fb), m in S.items():
        groups = {}
        for (p, q, s), v in m.items():
            if v != 0:
                groups.setdefault(s, []).append((p, q, _flt(v)))
        out.append((_flt(fa), _flt(fb), groups))
    return out


def fp_integral(S, **kw):
    """he_d3_own.fp_integral with the exact conversion above (same quadrature, he_d3_own.fp_region)."""
    a1, p1 = d3.fp_region(prepare(S), **kw)
    a2, p2 = d3.fp_region(prepare(OD.swap(S)), **kw)
    return a1 + a2, {k: p1.get(k, 0.0) + p2.get(k, 0.0) for k in sorted(set(p1) | set(p2))}, (a1, a2)


def g3_only(V, E, Z, lam=1, grid=None):
    """G3 = -(3 ||X||^2 - 2 <Y|v>)/(10 N) - <L^2>/4 (<L^2> = 2) by the Cartesian tensors (no H needed)."""
    kw = grid if grid is not None else GRIDS[0]
    X, Y, v = sources(V)
    N = fp_integral(od.vdot(V, V), **kw)[0]
    xx = fp_integral(r3dot(X, X), **kw)[0] / N
    yv = fp_integral(od.tdot(Y, v), **kw)[0] / N
    return -(3 * xx - 2 * yv) / 10 - 0.5


def constants(V, E, Z, lam=1, grids=GRIDS, verbose=True, label=""):
    t0 = time.time()
    I, _ = integrands(V, E, Z, lam)
    res = {"build s": round(time.time() - t0, 1),
           "monomials D3": sum(len(m) for k in ("D3X", "D3Y") for m in I[k].values())}
    for gi, kw in enumerate(grids):
        t1 = time.time()
        N = fp_integral(I["norm"], **kw)[0]
        xx = fp_integral(I["XX"], **kw)[0] / N
        yv = fp_integral(I["Yv"], **kw)[0] / N
        xax = fp_integral(I["XaX"], **kw)[0] / N
        yav = fp_integral(I["YaV"], **kw)[0] / N
        a3x, pax, _ = fp_integral(I["A3X"], **kw)
        a3y, pay, _ = fp_integral(I["A3Y"], **kw)
        dX, pX, hX = fp_integral(I["D3X"], **kw)
        dY, pY, hY = fp_integral(I["D3Y"], **kw)
        lamX, lamY = pX.get(0, 0.0) / N, pY.get(0, 0.0) / N
        p1X, p1Y = pX.get(1, 0.0) / N, pY.get(1, 0.0) / N
        out = {"N": N, "G3 = -(3XX - 2Yv)/10 - 1/2": -(3 * xx - 2 * yv) / 10 - 0.5,
               "F3 = -(3<X|aX> - 2<Y|av>)/10": -(3 * xax - 2 * yav) / 10,
               "A3": (a3x + a3y) / N, "A3 T part": a3x / N, "A3 W part": a3y / N,
               "A3 poles": {k: (pax.get(k, 0.0) + pay.get(k, 0.0)) / N for k in sorted(set(pax) | set(pay))},
               "FP/N": (dX + dY) / N, "FP T, W": (dX / N, dY / N),
               "P1 T, W": (p1X, p1Y), "Lam T, W": (lamX, lamY),
               "poles eps^-o, o >= 2": {k: (pX.get(k, 0.0) + pY.get(k, 0.0)) / N
                                        for k in sorted(set(pX) | set(pY)) if k >= 2},
               "B3 per part": d3.CB_X * p1X + d3.CB_Y * p1Y,
               "B3 one constant": 5 * math.sqrt(2) / 7 * (p1X + p1Y),
               "C3": -(lamX + lamY) / 2,
               "D3 per part": (dX + dY) / N + d3.KAPPA_X * lamX + d3.KAPPA_Y * lamY,
               "D3 one kappa": (dX + dY) / N + d3.KAPPA * (lamX + lamY),
               "P1 ratio T/W": p1X / p1Y if p1Y else float("nan"),
               "Lam ratio T/W": lamX / lamY if lamY else float("nan"),
               "halves D3 (FP)": ((hX[0] + hY[0]) / N, (hX[1] + hY[1]) / N),
               "quad s": round(time.time() - t1, 1)}
        res[f"grid {gi}"] = out
        if verbose:
            print(f"  {label}grid {gi} {kw or 'default'}:", flush=True)
            for k, v_ in out.items():
                print(f"    {k:32s} {v_}", flush=True)
    if verbose:
        print(f"  {label}build {res['build s']} s, D3 pairings {res['monomials D3']} monomials", flush=True)
    return res


# ---------------------------------------------------------------------------------------------------------------------
# (X) pointwise against SymPy

def cartesian_check(prims, E, Z=2, lam=1, points=2, seed=3, dps=40):
    """prims [(i, j, k, A, B, x)]: Phi^m = sum x [r1^m r1^i r2^j r^k e^(-A r1 - B r2) - (1 <-> 2)] (pstate's form).
    The largest relative difference of each contraction at random points."""
    import sympy as sp
    X1 = sp.symbols("x1 y1 z1", real=True)
    X2 = sp.symbols("x2 y2 z2", real=True)
    r1 = sp.sqrt(sum(c ** 2 for c in X1))
    r2 = sp.sqrt(sum(c ** 2 for c in X2))
    r = sp.sqrt(sum((c - d) ** 2 for c, d in zip(X1, X2)))
    Ef = Fraction(E)
    Es = sp.Rational(Ef.numerator, Ef.denominator)
    Zs = sp.Rational(Fraction(Z).numerator, Fraction(Z).denominator)

    def f12(a, b):
        return sum(sp.Rational(str(x)) * a ** i * b ** j * r ** k *
                   sp.exp(-sp.Rational(str(A)) * a - sp.Rational(str(B)) * b) for i, j, k, A, B, x in prims)
    phi, phit = f12(r1, r2), f12(r2, r1)
    Phi = [X1[m] * phi - X2[m] * phit for m in range(3)]
    Xs = (X1, X2)
    Vp = -Zs / r1 - Zs / r2 + lam / r

    def H(f):
        return -sum(sp.diff(f, c, 2) for c in X1 + X2) / 2 + Vp * f

    def d(a, i, f):
        return sp.diff(f, Xs[a][i])
    # T+ Phi: sum_a r_a^j d_a^i Phi^m, symmetric traceless in ij
    Yr = [[[sum(Xs[a][j] * d(a, i, Phi[m]) for a in (0, 1)) for m in range(3)] for j in range(3)] for i in range(3)]
    Xt = [[[(Yr[i][j][m] + Yr[j][i][m]) / 2 - (sum(Yr[k][k][m] for k in range(3)) / 3 if i == j else 0)
            for m in range(3)] for j in range(3)] for i in range(3)]
    Wt = [[sum(2 * (sum(c ** 2 for c in Xs[a])) * d(a, j, Phi[m])
               - Xs[a][j] * sum(Xs[a][i] * d(a, i, Phi[m]) for i in range(3)) for a in (0, 1))
           for m in range(3)] for j in range(3)]
    vt = [[d(0, j, Phi[m]) + d(1, j, Phi[m]) for m in range(3)] for j in range(3)]
    I3 = [(i, j, m) for i in range(3) for j in range(3) for m in range(3)]
    I2 = [(j, m) for j in range(3) for m in range(3)]
    aX = {t: Es * Xt[t[0]][t[1]][t[2]] - H(Xt[t[0]][t[1]][t[2]]) for t in I3}
    aY = {t: Es * Wt[t[0]][t[1]] - H(Wt[t[0]][t[1]]) for t in I2}
    av = {t: Es * vt[t[0]][t[1]] - H(vt[t[0]][t[1]]) for t in I2}
    # pointwise evaluation of the SymPy forms: lambdify the components, not the (large) products
    pts = []
    rnd = random.Random(seed)
    for _ in range(points):
        pts.append([sp.Rational(rnd.randint(-900, 900), 1000) for _ in range(6)])
    exprs = {"X.X": [(Xt[i][j][m], Xt[i][j][m]) for i, j, m in I3],
             "Y.v": [(Wt[j][m], vt[j][m]) for j, m in I2],
             "X.aX": [(Xt[i][j][m], aX[(i, j, m)]) for i, j, m in I3],
             "aX.aX": [(aX[t], aX[t]) for t in I3],
             "aY.av": [(aY[t], av[t]) for t in I2]}
    # (H - E) a_X and (H - E) a_Y: one more Laplacian each
    waX = {t: H(aX[t]) - Es * aX[t] for t in I3}
    waY = {t: H(aY[t]) - Es * aY[t] for t in I2}
    exprs["aX.waX"] = [(aX[t], waX[t]) for t in I3]
    exprs["waY.av"] = [(waY[t], av[t]) for t in I2]
    # the function dicts
    from solver import Primitive
    pb = [Primitive(i, j, k, od._q(Fraction(str(A))), od._q(Fraction(str(B)))) for i, j, k, A, B, _ in prims]
    xs = [od._q(Fraction(str(x))) for *_, x in prims]
    _, _, Vd = dj.state_functions(pb, xs)
    I, (Xd, Yd, vd, aXd, waXd, aYd, avd, waYd) = integrands(Vd, od._q(Ef), Z, lam)
    funcs = {"X.X": I["XX"], "Y.v": I["Yv"], "X.aX": I["XaX"], "aX.aX": P.fscale(I["A3X"], Q(-10, 3)),
             "aY.av": P.fscale(I["A3Y"], Q(10, 2)), "aX.waX": P.fscale(I["D3X"], Q(10, 3)),
             "waY.av": P.fscale(I["D3Y"], Q(-10, 2))}
    worst = {k: 0.0 for k in exprs}
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        for pt in pts:
            subs = dict(zip(X1 + X2, pt))
            fl = [mp.mpf(int(p.p)) / int(p.q) for p in pt]
            rr1 = mp.sqrt(sum(c * c for c in fl[:3]))
            rr2 = mp.sqrt(sum(c * c for c in fl[3:]))
            rr = mp.sqrt(sum((a - b) ** 2 for a, b in zip(fl[:3], fl[3:])))
            cache = {}

            def ev(e):
                key = id(e)
                if key not in cache:
                    cache[key] = mp.mpf(str(sp.N(e.subs(subs), dps + 10)))
                return cache[key]
            for k, pairs in exprs.items():
                ref = sum(ev(a) * ev(b) for a, b in pairs)
                got = od.eval_fn(funcs[k], rr1, rr2, rr)
                worst[k] = max(worst[k], float(abs(got - ref) / abs(ref)))
    finally:
        mp.mp.dps = old
    return worst


def _rand_f(rnd, ex=((1, 2), (3, 2))):
    """A small function dict with r1, r2 and r dependence (non-negative powers, so every point is regular)."""
    out = {}
    for A, B in ex:
        m = {}
        for _ in range(2):
            key = (rnd.randint(0, 2), rnd.randint(0, 2), rnd.randint(0, 2))
            m[key] = m.get(key, Q(0)) + Q(rnd.randint(-5, 5) or 1, rnd.randint(1, 4))
        out[(Q(A, 2), Q(B, 2))] = m
    return P.clean(out)


def _sym_f(f, r1, r2, r):
    import sympy as sp
    tot = 0
    for (A, B), m in f.items():
        ex = sp.exp(-sp.Rational(int(A.p), int(A.q)) * r1 - sp.Rational(int(B.p), int(B.q)) * r2)
        for (p, q, s), v in m.items():
            tot += sp.Rational(int(v.p), int(v.q)) * r1 ** p * r2 ** q * r ** s * ex
    return tot


def operator_check(seed=5, points=2, Z=2, lam=1, E=Fraction(-21, 10), dps=30):
    """(H) Ham.rank3, Ham.tensor and the contractions on random tensors with every field filled and r12 dependence,
    against SymPy, which builds each Cartesian component and applies -(lap1 + lap2)/2 + V - E to it directly.
    Returns the largest relative difference of R.(H - E)R, T.(H - E)T, R.R and T.T over the points."""
    import sympy as sp
    rnd = random.Random(seed)
    R = {"S": {b: {k: _rand_f(rnd) for k in (0,) + KEYS} for b in (1, 2)},
         "P": {b: _rand_f(rnd) for b in (1, 2)}, "Q": {b: _rand_f(rnd) for b in (1, 2)}}
    T = {k: _rand_f(rnd) for k in (0,) + KEYS}
    Hm = Ham(Z, lam)
    Eq = od._q(E)
    HR = r3add(Hm.rank3(R), r3scale(R, Eq), -1)
    HT = od.tadd(Hm.tensor(T), od.tscale(T, Eq), -1)
    funcs = {"R.(H-E)R": r3dot(R, HR), "T.(H-E)T": od.tdot(T, HT), "R.R": r3dot(R, R), "T.T": od.tdot(T, T)}
    X1 = sp.symbols("x1 y1 z1", real=True)
    X2 = sp.symbols("x2 y2 z2", real=True)
    s1 = sp.sqrt(sum(c ** 2 for c in X1))
    s2 = sp.sqrt(sum(c ** 2 for c in X2))
    s = sp.sqrt(sum((c - d) ** 2 for c, d in zip(X1, X2)))
    rv = {1: X1, 2: X2}
    Es = sp.Rational(E.numerator, E.denominator)
    Vp = -sp.Integer(Z) / s1 - sp.Integer(Z) / s2 + sp.Integer(lam) / s

    def F(f):
        return _sym_f(f, s1, s2, s)

    def Hs(f):
        return -sum(sp.diff(f, c, 2) for c in X1 + X2) / 2 + (Vp - Es) * f

    def d(i, j):
        return 1 if i == j else 0

    def t2(Tt, i, j):
        return d(i, j) * F(Tt[0]) + sum(rv[a][i] * rv[b][j] * F(Tt[(a, b)]) for (a, b) in KEYS)

    Rc = {(i, j, m): sum(rv[b][m] * t2(R["S"][b], i, j) for b in (1, 2))
          + d(i, m) * sum(rv[b][j] * F(R["P"][b]) for b in (1, 2)) + d(j, m) * sum(rv[b][i] * F(R["Q"][b]) for b in (1, 2))
          for i in range(3) for j in range(3) for m in range(3)}
    Tc = {(j, m): t2(T, j, m) for j in range(3) for m in range(3)}
    HRc = {k: Hs(v) for k, v in Rc.items()}
    HTc = {k: Hs(v) for k, v in Tc.items()}
    syms = list(X1 + X2)
    lam_ = {name: [sp.lambdify(syms, e, modules="mpmath") for e in exprs] for name, exprs in
            (("R", list(Rc.values())), ("HR", list(HRc.values())), ("T", list(Tc.values())), ("HT", list(HTc.values())))}
    worst = {k: 0.0 for k in funcs}
    old = mp.mp.dps
    mp.mp.dps = dps
    try:
        for _ in range(points):
            pt = [mp.mpf(rnd.randint(-900, 900)) / 1000 for _ in range(6)]
            ev = {k: [fn(*pt) for fn in v] for k, v in lam_.items()}
            ref = {"R.(H-E)R": sum(a * b for a, b in zip(ev["R"], ev["HR"])),
                   "T.(H-E)T": sum(a * b for a, b in zip(ev["T"], ev["HT"])),
                   "R.R": sum(a * a for a in ev["R"]), "T.T": sum(a * a for a in ev["T"])}
            rr1 = mp.sqrt(sum(c * c for c in pt[:3]))
            rr2 = mp.sqrt(sum(c * c for c in pt[3:]))
            rr = mp.sqrt(sum((a - b) ** 2 for a, b in zip(pt[:3], pt[3:])))
            for k in funcs:
                got = od.eval_fn(funcs[k], rr1, rr2, rr)
                worst[k] = max(worst[k], float(abs(got - ref[k]) / abs(ref[k])))
    finally:
        mp.mp.dps = old
    return worst


# ---------------------------------------------------------------------------------------------------------------------
# (P) the non-interacting 1s2p state, and (G) G3 against he_2p_g3

def noninteracting(Z=2, verbose=True, grids=GRIDS):
    """Phi^m = r2^m e^(-Z r1 - Z r2/2) - r1^m e^(-Z r2 - Z r1/2) (1s(1) 2p(2) - (1 <-> 2)), lam = 0, E = -5 Z^2/8."""
    Zq = od._q(Fraction(Z))
    V = {1: {(Zq / 2, Zq): {(0, 0, 0): Q(-1)}}, 2: {(Zq, Zq / 2): {(0, 0, 0): Q(1)}}}
    E = Fraction(-5 * Z * Z, 8)
    exact = {"B3": 8 * math.sqrt(2) * Z ** 5, "C3": -8.0 * Z ** 6}
    if verbose:
        print(f"non-interacting 1s2p, Z = {Z}, lam = 0, E = {E}: appendix C (exact for an eigenstate) B3 = 8 sqrt2 Z^5 = "
              f"{exact['B3']:.10f}, C3 = -8 Z^6 = {exact['C3']}", flush=True)
    res = constants(V, E, Z, lam=0, grids=grids, verbose=verbose, label="1s2p ")
    for g in [k for k in res if k.startswith("grid")]:
        o = res[g]
        o["B3 per part - exact"] = o["B3 per part"] - exact["B3"]
        o["B3 one constant - exact"] = o["B3 one constant"] - exact["B3"]
        o["C3 - exact"] = o["C3"] - exact["C3"]
        if verbose:
            print(f"  1s2p {g}: B3 per part - exact {o['B3 per part - exact']:.3e}, one constant - exact "
                  f"{o['B3 one constant - exact']:.3e}, C3 - exact {o['C3 - exact']:.3e}", flush=True)
    return res, exact


def product_1s2p(Z=2, verbose=True, grids=GRIDS):
    """(Q) Phi^m = r2^m e^(-Z r1 - Z r2/2), the product 1s(r1) 2p(r2), not antisymmetrized, lam = 0: every constant is the
    1s value (exact: A3 = -3 Z^4, D3 = Z^6 (-10 + 24 ln 2 + 16 ln Z), B3 = 8 sqrt2 Z^5, C3 = -8 Z^6) plus the 2p value
    (hyd_2p_pl3.py, another route; no pole). Returns the constants and the 1s values."""
    Zq = od._q(Fraction(Z))
    V = {1: {}, 2: {(Zq, Zq / 2): {(0, 0, 0): Q(1)}}}
    E = Fraction(-Z * Z, 2) + Fraction(-Z * Z, 8)
    res = constants(V, E, Z, lam=0, grids=grids, verbose=False)
    one_s = {"A3": -3.0 * Z ** 4, "D3": Z ** 6 * (-10 + 24 * math.log(2) + 16 * math.log(Z)),
             "B3": 8 * math.sqrt(2) * Z ** 5, "C3": -8.0 * Z ** 6}
    if verbose:
        for g in [k for k in res if k.startswith("grid")]:
            o = res[g]
            print(f"  product 1s(r1) 2p(r2), Z = {Z}, {g}: A3 {o['A3']!r} (minus 1s: {o['A3'] - one_s['A3']!r}), D3 per part "
                  f"{o['D3 per part']!r} (minus 1s: {o['D3 per part'] - one_s['D3']!r}), B3 - 1s {o['B3 per part'] - one_s['B3']:.2e}, "
                  f"C3 - 1s {o['C3'] - one_s['C3']:.2e}", flush=True)
    return res, one_s


def shared_inputs(omega):
    st, x = b2.state(omega)
    E = Fraction(st.energy.mid().str(60, radius=False))
    _, _, V = dj.state_functions(st.basis, x)
    return st, x, V, E


def g3_exact(omega):
    """he_2p_g3's exact G3 of the shared state, if it offers one (another route); None otherwise."""
    try:
        import he_2p_g3 as g3m
    except Exception:
        return None
    for name in ("g3_def", "g3_exact", "exact_g3"):
        fn = getattr(g3m, name, None)
        if fn is not None:
            try:
                return fn(omega)
            except Exception as exc:  # noqa: BLE001
                return f"{name} failed: {exc}"
    return None


def shared(omega, verbose=True, grids=GRIDS):
    t0 = time.time()
    st, x, V, E = shared_inputs(omega)
    sh = json.load(open(SHARED_JSON, encoding="utf-8")).get(str(omega), {})
    B2, rho = float(sh.get("B2", "nan")), float(sh.get("rho", "nan"))
    if verbose:
        print(f"shared 2³P state, omega {omega} (N_P {len(st.basis)}), E = {float(E):.16f}; state {time.time() - t0:.1f} s",
              flush=True)
    res = constants(V, E, 2, lam=1, grids=grids, verbose=verbose, label=f"omega {omega} ")
    res.update(omega=omega, N_P=len(st.basis), B2=B2, rho=rho)
    if B2 == B2:
        for g in [k for k in res if k.startswith("grid")]:
            o = res[g]
            o["B3/(-2 B2) - 1"] = o["B3 per part"] / (-2 * B2) - 1
            o["B3/(-2 B2 (1 + rho)) - 1"] = o["B3 per part"] / (-2 * B2 * (1 + rho)) - 1
            o["C3/(sqrt2 Z B2) - 1"] = o["C3"] / (math.sqrt(2) * 2 * B2) - 1
            o["C3/(sqrt2 Z B2 (1 + rho)) - 1"] = o["C3"] / (math.sqrt(2) * 2 * B2 * (1 + rho)) - 1
            if verbose:
                print(f"  omega {omega} {g}: B3/(-2B2) - 1 {o['B3/(-2 B2) - 1']:.3e}, B3/(-2B2(1+rho)) - 1 "
                      f"{o['B3/(-2 B2 (1 + rho)) - 1']:.3e}, C3/(sqrt2 Z B2) - 1 {o['C3/(sqrt2 Z B2) - 1']:.3e}, "
                      f"C3/(sqrt2 Z B2 (1+rho)) - 1 {o['C3/(sqrt2 Z B2 (1 + rho)) - 1']:.3e}, rho {rho:.3e}", flush=True)
    return res


def record(res):
    data = json.load(open(JSON, encoding="utf-8")) if os.path.exists(JSON) else {}
    o = res["grid 0"]
    data[str(res["omega"])] = {k: repr(o[k]) for k in ("A3", "A3 T part", "A3 W part", "B3 per part", "B3 one constant",
                                                       "C3", "D3 per part", "D3 one kappa", "FP/N", "P1 T, W", "Lam T, W",
                                                       "G3 = -(3XX - 2Yv)/10 - 1/2", "F3 = -(3<X|aX> - 2<Y|av>)/10")}
    data[str(res["omega"])]["grid 1 D3 per part"] = repr(res.get("grid 1", {}).get("D3 per part"))
    data[str(res["omega"])]["grid 1 B3 per part"] = repr(res.get("grid 1", {}).get("B3 per part"))
    data[str(res["omega"])]["made_by"] = "python helium/checks/w3c/he_2p_d3_own.py (W3c run 64)"
    json.dump(data, open(JSON, "w", encoding="utf-8"), indent=1, sort_keys=True)


def rows_against_own(show=True):
    """The stored rows kR_N/10 of he_2p_a3_fit.stored() read with Phi's own constants of he_2p_d3_own.json (no new rows):
    B3 fitted (he_pl3_tail.fit_b on W5: A3, B3, D3, E, F) with Phi's own C3 fixed, against Phi's own B3; and A3, D3 fitted
    (he_pl3_tail.fit on its 4-node windows) with Phi's own B3 and C3 fixed, against Phi's own D3 and A3."""
    import he_2p_a3_fit as af
    import he_pl3_tail as tail
    own = json.load(open(JSON, encoding="utf-8"))
    st = af.stored()
    names = {af.R4: "R4", af.R2: "R2", af.HALF: "HALF"}
    out = {}
    for (om, lad), rw in sorted(st.items()):
        if str(om) not in own or lad not in names:
            continue
        o = own[str(om)]
        B3, C3, D3, A3 = (mp.mpf(o[k]) for k in ("B3 per part", "C3", "D3 per part", "A3"))
        res = {"A3N": rw.get("A3N")}
        if all(k in rw for k in af.W5):
            x = tail.fit_b(rw, af.W5, C3)
            res["B3 fit (own C3)"] = x[1]
            res["B3 fit / own - 1"] = x[1] / B3 - 1
            res["D3 fit (B3 free)"] = x[2]
        wins = [w for w in tail.WINDOWS if all(k in rw for k in w)]
        res["windows (A3, D3) with own B3, C3"] = [(w, tail.fit(rw, w, B3, C3)[:2]) for w in wins]
        out[(om, names[lad])] = res
        if show:
            print(f"  omega {om} {names[lad]:4s}: own B3 {mp.nstr(B3, 10)}, C3 {mp.nstr(C3, 10)}, D3 {mp.nstr(D3, 8)}, "
                  f"A3 {mp.nstr(A3, 10)}; A3_N {mp.nstr(rw.get('A3N'), 10) if rw.get('A3N') is not None else '-'}",
                  flush=True)
            if "B3 fit (own C3)" in res:
                print(f"    B3 fitted on W5 with own C3: {mp.nstr(res['B3 fit (own C3)'], 10)} (/ own - 1 "
                      f"{mp.nstr(res['B3 fit / own - 1'], 3)}), its D3 {mp.nstr(res['D3 fit (B3 free)'], 7)}", flush=True)
            for w, (a, dd) in res["windows (A3, D3) with own B3, C3"]:
                print(f"    window {str(w):28s} A3 {mp.nstr(a, 10)}  D3 {mp.nstr(dd, 7)}  (D3 - own {mp.nstr(dd - D3, 4)})",
                      flush=True)
    return out


CHECK_PRIMS = [(0, 0, 1, "2", "1/2", "1"), (1, 0, 0, "5/2", "3/5", "-1/3")]
CHECK_E = Fraction(-21, 10)


def checks(verbose=True):
    t0 = time.time()
    w = cartesian_check(CHECK_PRIMS, CHECK_E, Z=2, lam=1, points=2)
    if verbose:
        print(f"(X) pointwise against SymPy, Phi with an r12 factor, Z = 2, lam = 1, E = {CHECK_E} (largest relative "
              f"difference over 2 points; {time.time() - t0:.0f} s):", flush=True)
        for k, v in w.items():
            print(f"    {k:8s} {v:.2e}", flush=True)
    return w


def main(argv):
    if argv and argv[0] == "checks":
        print("(H) operators against SymPy:", operator_check(), flush=True)
        noninteracting()
        product_1s2p()
        return
    if argv and argv[0] == "nonint":
        noninteracting()
        product_1s2p()
        return
    if argv and argv[0] == "rows":
        rows_against_own()
        return
    for om in [int(a) for a in argv] or [2, 3]:
        res = shared(om)
        record(res)


if __name__ == "__main__":
    main(sys.argv[1:])
