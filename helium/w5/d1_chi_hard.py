#!/usr/bin/env python3
"""W5 stage D1 part 2, step 2 (NOTES 45b): chi of delta H_3 in d dimensions, from its own amplitude.

    python helium/w5/d1_chi_hard.py            # writes d1_chi_hard.json and d1_chi_hard_output.txt
    python helium/w5/d1_chi_hard.py --order 0  # a quick run through lambda^0 only; writes nothing

Pushed before its output. No printed value is read. Inputs: step 1's committed form factors (d1_chi_engine.json,
our own) for the subtraction, and step 1's engine (d1_chi_engine.py: contraction identities, J(a, b)).
Hard region, dimensional regularization, Feynman gauge, on-shell renormalization. Units: alpha/pi, m = 1,
D = 4 - 2 eps, (4 pi)^eps Gamma(1 + eps) pulled out per loop.

The amplitude (45b; JCP05 = arXiv:physics/0603123v1, nrqed4.tex, Appendix appb). An electron p3 -> p2 -> p1 absorbs
two static Coulomb photons (vertices gamma^0, q1 = p1 - p2, q2 = p2 - p3, no energy transfer); p1^2 = p3^2 = 1,
p2 off the shell. With the spin trace of eq. Ttree, T = (1/8) Tr[(p1 + 1) X (p3 + 1)]:
  T^(0): X = gamma^0 S(p2) gamma^0, S(p) = (p + 1)/(p^2 - 1), kept exact;
  T^(1): X = B + [Lam_R(p1, p2) - G(q1)] S(p2) gamma^0 + gamma^0 S(p2) [Lam_R(p2, p3) - G(q2)]
             + gamma^0 S(p2) Sigma_R(p2) S(p2) gamma^0,
  B = (1/4) int_J gamma^nu (p1 - k + 1) gamma^0 (p2 - k + 1) gamma^0 (p3 - k + 1) gamma_nu / (k^2 prod (p_i - k)^2 - 1),
  Lam the one-loop vertex with gamma^0, Lam_R = Lam - F1(0)_unren gamma^0 (B, Lam and Sigma each carry
  -i e^2 int d^Dk/(2 pi)^D, the factor (1/4) int_J of step 1's vertex in these units),
  Sigma_R = Sigma - dm - dZ (p - 1) on shell, and G(q) = (F1(q^2) - F1(0)) gamma^0 + F2(q^2) (1/4)[q, gamma^0] the
  one-loop on-shell vertex in JCP05's eq. A1 form (i sigma^{0 nu} q_nu / 2 = (1/4)[q, gamma^0], q the momentum the
  electron absorbs, step 1's convention), with step 1's own F1, F2 (F1 through Q^2, F2 through Q^1).
  The external legs carry nothing in the on-shell scheme.

Kinematics: t = (1, 0); p_i = E t + lam u_i with u_i spatial (t.u_i = 0), E = sqrt(1 - lam^2 s11) on the shell of p1
and p3; the six products u_i.u_j (Minkowski metric, so u.u = -|u|^2) are symbols s11, s22, s12, s13, s23, with
u3.u3 = u1.u1 = s11 built in. Then p2^2 - 1 = lam^2 (s22 - s11) and q1.q2 = s12 - s13 - s22 + s23 (4-vectors).
lam counts the order in the small momenta (eta in 45b).

Hard region: every electron propagator inside the loop is expanded around t,
  1/((p - k)^2 - 1) = sum_n X^n / B0^(n + 1), B0 = k^2 - 2 k.t, X = 2 k.(p - t) - (p^2 - 1),
and k = (k.t) t + k_perp with the isotropic average in D - 1 dimensions,
  <prod_{j=1..2n} (k_perp.a_j)> = (k_perp^2)^n / prod_{m<n} (D - 1 + 2m) * sum over pairings of prod (a.b),
then the on-shell integrals J(a, b) of step 1. Sigma is computed in the rest frame of p as A(w) p + B(w),
w = p^2 - 1, and inserted exactly.

What is read off: T^(1) at lam^2, a linear form in the five symbols. 45b: it must be chi q1.q2 with no other
structure; any other structure is recorded. chi is exact in eps.

Checks (all must pass; the JSON records each):
  1. T^(0) = N0/(p2^2 - 1) with N0 = 2 + O(lam^2) (the nonrelativistic kernel 2/(p2^2 - 1) = 1/(E - E2));
  2. the Ward identity: dZ = A(0) + 2 A'(0) + 2 B'(0) from Sigma equals -F1(0)_unren of step 1 (exact in eps);
  3. the subtracted vertices leave no pole: each numerator vanishes at p2^2 = 1 (s22 = s11) at every order in lam,
     and the renormalized self-energy's numerator vanishes to second order there (the off-shell vertex check, 40d);
  4. T^(1) has no lam^0 and no lam^1 part;
  5. the lam^2 part is a multiple of q1.q2 (no s11 term; the s12, s13, s22, s23 coefficients in the ratio 1:-1:-1:1);
  6. chi's pole equals our own -1/3 (26b, from the pole cancellation in E_SE);
  7. negative controls, each must fail a check: F2 of the wrong sign in the subtraction leaves V1's pole; the
     subtraction of V2 left out leaves V2's pole; and the box left out breaks check 4 or 5.
"""

import argparse
import json
import pathlib
import sys
import time
from functools import lru_cache

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_chi_engine as eng  # noqa: E402  (step 1's engine: contraction identities, J(a, b), element products)

eps = eng.eps
D = eng.D
kk, kt = eng.kk, eng.kt
lam = sp.Symbol("lambda")
Es = sp.Symbol("E")
W = sp.Symbol("W")  # p2^2 - 1 = lam^2 W, W = s22 - s11
KU = {1: sp.Symbol("ku1"), 2: sp.Symbol("ku2"), 3: sp.Symbol("ku3")}
s11, s22, s12, s13, s23 = sp.symbols("s11 s22 s12 s13 s23")
SD = {(1, 1): s11, (2, 2): s22, (3, 3): s11, (1, 2): s12, (1, 3): s13, (2, 3): s23}
SYMS = (s11, s22, s12, s13, s23)
Q1Q2 = s12 - s13 - s22 + s23  # q1.q2 with q1 = u1 - u2, q2 = u2 - u3 (times lam^2)


# ------------------------------------------------------------------ traces with the basis t, u1, u2, u3, k
def dot2(a, b):
    if a > b:
        a, b = b, a  # string order: k < t < u1 < u2 < u3
    if a == "k":
        return kk if b == "k" else (kt if b == "t" else KU[int(b[1])])
    if a == "t":
        return sp.Integer(1) if b == "t" else sp.Integer(0)
    return SD[(int(a[1]), int(b[1]))]


@lru_cache(maxsize=None)
def tr_vec(word):
    n = len(word)
    if n == 0:
        return sp.Integer(4)
    if n % 2:
        return sp.Integer(0)
    a, rest = word[0], word[1:]
    tot = 0
    for j, b in enumerate(rest):
        d = dot2(a[1], b[1])
        if d == 0:
            continue
        tot += (-1) ** j * d * tr_vec(rest[:j] + rest[j + 1:])
    return sp.expand(tot)


def tr_el(el, dim=D):
    """Trace of an element {word: coefficient}: contracted pairs removed by step 1's identities, then pairings."""
    acc = {}
    for w, c in el.items():
        for w2, c2 in eng.remove_indices(w, dim).items():
            acc[w2] = acc.get(w2, 0) + c * c2
    return sp.expand(sum(sp.expand(c) * tr_vec(w) for w, c in acc.items() if c != 0))


def pslash(i, with_k=False):
    """p_i + 1 (or p_i - k + 1) as an element, p_i = E t + lam u_i."""
    comp = {"t": Es, f"u{i}": lam, "m": 1}
    if with_k:
        comp["k"] = -1
    return eng.vec(**comp)


G0 = eng.vec(t=1)


# ------------------------------------------------------------------ series helpers
def trunc(expr, n):
    expr = sp.expand(expr)
    if expr == 0:
        return sp.Integer(0)
    p = sp.Poly(expr, lam)
    return sp.Add(*[c * lam ** m[0] for m, c in p.terms() if m[0] <= n])


def E_series(n):
    return sp.series(sp.sqrt(1 - lam ** 2 * s11), lam, 0, n + 1).removeO()


def lam_coeffs(expr, n):
    expr = sp.expand(expr)
    if expr == 0:
        return [sp.Integer(0)] * (n + 1)
    p = sp.Poly(expr, lam)
    out = [sp.Integer(0)] * (n + 1)
    for m, c in p.terms():
        if m[0] <= n:
            out[m[0]] = c
    return out


# ------------------------------------------------------------------ the loop integral
@lru_cache(maxsize=None)
def pairing(a, b, c):
    """Sum over the pairings of the multiset u1^a u2^b u3^c of the products of the u_i.u_j."""
    if a + b + c == 0:
        return sp.Integer(1)
    if (a + b + c) % 2:
        return sp.Integer(0)
    cnt = [a, b, c]
    i = next(j for j in range(3) if cnt[j] > 0)
    cnt[i] -= 1
    tot = 0
    for j in range(3):
        if cnt[j] == 0:
            continue
        rest = list(cnt)
        rest[j] -= 1
        tot += cnt[j] * SD[(min(i, j) + 1, max(i, j) + 1)] * pairing(*rest)
    return sp.expand(tot)


@lru_cache(maxsize=None)
def scalar_int(i, j, n, a0, b0):
    """int_J kk^i kt^j (kk - kt^2)^n / (kk^a0 B0^b0) / Gamma(1 + eps), divided by prod_{m<n} (D - 1 + 2m)."""
    B0s = sp.Symbol("B0s")
    red = sp.expand(kk ** i * ((kk - B0s) / 2) ** j * (kk - ((kk - B0s) / 2) ** 2) ** n)
    tot = 0
    for (ii, jj), cc in sp.Poly(red, kk, B0s).terms():
        ipow, bpow = ii - a0, b0 - jj
        tot += cc * (-1) ** (ipow + bpow) * eng.J(-ipow, bpow)
    den = sp.Integer(1)
    for m in range(n):
        den *= (D - 1 + 2 * m)
    return sp.cancel(tot / den)


def k_int(expr, a0, b0):
    """int_J expr / (kk^a0 B0^b0) / Gamma(1 + eps); expr a polynomial in kk, kt, ku1, ku2, ku3."""
    expr = sp.expand(expr)
    if expr == 0:
        return sp.Integer(0)
    tot = 0
    for (i, j, a, b, c), cc in sp.Poly(expr, kk, kt, KU[1], KU[2], KU[3]).terms():
        if (a + b + c) % 2:
            continue
        tot += cc * pairing(a, b, c) * scalar_int(i, j, (a + b + c) // 2, a0, b0)
    return tot


def loop(num, props, order):
    """(1/4) int_J num / (k^2 prod_i ((p_i - k)^2 - 1)), through lam^order. props: list of (i, w_i) with
    w_i = p_i^2 - 1 (a polynomial in lam). num must already have E replaced by its series."""
    e1 = E_series(order) - 1
    X = [2 * (e1 * kt + lam * KU[i]) - wi for i, wi in props]
    np_ = len(props)
    total = 0
    # all exponent tuples with sum m <= order (each X is O(lam))
    def tuples(k, m):
        if k == 0:
            yield ()
            return
        for a in range(m + 1):
            for rest in tuples(k - 1, m - a):
                yield (a,) + rest
    for m in range(order + 1):
        fac = 0
        for tup in tuples(np_, m):
            if sum(tup) != m:
                continue
            term = sp.Integer(1)
            for x, n in zip(X, tup):
                term *= x ** n
            fac += term
        fac = trunc(fac, order)
        integrand = trunc(sp.expand(num * fac), order)
        if integrand == 0:
            continue
        total += k_int(integrand, 1, np_ + m)
    return sp.expand(sp.Rational(1, 4) * total)


def subs_E(expr, order):
    return trunc(sp.expand(expr).subs(Es, E_series(order)), order)


# ------------------------------------------------------------------ the self-energy, A(w) p + B(w)
def self_energy(nw):
    """Sigma(p) = A(w) p + B(w), w = p^2 - 1, as series through w^nw (hard region, rest frame p = r t)."""
    wv = sp.Symbol("w")
    r = sp.series(sp.sqrt(1 + wv), wv, 0, nw + 1).removeO()
    num = eng.product(eng.gam("nu"), eng.vec(t=Es, k=-1, m=1), eng.gam("nu"))  # gamma^nu (r t - k + 1) gamma_nu
    trA = tr_el(eng.product(G0, num)) / 4  # Tr[t Sigma_num]/4 = r A_num
    trB = tr_el(num) / 4                   # Tr[Sigma_num]/4 = B_num
    X = 2 * (r - 1) * kt - wv

    def integ(expr):
        expr = sp.expand(expr.subs(Es, r))
        tot = 0
        for m in range(nw + 1):
            integrand = sp.expand(expr * X ** m)
            # truncate in w
            pw = sp.Poly(integrand, wv)
            integrand = sp.Add(*[c * wv ** d[0] for d, c in pw.terms() if d[0] <= nw])
            tot += eng_k_int_w(integrand, 1, 1 + m)
        tot = sp.expand(sp.Rational(1, 4) * tot)
        pw = sp.Poly(tot, wv)
        return [sp.cancel(sum(c for d, c in pw.terms() if d[0] == n)) for n in range(nw + 1)]

    rA = integ(trA)   # series of r A
    Bc = integ(trB)
    rinv = sp.series(1 / sp.sqrt(1 + wv), wv, 0, nw + 1).removeO()
    rinv_c = [rinv.coeff(wv, n) for n in range(nw + 1)]
    Ac = [sp.cancel(sum(rA[i] * rinv_c[n - i] for i in range(n + 1))) for n in range(nw + 1)]
    return Ac, Bc


def eng_k_int_w(expr, a0, b0):
    """k_int for an integrand in kk, kt only (other symbols, w among them, in the coefficients)."""
    expr = sp.expand(expr)
    if expr == 0:
        return sp.Integer(0)
    tot = 0
    for (i, j), cc in sp.Poly(expr, kk, kt).terms():
        tot += cc * scalar_int(i, j, 0, a0, b0)
    return tot


# ------------------------------------------------------------------ the pieces of T
def form_factors():
    d = json.loads((HERE / "d1_chi_engine.json").read_text())
    loc = {"epsilon": eps}
    f1 = [sp.Integer(0)] + [sp.sympify(d["F1_minus_F1_0_exact"][f"Q^{n}"], locals=loc) for n in (1, 2)]
    f2 = [sp.sympify(d["F2_exact"][f"Q^{n}"], locals=loc) for n in (0, 1)]
    F10 = sp.sympify(d["F1_0_unrenormalized_exact"], locals=loc)
    return f1, f2, F10


def G_vertex(i_out, i_in, f1, f2, signF2=1):
    """G(q) = (F1(Q) - F1(0)) gamma^0 + F2(Q) (1/4)[q, gamma^0], q = p_out - p_in = lam (u_out - u_in)."""
    Q = lam ** 2 * (SD[tuple(sorted((i_out, i_out)))] - 2 * SD[tuple(sorted((i_out, i_in)))]
                    + SD[tuple(sorted((i_in, i_in)))])
    F1m = sum(c * Q ** n for n, c in enumerate(f1))
    F2v = sum(c * Q ** n for n, c in enumerate(f2))
    qv = eng.vec(**{f"u{i_out}": lam, f"u{i_in}": -lam})
    comm = {}
    eng.el_add(comm, eng.product(qv, G0), sp.Rational(1, 4))
    eng.el_add(comm, eng.product(G0, qv), -sp.Rational(1, 4))
    el = {}
    eng.el_add(el, G0, F1m)
    eng.el_add(el, comm, signF2 * F2v)
    return el


def divide_by_W(coeffs, power):
    """Each lam coefficient, written with s22 = s11 + W, must vanish to order W^(power - 1); returns the quotients
    (as functions of the s symbols again) and whether the division was exact."""
    exact = True
    out = []
    for c in coeffs:
        cw = sp.expand(sp.expand(c).subs(s22, s11 + W))
        if cw == 0:
            out.append(sp.Integer(0))
            continue
        pw = sp.Poly(cw, W)
        low = [sp.cancel(sum(cc for d, cc in pw.terms() if d[0] == n)) for n in range(power)]
        if any(x != 0 for x in low):
            exact = False
        q = sp.Add(*[cc * W ** (d[0] - power) for d, cc in pw.terms() if d[0] >= power])
        out.append(sp.expand(q.subs(W, s22 - s11)))
    return out, exact


def raw_pieces(order):
    """The loop integrals and subtraction terms, computed once; T^(1) is assembled from them by assemble()."""
    t0 = time.time()
    raw = {}
    f1, f2, F10 = form_factors()
    w2 = lam ** 2 * (s22 - s11)
    on = sp.Integer(0)
    nN = order + 2   # vertex numerators (one exact propagator 1/(lam^2 W))
    nS = order + 4   # self-energy numerator (two exact propagators)
    raw.update(order=order, nN=nN, nS=nS, F10=F10)

    # T^(0) numerator; also the vertex counterterm's trace
    N0 = subs_E(sp.Rational(1, 8) * tr_el(eng.product(pslash(1), G0, pslash(2), G0, pslash(3))), nN)
    raw["N0"] = N0

    # V1: (1/8) Tr[(p1+1) Lam(p1, p2) (p2+1) gamma^0 (p3+1)]
    num = sp.Rational(1, 8) * tr_el(eng.product(pslash(1), eng.gam("nu"), pslash(1, True), G0, pslash(2, True),
                                               eng.gam("nu"), pslash(2), G0, pslash(3)))
    raw["V1"] = loop(subs_E(num, nN), [(1, on), (2, w2)], nN)
    for sg in (1, -1):
        raw[f"FF1_{sg}"] = subs_E(sp.Rational(1, 8) * tr_el(eng.product(pslash(1), G_vertex(1, 2, f1, f2, sg),
                                                                       pslash(2), G0, pslash(3))), nN)
    raw["t_V1"] = round(time.time() - t0, 1)

    # V2: (1/8) Tr[(p1+1) gamma^0 (p2+1) Lam(p2, p3) (p3+1)]
    num = sp.Rational(1, 8) * tr_el(eng.product(pslash(1), G0, pslash(2), eng.gam("nu"), pslash(2, True), G0,
                                               pslash(3, True), eng.gam("nu"), pslash(3)))
    raw["V2"] = loop(subs_E(num, nN), [(2, w2), (3, on)], nN)
    raw["FF2"] = subs_E(sp.Rational(1, 8) * tr_el(eng.product(pslash(1), G0, pslash(2), G_vertex(2, 3, f1, f2, 1),
                                                              pslash(3))), nN)
    raw["t_V2"] = round(time.time() - t0, 1)

    # SE: (1/8) Tr[(p1+1) gamma^0 (p2+1) Sigma_R(p2) (p2+1) gamma^0 (p3+1)], Sigma_R = A_R p2 + B_R
    nw = nS // 2
    Ac, Bc = self_energy(nw)
    dm = sp.cancel(Ac[0] + Bc[0])
    dZ = sp.cancel(Ac[0] + 2 * Ac[1] + 2 * Bc[1])
    AR = [sp.cancel(Ac[0] - dZ)] + Ac[1:]
    BR = [sp.cancel(Bc[0] - dm + dZ)] + Bc[1:]
    asym, bsym = sp.symbols("a_sig b_sig")
    numS = sp.expand(sp.Rational(1, 8) * tr_el(eng.product(pslash(1), G0, pslash(2),
                                                           eng.vec(t=asym * Es, u2=asym * lam, m=bsym),
                                                           pslash(2), G0, pslash(3))))
    Aw = sum(c * w2 ** n for n, c in enumerate(AR))
    Bw = sum(c * w2 ** n for n, c in enumerate(BR))
    raw["SE"] = subs_E(sp.expand(numS.coeff(asym) * Aw + numS.coeff(bsym) * Bw), nS)
    raw.update(dm=dm, dZ=dZ, A_series=Ac, B_series=Bc)
    raw["t_SE"] = round(time.time() - t0, 1)

    # B
    num = sp.Rational(1, 8) * tr_el(eng.product(pslash(1), eng.gam("nu"), pslash(1, True), G0, pslash(2, True), G0,
                                               pslash(3, True), eng.gam("nu"), pslash(3)))
    raw["B"] = loop(subs_E(num, order), [(1, on), (2, w2), (3, on)], order)
    raw["t_B"] = round(time.time() - t0, 1)
    return raw


def assemble(raw, signF2=1, drop_FF2=False, drop_box=False):
    """T^(1) through lam^order from the raw pieces: the exact propagators divided out (numerators at lam^n give T
    at lam^(n - 2) for the vertices and lam^(n - 4) for SE), with the division checked to be exact."""
    order, nN, nS, F10 = raw["order"], raw["nN"], raw["nS"], raw["F10"]
    V1n = sp.expand(raw["V1"] - F10 * raw["N0"] - raw[f"FF1_{signF2}"])
    V2n = sp.expand(raw["V2"] - F10 * raw["N0"] - (0 if drop_FF2 else raw["FF2"]))
    cV1, cV2, cSE = lam_coeffs(V1n, nN), lam_coeffs(V2n, nN), lam_coeffs(raw["SE"], nS)
    qV1, ok1 = divide_by_W(cV1, 1)
    qV2, ok2 = divide_by_W(cV2, 1)
    qSE, okS = divide_by_W(cSE, 2)
    # the numerators' lowest orders must vanish (a constant cannot be divisible by W)
    ok1 = ok1 and all(sp.cancel(cV1[n]) == 0 for n in range(2))
    ok2 = ok2 and all(sp.cancel(cV2[n]) == 0 for n in range(2))
    okS = okS and all(sp.cancel(cSE[n]) == 0 for n in range(4))
    pieces = {"B": [sp.Integer(0)] * (order + 1) if drop_box else lam_coeffs(raw["B"], order),
              "V1": [qV1[n + 2] for n in range(order + 1)],
              "V2": [qV2[n + 2] for n in range(order + 1)],
              "SE": [qSE[n + 4] for n in range(order + 1)]}
    total = [sp.expand(sum(pieces[k][n] for k in pieces)) for n in range(order + 1)]
    return total, pieces, {"V1": ok1, "V2": ok2, "SE": okS}


def linear_form(expr):
    """Coefficients of the five symbols in a linear form; also whether expr is exactly that linear form."""
    expr = sp.expand(expr)
    co = {str(s): sp.cancel(expr.coeff(s)) for s in SYMS}
    rest = sp.cancel(expr - sum(sp.sympify(co[str(s)]) * s for s in SYMS))
    return co, rest == 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--order", type=int, default=2)
    args = ap.parse_args()
    order = args.order
    t0 = time.time()
    raw = raw_pieces(order)
    total, pieces, pole_free = assemble(raw)
    info = {"N0_lam0": sp.expand(raw["N0"]).subs(lam, 0), "dZ": raw["dZ"], "dm": raw["dm"], "F10": raw["F10"],
            "pole_free": pole_free, "seconds": round(time.time() - t0, 1),
            "timing": {k: raw[k] for k in ("t_V1", "t_V2", "t_SE", "t_B")}}
    checks = {}
    checks["1_T0_numerator_is_2_at_lam0"] = sp.simplify(info["N0_lam0"] - 2) == 0
    checks["2_Ward_dZ_equals_minus_F1(0)_unren"] = sp.simplify(info["dZ"] + info["F10"]) == 0
    checks["3_no_pole_left_V1_V2_SE"] = all(info["pole_free"].values())
    checks["4_no_lam0_no_lam1"] = all(sp.cancel(total[n]) == 0 for n in range(min(order, 1) + 1))
    res = {"order": order, "info_seconds": info["seconds"], "timing": info["timing"],
           "pole_free": {k: bool(v) for k, v in info["pole_free"].items()},
           "dm": str(sp.factor(info["dm"])), "dZ": str(sp.factor(info["dZ"]))}
    if order < 2:
        print(json.dumps(res, indent=1), {k: bool(v) for k, v in checks.items()})
        print("lam^0 pieces:", {k: str(sp.cancel(v[0])) for k, v in pieces.items()})
        return 0
    co, is_lin = linear_form(total[2])
    chi = sp.cancel(co["s12"])
    ratio_ok = (sp.cancel(co["s11"]) == 0 and sp.cancel(co["s13"] + chi) == 0 and sp.cancel(co["s22"] + chi) == 0
                and sp.cancel(co["s23"] - chi) == 0)
    checks["5_lam2_is_chi_times_q1.q2"] = bool(is_lin and ratio_ok)
    laurent = sp.series(chi, eps, 0, 2).removeO()
    chi_m1 = sp.cancel(laurent.coeff(eps, -1))
    chi_0 = sp.cancel(laurent.coeff(eps, 0))
    chi_1 = sp.cancel(laurent.coeff(eps, 1))
    checks["6_chi_pole_is_our_-1/3"] = chi_m1 == sp.Rational(-1, 3)

    # negative controls
    _, _, pc = assemble(raw, signF2=-1)
    c_sign = not pc["V1"]
    _, _, pc2 = assemble(raw, drop_FF2=True)
    c_ff2 = not pc2["V2"]
    tc3, _, _ = assemble(raw, drop_box=True)
    co3, lin3 = linear_form(tc3[2])
    chi3 = sp.cancel(co3["s12"])
    box_ok3 = (all(sp.cancel(tc3[n]) == 0 for n in range(2)) and lin3 and sp.cancel(co3["s11"]) == 0
               and sp.cancel(co3["s13"] + chi3) == 0 and sp.cancel(co3["s22"] + chi3) == 0
               and sp.cancel(co3["s23"] - chi3) == 0)
    c_box = not box_ok3
    checks["7_negative_controls_fail"] = c_sign and c_ff2 and c_box
    checks = {k: bool(v) for k, v in checks.items()}

    def lf(expr):
        c, lin = linear_form(expr)
        return {"coefficients": {k: str(sp.factor(v)) for k, v in c.items()}, "is_linear_form": bool(lin)}

    out = {
        "stage": "W5 D1 part 2, step 2 (NOTES 45b): chi of delta H_3 in d dimensions from its own amplitude",
        "units": "alpha/pi; D = 4 - 2 eps; (4 pi)^eps Gamma(1 + eps) pulled out per loop; m = 1; "
                 "T^(1) = chi q1.q2 at lam^2, q1.q2 the 4-vector product (= -q1vec.q2vec)",
        "method": "hard region (Taylor expansion around t = (1, 0) of every loop propagator), Feynman gauge, "
                  "on-shell renormalization, exact tree propagators, form factors subtracted in JCP05's eq. A1 form "
                  "with step 1's own F1 (through Q^2) and F2 (through Q^1)",
        "chi_exact_in_eps": str(sp.factor(chi)),
        "chi_laurent": {"eps^-1": str(chi_m1), "eps^0": str(chi_0), "eps^1": str(chi_1)},
        "T1_lam2_total": lf(total[2]),
        "T1_lam2_pieces": {k: lf(v[2]) for k, v in pieces.items()},
        "T1_lam0_pieces": {k: str(sp.factor(sp.cancel(v[0]))) for k, v in pieces.items()},
        "renormalization": {"dm": str(sp.factor(info["dm"])), "dZ": str(sp.factor(info["dZ"])),
                            "F1_0_unren_step1": str(sp.factor(info["F10"]))},
        "pole_free": {k: bool(v) for k, v in info["pole_free"].items()},
        "negative_controls": {
            "F2_wrong_sign_leaves_V1_pole": bool(c_sign),
            "V2_subtraction_left_out_leaves_V2_pole": bool(c_ff2),
            "box_left_out_breaks_check_4_or_5": bool(c_box),
            "box_left_out_lam2_form": lf(tc3[2]),
            "box_left_out_lam0": str(sp.factor(sp.cancel(tc3[0]))),
        },
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "inputs": ["helium/w5/d1_chi_engine.json (step 1, our own): F1 - F1(0) through Q^2, F2 through Q^1, "
                   "F1(0) before renormalization",
                   "helium/w5/d1_chi_engine.py (step 1's engine, imported)"],
        "seconds_main_run": info["seconds"],
    }
    (HERE / "d1_chi_hard.json").write_text(json.dumps({k: v for k, v in out.items() if k != "seconds_main_run"},
                                                      indent=1, sort_keys=True) + "\n")
    lines = ["W5 stage D1 part 2, step 2: chi of delta H_3 in d dimensions from its own amplitude (NOTES 45b)",
             "Units: " + out["units"], "Method: " + out["method"], ""]
    lines.append(f"  chi (exact in eps): {out['chi_exact_in_eps']}")
    lines.append(f"  chi = ({chi_m1})/eps + ({chi_0}) + ({chi_1}) eps + O(eps^2)")
    lines.append("  T^(1) at lam^2, total: " + json.dumps(out["T1_lam2_total"]))
    for k, v in out["T1_lam2_pieces"].items():
        lines.append(f"  piece {k} at lam^2: " + json.dumps(v))
    lines.append("  pieces at lam^0: " + json.dumps(out["T1_lam0_pieces"]))
    lines.append("  renormalization: " + json.dumps(out["renormalization"]))
    lines.append("  negative controls: " + json.dumps({k: v for k, v in out["negative_controls"].items()
                                                       if not isinstance(v, dict)}))
    lines.append("")
    for k, v in checks.items():
        lines.append(f"  check {k}: {v}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    (HERE / "d1_chi_hard_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"({round(time.time() - t0, 1)} s)")
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
