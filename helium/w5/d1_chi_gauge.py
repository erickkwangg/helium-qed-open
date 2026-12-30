#!/usr/bin/env python3
"""W5 stage D1 part 2, step 4 (NOTES 45b, 46h item 2): chi of delta H_3 in a general covariant gauge.

    python helium/w5/d1_chi_gauge.py            # writes d1_chi_gauge.json and d1_chi_gauge_output.txt
    python helium/w5/d1_chi_gauge.py --order 0  # a quick run through lam^0 only (vertex through s^2); writes nothing

Pushed before its output. No printed value is read. Inputs: step 2's and step 2b's committed outputs
(d1_chi_hard.json, d1_chi_sym.json, our own) for the Feynman-gauge kernel and chi, and the code of steps 1 and 2
(d1_chi_engine.py, d1_chi_hard.py: contraction identities, J(a, b), the hard-region loop, the symbols).
Units as in step 2: alpha/pi, m = 1, D = 4 - 2 eps, (4 pi)^eps Gamma(1 + eps) pulled out per loop.

The gauge. Step 2 used Feynman gauge, photon propagator -i g_{mu nu}/k^2. A general covariant gauge has
-i [g_{mu nu} - a k_mu k_nu/k^2]/k^2, a = 1 - xi (a = 0 Feynman, a = 1 Landau). Every one-loop piece is linear in a:
X(a) = X_F + a X_a. The gauge part X_a is step 2's piece with the pair gamma^nu ... gamma_nu replaced by -k ... k
(slashed) and one more 1/k^2, so the on-shell integrals J(a0, b) with a0 = 2 in place of 1. Everything else is step 2:
the hard region, the exact tree propagators S(p2), on-shell renormalization (Lam_R = Lam - F1(0)_unren gamma^0,
Sigma_R = Sigma - dm - dZ (p - 1)), and the subtraction of the tree with one vertex's form factor G(q).

What is computed, exact in eps:
  - the gauge part of the on-shell vertex: step 1's Breit-frame projections on gamma_mu, P_mu and q_mu, with
    k ... k in place of gamma^nu ... gamma_nu, through s^6 (step 1's order);
  - the gauge part of Sigma, A_a(w) p + B_a(w), through w^3, and with it dm_a and dZ_a (step 2's formulas);
  - the gauge part of each of B, V1, V2 and SE through lam^2, the counterterms' gauge parts included as in step 2,
    the V numerators divided by p2^2 - 1 and SE's by (p2^2 - 1)^2 exactly (step 2's divide_by_W);
  - G = (1/4) int_J (1/8) Tr[(p1 + 1) g0 (p2 - k + 1) g0 (p3 + 1)] / (k^4 ((p2 - k)^2 - 1)), one propagator only.
    A prediction, from k = (p - 1) - (p - k - 1) next to an on-shell spin projector, (p1 + 1)(p1 - 1) = p1^2 - 1 = 0,
    and the same next to the numerator p2 + 1 of the exact S(p2), with scaleless integrals zero: each diagram's gauge
    part reduces to G, B_a = SE_a = -G and V1_a = V2_a = +G, so they cancel in the sum without any symmetrization.
    45b asked only that the gauge term drop out of the sum (of the symmetrized kernel, 46h), not of each diagram.

Checks (all must pass; the JSON records each):
  1. the vertex's gauge part vanishes: all three projections, at every order through s^6; so F1 - F1(0), F2 and
     F1(0) before renormalization have no gauge part, and step 2's subtraction is the same in every gauge;
  2. dm_a = 0 and dZ_a = 0, exact in eps (the on-shell mass and, in dimensional regularization with one eps, Z2 do
     not depend on the gauge), so the Ward identity dZ = -F1(0)_unren holds in every gauge;
  3. no pole is left: the V1_a and V2_a numerators divide exactly by p2^2 - 1 and SE_a's by (p2^2 - 1)^2;
  4. the gauge parts cancel in the sum B + V1 + V2 + SE: (a) the sum of the divided pieces is zero at lam^0, lam^1
     and lam^2; (b) the combined numerator lam^4 W^2 B_a + lam^2 W (V1_a + V2_a) + SE_a, before any division, is zero
     through lam^6;
  5. each diagram's gauge part is not zero at lam^0: the cancellation is between diagrams;
  6. the Ward pattern: B_a = SE_a = -G and V1_a = V2_a = +G at lam^0, lam^1 and lam^2;
  7. chi(a): step 2's committed lam^2 kernel plus a times the gauge part, symmetrized as in step 2b
     (p2 -> p1 + p3 - p2), is chi(a) q1.q2 with chi(a) equal to step 2b's committed chi for every a;
  8. negative controls, each must fail: the gauge term in the box alone (others left out) leaves a nonzero sum; the
     gauge part of V1 with the wrong sign leaves a nonzero sum; and with the external electrons off the shell
     (E^2 = 1 - lam^2 (s11 - c), so p1^2 - 1 = p3^2 - 1 = lam^2 c, c a new symbol) the combined numerator of check 4b
     is not zero through lam^6, while it is at c = 0; and check 1's vanishing is a cancellation: at least two
     single terms (n1, n2, lam order) of the gamma and of the P projection integrate to nonzero values (the q
     projection vanishes in Feynman gauge too, step 1's flag Pi_q_vanishes, so its count is only recorded);
  9. exact: no floating-point number anywhere in the computed pieces (the quick run found the engine's sign factor
     becoming a float for a0 = 2; this script uses exact copies of the three integral routines).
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
import d1_chi_engine as eng  # noqa: E402  (step 1's engine: contraction identities, J(a, b), the Breit frame)
import d1_chi_hard as hard  # noqa: E402  (step 2: the symbols, traces with t, u1, u2, u3, k; k_int; divide_by_W)
import d1_chi_sym as sym  # noqa: E402  (step 2b: the relabelling p2 -> p1 + p3 - p2)

eps, D = eng.eps, eng.D
kk, kt, kz = eng.kk, eng.kt, eng.kz
lam, Es, Wsym, KU = hard.lam, hard.Es, hard.W, hard.KU
s11, s22, s12, s13, s23 = hard.s11, hard.s22, hard.s12, hard.s13, hard.s23
SYMS, Q1Q2 = hard.SYMS, hard.Q1Q2
A_GAUGE = sp.Symbol("a")        # a = 1 - xi
C_OFF = sp.Symbol("c_off")      # control 8c: p1^2 - 1 = p3^2 - 1 = lam^2 c_off
KS = eng.vec(k=1)               # slashed k
G0 = hard.G0
pslash = hard.pslash


# ------------------------------------------------------------------ exact integral routines for a0 >= 2
# Steps 1 and 2 write the sign of kk^ipow / B0^bpow as (-1) ** (ipow + bpow) with Python integers. With a0 = 1 the
# exponent is never negative where J is nonzero (ipow >= -1, bpow >= 1), but with a0 = 2 it can be, and Python then
# returns the float -1.0. These are steps 1 and 2's routines with an exact sign; steps 1 and 2 are not changed.
def sign(n):
    return 1 if n % 2 == 0 else -1


@lru_cache(maxsize=None)
def scalar_int(i, j, n, a0, b0):
    """d1_chi_hard.scalar_int with an exact sign."""
    B0s = sp.Symbol("B0s")
    red = sp.expand(kk ** i * ((kk - B0s) / 2) ** j * (kk - ((kk - B0s) / 2) ** 2) ** n)
    tot = 0
    for (ii, jj), cc in sp.Poly(red, kk, B0s).terms():
        ipow, bpow = ii - a0, b0 - jj
        tot += cc * sign(ipow + bpow) * eng.J(-ipow, bpow)
    den = sp.Integer(1)
    for m in range(n):
        den *= (D - 1 + 2 * m)
    return sp.cancel(tot / den)


def k_int(expr, a0, b0):
    """d1_chi_hard.k_int with the exact scalar_int above."""
    expr = sp.expand(expr)
    if expr == 0:
        return sp.Integer(0)
    tot = 0
    for (i, j, a, b, c), cc in sp.Poly(expr, kk, kt, KU[1], KU[2], KU[3]).terms():
        if (a + b + c) % 2:
            continue
        tot += cc * hard.pairing(a, b, c) * scalar_int(i, j, (a + b + c) // 2, a0, b0)
    return tot


def k_int_w(expr, a0, b0):
    """d1_chi_hard.eng_k_int_w with the exact scalar_int above."""
    expr = sp.expand(expr)
    if expr == 0:
        return sp.Integer(0)
    tot = 0
    for (i, j), cc in sp.Poly(expr, kk, kt).terms():
        tot += cc * scalar_int(i, j, 0, a0, b0)
    return tot


def k_integral(poly, a0, b0):
    """d1_chi_engine.k_integral (the Breit frame's single direction z) with an exact sign."""
    poly = sp.Poly(sp.expand(poly), kk, kt, kz)
    total = 0
    B0s = sp.Symbol("B0s")
    for (i, j, l), c in poly.terms():
        if l % 2:
            continue
        n = l // 2
        df = sp.Integer(1)
        for m in range(1, 2 * n, 2):
            df *= m
        den = sp.Integer(1)
        for m in range(n):
            den *= (D - 1 + 2 * m)
        red = sp.expand(c * (-1) ** n * df / den * kk ** i * kt ** j * (kk - kt ** 2) ** n)
        red = sp.expand(red.subs(kt, (kk - B0s) / 2))
        for (ii, jj), cc in sp.Poly(red, kk, B0s).terms():
            ipow, bpow = ii - a0, b0 - jj
            total += cc * sign(ipow + bpow) * eng.J(-ipow, bpow)
    return sp.expand(total)


def has_float(*exprs):
    return any(bool(sp.sympify(e).atoms(sp.Float)) for e in exprs)


# ------------------------------------------------------------------ kinematics with an optional off-shell parameter
def E_ser(n, c=0):
    """E through lam^n, E^2 = 1 - lam^2 (s11 - c); c = 0 is step 2's shell p1^2 = p3^2 = 1."""
    return sp.series(sp.sqrt(1 - lam ** 2 * (s11 - c)), lam, 0, n + 1).removeO()


def subs_E(expr, n, c=0):
    return hard.trunc(sp.expand(expr).subs(Es, E_ser(n, c)), n)


def loop_g(num, props, order, a0, c=0):
    """(1/4) int_J num / (k^(2 a0) prod_i ((p_i - k)^2 - 1)) through lam^order: step 2's loop() with the photon's
    power a0 (1 Feynman, 2 the gauge term) and E from E_ser(order, c). props: (i, w_i), w_i = p_i^2 - 1."""
    e1 = E_ser(order, c) - 1
    X = [2 * (e1 * kt + lam * KU[i]) - wi for i, wi in props]
    npr = len(props)

    def tuples(k, m):
        if k == 0:
            yield ()
            return
        for x in range(m + 1):
            for rest in tuples(k - 1, m - x):
                yield (x,) + rest

    total = 0
    for m in range(order + 1):
        fac = 0
        for tup in tuples(npr, m):
            if sum(tup) != m:
                continue
            term = sp.Integer(1)
            for x, n in zip(X, tup):
                term *= x ** n
            fac += term
        fac = hard.trunc(fac, order)
        integrand = hard.trunc(sp.expand(num * fac), order)
        if integrand == 0:
            continue
        total += k_int(integrand, a0, npr + m)
    return sp.expand(sp.Rational(1, 4) * total)


# ------------------------------------------------------------------ check 1: the vertex's gauge part (Breit frame)
def vertex_projections_gauge(order_s):
    """Step 1's vertex_projections with -k ... k in place of gamma^nu ... gamma_nu and 1/k^4 (a0 = 2).
    Also returns, per projection, how many single terms (n1, n2, lam order) of the expansion integrate to a nonzero
    value: a control on check 1, since a vanishing sum of nonzero terms is a cancellation, not an empty sum."""
    s = eng.s
    Ev = sp.series(sp.sqrt(1 + lam ** 2 * s ** 2 / 4), lam, 0, order_s + 1).removeO()
    kP = (Ev - 1) * kt - lam * s / 2 * kz
    kPp = (Ev - 1) * kt + lam * s / 2 * kz
    Np = eng.vec(t=Ev, z=-lam * s / 2, k=-1, m=1)
    Npp = eng.vec(t=Ev, z=lam * s / 2, k=-1, m=1)
    left = eng.vec(t=Ev, z=lam * s / 2, m=1)
    right = eng.vec(t=Ev, z=-lam * s / 2, m=1)
    out, nonzero_terms = {}, {}
    for name, O in (("gamma", None), ("P", {"t": 2 * Ev}), ("q", {"z": lam * s})):
        if O is None:
            el = eng.product(left, KS, Npp, eng.gam("mu"), Np, KS, right, eng.gam("mu"))
        else:
            el = eng.product(left, KS, Npp, eng.vec(**O), Np, KS, right)
        num = eng.series_trunc(-eng.trace_element(el), order_s)
        total = 0
        nz = 0
        for n1 in range(order_s + 1):
            for n2 in range(order_s + 1 - n1):
                fac = eng.series_trunc(sp.expand((2 * kP) ** n1 * (2 * kPp) ** n2), order_s)
                integrand = eng.series_trunc(sp.expand(num * fac), order_s)
                if integrand == 0:
                    continue
                for o in range(order_s + 1):
                    co = integrand.coeff(lam, o)
                    if co == 0:
                        continue
                    term = k_integral(co, 2, n1 + n2 + 2)
                    if sp.expand(term) != 0:
                        nz += 1
                    total += lam ** o * term
        out[name] = sp.expand(sp.Rational(1, 4) * total)
        nonzero_terms[name] = nz
    return out, nonzero_terms


# ------------------------------------------------------------------ the self-energy's gauge part
def self_energy_gauge(nw):
    """Sigma_a(p) = A_a(w) p + B_a(w) through w^nw (hard region, rest frame p = r t), numerator -k (r t - k + 1) k."""
    wv = sp.Symbol("w")
    r = sp.series(sp.sqrt(1 + wv), wv, 0, nw + 1).removeO()
    num = {}
    eng.el_add(num, eng.product(KS, eng.vec(t=Es, k=-1, m=1), KS), -1)
    trA = hard.tr_el(eng.product(G0, num)) / 4
    trB = hard.tr_el(num) / 4
    X = 2 * (r - 1) * kt - wv

    def integ(expr):
        expr = sp.expand(expr.subs(Es, r))
        tot = 0
        for m in range(nw + 1):
            integrand = sp.expand(expr * X ** m)
            pw = sp.Poly(integrand, wv)
            integrand = sp.Add(*[c * wv ** d[0] for d, c in pw.terms() if d[0] <= nw])
            tot += k_int_w(integrand, 2, 1 + m)
        tot = sp.expand(sp.Rational(1, 4) * tot)
        if tot == 0:
            return [sp.Integer(0)] * (nw + 1)
        pw = sp.Poly(tot, wv)
        return [sp.cancel(sum(c for d, c in pw.terms() if d[0] == n)) for n in range(nw + 1)]

    rA = integ(trA)
    Bc = integ(trB)
    rinv = sp.series(1 / sp.sqrt(1 + wv), wv, 0, nw + 1).removeO()
    rinv_c = [rinv.coeff(wv, n) for n in range(nw + 1)]
    Ac = [sp.cancel(sum(rA[i] * rinv_c[n - i] for i in range(n + 1))) for n in range(nw + 1)]
    return Ac, Bc


# ------------------------------------------------------------------ the four diagrams' gauge parts
def trace8(*factors):
    return sp.Rational(1, 8) * hard.tr_el(eng.product(*factors))


def gauge_pieces(order, c=0, vertex_gauge_zero=True):
    """Numerators of the gauge parts of B, V1, V2, SE (coefficient of a), and G; c the off-shell parameter."""
    t0 = time.time()
    nN, nS = order + 2, order + 4
    w13 = lam ** 2 * c
    w2 = lam ** 2 * (s22 - s11 + c)
    raw = {"order": order, "nN": nN, "nS": nS, "c": c}
    # V1: -(1/8) Tr[(p1+1) k (p1-k+1) g0 (p2-k+1) k (p2+1) g0 (p3+1)] / k^4
    num = -trace8(pslash(1), KS, pslash(1, True), G0, pslash(2, True), KS, pslash(2), G0, pslash(3))
    raw["V1"] = loop_g(subs_E(num, nN, c), [(1, w13), (2, w2)], nN, 2, c)
    raw["t_V1"] = round(time.time() - t0, 1)
    num = -trace8(pslash(1), G0, pslash(2), KS, pslash(2, True), G0, pslash(3, True), KS, pslash(3))
    raw["V2"] = loop_g(subs_E(num, nN, c), [(2, w2), (3, w13)], nN, 2, c)
    raw["t_V2"] = round(time.time() - t0, 1)
    # the vertex counterterm and the form-factor subtraction have no gauge part when check 1 passes; otherwise this
    # assembly is not step 2's in that gauge, and check 7 is not established (the flag is recorded)
    raw["vertex_gauge_zero"] = bool(vertex_gauge_zero)
    # SE: Sigma_a renormalized with its own dm_a, dZ_a
    nw = nS // 2
    Ac, Bc = self_energy_gauge(nw)
    dm = sp.cancel(Ac[0] + Bc[0])
    dZ = sp.cancel(Ac[0] + 2 * Ac[1] + 2 * Bc[1])
    AR = [sp.cancel(Ac[0] - dZ)] + Ac[1:]
    BR = [sp.cancel(Bc[0] - dm + dZ)] + Bc[1:]
    asym, bsym = sp.symbols("a_sig b_sig")
    numS = sp.expand(trace8(pslash(1), G0, pslash(2), eng.vec(t=asym * Es, u2=asym * lam, m=bsym), pslash(2), G0,
                            pslash(3)))
    Aw = sum(cc * w2 ** n for n, cc in enumerate(AR))
    Bw = sum(cc * w2 ** n for n, cc in enumerate(BR))
    raw["SE"] = subs_E(sp.expand(numS.coeff(asym) * Aw + numS.coeff(bsym) * Bw), nS, c)
    raw.update(dm=dm, dZ=dZ, A_series=Ac, B_series=Bc)
    raw["t_SE"] = round(time.time() - t0, 1)
    # B: -(1/8) Tr[(p1+1) k (p1-k+1) g0 (p2-k+1) g0 (p3-k+1) k (p3+1)] / k^4
    num = -trace8(pslash(1), KS, pslash(1, True), G0, pslash(2, True), G0, pslash(3, True), KS, pslash(3))
    raw["B"] = loop_g(subs_E(num, order, c), [(1, w13), (2, w2), (3, w13)], order, 2, c)
    raw["t_B"] = round(time.time() - t0, 1)
    # G: (1/8) Tr[(p1+1) g0 (p2-k+1) g0 (p3+1)] / (k^4 ((p2-k)^2 - 1))
    num = trace8(pslash(1), G0, pslash(2, True), G0, pslash(3))
    raw["G"] = loop_g(subs_E(num, order, c), [(2, w2)], order, 2, c)
    raw["t_G"] = round(time.time() - t0, 1)
    return raw


def assemble(raw, sign_V1=1, keep=("B", "V1", "V2", "SE")):
    """The gauge parts as T pieces through lam^order (step 2's division), and the combined numerator."""
    order, nN, nS = raw["order"], raw["nN"], raw["nS"]
    cV1 = hard.lam_coeffs(sign_V1 * raw["V1"], nN)
    cV2 = hard.lam_coeffs(raw["V2"], nN)
    cSE = hard.lam_coeffs(raw["SE"], nS)
    qV1, ok1 = hard.divide_by_W(cV1, 1)
    qV2, ok2 = hard.divide_by_W(cV2, 1)
    qSE, okS = hard.divide_by_W(cSE, 2)
    ok1 = ok1 and all(sp.cancel(cV1[n]) == 0 for n in range(2))
    ok2 = ok2 and all(sp.cancel(cV2[n]) == 0 for n in range(2))
    okS = okS and all(sp.cancel(cSE[n]) == 0 for n in range(4))
    zero = [sp.Integer(0)] * (order + 1)
    pieces = {"B": hard.lam_coeffs(raw["B"], order),
              "V1": [qV1[n + 2] for n in range(order + 1)],
              "V2": [qV2[n + 2] for n in range(order + 1)],
              "SE": [qSE[n + 4] for n in range(order + 1)]}
    pieces = {k: (v if k in keep else zero) for k, v in pieces.items()}
    total = [sp.expand(sum(pieces[k][n] for k in pieces)) for n in range(order + 1)]
    return total, pieces, {"V1": ok1, "V2": ok2, "SE": okS}


def combined_numerator(raw, c=0):
    """lam^4 W^2 B + lam^2 W (V1 + V2) + SE through lam^(order + 4), W = s22 - s11 + c: zero iff the gauge parts of
    T^(1) cancel through lam^order, with no division."""
    order = raw["order"]
    Wc = s22 - s11 + c
    tot = lam ** 4 * Wc ** 2 * raw["B"] + lam ** 2 * Wc * (raw["V1"] + raw["V2"]) + raw["SE"]
    return hard.trunc(sp.expand(tot), order + 4)


def lf(expr):
    c, lin = hard.linear_form(expr)
    return {"coefficients": {k: str(sp.factor(v)) for k, v in c.items()}, "is_linear_form": bool(lin)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--order", type=int, default=2)
    args = ap.parse_args()
    order = args.order
    order_s = 6 if order >= 2 else 2
    t0 = time.time()
    checks = {}

    # 1. the vertex's gauge part
    Pi, nz_terms = vertex_projections_gauge(order_s)
    checks["1_vertex_gauge_part_vanishes_through_s^%d" % order_s] = all(sp.expand(v) == 0 for v in Pi.values())
    t_vertex = round(time.time() - t0, 1)

    # 2-6. the four diagrams
    raw = gauge_pieces(order, 0, vertex_gauge_zero=checks["1_vertex_gauge_part_vanishes_through_s^%d" % order_s])
    checks["2_dm_a_and_dZ_a_vanish"] = sp.cancel(raw["dm"]) == 0 and sp.cancel(raw["dZ"]) == 0
    total, pieces, pole_free = assemble(raw)
    checks["3_no_pole_left_V1_V2_SE"] = all(pole_free.values())
    sum_zero = all(sp.cancel(total[n]) == 0 for n in range(order + 1))
    Ncomb = combined_numerator(raw)
    checks["4_gauge_parts_cancel_in_the_sum"] = bool(sum_zero and sp.expand(Ncomb) == 0)
    nonzero0 = {k: sp.cancel(v[0]) != 0 for k, v in pieces.items()}
    checks["5_each_diagram_gauge_part_nonzero_at_lam0"] = all(nonzero0.values())
    Gc = hard.lam_coeffs(raw["G"], order)
    pattern = {"B": -1, "V1": 1, "V2": 1, "SE": -1}
    patt_ok = {k: all(sp.cancel(pieces[k][n] - pattern[k] * Gc[n]) == 0 for n in range(order + 1))
               for k in pieces}
    checks["6_Ward_pattern_B=SE=-G_V1=V2=+G"] = all(patt_ok.values())

    res_quick = {"order": order, "seconds": round(time.time() - t0, 1),
                 "pieces_lam0": {k: str(sp.factor(v[0])) for k, v in pieces.items()},
                 "G_lam0": str(sp.factor(Gc[0])), "dm_a": str(raw["dm"]), "dZ_a": str(raw["dZ"]),
                 "floats_present": has_float(*Pi.values(), raw["V1"], raw["V2"], raw["SE"], raw["B"], raw["G"],
                                             *raw["A_series"], *raw["B_series"])}
    if order < 2:
        print(json.dumps(res_quick, indent=1))
        print({k: bool(v) for k, v in checks.items()})
        return 0

    # 7. chi in every gauge, from step 2's committed kernel and step 2b's committed chi
    hard_json = json.loads((HERE / "d1_chi_hard.json").read_text())
    sym_json = json.loads((HERE / "d1_chi_sym.json").read_text())
    K_F = sym.form(hard_json["T1_lam2_total"])
    chi_2b = sp.sympify(sym_json["chi_exact_in_eps"], locals={"epsilon": eps})
    K_a = sp.expand(K_F + A_GAUGE * total[2])
    K_as = sp.expand((K_a + sym.relabel(K_a)) / 2)
    chi_a = sp.cancel(K_as.coeff(s12))
    rest = sp.cancel(K_as - chi_a * Q1Q2)
    checks["7_chi(a)_equals_step_2b_chi_for_every_a"] = bool(raw["vertex_gauge_zero"] and rest == 0
                                                           and sp.cancel(chi_a - chi_2b) == 0)

    # 8. negative controls
    tb, _, _ = assemble(raw, keep=("B",))
    c_box = any(sp.cancel(tb[n]) != 0 for n in range(order + 1))
    tv, _, _ = assemble(raw, sign_V1=-1)
    c_sign = any(sp.cancel(tv[n]) != 0 for n in range(order + 1))
    raw_off = gauge_pieces(order, C_OFF)
    Noff = combined_numerator(raw_off, C_OFF)
    c_off = sp.expand(Noff) != 0
    Noff_c = hard.lam_coeffs(Noff, order + 4)
    first_off = next((n for n in range(order + 5) if sp.expand(Noff_c[n]) != 0), None)
    # the q projection vanishes in Feynman gauge too (step 1's flag Pi_q_vanishes), so only gamma and P are asked
    c_vertex = nz_terms["gamma"] >= 2 and nz_terms["P"] >= 2
    checks["8_negative_controls_fail"] = bool(c_box and c_sign and c_off and c_vertex)
    checks["9_exact_no_floats"] = not has_float(*Pi.values(), raw["V1"], raw["V2"], raw["SE"], raw["B"], raw["G"],
                                                *raw["A_series"], *raw["B_series"], chi_a, Noff)
    checks = {k: bool(v) for k, v in checks.items()}

    # symmetrized gauge parts of each diagram (recorded: 45b expected the cancellation only after symmetrization)
    sym_pieces = {}
    for k, v in pieces.items():
        P = sp.expand(v[2])
        Ps = sp.expand((P + sym.relabel(P)) / 2)
        cP = {str(x): sp.cancel(Ps.coeff(x)) for x in SYMS}
        sym_pieces[k] = {"coefficients": {kk_: str(sp.factor(vv)) for kk_, vv in cP.items()},
                         "multiple_of_q1.q2": bool(sp.cancel(Ps - cP["s12"] * Q1Q2) == 0)}

    out = {
        "stage": "W5 D1 part 2, step 4 (NOTES 45b, 46h item 2): chi of delta H_3 in a general covariant gauge",
        "units": "alpha/pi; D = 4 - 2 eps; (4 pi)^eps Gamma(1 + eps) pulled out per loop; m = 1; the gauge part is "
                 "the coefficient of a = 1 - xi, photon propagator -i [g - a k k/k^2]/k^2",
        "method": "step 2's hard region, exact tree propagators and on-shell renormalization; the gauge term "
                  "-k ... k / k^4 in every diagram and in the counterterms; step 1's Breit-frame projections for "
                  "the on-shell vertex",
        "vertex_gauge_part": {"order_s": order_s, "projections_vanish": {k: bool(sp.expand(v) == 0)
                                                                         for k, v in Pi.items()},
                              "nonzero_single_terms": nz_terms},
        "self_energy_gauge_part": {"A_series": [str(sp.factor(x)) for x in raw["A_series"]],
                                   "B_series": [str(sp.factor(x)) for x in raw["B_series"]],
                                   "dm_a": str(sp.factor(raw["dm"])), "dZ_a": str(sp.factor(raw["dZ"]))},
        "gauge_parts": {k: {f"lam^{n}": (str(sp.factor(v[n])) if n != 2 else lf(v[2]))
                            for n in range(order + 1)} for k, v in pieces.items()},
        "G": {f"lam^{n}": (str(sp.factor(Gc[n])) if n != 2 else lf(Gc[2])) for n in range(order + 1)},
        "gauge_parts_sum": {f"lam^{n}": str(sp.factor(sp.cancel(total[n]))) for n in range(order + 1)},
        "combined_numerator_is_zero_through_lam^%d" % (order + 4): bool(sp.expand(Ncomb) == 0),
        "pole_free": {k: bool(v) for k, v in pole_free.items()},
        "ward_pattern": {k: bool(v) for k, v in patt_ok.items()},
        "gauge_parts_symmetrized_lam2": sym_pieces,
        "chi_general_gauge": str(sp.factor(chi_a)),
        "chi_step_2b": str(sp.factor(chi_2b)),
        "negative_controls": {
            "gauge_term_in_box_only_leaves_nonzero_sum": bool(c_box),
            "V1_gauge_part_wrong_sign_leaves_nonzero_sum": bool(c_sign),
            "external_legs_off_shell_combined_numerator_nonzero": bool(c_off),
            "vertex_gauge_part_is_a_cancellation_of_nonzero_single_terms": bool(c_vertex),
            "off_shell_first_nonzero_lam_order_of_combined_numerator": first_off,
            "off_shell_combined_numerator_at_that_order": (str(sp.factor(Noff_c[first_off]))
                                                           if first_off is not None else None),
        },
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "inputs": ["helium/w5/d1_chi_hard.json (step 2, committed in 3aafa91): the Feynman-gauge lam^2 kernel",
                   "helium/w5/d1_chi_sym.json (step 2b, committed in e747bde): chi",
                   "helium/w5/d1_chi_engine.py, d1_chi_hard.py, d1_chi_sym.py (code of steps 1, 2 and 2b, imported)"],
        "timing_seconds": {"vertex": t_vertex, **{k: raw[k] for k in ("t_V1", "t_V2", "t_SE", "t_B", "t_G")},
                           "total": round(time.time() - t0, 1)},
    }
    (HERE / "d1_chi_gauge.json").write_text(json.dumps({k: v for k, v in out.items() if k != "timing_seconds"},
                                                       indent=1, sort_keys=True) + "\n")
    lines = ["W5 stage D1 part 2, step 4: chi of delta H_3 in a general covariant gauge (NOTES 45b, 46h)",
             "Units: " + out["units"], "Method: " + out["method"], ""]
    lines.append("  vertex gauge part (Breit frame, through s^%d), projections vanish: %s; single terms of the "
                 "expansion with a nonzero integral: %s" % (order_s,
                                                            json.dumps(out["vertex_gauge_part"]["projections_vanish"]),
                                                            json.dumps(nz_terms)))
    lines.append("  self-energy gauge part: " + json.dumps(out["self_energy_gauge_part"]))
    for k, v in out["gauge_parts"].items():
        lines.append(f"  gauge part of {k}: " + json.dumps(v))
    lines.append("  G: " + json.dumps(out["G"]))
    lines.append("  sum of the gauge parts: " + json.dumps(out["gauge_parts_sum"]))
    lines.append("  combined numerator zero through lam^%d: %s" % (order + 4, bool(sp.expand(Ncomb) == 0)))
    lines.append("  Ward pattern per diagram: " + json.dumps(out["ward_pattern"]))
    for k, v in sym_pieces.items():
        lines.append(f"  gauge part of {k} at lam^2, symmetrized: multiple of q1.q2: {v['multiple_of_q1.q2']}; "
                     f"s12 coefficient {v['coefficients']['s12']}")
    lines.append(f"  chi in a general covariant gauge: {out['chi_general_gauge']}")
    lines.append(f"  chi of step 2b (Feynman gauge):   {out['chi_step_2b']}")
    lines.append("  negative controls: " + json.dumps(out["negative_controls"]))
    lines.append("")
    for k, v in checks.items():
        lines.append(f"  check {k}: {v}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    (HERE / "d1_chi_gauge_output.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("timing:", json.dumps(out["timing_seconds"]))
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
