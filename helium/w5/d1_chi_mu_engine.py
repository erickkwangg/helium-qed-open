#!/usr/bin/env python3
"""W5 stage D1 part 2, step 3a (NOTES 45b step 3, 47g item 2): the engine at photon mass, checked on the vertex
and the self-energy.

    python helium/w5/d1_chi_mu_engine.py           # writes d1_chi_mu_engine.json and d1_chi_mu_engine_output.txt
    python helium/w5/d1_chi_mu_engine.py --quick   # vertex through Q^1 only; writes nothing

Pushed before its output. No printed value is read. The targets are our own committed photon-mass values from a
different route (D1's Feynman parameters with z mu^2 in Delta, d10_r2_hydrogen.py and d10_r2_step3_targets.py):
d10_r2_hydrogen.json (F1(0) unrenormalized, delta_Z2, F1'(0), F2(0)) and d10_r2_step3_targets.json
(vertex_through_Q2_mu: F1 and F2 through Q^2); and step 2's dm in d dimensions (d1_chi_hard.json), since the mass
shift is infrared finite.

Scheme R2 (NOTES 35d, 36b): the photon propagator -i g/(k^2 - mu^2); D = 4 - 2 eps kept for the ultraviolet poles
only; mu -> 0 at the end with O(mu) dropped; ln_mu = ln(mu/m), m = 1. Units as in steps 1 and 2: alpha/pi,
(4 pi)^eps Gamma(1 + eps) pulled out.

The new piece is the integral table at photon mass (Gamma(1 + eps) pulled out),
  J_mu(a, b) = int d^Dk/(i pi^(D/2)) [(-k^2 + mu^2)^a (-k^2 + 2 k.t)^b]^-1,
through a given power of mu. For a, b >= 1 it is the sum of two regions, exact in D term by term in mu:
  hard (k ~ m):  sum_n binom(-a, n) mu^(2n) J(a + n, b), with step 1's on-shell J;
  soft (k ~ mu): sum_m binom(-b, m) int (-k^2)^m / [(-k^2 + mu^2)^a (2 k.t)^(b + m)], (-k^2)^m written with
                 (-k^2 + mu^2) - mu^2, and
      I(a, c) = int d^Dk/(i pi^(D/2)) [(-k^2 + mu^2)^a (-2 k.v - i0)^c]^-1
              = Gamma(c/2) Gamma(a + c/2 - D/2) / (2 Gamma(a) Gamma(c)) mu^(D - 2a - c)
  (one Schwinger parameter; k -> -k maps 2 k.t - i0 to -2 k.t - i0; zero for a <= 0, scaleless).
The soft terms carry mu^(-2 eps), kept as the symbol Mm; for odd c they also carry Gamma(1/2 + eps)/Gamma(1 + eps),
the symbol Rh, and odd powers of mu, which the hard region never has. At each even power of mu the infrared poles of
the hard terms cancel the ultraviolet poles of the soft terms (check 2), and ln_mu comes from Mm = exp(-2 eps ln_mu).
For a <= 0 the photon factor is a polynomial, and J_mu is a polynomial in mu^2 with step 1's J; for b <= 0 it is a
massive tadpole.

Everything else is step 1's engine (d1_chi_engine.py), imported unchanged: D-dimensional traces, the expansion of the
electron propagators around t (a Taylor expansion in the external momenta; for the on-shell vertex at fixed mu > 0
this is exact order by order, since F(q^2) is analytic at q^2 = 0 below the pair threshold), the Breit frame and the
projections. The integrand's k^2 is written as A + mu^2, A = k^2 - mu^2 the photon denominator. The projection solve
is linear and independent of mu, so it is applied to each component (power of mu, Mm, Rh) separately; the components
are then summed and expanded in eps.

The self-energy at photon mass, Sigma = A(w) p + B(w), w = p^2 - 1, is computed as in step 2 (rest frame of p,
expansion in w at fixed mu, valid for w << mu). Its coefficients of w^2 and w^3 have negative powers of mu (the
threshold at p^2 = (1 + mu)^2, 45b); they are recorded for step 3b, not checked.

Checks (all must pass; the JSON records each):
  1. J_mu(a, b) from the regions against a direct numerical integration of its Feynman-parameter form,
     Gamma(a + b - D/2)/(Gamma(a) Gamma(b)) int_0^1 x^(b-1) (1-x)^(a-1) [x^2 + (1-x) mu^2]^(D/2-a-b) dx, at D = 3.7
     and mu = 1/500, for nine index pairs up to b = 7 (negative powers of mu included);
  2. every J_mu(a, b) the run uses (a, b >= 1): at each power of mu the pole in eps is free of ln_mu, and it is zero
     except the ultraviolet 1/eps of J_mu(1, 1) at mu^0; the odd-power (Rh) components have no pole;
  3. the vertex: c3 = 0 and no 1/Q terms in each component (as in step 1), odd orders in s vanish, and no negative
     power of mu is left in F1 or F2 at any order kept;
  4. F1 through Q^2 (F1(0) unrenormalized included) and F2 through Q^2 equal the committed photon-mass values
     (d10_r2_step3_targets.json, vertex_through_Q2_mu; and d10_r2_hydrogen.json), exactly through eps^0;
  5. the self-energy: dm = A(0) + B(0) equals step 2's dm through eps^0 (no ln_mu), and dZ = A(0) + 2A'(0) + 2B'(0)
     equals -F1(0) unrenormalized (the Ward identity at photon mass) and d10_r2_hydrogen's delta_Z2;
  6. negative controls, each must fail its check: the soft region left out (the hard region alone) gives an F1'(0)
     with a pole and no ln_mu; the odd-c soft terms with the wrong sign fail check 1.
Every zero test is over a common denominator (sp.cancel), as 47g asks.
"""

import argparse
import json
import pathlib
import sys
import time
from functools import lru_cache

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import d1_chi_engine as eng  # noqa: E402  (step 1's engine: traces, J(a, b), projections, series solve)

eps, s, lam = eng.eps, eng.s, eng.lam
D = eng.D
kk, kt, kz = eng.kk, eng.kt, eng.kz
L = sp.Symbol("ln_mu")
Mm = sp.Symbol("Mm")  # mu^(-2 eps)
Rh = sp.Symbol("Rh")  # Gamma(1/2 + eps)/Gamma(1 + eps)
B0s = sp.Symbol("B0s")
ONE, MONE = sp.Integer(1), sp.Integer(-1)
PMAX = 0  # the final power of mu kept (mu -> 0, O(mu) dropped)
_USED = set()  # every (a, b, pmax, hard_only, odd_sign) for which J_mu was computed (check 2)


def sgn(n):
    """(-1)^n as an exact SymPy integer for any integer n (47b: Python's (-1) ** n is a float for n < 0)."""
    return ONE if n % 2 == 0 else MONE


def binom_neg(a, n):
    """binom(-a, n) for integer a and n >= 0."""
    r = sp.Integer(1)
    for j in range(n):
        r *= (-a - j)
    return r / sp.factorial(n)


def half_gamma_ratio(n):
    """Gamma(n + 1/2 + eps)/Gamma(1/2 + eps), rational in eps."""
    r = sp.Integer(1)
    if n >= 0:
        for j in range(n):
            r *= (sp.Rational(1, 2) + j + eps)
    else:
        for j in range(n, 0):
            r /= (sp.Rational(1, 2) + j + eps)
    return r


def ms_add(acc, other, factor=1, shift=0):
    """acc += factor * mu^shift * other, for dicts {(power of mu, power of Mm, power of Rh): coefficient}."""
    for (p, m, r), v in (other.items() if isinstance(other, dict) else other):
        key = (p + shift, m, r)
        acc[key] = acc.get(key, 0) + factor * v
    return acc


def soft_I(a, c, odd_sign=1):
    """I(a, c)/Gamma(1 + eps) as {(p, m, r): coefficient}; p = 4 - 2a - c, m = 1 (mu^(-2 eps))."""
    assert c >= 1
    if a <= 0:
        return {}
    p = 4 - 2 * a - c
    pre = sp.gamma(sp.Rational(c, 2)) / (2 * sp.factorial(a - 1) * sp.factorial(c - 1))
    if c % 2 == 0:
        return {(p, 1, 0): sp.cancel(pre * eng.gamma_ratio(a + c // 2 - 2, 1))}
    n = a + (c - 1) // 2 - 2
    return {(p, 1, 1): sp.cancel(odd_sign * pre * half_gamma_ratio(n))}


@lru_cache(maxsize=None)
def J_mu(a, b, pmax, hard_only=False, odd_sign=1):
    """J_mu(a, b)/Gamma(1 + eps) through mu^pmax, as a tuple of ((p, m, r), coefficient) items."""
    _USED.add((a, b, pmax, hard_only, odd_sign))
    out = {}
    if a <= 0 and b <= 0:
        return ()
    if a <= 0:
        n = -a
        for r in range(n + 1):
            p = 2 * (n - r)
            if p <= pmax:
                ms_add(out, {(p, 0, 0): sp.binomial(n, r) * eng.J(-r, b)})
    elif b <= 0:
        if hard_only:
            return ()
        # massive tadpole: int (-k^2 + 2 k.t)^n / (-k^2 + mu^2)^a, n = -b; odd powers of k.t vanish;
        # (k.t)^(2i) -> (k^2)^i (2i - 1)!!/prod_{j<i} (D + 2j), k^2 = -(-k^2)
        n = -b
        for jj in range(0, n + 1, 2):
            i = jj // 2
            df = sp.Integer(1)
            for o in range(1, 2 * i, 2):
                df *= o
            den = sp.Integer(1)
            for o in range(i):
                den *= (D + 2 * o)
            rr = n - jj + i
            p = 4 - 2 * a + 2 * rr
            if p > pmax:
                continue
            g1 = sp.Integer(1)
            for o in range(rr):
                g1 *= (2 - eps + o)  # Gamma(rr + D/2)/Gamma(D/2)
            # T(a, rr) = Gamma(rr + D/2) Gamma(a - rr - D/2) / (Gamma(D/2) Gamma(a)) mu^(D - 2a + 2 rr)
            val = sp.binomial(n, jj) * 2 ** jj * sgn(i) * df / den * g1 * eng.gamma_ratio(a - rr - 2, 1) / sp.factorial(a - 1)
            ms_add(out, {(p, 1, 0): val})
    else:
        n = 0
        while 2 * n <= pmax:
            ms_add(out, {(2 * n, 0, 0): binom_neg(a, n) * eng.J(a + n, b)})
            n += 1
        if not hard_only:
            m = 0
            while 4 - 2 * a - b + m <= pmax:
                cm = binom_neg(b, m)
                for r in range(m + 1):
                    ms_add(out, soft_I(a - r, b + m, odd_sign), factor=cm * sp.binomial(m, r) * sgn(m - r),
                           shift=2 * (m - r))
                m += 1
    items = []
    for k, v in out.items():
        v = sp.cancel(v)
        if v != 0:
            items.append((k, v))
    return tuple(sorted(items))


def k_integral_mu(poly, a0, b0, pmax=PMAX, hard_only=False, odd_sign=1):
    """int_J poly(kk, kt, kz) / ((kk - mu^2)^a0 * B0^b0) / Gamma(1 + eps), B0 = kk - 2 kt, through mu^pmax, as
    {(p, m, r): coefficient}. As step 1's k_integral, with kk^i = sum_r binom(i, r) mu^(2(i - r)) A^r, A = kk - mu^2."""
    poly = sp.Poly(sp.expand(poly), kk, kt, kz)
    total = {}
    for (i, j, l), c in poly.terms():
        if l % 2:
            continue
        n = l // 2
        df = sp.Integer(1)
        for o in range(1, 2 * n, 2):
            df *= o
        den = sp.Integer(1)
        for o in range(n):
            den *= (D - 1 + 2 * o)
        red = sp.expand(c * sgn(n) * df / den * kk ** i * kt ** j * (kk - kt ** 2) ** n)
        red = sp.expand(red.subs(kt, (kk - B0s) / 2))
        for (ii, jj), cc in sp.Poly(red, kk, B0s).terms():
            for r in range(ii + 1):
                a_, b_ = a0 - r, b0 - jj
                shift = 2 * (ii - r)
                # A^(-a_) B0^(-b_) = (-1)^(a_ + b_) (-k^2 + mu^2)^(-a_) (-k^2 + 2 k.t)^(-b_)
                fac = cc * sp.binomial(ii, r) * sgn(a_ + b_)
                ms_add(total, J_mu(a_, b_, pmax - shift, hard_only, odd_sign), factor=fac, shift=shift)
    return {k: sp.expand(v) for k, v in total.items() if sp.expand(v) != 0}


# ------------------------------------------------------------------ check 1: J_mu against quadrature
CHECK1_CASES = [(1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 7), (2, 1), (2, 3), (3, 2)]


def check_J_mu_numeric(odd_sign=1):
    mp.mp.dps = 30
    e_val = sp.Rational(3, 20)
    em = mp.mpf(3) / 20
    Dn = 4 - 2 * em
    mu_v = mp.mpf(1) / 500
    rh = mp.gamma(mp.mpf(1) / 2 + em) / mp.gamma(1 + em)
    rows, ok = [], True
    for a, b in CHECK1_CASES:
        pmax = 4
        f = lambda x: x ** (b - 1) * (1 - x) ** (a - 1) * (x ** 2 + (1 - x) * mu_v ** 2) ** (Dn / 2 - a - b)
        integ = mp.quad(f, [0, mu_v / 10, mu_v, 10 * mu_v, 100 * mu_v, mp.mpf(1) / 10, 1])
        exact = mp.gamma(a + b - Dn / 2) / (mp.gamma(a) * mp.gamma(b)) * integ
        reg = mp.mpf(0)
        for (p, m, r), v in J_mu(a, b, pmax, False, odd_sign):
            vv = mp.mpf(str(sp.N(v.subs(eps, e_val), 40)))
            reg += vv * mu_v ** p * (mu_v ** (-2 * em)) ** m * rh ** r
        reg *= mp.gamma(1 + em)
        rel = abs(exact - reg) / max(1, abs(exact))
        good = rel < mp.mpf("1e-9")
        rows.append({"a": a, "b": b, "D": "3.7", "mu": "1/500", "through_mu^": pmax,
                     "quadrature": mp.nstr(exact, 15), "regions": mp.nstr(reg, 15), "relative_difference": mp.nstr(rel, 3),
                     "agree": bool(good)})
        ok = ok and good
    return ok, rows


# ------------------------------------------------------------------ the vertex at photon mass
def vertex_projections_mu(order_s, hard_only=False, odd_sign=1):
    """Step 1's vertex_projections with the photon 1/(k^2 - mu^2); returns {name: {(p, m, r): expr}}."""
    E = sp.sqrt(1 + lam ** 2 * s ** 2 / 4)
    Es = sp.series(E, lam, 0, order_s + 1).removeO()
    p = {"t": Es, "z": -lam * s / 2}
    pp = {"t": Es, "z": lam * s / 2}
    kP = (Es - 1) * kt - lam * s / 2 * kz
    kPp = (Es - 1) * kt + lam * s / 2 * kz
    Np = eng.vec(t=p["t"], z=p["z"], k=-1, m=1)
    Npp = eng.vec(t=pp["t"], z=pp["z"], k=-1, m=1)
    proj_left = eng.vec(t=pp["t"], z=pp["z"], m=1)
    proj_right = eng.vec(t=p["t"], z=p["z"], m=1)
    P_vec = {"t": 2 * Es}
    q_vec = {"z": lam * s}
    out = {}
    for name, O in (("gamma", None), ("P", P_vec), ("q", q_vec)):
        if O is None:
            el = eng.product(proj_left, eng.gam("nu"), Npp, eng.gam("mu"), Np, eng.gam("nu"), proj_right, eng.gam("mu"))
        else:
            el = eng.product(proj_left, eng.gam("nu"), Npp, eng.vec(**O), Np, eng.gam("nu"), proj_right)
        num = eng.series_trunc(eng.trace_element(el), order_s)
        total = {}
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
                    ms_add(total, k_integral_mu(co, 1, n1 + n2 + 2, PMAX, hard_only, odd_sign), factor=lam ** o)
        out[name] = {k: sp.expand(sp.Rational(1, 4) * v) for k, v in total.items()}
    return out


def form_factor_components(order_s, hard_only=False, odd_sign=1):
    """F1 and F2 coefficients of Q^0 .. Q^(order_s/2 - 1) for each (p, m, r) component, with step 1's solve."""
    Pi = vertex_projections_mu(order_s, hard_only, odd_sign)
    A = eng.basis_projections(order_s)
    n = order_s + 2
    g = {k: eng.coeffs_s(v, n) for k, v in A.items()}
    det = [sp.cancel(x - y) for x, y in zip(eng.series_mul(g[("g", "g")], g[("P", "P")], n),
                                            eng.series_mul(g[("g", "P")], g[("P", "g")], n))]
    nout = order_s - 2
    flags = {"det_starts_at_s^2": det[0] == 0 and det[1] == 0 and det[2] != 0,
             "q_row_and_column_vanish": all(x == 0 for key in (("g", "q"), ("P", "q"), ("q", "g"), ("q", "P"))
                                            for x in g[key][:order_s + 1])}
    inv = eng.series_inv(det[2:], nout)
    keys = sorted(set().union(*[set(Pi[nm]) for nm in Pi]))
    comps = {}
    pi_q_zero, no_1Q, odd_zero = True, True, True
    nQ = nout // 2
    for key in keys:
        pg, pP, pq = (eng.coeffs_s(Pi[nm].get(key, sp.Integer(0)), order_s) for nm in ("gamma", "P", "q"))
        pi_q_zero = pi_q_zero and all(sp.cancel(x) == 0 for x in pq)
        N1 = [sp.cancel(x - y) for x, y in zip(eng.series_mul(pg, g[("P", "P")], order_s),
                                               eng.series_mul(pP, g[("P", "g")], order_s))]
        N2 = [sp.cancel(x - y) for x, y in zip(eng.series_mul(pP, g[("g", "g")], order_s),
                                               eng.series_mul(pg, g[("g", "P")], order_s))]
        no_1Q = no_1Q and all(x == 0 for x in (N1[0], N1[1], N2[0], N2[1]))
        c1 = eng.series_mul(N1[2:], inv, nout)
        c2 = eng.series_mul(N2[2:], inv, nout)
        odd_zero = odd_zero and all(c1[j] == 0 and c2[j] == 0 for j in range(1, 2 * nQ + 1, 2))
        F1c = [sp.cancel(sgn(m) * (c1[2 * m] + c2[2 * m])) for m in range(nQ + 1)]
        F2c = [sp.cancel(-sgn(m) * c2[2 * m]) for m in range(nQ + 1)]
        comps[key] = (F1c, F2c)
    flags.update({"Pi_q_vanishes": pi_q_zero, "no_1/Q_or_1/s": no_1Q, "odd_orders_in_s_vanish": odd_zero})
    return comps, nQ, flags


def mu0_laurent(comp):
    """The mu^0 part of {(p, m, r): coefficient}, expanded in eps through eps^0, Mm = exp(-2 eps ln_mu)."""
    assert all(not (k[0] == 0 and k[2] != 0) for k in comp), "an Rh term at mu^0"
    h = comp.get((0, 0, 0), sp.Integer(0))
    so = comp.get((0, 1, 0), sp.Integer(0))
    ser = sp.series(h + so * sp.exp(-2 * eps * L), eps, 0, 1).removeO()
    return sp.expand(ser)


def negative_powers(comp):
    """{p: value at eps = 0} for p < 0 (Mm -> 1, Rh -> sqrt(pi)); also whether any of them has a pole."""
    out, pole = {}, False
    for (p, m, r), v in comp.items():
        if p >= 0:
            continue
        ser = sp.series(sp.cancel(v), eps, 0, 1).removeO()
        if sp.cancel(ser.coeff(eps, -1)) != 0:
            pole = True
        val = sp.cancel(ser.coeff(eps, 0)) * (sp.sqrt(sp.pi) if r else 1)
        out[p] = sp.nsimplify(sp.simplify(out.get(p, 0) + val))
    return {p: v for p, v in out.items() if v != 0}, pole


def assemble(comps, idx, which):
    """{(p, m, r): coefficient} of F1 (which = 0) or F2 (which = 1) at Q^idx."""
    return {k: v[which][idx] for k, v in comps.items() if v[which][idx] != 0}


# ------------------------------------------------------------------ the self-energy at photon mass
def self_energy_mu(nw):
    """Sigma(p) = A(w) p + B(w) at photon mass through w^nw: lists of {(p, m, r): coefficient}."""
    wv = sp.Symbol("w")
    Es = sp.Symbol("E")
    r = sp.series(sp.sqrt(1 + wv), wv, 0, nw + 1).removeO()
    num = eng.product(eng.gam("nu"), eng.vec(t=Es, k=-1, m=1), eng.gam("nu"))
    trA = eng.trace_element(eng.product(eng.vec(t=1), num)) / 4  # r A_num
    trB = eng.trace_element(num) / 4                             # B_num
    X = 2 * (r - 1) * kt - wv

    def integ(expr):
        expr = sp.expand(expr.subs(Es, r))
        tot = {}
        for m in range(nw + 1):
            integrand = sp.expand(expr * X ** m)
            pw = sp.Poly(integrand, wv)
            integrand = sp.Add(*[c * wv ** d[0] for d, c in pw.terms() if d[0] <= nw])
            ms_add(tot, k_integral_mu(integrand, 1, 1 + m))
        series = []
        for n in range(nw + 1):
            series.append({k: sp.cancel(sp.Rational(1, 4) * sp.expand(v).coeff(wv, n)) for k, v in tot.items()})
        return series

    rA = integ(trA)
    Bc = integ(trB)
    rinv = sp.series(1 / sp.sqrt(1 + wv), wv, 0, nw + 1).removeO()
    rinv_c = [rinv.coeff(wv, n) for n in range(nw + 1)]
    Ac = []
    for n in range(nw + 1):
        acc = {}
        for i in range(n + 1):
            ms_add(acc, rA[i], factor=rinv_c[n - i])
        Ac.append({k: sp.cancel(v) for k, v in acc.items() if sp.cancel(v) != 0})
    Bc = [{k: v for k, v in b.items() if v != 0} for b in Bc]
    return Ac, Bc


def combine(*pairs):
    acc = {}
    for c, comp in pairs:
        ms_add(acc, comp, factor=c)
    return {k: sp.cancel(v) for k, v in acc.items() if sp.cancel(v) != 0}


# ------------------------------------------------------------------ check 2: the pole structure of J_mu
def pole_structure(keys):
    """For each cached J_mu(a, b, pmax) with a, b >= 1 (default flags): poles per power of mu."""
    ok, rows = True, []
    for (a, b, pmax) in sorted(keys):
        comp = dict(J_mu(a, b, pmax))
        powers = sorted({k[0] for k in comp})
        for p in powers:
            if any(k[0] == p and k[2] for k in comp):
                vals = [v for k, v in comp.items() if k[0] == p]
                pole = any(sp.cancel(sp.series(v, eps, 0, 1).removeO().coeff(eps, -1)) != 0 for v in vals)
                good = not pole
            else:
                h = comp.get((p, 0, 0), sp.Integer(0))
                so = comp.get((p, 1, 0), sp.Integer(0))
                ser = sp.series(h + so * sp.exp(-2 * eps * L), eps, 0, 1).removeO()
                pl = sp.expand(ser.coeff(eps, -1))
                expect = 1 if (a, b, p) == (1, 1, 0) else 0
                good = sp.simplify(pl - expect) == 0
            if not good:
                rows.append({"a": a, "b": b, "power_of_mu": p})
            ok = ok and good
    return ok, rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="vertex through Q^1 only; writes nothing")
    args = ap.parse_args()
    t0 = time.time()
    checks = {}

    ok1, rows1 = check_J_mu_numeric()
    checks["1_J_mu_regions_vs_quadrature"] = ok1

    order_s = 4 if args.quick else 6
    comps, nQ, flags = form_factor_components(order_s)
    F1, F2, negF = {}, {}, {}
    any_neg = False
    for m in range(nQ + 1):
        for which, store, nm in ((0, F1, "F1"), (1, F2, "F2")):
            comp = assemble(comps, m, which)
            store[m] = mu0_laurent(comp)
            neg, pole = negative_powers(comp)
            if neg or pole:
                any_neg = True
            negF[f"{nm}_Q^{m}"] = {str(p): str(v) for p, v in neg.items()}
    checks["3_vertex_c3_zero_no_1/Q_no_negative_powers_of_mu"] = all(flags.values()) and not any_neg

    tg = json.loads((HERE / "d10_r2_step3_targets.json").read_text())["vertex_through_Q2_mu"]
    hy = json.loads((HERE / "d10_r2_hydrogen.json").read_text())
    loc = {"epsilon": eps, "ln_mu": L}
    rows4, ok4 = {}, True
    for m in range(nQ + 1):
        for nm, store in (("F1", F1), ("F2", F2)):
            theirs = sp.sympify(tg[nm][str(m)], locals=loc)
            eq = sp.simplify(store[m] - theirs) == 0
            rows4[f"{nm}_Q^{m}"] = {"ours": str(store[m]), "committed": str(theirs), "equal": bool(eq)}
            ok4 = ok4 and eq
    for nm, key, ours in (("F1(0)_unren", "F1_0_unrenormalized", F1[0]), ("F1'(0)", "F1p_mu", F1[1]),
                          ("F2(0)", "F2_0_mu", F2[0])):
        theirs = sp.sympify(hy[key], locals=loc)
        eq = sp.simplify(ours - theirs) == 0
        rows4[f"{nm}_vs_d10_r2_hydrogen"] = {"ours": str(ours), "committed": str(theirs), "equal": bool(eq)}
        ok4 = ok4 and eq
    checks["4_F1_F2_equal_committed_photon_mass_values"] = ok4

    # the self-energy
    Ac, Bc = self_energy_mu(3)
    dm_c = combine((1, Ac[0]), (1, Bc[0]))
    dZ_c = combine((1, Ac[0]), (2, Ac[1]), (2, Bc[1]))
    dm = mu0_laurent(dm_c)
    dZ = mu0_laurent(dZ_c)
    dm_neg, dm_pole = negative_powers(dm_c)
    dZ_neg, dZ_pole = negative_powers(dZ_c)
    hard = json.loads((HERE / "d1_chi_hard.json").read_text())["renormalization"]
    dm_d = sp.sympify(hard["dm"], locals=loc)
    dm_d_laurent = sp.expand(sp.series(dm_d, eps, 0, 1).removeO())
    dZ2_r2 = sp.sympify(hy["delta_Z2"], locals=loc)
    ok5 = (sp.simplify(dm - dm_d_laurent) == 0 and sp.simplify(dZ + F1[0]) == 0 and sp.simplify(dZ - dZ2_r2) == 0
           and not dm_neg and not dZ_neg and not dm_pole and not dZ_pole)
    checks["5_self_energy_dm_and_Ward_dZ"] = ok5
    sig_rec = {}
    for nm, ser in (("A", Ac), ("B", Bc)):
        for n in range(len(ser)):
            neg, pole = negative_powers(ser[n])
            sig_rec[f"{nm}_w^{n}"] = {"mu^0_through_eps^0": str(mu0_laurent(ser[n])),
                                      "negative_powers_of_mu_at_eps_0": {str(p): str(v) for p, v in neg.items()},
                                      "pole_in_a_negative_power": bool(pole)}

    # check 2 on every J_mu the vertex and the self-energy used (default flags, a, b >= 1)
    used = {(a, b, pm) for (a, b, pm, ho, osg) in _USED if a >= 1 and b >= 1 and not ho and osg == 1}
    ok2, rows2 = pole_structure(used)
    checks["2_J_mu_poles_cancel_except_the_UV_pole"] = ok2

    # negative controls
    ok1w, _ = check_J_mu_numeric(odd_sign=-1)
    compsH, _, _ = form_factor_components(4, hard_only=True)
    F1p_hard = sp.expand(sp.series(sp.cancel(compsH.get((0, 0, 0), ([0, 0], [0, 0]))[0][1]), eps, 0, 1).removeO())
    ctrl = {"odd_c_soft_terms_wrong_sign_check_1": bool(ok1w),
            "hard_region_alone_F1'(0)": str(F1p_hard)}
    ctrl_ok = (not ok1w) and sp.cancel(F1p_hard.coeff(eps, -1)) != 0 and not F1p_hard.has(L)
    checks["6_negative_controls_fail"] = bool(ctrl_ok)

    checks = {k: bool(v) for k, v in checks.items()}
    out = {
        "stage": "W5 D1 part 2, step 3a (NOTES 45b step 3, 47g): the engine at photon mass, checked on the vertex "
                 "and the self-energy",
        "units": "alpha/pi; D = 4 - 2 eps for the ultraviolet poles only; photon mass mu, mu -> 0 with O(mu) dropped; "
                 "ln_mu = ln(mu/m), m = 1; (4 pi)^eps Gamma(1 + eps) pulled out; Q = q^2 (Lorentz)",
        "method": "step 1's engine with J_mu(a, b) = hard region (step 1's J) + soft region (one Schwinger parameter), "
                  "term by term in mu; projections solved per component (power of mu, mu^(-2 eps), "
                  "Gamma(1/2 + eps)/Gamma(1 + eps)); ln_mu from mu^(-2 eps) = exp(-2 eps ln_mu)",
        "order_s": order_s,
        "F1_mu_through_eps0": {f"Q^{m}": str(v) for m, v in F1.items()},
        "F2_mu_through_eps0": {f"Q^{m}": str(v) for m, v in F2.items()},
        "vertex_negative_powers_of_mu": negF,
        "solve_flags": {k: bool(v) for k, v in flags.items()},
        "comparison": rows4,
        "self_energy": {"dm_through_eps0": str(dm), "dZ_through_eps0": str(dZ),
                        "dm_d_dimensions_step2_through_eps0": str(dm_d_laurent), "delta_Z2_d10_r2": str(dZ2_r2),
                        "series": sig_rec},
        "J_mu_numeric_rows": rows1,
        "J_mu_pole_failures": rows2,
        "J_mu_count_checked_for_poles": len(used),
        "negative_controls": ctrl,
        "checks": checks,
        "all_checks_pass": all(checks.values()),
        "inputs": ["helium/w5/d1_chi_engine.py (step 1's engine, imported unchanged)",
                   "helium/w5/d10_r2_step3_targets.json (vertex_through_Q2_mu)",
                   "helium/w5/d10_r2_hydrogen.json (F1_0_unrenormalized, delta_Z2, F1p_mu, F2_0_mu)",
                   "helium/w5/d1_chi_hard.json (renormalization.dm)"],
    }
    secs = round(time.time() - t0, 1)
    lines = ["W5 stage D1 part 2, step 3a: the engine at photon mass, checked on the vertex and the self-energy "
             "(NOTES 45b, 47g)", "Units: " + out["units"], ""]
    for k, v in rows4.items():
        lines.append(f"  {k}: ours {v['ours']}   committed {v['committed']}   equal: {v['equal']}")
    lines.append(f"  vertex: negative powers of mu left: {negF}")
    lines.append(f"  self-energy: dm = {dm} (step 2, d dimensions: {dm_d_laurent}); dZ = {dZ} (d10_r2: {dZ2_r2})")
    for k, v in sig_rec.items():
        lines.append(f"    {k}: mu^0 {v['mu^0_through_eps^0']}; negative powers {v['negative_powers_of_mu_at_eps_0']}")
    lines.append("  J_mu(a, b) at D = 3.7, mu = 1/500: " + ", ".join(
        f"({r['a']},{r['b']}) {r['relative_difference']}" for r in rows1))
    lines.append(f"  J_mu pole structure: {len(used)} tables checked, failures {rows2}")
    lines.append(f"  negative controls: {ctrl}")
    lines.append("")
    for k, v in checks.items():
        lines.append(f"  check {k}: {v}")
    lines.append(f"All checks pass: {out['all_checks_pass']}")
    print("\n".join(lines))
    print(f"({secs} s)")
    if not args.quick:
        (HERE / "d1_chi_mu_engine.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
        (HERE / "d1_chi_mu_engine_output.txt").write_text("\n".join(lines) + "\n")
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
