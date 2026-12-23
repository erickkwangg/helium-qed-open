"""W3c run 6: the large-k constants A2 and D2 of P_L2 (YPP18 appendix B, arXiv:1808.00806v3) for helium 2³S,
with our own averages on the variational psi of he_pl2.py (R3c's 'single' pair (5/2, 4/5), shared solver).

A2. P_L2(k) = <a| (E - H - k)^-1 |c> with c = -v (he_pl2.py), so k P_L2 -> <a|v> / <psi|psi> =: A2(psi) as k -> inf.
For the exact state this is appendix B's
    A2 = (1/2) < 4 (E - V)^2 - 2 p1^2 p2^2 + 2 (E - V) p1.p2 + B^ij P^i P^j >;
for the variational psi the two differ by terms of the size of psi's residual. A2(psi) is what the rows of
P_L2,N(k) on a basis that follows P_L2 tend to, so a rule subtracts A2(psi), not the formula. It is evaluated with
he_pl2.a_entry on V = v = x1 u + x2 w (u, w of he_pl2.psi_functions), which has the exchange symmetry a_entry assumes.

D2 (appendix B, last equation; atomic units, r = r1 - r2, B^ij = d^ij / r + r^i r^j / r^3):
    D2 = < (Z/4) B^ij (3 r1^i r1^j - d^ij r1^2) / r1^5
           - (E/2 + (3Z - 1)/(6 r2) - Z^2 (5 - 3 ln 2)/2 - p2^2/4) 4 pi Z d3(r1)
           + X1 + (Z/2) r1.r / (r1^3 r^3) + (1 <-> 2) >,
    X1 = (Z^2/r1^2)(E - V - p2^2/2) - (1/2) p1 (Z^2/r1^2) p1      (appendix A),
with appendix A's regularized <1/r1^3> = lim_a [<theta(r1 - a)/r1^3> + 4 pi <d3(r1)> (gamma + ln a)]. For 2³S, |psi|^2
is symmetric, so (1 <-> 2) doubles every term. With x = cos(r1, r):
    B^ij (3 r1^i r1^j - d^ij r1^2) / r1^5 = (3x^2 - 1)/(r1^3 r) = -(integrand of Q62),
    r1.r / (r1^3 r^3) = x / (r1^2 r^2) = integrand of Q18,
Q62 and Q18 as named in helium/wavefunctions/quadrature.py (task H3: double-precision quadrature, angles first around
r1 = 0, which is the order the conditionally convergent Q62 needs). Since V = -Z/r1 - Z/r2 + 1/r and r1^-2 commutes
with p2,
    <X1> = Z^2 [ E <r1^-2> + Z <r1^-3>_reg + Z <r1^-2 r2^-1> - <r1^-2 r^-1> - (1/2) <|grad2 psi|^2 r1^-2>
                 - (1/2) <|grad1 psi|^2 r1^-2> ].
The delta terms, with g(r) = psi(r1 = 0, r2 = r) (p2 acts on r2 only, so (grad2 psi)(0, r2) = grad g):
    d0 = <4 pi d3(r1)>,  d1 = <4 pi d3(r1)/r2>,  dp = <4 pi d3(r1) p2^2> = 16 Int r^2 g'(r)^2 dr / (<psi|psi>/pi^2).
So D2 = 2 { -(Z/4) Q62 - Z [(E/2 - Z^2 (5 - 3 ln 2)/2) d0 + ((3Z - 1)/6) d1 - dp/4] + <X1> + (Z/2) Q18 }.
For one electron (drop electron 2 and r) this is run 1's Z^6 (9 - 10 ln 2 - 4 ln Z) for 1s (hyd_d2.py).

The radial route for the r1^-2 and r1^-3 integrals (new here, independent of he_pl2.quad_I). For a monomial
r1^i r2^j r^k e^(-A r1 - B r2) with k >= -1, after the angles (Sack's monopole, as in S7) and the r integral,
    I(i, j, k) / pi^2 = 8 Int_0^inf r1^(i+1) e^(-A r1) F(r1) dr1,
    F(r1) = (1/n) Int_0^inf r2^q [(r1 + r2)^n - |r1 - r2|^n] e^(-B r2) dr2,   q = j + 1, n = k + 2 >= 1,
    n F = Sum_m C(n,m) r1^(n-m) (q+m)!/B^(q+m+1) - r1^(q+n+1) Beta(q+1, n+1) 1F1(q+1; q+n+2; -B r1)
          - e^(-B r1) Sum_m C(q,m) r1^(q-m) (n+m)!/B^(n+m+1).
F(r1) = F'(0) r1 + O(r1^3) (q >= 1), and 8 pi^2 F'(0) = 16 pi^2 (j + k + 2)!/B^(j+k+3) is exactly the coefficient of
4 pi d3(r1) on the same monomial. So for i = -3 the regularized value is
    I_reg(-3, j, k) / pi^2 = 8 [ Int_0^inf r1^-2 e^(-A r1) (F(r1) - F'(0) r1) dr1 - F'(0) ln A ],
since Int_a^inf e^(-A r)/r dr + gamma + ln a -> -ln A. Applied monomial by monomial, the same subtraction gives the
right value for the convergent combinations in |grad1 psi|^2 r1^-2, whose r1^-3 terms come as (r^2 - r2^2) pairs:
their delta coefficients cancel. The 1D integral is done with mpmath (tanh-sinh, RDPS digits). The tests compare this
route with the exact table of S7 for i >= -1 and with he_pl2.quad_I for i = -2.

Every number this file prints is an estimate on a finite basis (and Q62, Q18 are double-precision quadratures).

Run:  OMP_NUM_THREADS=1 python helium/checks/w3c/he_d2.py OMEGA_PSI [OMEGA_PSI ...]   (the rows of he_d2_output.txt)
      python helium/checks/w3c/he_d2.py rows helium/checks/w3c/he_pl2_steep_output.txt A2   (the diagnostic rows_fit)
      python helium/checks/w3c/he_d2.py cusp OMEGA_PSI [...]   (psi's electron-nucleus cusp against Kato's Z)
"""
import math
import os
import sys
import time
from functools import lru_cache

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import he_pl2 as P  # noqa: E402
from pe import mono, mul  # noqa: E402  (R3c's monomial helpers, via he_pl2's path)

Q = flint.fmpq
Z = 2
RDPS = 40                      # digits of the radial route


# ---------------------------------------------------------------------------------------------------------------
# the radial route

def _F(r1, q, n, B):
    """F(r1) of the docstring (mpf), q >= 0, n >= 1."""
    s1 = mp.fsum(mp.binomial(n, m) * r1 ** (n - m) * mp.factorial(q + m) / B ** (q + m + 1) for m in range(n + 1))
    s2 = r1 ** (q + n + 1) * mp.beta(q + 1, n + 1) * mp.hyp1f1(q + 1, q + n + 2, -B * r1)
    s3 = mp.exp(-B * r1) * mp.fsum(mp.binomial(q, m) * r1 ** (q - m) * mp.factorial(n + m) / B ** (n + m + 1)
                                   for m in range(q + 1))
    return (s1 - s2 - s3) / n


@lru_cache(maxsize=None)
def radial_I(i, j, k, A, B):
    """I(i, j, k) / pi^2 by the radial route (A, B as strings); i >= -2, or i = -3 regularized; returns an mpf."""
    if k < -1 or j < -1:
        raise ValueError("k >= -1 and j >= -1 needed")
    q, n = j + 1, k + 2
    with mp.workdps(RDPS + 2 * (q + n) + 20):
        Am, Bm = [mp.mpf(a) / b for a, b in (_nd(A), _nd(B))]
        fp0 = 2 * mp.factorial(q + n - 1) / Bm ** (q + n)
        if i == -3:
            def f(r):
                if r < mp.mpf(10) ** (-(RDPS // 2)):
                    return mp.mpf(0)                       # (F - F'(0) r)/r^2 = O(r)
                return mp.exp(-Am * r) * (_F(r, q, n, Bm) - fp0 * r) / r ** 2
            val = mp.quad(f, [0, 1 / Am, 4 / Am, 16 / Am, mp.inf]) - fp0 * mp.log(Am)
        elif i >= -2:
            def f(r):
                if r == 0:
                    return fp0 if i == -2 else mp.mpf(0)
                return r ** (i + 1) * mp.exp(-Am * r) * _F(r, q, n, Bm)
            val = mp.quad(f, [0, 1 / Am, 4 / Am, 16 / Am, mp.inf])
        else:
            raise ValueError("i >= -3 needed")
        return +(8 * val)


def _nd(s):
    from fractions import Fraction
    f = Fraction(s)
    return f.numerator, f.denominator


# ---------------------------------------------------------------------------------------------------------------
# functions of (r1, r2, r) with fmpq coefficients: dict (A, B) -> {(p, q, s): c}, times exp(-A r1 - B r2)

def fprod(f, g):
    out = {}
    for (fa, fb), fm in f.items():
        for (ga, gb), gm in g.items():
            key = (fa + ga, fb + gb)
            prod = mul(fm, gm)
            tgt = out.setdefault(key, {})
            for mon, v in prod.items():
                tgt[mon] = tgt.get(mon, Q(0)) + v
    return P.clean(out)


def integrate(f, regularize=False):
    """Int f d3r1 d3r2 / pi^2 for a function f; r1^-2 and r1^-3 monomials by the radial route (r1^-3 regularized,
    only if regularize is True), the rest by he_pl2.integral (exact table where it applies)."""
    tot = mp.mpf(0)
    for (fa, fb), m in f.items():
        A, B = str(fa), str(fb)
        for (p, q, s), v in m.items():
            if v == 0:
                continue
            if p <= -3:
                if p < -3 or not regularize:
                    raise ValueError(f"divergent monomial r1^{p}")
                val = radial_I(-3, q, s, A, B)
            elif p == -2:
                val = radial_I(-2, q, s, A, B)
            else:
                val = P.integral(p, q, s, 0, A, B)
            tot += P._mpf(v) * val
    return tot


def grad_sq(psi, which):
    """|grad_a psi|^2 as a function: psi_a^2 + psi_r^2 + psi_a psi_r (r_a^2 - r_b^2 + r^2)/(r_a r) (solver.py's form)."""
    pa = P.fd1(psi) if which == 1 else P.fd2(psi)
    pr = P.fdr(psi)
    if which == 1:
        C = {(1, 0, -1): Q(1), (-1, 2, -1): Q(-1), (-1, 0, 1): Q(1)}      # (r1^2 - r2^2 + r^2)/(r1 r)
    else:
        C = {(2, -1, -1): Q(-1), (0, 1, -1): Q(1), (0, -1, 1): Q(1)}      # (r2^2 - r1^2 + r^2)/(r2 r)
    out = P.fadd(fprod(pa, pa), fprod(pr, pr))
    out = P.fadd(out, P.fmulmono(fprod(pa, pr), C))
    return P.clean(out)


def delta_terms(basis, xs, norm):
    """d0 = <4 pi d3(r1)>, d1 = <4 pi d3(r1)/r2>, dp = <4 pi d3(r1) p2^2> from g(r) = psi(0, r, r), exactly (mpf)."""
    g0 = {}
    for prim, xv in zip(basis, xs):
        for sgn, h in ((1, prim), (-1, prim.swapped())):
            if h.a == 0:
                key = (h.b + h.c, h.beta)
                g0[key] = g0.get(key, Q(0)) + sgn * xv
    gd = {}                                        # g'(r) = sum c (n r^(n-1) - be r^n) e^(-be r)
    for (n, be), c in g0.items():
        if n > 0:
            gd[(n - 1, be)] = gd.get((n - 1, be), Q(0)) + c * n
        gd[(n, be)] = gd.get((n, be), Q(0)) - c * be

    def mom(g, extra):
        tot = mp.mpf(0)
        for (n1, b1), c1 in g.items():
            for (n2, b2), c2 in g.items():
                nn = n1 + n2 + extra
                tot += P._mpf(c1 * c2) * mp.factorial(nn) / (P._mpf(b1) + P._mpf(b2)) ** (nn + 1)
        return tot
    return 16 * mom(g0, 2) / norm, 16 * mom(g0, 1) / norm, 16 * mom(gd, 2) / norm


def h3_quadrature(basis, xs, E, n=16, rmax=90.0):
    """Q62 and Q18 (and checks) by task H3's double-precision quadrature on this psi (helium/wavefunctions)."""
    import quadrature
    from states import TripletState
    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        xa = flint.arb_mat([[flint.arb(mp.nstr(P._mpf(v), 60))] for v in xs])
    finally:
        flint.ctx.prec = old
    st = TripletState("2S3", "S", basis, xa, energy=E)
    return quadrature.expectation_values(st, n=n, rmax=rmax)


def _work(chunk):
    mp.mp.dps = P.DPS
    out = []
    for kind, key in chunk:
        val = P.quad_I(*key) if kind == "q" else radial_I(*key)
        out.append((kind, key, mp.nstr(val, P.DPS + 5)))
    return out


def constants(omega_psi, quad_n=16, workers=4):
    """A2(psi), the averages and D2 for 2³S on psi to omega_psi. A first pass with the quadratures stubbed out lists
    the distinct non-standard integrals; a pool of `workers` processes evaluates them; then the real pass."""
    global radial_I
    import multiprocessing as mpc
    real_quad, real_radial = P.quad_I, radial_I
    keys = set()
    P.integral.cache_clear()           # values cached by an earlier omega would hide their keys from the stub pass
    P.contracted.cache_clear()

    def stub_q(*key):
        keys.add(("q", key))
        return mp.mpf(0)

    def stub_r(*key):
        keys.add(("r", key))
        return mp.mpf(0)
    P.quad_I, radial_I = stub_q, stub_r
    try:
        _constants(omega_psi, quad_n, stub=True)
    finally:
        P.quad_I, radial_I = real_quad, real_radial
        P.integral.cache_clear()
        P.contracted.cache_clear()
    keys = sorted(keys)
    t0 = time.time()
    chunks = [keys[i::workers * 8] for i in range(workers * 8)]
    with mpc.Pool(workers) as pool:
        done = pool.map(_work, chunks)
    table = {(kind, key): mp.mpf(v) for part in done for kind, key, v in part}
    P.quad_I = lambda *key: table[("q", key)]
    radial_I = lambda *key: table[("r", key)]
    try:
        out = _constants(omega_psi, quad_n)
    finally:
        P.quad_I, radial_I = real_quad, real_radial
    out["n_nonstandard"] = (sum(1 for k in keys if k[0] == "q"), sum(1 for k in keys if k[0] == "r"))
    out["seconds_pool"] = round(time.time() - t0, 1)
    return out


def _constants(omega_psi, quad_n=16, stub=False):
    mp.mp.dps = P.DPS
    t0 = time.time()
    basis, xs, E = P.solve_psi(omega_psi)
    psi, L1, u, w = P.psi_functions(basis, xs)
    psi2 = fprod(psi, psi)
    norm = integrate(psi2)
    out = {"omega_psi": omega_psi, "N_psi": len(basis), "E": E, "norm": norm}
    # A2(psi) = <a|v>/<psi|psi>
    for name, g in (("L1", L1), ("u", u), ("w", w), ("upw", P.fadd(u, w)), ("umw", P.fadd(u, w, -1))):
        P.register(name, P.clean(g))
    kin, br = P.a_entry(u, w)
    out["A2_kin"], out["A2_breit"] = kin / norm, br / norm
    out["A2"] = (kin + br) / norm
    t1 = time.time()
    # averages for D2
    out["r1m2"] = integrate(P.fmulmono(psi2, mono(-2, 0, 0))) / norm
    out["r1m2_r2m1"] = integrate(P.fmulmono(psi2, mono(-2, -1, 0))) / norm
    out["r1m2_rm1"] = integrate(P.fmulmono(psi2, mono(-2, 0, -1))) / norm
    out["r1m3_reg"] = integrate(P.fmulmono(psi2, mono(-3, 0, 0)), regularize=True) / norm
    out["g1_r1m2"] = integrate(P.fmulmono(grad_sq(psi, 1), mono(-2, 0, 0)), regularize=True) / norm
    out["g2_r1m2"] = integrate(P.fmulmono(grad_sq(psi, 2), mono(-2, 0, 0))) / norm
    out["d0"], out["d1"], out["dp"] = delta_terms(basis, xs, norm)
    t2 = time.time()
    if stub:
        return out
    h3 = h3_quadrature(basis, xs, E, n=quad_n)
    out["Q62"], out["Q18"] = mp.mpf(h3["Q62"]), mp.mpf(h3["Q18"])
    out["h3_norm_ratio"] = h3["norm_quadrature"] / h3["norm_exact"]
    out["h3_Q7"], out["h3_Q53"] = h3["Q7"], h3["Q53"]
    out["exact_rm1"] = integrate(P.fmulmono(psi2, mono(0, 0, -1))) / norm
    out["exact_r1m1"] = integrate(P.fmulmono(psi2, mono(-1, 0, 0))) / norm
    t3 = time.time()
    out.update(d2_from(out, E))
    out["seconds"] = (round(t1 - t0, 1), round(t2 - t1, 1), round(t3 - t2, 1))
    return out


def d2_from(av, E):
    """D2 and its parts from the averages (the docstring's formula)."""
    ln2 = mp.log(2)
    X1 = Z ** 2 * (E * av["r1m2"] + Z * av["r1m3_reg"] + Z * av["r1m2_r2m1"] - av["r1m2_rm1"]
                   - av["g2_r1m2"] / 2 - av["g1_r1m2"] / 2)
    tensor = -mp.mpf(Z) / 4 * av["Q62"]
    delta = -Z * ((E / 2 - Z ** 2 * (5 - 3 * ln2) / 2) * av["d0"] + mp.mpf(3 * Z - 1) / 6 * av["d1"] - av["dp"] / 4)
    q18 = mp.mpf(Z) / 2 * av["Q18"]
    return {"X1": X1, "D2_tensor": 2 * tensor, "D2_delta": 2 * delta, "D2_X1": 2 * X1, "D2_q18": 2 * q18,
            "D2": 2 * (tensor + delta + X1 + q18),
            "B2": -mp.sqrt(2) * Z ** 2 * 2 * av["d0"], "C2": mp.mpf(Z) ** 3 / 2 * 2 * av["d0"]}


def show(o):
    keys = ["E", "A2", "A2_kin", "A2_breit", "r1m2", "r1m2_r2m1", "r1m2_rm1", "r1m3_reg", "g1_r1m2", "g2_r1m2",
            "d0", "d1", "dp", "Q62", "Q18", "X1", "D2_tensor", "D2_delta", "D2_X1", "D2_q18", "D2", "B2", "C2"]
    print(f"omega_psi {o['omega_psi']}  N_psi {o['N_psi']}  non-standard integrals (quad_I, radial) "
          f"{o['n_nonstandard']} in {o['seconds_pool']} s; other seconds {o['seconds']}")
    for key in keys:
        print(f"  {key:10s} {mp.nstr(o[key], 15)}")
    print(f"  checks: H3 norm ratio {o['h3_norm_ratio']:.12f}; <1/r> exact {mp.nstr(o['exact_rm1'], 12)} H3 "
          f"{o['h3_Q7']:.12f}; <1/r1> exact {mp.nstr(o['exact_r1m1'], 12)} H3 {o['h3_Q53']:.12f}")


def cusp_ratio(omega_psi):
    """c = -<d3(r1) d psi/d r1 . psi> / <d3(r1) psi^2> (exact): the electron-nucleus cusp of psi at r1 = 0, averaged over
    r2 (the angular part r1^.r^ psi_r averages to zero there). Kato's condition for the exact state: c = Z. The large-k
    constants B2, C2, D2 of the formula assume it; a variational psi meets it only approximately."""
    mp.mp.dps = P.DPS
    basis, xs, E = P.solve_psi(omega_psi)
    psi, L1, u, w = P.psi_functions(basis, xs)

    def at0(f):
        g = {}
        for (fa, fb), m in f.items():
            for (p, q, s), v in m.items():
                if p == 0 and v != 0:
                    g[(q + s, fb)] = g.get((q + s, fb), Q(0)) + v
                elif p < 0 and v != 0:
                    raise ValueError("singular at r1 = 0")
        return g

    def mom(g, h):
        tot = mp.mpf(0)
        for (n1, b1), c1 in g.items():
            for (n2, b2), c2 in h.items():
                nn = n1 + n2 + 2
                tot += P._mpf(c1 * c2) * mp.factorial(nn) / (P._mpf(b1) + P._mpf(b2)) ** (nn + 1)
        return tot
    g, gd = at0(psi), at0(P.fd1(psi))
    return -mom(g, gd) / mom(g, g)


def own_b_ratio(omega_psi):
    """<d3(r1) (d psi/d r1)^2> / (Z^2 <d3(r1) psi^2>) - 1 (exact): if psi's own B of P_L2 is -sqrt(2) <4 pi [(d psi/d r1)^2]_0
    + (1 <-> 2)>, the one-electron result of hyd_cusp.py carried to two electrons (a conjecture, not derived), this is
    B(psi)/B2 - 1 with appendix B's B2 = -sqrt(2) Z^2 <4 pi (d3(r1) + d3(r2))>. A diagnostic for the next rule."""
    mp.mp.dps = P.DPS
    basis, xs, E = P.solve_psi(omega_psi)
    psi, L1, u, w = P.psi_functions(basis, xs)
    g, gd = {}, {}
    for f, tgt in ((psi, g), (P.fd1(psi), gd)):
        for (fa, fb), m in f.items():
            for (p, q, s_), v in m.items():
                if p == 0 and v != 0:
                    tgt[(q + s_, fb)] = tgt.get((q + s_, fb), Q(0)) + v

    def mom(a, b):
        return mp.fsum(P._mpf(c1 * c2) * mp.factorial(n1 + n2 + 2) / (P._mpf(b1) + P._mpf(b2)) ** (n1 + n2 + 3)
                       for (n1, b1), c1 in a.items() for (n2, b2), c2 in b.items())
    return mom(gd, gd) / (Z ** 2 * mom(g, g)) - 1


def rows_fit(path, A2):
    """A diagnostic on run 5's stored rows of P_L2,N(k) on the steep basis T1 (psi to omega 5): with A2 (this file,
    same psi), B2 and C2 (stored) fixed, R(k) = k P - A2 - B2/sqrt(k) - C2 ln k / k = D/k + (E ln k + F)/k^(3/2) solved for
    D, E, F on three k of a window, and the plain D_eff(k) = k R(k)."""
    import re
    mp.mp.dps = 30
    t = open(path).read()
    kp = {mp.mpf(k): mp.mpf(v) for k, v in re.findall(r"k (\d+)\s+kP (\S+)", t)}
    B2 = mp.mpf(re.search(r"B2 (\S+)", t).group(1))
    C2 = mp.mpf(re.search(r"C2 (\S+)", t).group(1))
    A2 = mp.mpf(A2)

    def R(k):
        return kp[k] - A2 - B2 / mp.sqrt(k) - C2 * mp.log(k) / k
    for k in sorted(kp):
        if k >= 10:
            print(f"k {int(k)}  D_eff = k R(k) {mp.nstr(k * R(k), 8)}")
    for ks in ([100, 1000, 10000], [300 if 300 in kp else 1000, 3000, 30000], [1000, 10000, 100000]):
        ks = [mp.mpf(k) for k in ks if mp.mpf(k) in kp]
        if len(ks) < 3:
            continue
        M = mp.matrix([[1 / k, mp.log(k) / k ** 1.5, 1 / k ** 1.5] for k in ks])
        D, E, F = mp.lu_solve(M, mp.matrix([R(k) for k in ks]))
        print("fit k =", [int(k) for k in ks], " D", mp.nstr(D, 8), " E", mp.nstr(E, 6), " F", mp.nstr(F, 6))


if __name__ == "__main__":
    if sys.argv[1] == "rows":
        rows_fit(sys.argv[2], sys.argv[3])
        sys.exit()
    if sys.argv[1] == "cusp":
        for om in [int(a) for a in sys.argv[2:]]:
            print(f"omega_psi {om}  cusp ratio c = {mp.nstr(cusp_ratio(om), 12)}  (Kato: Z = {Z})  "
                  f"conjectured B(psi)/B2 - 1 = {mp.nstr(own_b_ratio(om), 6)}")
        sys.exit()
    for om in [int(a) for a in sys.argv[1:]] or [4]:
        show(constants(om))
        sys.stdout.flush()
