#!/usr/bin/env python3
"""RV2 item 2, part 2 (estimates): the complete long-range retardation energy beyond alpha^6,
next to RV1's one-mechanism model, for a distant outer electron (3d; also 2p and 2s for scale).

Complete potential: Au, Feinberg and Sucher (1984) in Babb and Spruch's form, as printed in
arXiv:1007.1440v1 eq. (ION-ALL).  rv2_kernel_exact.py shows (exact SymPy) that everything beyond
its order-alpha^6 term is

    dE(rho) = (4 Z^4/(3 pi^2 rho)) T_c(Z^2 alpha rho)   [alpha^7 m],
    T_c(s) = Int_0^inf W1(t) f_c(s t) dt,    f_c(x) = -(pi/2) x I(x),

i.e. RV1's formula with the kernel f replaced by f_c.  W1(t) = t P(t) + 1 is the exact dipole
response of the hydrogenic 1s electron.

What is independent of RV1 here: the kernel f_c (from the literature formula), W1 from the
Bethe-Salpeter oscillator strengths (checked against the closed form), the quadrature, a second
route for T_c through imaginary frequencies, and the orbital averages.  RV1's kernel f is
imported from reviews/RV1/F_overall/thomson_model.py only to put the model next to the complete
result and to test this script's quadrature against RV1's printed table.

Every number is an ESTIMATE (double precision quadrature; accuracy from the checks printed).
Frozen core, dipole approximation for the core, static outer electron, no exchange, no
penetration: the assumptions of the long-range potential.  Exploratory (DEVIATIONS.md D-008).
"""
import importlib.util
import json
from fractions import Fraction
import pathlib
import sys

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
RV1F = HERE.parent / "RV1" / "F_overall"
spec = importlib.util.spec_from_file_location("thomson_model", RV1F / "thomson_model.py")
tm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(tm)

mp.mp.dps = 25
ALPHA = 1 / 137.035999084
LNK0 = 2.984128555765498            # 1s Bethe logarithm, k0 in Z^2 Ry
EULER = 0.5772156649015329
A7M_MHZ = 0.136154                  # 1 alpha^7 m in MHz (rv2_3d_comparison.py)
KX = json.load(open(HERE / "rv2_kernel_exact.json"))
XI_COEF = [float(Fraction(c)) for c in KX["xI_series_even_coeffs"]]
C_COMPLETE = float(KX["c_complete"])      # ln 2 + gamma - 193/165
C_MODEL = float(KX["c_model"])            # (11/10) ln 2 + gamma - 17/15
out = []


def w(line=""):
    out.append(line)
    print(line, flush=True)


# ------------------------------------------------------------------------------------------------
# kernels
# ------------------------------------------------------------------------------------------------
def xI(x):
    """x I(x), I(x) = sin 2x (x^-2 - 5 x^-4 + 3 x^-6) + cos 2x (2 x^-3 - 6 x^-5); series below 0.5."""
    x = np.asarray(x, dtype=float)
    o = np.empty_like(x)
    sm = x < 0.5
    xs = x[sm] ** 2
    acc = np.zeros_like(xs)
    for c in reversed(XI_COEF):
        acc = acc * xs + c
    o[sm] = acc
    xl = x[~sm]
    o[~sm] = np.sin(2 * xl) * (1 / xl - 5 / xl**3 + 3 / xl**5) + np.cos(2 * xl) * (2 / xl**2 - 6 / xl**4)
    return o


def f_complete(x):
    return -np.pi / 2 * xI(x)


def make_f_model():
    """RV1's kernel f(x) in double precision: mp closed form (thomson_model.f_fn) tabulated on a fine
    grid for x < 1.2 (even polynomial fit as in RV1 would do; here Chebyshev interpolation), closed
    form in numpy above."""
    with mp.workdps(40):
        n = 40
        nodes = np.cos(np.pi * (np.arange(n) + 0.5) / n)            # Chebyshev nodes in y = x^2 on [0, 1.44]
        ys = 0.72 * (nodes + 1)
        vals = np.array([float(tm.f_fn(mp.sqrt(mp.mpf(float(y))))) for y in ys])
    cheb = np.polynomial.chebyshev.Chebyshev.fit(ys, vals, n - 1, domain=[0, 1.44])

    def f(x):
        x = np.asarray(x, dtype=float)
        o = np.empty_like(x)
        sm = x < 1.2
        o[sm] = cheb(x[sm] ** 2)
        xl = x[~sm]
        s_, c_ = np.sin(xl), np.cos(xl)
        j0 = s_ / xl
        a = (s_ - xl * c_) / xl**3
        b = (3 / xl**3 - 1 / xl) * s_ - 3 * c_ / xl**2
        J0 = -np.pi / 2 * c_
        Ja = np.pi / (2 * xl**2) * (1 - c_) - np.pi / (2 * xl) * s_
        Jb = 3 * np.pi / (2 * xl**2) * (1 - c_) + np.pi / 2 * c_ - 3 * np.pi / (2 * xl) * s_
        o[~sm] = j0 * J0 + 3 * a * Ja - a * Jb - b * Ja + b * Jb
        return o
    return f


# ------------------------------------------------------------------------------------------------
# W1(t): closed form (literature) and the Bethe-Salpeter spectral sum (independent)
# ------------------------------------------------------------------------------------------------
def Pi_closed(kappa):
    """Sum_u |p_u0|^2/(eps_u + kappa) for hydrogen 1s, Z = 1 (Gavrila's closed form; complex kappa allowed)."""
    tau = 1 / mp.sqrt(1 + 2 * kappa)
    z = ((1 - tau) / (1 + tau)) ** 2
    return 384 * tau**5 / ((1 + tau) ** 8 * (2 - tau)) * mp.hyp2f1(4, 2 - tau, 3 - tau, z)


def W1_closed(t):
    t = mp.mpf(t)
    if t == 0:
        return mp.mpf(1)
    with mp.workdps(mp.mp.dps + 12 + 2 * max(0, int(mp.log10(t + 1)))):
        v = 1 - t * Pi_closed(t)
    return +v


def f_discrete(n):
    n = mp.mpf(n)
    return 256 * n**5 * (n - 1) ** (2 * n - 4) / (3 * (n + 1) ** (2 * n + 4))


def dfde(k):
    """continuum oscillator-strength density df/d(eps) of hydrogen 1s, eps = (1 + k^2)/2 (Bethe-Salpeter)."""
    k = mp.mpf(k)
    return mp.mpf(256) / 3 * mp.exp(-4 * mp.atan(k) / k) / ((1 + k * k) ** 4 * (1 - mp.exp(-2 * mp.pi / k)))


def spectral_sum(g):
    """Sum_u f_u g(eps_u) over the discrete and continuous spectrum of hydrogen 1s."""
    disc = mp.nsum(lambda n: f_discrete(n) * g((1 - 1 / mp.mpf(n) ** 2) / 2), [2, mp.inf])
    cont = mp.quad(lambda k: k * dfde(k) * g((1 + k * k) / 2), [0, 0.5, 1, 2, 5, 20, 100, 1e3, 1e4, mp.inf])
    return disc + cont


def make_W(n=6000, umin=-16.0, umax=23.0):
    us = np.linspace(umin, umax, n)
    with mp.workdps(20):
        g = np.array([float(W1_closed(mp.exp(u)) * (1 + mp.exp(u))) for u in us])
    du = us[1] - us[0]

    def W(t):
        t = np.asarray(t, dtype=float)
        o = np.empty_like(t)
        lo = t < np.exp(umin + 2 * du)
        hi = t > np.exp(umax - 2 * du)
        mid = ~(lo | hi)
        o[lo] = 1.0
        th = t[hi]
        o[hi] = 2 / th - 4 * np.sqrt(2) / th**1.5
        u = np.log(t[mid])
        i = np.clip(((u - umin) / du).astype(int), 1, n - 3)
        xx = (u - us[i]) / du
        gm1, g0, g1, g2 = g[i - 1], g[i], g[i + 1], g[i + 2]
        val = (-xx * (xx - 1) * (xx - 2) / 6 * gm1 + (xx + 1) * (xx - 1) * (xx - 2) / 2 * g0
               - (xx + 1) * xx * (xx - 2) / 2 * g1 + (xx + 1) * xx * (xx - 1) / 6 * g2)
        o[mid] = val / (1 + t[mid])
        return o
    return W


GLX, GLW = np.polynomial.legendre.leggauss(16)


def T_num(s, W, f, npanels=1600):
    """Int_0^inf W1(t) f(s t) dt: panels of pi/4 in x = s t united with a geometric mesh in t;
    leading analytic tail -pi cos(2 X)/(2 X^2) (both kernels behave as -(pi/2) sin(2x)/x at large x)."""
    h = np.pi / 4
    tmax = npanels * h / s
    lin = np.arange(npanels + 1) * h / s
    geo = 1e-9 * 1.1 ** np.arange(0, int(np.log(tmax / 1e-9) / np.log(1.1)) + 1)
    edges = np.unique(np.concatenate([lin, geo[geo < tmax]]))
    mid = 0.5 * (edges[:-1] + edges[1:])
    half = 0.5 * (edges[1:] - edges[:-1])
    t = (mid[:, None] + half[:, None] * GLX[None, :]).ravel()
    wt = (half[:, None] * GLW[None, :]).ravel()
    X = npanels * h
    return float(np.sum(wt * W(t) * f(s * t)) - np.pi * np.cos(2 * X) / (2 * X**2))


def Phi7(s, f0, c):
    """alpha^7 truncation: -2 f(0) [ln s + ln(k0/2) + c]"""
    return -2 * f0 * (np.log(s) + LNK0 - np.log(2.0) + c)


# second route for T_c: imaginary frequencies.  U(s) = -K(s)/s^5,
# K(s) = Int_0^inf du alpha_d(iu) [e^{-2su} P(su) - 3]/u^2,  P(y) = y^4 + 2y^3 + 5y^2 + 6y + 3,
# T_c = (3 pi/4) [U - pi/s^3 + (7/6)/s^2 - pi/(3 s)].
def alpha_d_im(u):
    u = mp.mpf(u)
    if u == 0:
        return mp.mpf(9) / 2
    with mp.workdps(mp.mp.dps + 25):
        v = mp.mpf(2) / 3 * (mp.mpf(3) / 2 - mp.re(Pi_closed(mp.mpc(0, u)))) / u**2
    return +v


def T_c_imag(s):
    s = mp.mpf(s)

    def E(y):
        with mp.workdps(mp.mp.dps + 25):
            v = mp.exp(-2 * y) * (y**4 + 2 * y**3 + 5 * y**2 + 6 * y + 3) - 3
        return +v

    def integrand(u):
        if u == 0:
            return -mp.mpf(9) / 2 * s**2
        return alpha_d_im(u) * E(s * u) / u**2
    pts = sorted({mp.mpf(0), mp.mpf("0.05"), mp.mpf("0.3"), mp.mpf(1), mp.mpf(4), mp.mpf(20), mp.mpf(200), 1 / (4 * s), 1 / s, 4 / s, 20 / s})
    K = mp.quad(integrand, pts + [mp.inf])
    U = -K / s**5
    return 3 * mp.pi / 4 * (U - mp.pi / s**3 + mp.mpf(7) / 6 / s**2 - mp.pi / (3 * s))


# ------------------------------------------------------------------------------------------------
# hydrogenic outer orbitals: |u_nl(r)|^2, Int u^2 dr = 1
# ------------------------------------------------------------------------------------------------
def dens(n, l, zeff):
    if (n, l) == (3, 2):
        return lambda r: 8.0 / 98415.0 * zeff**7 * r**6 * np.exp(-2 * zeff * r / 3)
    if (n, l) == (2, 1):
        return lambda r: zeff**5 / 24.0 * r**4 * np.exp(-zeff * r)
    if (n, l) == (2, 0):
        return lambda r: zeff**3 / 2.0 * r**2 * (1 - zeff * r / 2) ** 2 * np.exp(-zeff * r)
    raise ValueError


def main():
    w("RV2 item 2, part 2: complete long-range retardation energy beyond alpha^6 vs RV1's model (estimates)")
    w("=" * 100)
    # ---- checks of the ingredients
    w("A. Ingredients")
    with mp.workdps(30):
        s0 = spectral_sum(lambda e: mp.mpf(1))
        sm2 = spectral_sum(lambda e: 1 / e**2)
        sm3 = spectral_sum(lambda e: 1 / e**3)
        s1 = spectral_sum(lambda e: e)
    w(f"   Bethe-Salpeter oscillator strengths of H(1s): S(0) = {mp.nstr(s0, 12)} (1), S(1) = {mp.nstr(s1, 12)} (2/3),"
      f" S(-2) = {mp.nstr(sm2, 12)} (9/2), S(-3) = {mp.nstr(sm3, 12)} (43/4)")
    worst = 0
    for t in (0.01, 0.3, 2.0, 15.0, 400.0):
        a = W1_closed(t)
        b = mp.mpf(3) / 2 * spectral_sum(lambda e: e * e / (e + t))
        worst = max(worst, abs(a - b) / abs(a))
    w(f"   W1(t): closed form (hypergeometric) against the spectral sum (3/2) Sum f eps^2/(eps + t), 5 values of t:"
      f" largest relative difference {mp.nstr(worst, 3)}")
    worst = 0
    for u in (0.0, 0.2, 1.0, 7.0):
        a = alpha_d_im(u)
        b = spectral_sum(lambda e: 1 / (e * e + mp.mpf(u) ** 2))
        worst = max(worst, abs(a - b) / abs(a))
    w(f"   alpha_d(iu): closed form against the spectral sum, 4 values of u: largest relative difference {mp.nstr(worst, 3)}")

    W = make_W()
    fm = make_f_model()
    fc = f_complete
    w(f"   kernels at 0: f_c(0) = {fc(np.array([0.0]))[0]:.12f} (-11 pi/15 = {-11*np.pi/15:.12f});"
      f" f(0) = {fm(np.array([0.0]))[0]:.12f} (-2 pi/3 = {-2*np.pi/3:.12f})")

    # ---- T(s) for both kernels
    w()
    w("B. T(s) = Int W1(t) f(s t) dt for RV1's kernel f (model) and the complete kernel f_c")
    w("   quadrature test against RV1's printed table (FINDINGS 3.3, exact T_ex): s = 0.001: -19.26, 0.01: -11.03,")
    w("   0.05: -6.34, 0.0823: -5.13 (thomson_crosscheck: -5.1348059), 0.15: -3.87, 0.3: -2.66, 1.2: -1.07")
    tab = {}
    hdr = f"   {'s':>8s} {'T_model':>11s} {'Phi7_model':>11s} {'rem_model':>10s} | {'T_complete':>11s} {'Phi7_c':>10s} {'rem_c':>10s} | {'T_c (2nd route)':>16s} {'diff':>9s}"
    w(hdr)
    for s in (0.001, 0.01, 0.05, 0.0823, 0.15, 0.3, 0.6, 1.2, 3.0, 10.0):
        Tm = T_num(s, W, fm)
        Tc = T_num(s, W, fc)
        p7m = Phi7(s, -2 * np.pi / 3, C_MODEL)
        p7c = Phi7(s, -11 * np.pi / 15, C_COMPLETE)
        with mp.workdps(34):
            Tc2 = float(T_c_imag(s))
        tab[s] = (Tm, Tc, Tc2)
        w(f"   {s:8.4f} {Tm:11.6f} {p7m:11.6f} {Tm-p7m:10.5f} | {Tc:11.6f} {p7c:10.5f} {Tc-p7c:10.5f} | {Tc2:16.8f} {Tc-Tc2:9.1e}")
    w("   small-s behaviour of the remainders (leading term a sqrt(s)): rem/sqrt(s) at s = 1e-4, 1e-3, 1e-2:")
    for nm, f, f0, c in (("model", fm, -2 * np.pi / 3, C_MODEL), ("complete", fc, -11 * np.pi / 15, C_COMPLETE)):
        vals = [(T_num(s, W, f, npanels=3000) - Phi7(s, f0, c)) / np.sqrt(s) for s in (1e-4, 1e-3, 1e-2)]
        w(f"      {nm:9s}: " + ", ".join(f"{v:.3f}" for v in vals))
    w("   far zone, complete kernel: T_c(s) against -(pi^2/4)/s + (7 pi/8)/s^2 - (3 pi^2/4)/s^3 + (297 pi/32)/s^4 (rv2_kernel_exact.py):")
    nxt = -(129 / 8) * (np.pi / 2) * (3 * np.pi / 2)   # w4 * Int x^4 f_c dx, w4 = (3/2) S(-3) = 129/8, M(6) = 3 pi/2
    w(f"   (next term of the series: -(387 pi^2/32)/s^5 = {nxt:.2f}/s^5; the quadrature's absolute error, about 5e-8 at large s,")
    w("    limits this test to s <= 20: at s = 40 it already moves (T_c - series) s^5 by about 3)")
    for s in (10.0, 20.0, 40.0):
        Tc = T_num(s, W, fc, npanels=4000)
        ser = -np.pi**2 / 4 / s + 7 * np.pi / 8 / s**2 - 3 * np.pi**2 / 4 / s**3 + 297 * np.pi / 32 / s**4
        w(f"      s = {s:5.1f}: T_c = {Tc:.8f}, series = {ser:.8f}, (T_c - series) s^5 = {(Tc - ser) * s**5:.2f}")

    # ---- table of T on a grid for the orbital averages
    sg = np.exp(np.linspace(np.log(2e-4), np.log(60.0), 260))
    Tm_g = np.array([T_num(s, W, fm) for s in sg])
    Tc_g = np.array([T_num(s, W, fc) for s in sg])
    ln_sg = np.log(sg)

    def interp(Tg):
        def T(s):
            return np.interp(np.log(s), ln_sg, Tg)
        return T
    Tm_i, Tc_i = interp(Tm_g), interp(Tc_g)

    # ---- orbital averages
    Z = 2
    pref = 4 * Z**4 / (3 * np.pi**2)
    x64, w64 = np.polynomial.legendre.leggauss(64)

    def average(density, func, rlo, rhi, nsub=40):
        """Int_rlo^rhi density(r) func(r) dr with composite Gauss-Legendre on a geometric mesh"""
        edges = np.exp(np.linspace(np.log(max(rlo, 1e-6)), np.log(rhi), nsub + 1))
        tot = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            r = 0.5 * (a + b) + 0.5 * (b - a) * x64
            tot += 0.5 * (b - a) * np.sum(w64 * density(r) * func(r))
        return tot

    def energies(density, rlo=1e-4, rhi=400.0):
        res = {}
        for nm, Ti, f0, c in (("model", Tm_i, -2 * np.pi / 3, C_MODEL), ("complete", Tc_i, -11 * np.pi / 15, C_COMPLETE)):
            ex = pref * average(density, lambda r: Ti(Z**2 * ALPHA * r) / r, rlo, rhi)
            a7 = pref * average(density, lambda r: Phi7(Z**2 * ALPHA * r, f0, c) / r, rlo, rhi)
            res[nm] = (a7, ex, ex - a7)
        return res

    w()
    w("C. Orbital averages for helium (Z = 2 core; outer orbital hydrogenic), in alpha^7 m")
    w("   E = (4 Z^4/(3 pi^2)) Int u(rho)^2 T(Z^2 alpha rho)/rho drho;  'beyond a6' is what the published 3D theory lacks")
    w(f"   {'orbital':22s} | {'model: a7 term':>14s} {'beyond a6':>10s} {'remainder':>10s} | {'complete: a7 term':>17s} {'beyond a6':>10s} {'remainder':>10s}")
    results = {}
    for lab, (n, l, ze) in (("3d, zeff = 1", (3, 2, 1.0)), ("2p, zeff = 1", (2, 1, 1.0)), ("2s, zeff = 1", (2, 0, 1.0))):
        e = energies(dens(n, l, ze))
        results[lab] = e
        w(f"   {lab:22s} | {e['model'][0]:14.4f} {e['model'][1]:10.4f} {e['model'][2]:10.4f} | {e['complete'][0]:17.4f} {e['complete'][1]:10.4f} {e['complete'][2]:10.4f}")
    w("   RV1's table (FINDINGS 3.3): 3d: +1.08, -0.74, -1.82;  2p: +0.50, -2.55, -3.05;  2s: -0.26, -3.11, -2.85")
    e3 = results["3d, zeff = 1"]
    w(f"   3d in MHz (x {A7M_MHZ}): model beyond a6 = {e3['model'][1]*A7M_MHZ:+.4f}; complete beyond a6 = {e3['complete'][1]*A7M_MHZ:+.4f};"
      f" complete alpha^7 term alone = {e3['complete'][0]*A7M_MHZ:+.4f}; complete remainder beyond a7 = {e3['complete'][2]*A7M_MHZ:+.4f}")
    w("   (2s and 2p penetrate the core, where the long-range potential does not hold: shown for scale only.)")

    # lower orders for 3d, to see the sizes the published theory already contains
    d3 = dens(3, 2, 1.0)
    r2 = average(d3, lambda r: 1 / r**2, 1e-4, 400.0)
    r3 = average(d3, lambda r: 1 / r**3, 1e-4, 400.0)
    r4 = average(d3, lambda r: 1 / r**4, 1e-4, 400.0)
    a4 = ALPHA**2 / Z**2 * r4 / ALPHA**5
    a5 = -7 / (6 * np.pi) * ALPHA**3 * r3 / ALPHA**5
    a6c = Z**2 * ALPHA**4 / 3 * r2 / ALPHA**5
    a6m = Z**2 * ALPHA**4 / 4 * r2 / ALPHA**5
    w()
    w("D. The orders the published 3D theory already contains, from the same potential (3d, zeff = 1), in alpha^7 m [MHz]:")
    w(f"   <r^-2> = {r2:.8f} (2/135 = {2/135:.8f}), <r^-3> = {r3:.8f} (1/405 = {1/405:.8f}), <r^-4> = {r4:.9f} (2/3645 = {2/3645:.9f})")
    w(f"   alpha^4 m:  alpha^2/(Z^2 r^4)            = {a4:9.3f}  [{a4*A7M_MHZ:+.4f} MHz]")
    w(f"   alpha^5 m: -7 alpha^3/(6 pi r^3)         = {a5:9.3f}  [{a5*A7M_MHZ:+.4f} MHz]")
    w(f"   alpha^6 m:  Z^2 alpha^4/(3 r^2)          = {a6c:9.3f}  [{a6c*A7M_MHZ:+.4f} MHz]   (RV1's model: Z^2 alpha^4/(4 r^2) = {a6m:.3f} [{a6m*A7M_MHZ:+.4f} MHz])")
    w(f"      in units of m alpha^6: complete {Z**2/3*r2*27:.4f}/n^3 at n = 3, 1/n^3 coefficient {Z**2/3*0.4:.4f}; model {Z**2/4*0.4:.4f}.")
    w("      Published nonradiative m alpha^6 for nD, leading 1/n^3 coefficient c0 (arXiv:2006.05115v2 tab:ass):")
    c0 = {"1D2": 0.4874, "3D1": 0.4098, "3D2": 0.5320, "3D3": 0.6093}
    cen = (3 * c0["3D1"] + 5 * c0["3D2"] + 7 * c0["3D3"]) / 15
    allav = (5 * c0["1D2"] + 15 * cen) / 20
    w(f"      1D2 {c0['1D2']}, 3D1 {c0['3D1']}, 3D2 {c0['3D2']}, 3D3 {c0['3D3']}; triplet centroid {cen:.4f}; average over all 20 states {allav:.4f}")
    w(f"      -> the complete potential's {Z**2/3*0.4:.4f} matches the spin average {allav:.4f} to {abs(Z**2/3*0.4-allav)/allav*100:.1f}%; the model's {Z**2/4*0.4:.4f} is {abs(Z**2/4*0.4-allav)/allav*100:.0f}% low.")
    nrad3 = {"1D2": 18.3532, "3D1": 14.2110, "3D2": 19.1548, "3D3": 22.5100}
    cen3 = (3 * nrad3["3D1"] + 5 * nrad3["3D2"] + 7 * nrad3["3D3"]) / 15
    all3 = (5 * nrad3["1D2"] + 15 * cen3) / 20
    w(f"      n = 3 directly (tab:ma6, nrad, 1e-3 m alpha^6): spin average {all3:.3f}; complete potential {Z**2/3*r2*1e3:.3f}; model {Z**2/4*r2*1e3:.3f}")

    # ---- where the 3d average comes from
    w()
    w("E. Where the 3d average comes from (beyond alpha^6), by distance rho [a.u.] and by s = Z^2 alpha rho")
    bins = [0, 3, 5, 7, 9, 12, 15, 20, 30, 400]
    w(f"   {'rho range':>10s} {'s range':>15s} {'weight':>8s} {'model':>9s} {'complete':>9s} {'compl. a7 term':>14s} {'compl. rem.':>11s}")
    tot_m = tot_c = 0
    for a, b in zip(bins[:-1], bins[1:]):
        lo = max(a, 1e-4)
        wt = average(d3, lambda r: np.ones_like(r), lo, b, nsub=12)
        em = pref * average(d3, lambda r: Tm_i(Z**2 * ALPHA * r) / r, lo, b, nsub=12)
        ec = pref * average(d3, lambda r: Tc_i(Z**2 * ALPHA * r) / r, lo, b, nsub=12)
        e7 = pref * average(d3, lambda r: Phi7(Z**2 * ALPHA * r, -11 * np.pi / 15, C_COMPLETE) / r, lo, b, nsub=12)
        tot_m += em
        tot_c += ec
        w(f"   {a:4d}-{b:<5d} {Z**2*ALPHA*a:6.3f}-{Z**2*ALPHA*b:<7.3f} {wt:8.4f} {em:9.4f} {ec:9.4f} {e7:14.4f} {ec-e7:11.4f}")
    w(f"   {'sum':>10s} {'':15s} {'':8s} {tot_m:9.4f} {tot_c:9.4f}")
    far = pref * average(d3, lambda r: Tc_i(Z**2 * ALPHA * r) / r, 1 / (Z**2 * ALPHA), 400.0, nsub=12)
    farm = pref * average(d3, lambda r: Tm_i(Z**2 * ALPHA * r) / r, 1 / (Z**2 * ALPHA), 400.0, nsub=12)
    wfar = average(d3, lambda r: np.ones_like(r), 1 / (Z**2 * ALPHA), 400.0, nsub=12)
    w(f"   far zone (s > 1, rho > {1/(Z**2*ALPHA):.1f} a.u.): weight {wfar:.2e}; model {farm:+.5f}; complete {far:+.5f} alpha^7 m")
    # median distance of the contribution
    rr = np.exp(np.linspace(np.log(0.05), np.log(120), 4000))
    dm = d3(rr) * Tm_i(Z**2 * ALPHA * rr) / rr
    dc = d3(rr) * Tc_i(Z**2 * ALPHA * rr) / rr
    for nm, d in (("model", dm), ("complete", dc)):
        cum = np.cumsum(0.5 * (d[1:] + d[:-1]) * np.diff(rr))
        q = [rr[1:][np.searchsorted(cum / cum[-1], x)] for x in (0.1, 0.5, 0.9)]
        w(f"   {nm:9s}: 10%, 50%, 90% of the 3d value is reached at rho = {q[0]:.1f}, {q[1]:.1f}, {q[2]:.1f} a.u."
          f" (s = {Z**2*ALPHA*q[0]:.2f}, {Z**2*ALPHA*q[1]:.2f}, {Z**2*ALPHA*q[2]:.2f})")
    w("   T(s) at the 3d distances:")
    for rho in (5.0, 8.0, 10.5, 14.0, 20.0):
        s = Z**2 * ALPHA * rho
        Tm, Tc = float(Tm_i(s)), float(Tc_i(s))
        w(f"      rho = {rho:5.1f} (s = {s:.3f}): model T = {Tm:8.4f} (a7 trunc. {Phi7(s, -2*np.pi/3, C_MODEL):7.3f});"
          f" complete T_c = {Tc:8.4f} (a7 trunc. {Phi7(s, -11*np.pi/15, C_COMPLETE):7.3f}); far-zone leading -(pi^2/4)/s = {-np.pi**2/4/s:8.3f}")

    json.dump({"orbital_averages_alpha7m": {k: {m: list(v) for m, v in e.items()} for k, e in results.items()},
               "columns": ["alpha7_term", "beyond_alpha6", "remainder_beyond_alpha7"],
               "T_table": {str(k): list(v) for k, v in tab.items()}, "T_table_columns": ["T_model", "T_complete", "T_complete_second_route"],
               "s_grid": list(map(float, sg)), "T_model_grid": list(map(float, Tm_g)), "T_complete_grid": list(map(float, Tc_g))},
              open(HERE / "rv2_complete_potential.json", "w"), indent=1)
    open(HERE / "rv2_complete_potential_output.txt", "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
