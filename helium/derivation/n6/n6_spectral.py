#!/usr/bin/env python3
"""N6, part 1: which core excitations carry the retardation energy beyond alpha^7 (spectral decomposition).

Exploratory (DEVIATIONS.md D-010).  Exact steps are SymPy identities; numbers are estimates (quadrature).

N1's result for a dipole core and a static outer electron (helium/derivation/n1/NOTES.md, section 2), in units
scaled to Z = 1 (energies in Z^2 hartree, s = Z^2 alpha R):
    E = alpha^5 (Z^4/(pi R)) U(s) hartree,   U(s) = -s^-5 Int_0^inf dxi alpha_1(i xi) xi^-2 b(xi s),
    b(u) = e^{-2u}(u^4 + 2u^3 + 5u^2 + 6u + 3) - 3,          alpha_1(i xi) = Sum_n f_n/(w_n^2 + xi^2).
So every core excitation (w, f) contributes separately:
    U(s) = Sum_n f_n w_n^2 g(w_n s),     g(x) = -x^-5 Int_0^inf dt b(x t)/(t^2 (1 + t^2)),
with ONE universal function g of x = w s = w R/c (core excitation energy over the photon energy c/R).

This script
  A. derives g in closed form (auxiliary sine/cosine integrals), its small-x series (the alpha^4 ... alpha^7 terms
     per oscillator, N1's limits recovered) and the per-oscillator remainder beyond alpha^7, rho(x);
  B. rebuilds T(s) - Phi7(s) from the exact H(1s) oscillator strengths and rho, and compares with N1's grid
     (a third code path for N1's function);
  C. gives the half-power coefficient a_c as (3 pi/4) C Int x^(-3/2) rho(x) dx, C = the coefficient of the w^(-7/2)
     photoabsorption tail;
  D. splits the 2^3S and 2^3P remainders (N1's delta^3(r1) weights, n6_weights.json) by core excitation energy.

Run:  python3 helium/derivation/n6/n6_spectral.py
"""
import json
import os
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


ALPHA = mp.mpf(1) / mp.mpf("137.035999084")
ZC = 2
LNK0 = mp.mpf("2.984128555765498")          # Bethe logarithm of H(1s), ln(k0/Ry)
C7 = mp.euler - mp.mpf(193) / 165            # constant next to ln(2x) in the alpha^7 term per oscillator


# ----------------------------------------------------------------------------------------------------------
# A. the universal per-oscillator function
# ----------------------------------------------------------------------------------------------------------
def aux_f(a):
    """Int_0^inf e^{-a t}/(1 + t^2) dt = Ci(a) sin a + (pi/2 - Si(a)) cos a."""
    return mp.ci(a) * mp.sin(a) + (mp.pi / 2 - mp.si(a)) * mp.cos(a)


def aux_g(a):
    """Int_0^inf t e^{-a t}/(1 + t^2) dt = -Ci(a) cos a + (pi/2 - Si(a)) sin a."""
    return -mp.ci(a) * mp.cos(a) + (mp.pi / 2 - mp.si(a)) * mp.sin(a)


def B_closed(x):
    """Int_0^inf dt b(x t)/(t^2 (1 + t^2)), closed form (section A of the output derives and checks it)."""
    a = 2 * x
    i0, i1 = aux_f(a), aux_g(a)
    i2 = 1 / a - i0
    i3 = 1 / a**2 - i1
    i4 = 2 / a**3 - i2
    return -mp.mpf(11) / 4 * x - (x**4 * i4 + 2 * x**3 * i3 + 5 * x**2 * i2 + 6 * x * i1 + 3 * i0 - 3 * mp.pi / 2)


def subtraction(x):
    """The alpha^4 ... alpha^7 terms of g(x)."""
    return mp.pi / 2 / x**3 - mp.mpf(7) / 6 / x**2 + mp.pi / 2 / x + mp.mpf(22) / 15 * (mp.log(2 * x) + C7)


def _extra_digits(x):
    """Digits lost to cancellation: B is a sum of O(1) terms but rho x^5 ~ x^6 at small x; x^4-fold at large x."""
    lx = mp.log10(x)
    return int(6 * abs(lx)) + 15 if lx < 0 else int(4 * lx) + 15


RHO_X2 = None      # coefficient function of the x^2 term of rho, set by part_A from the SymPy series


def rho(x):
    """Per-oscillator remainder beyond alpha^7: g(x) minus its alpha^4 ... alpha^7 terms."""
    x = mp.mpf(x)
    if x < mp.mpf(10)**-12:      # two terms of the series (relative error ~ x ln x < 1e-10 of the x^2 term)
        return -2 * mp.pi / 3 * x + x**2 * (-mp.mpf(92) / 105 * (mp.log(2 * x) + mp.euler) + mp.mpf(17662) / 11025)
    with mp.workdps(mp.mp.dps + _extra_digits(x)):
        return +(-B_closed(x) / x**5 - subtraction(x))


def part_A():
    say("A. The universal per-oscillator function (exact, SymPy; closed form checked by quadrature)")
    u, t, x, a = sp.symbols("u t x a", positive=True)
    b = sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3
    ser_b = sp.series(b, u, 0, 8).removeO()
    say("   b(u) =", sp.collect(sp.expand(ser_b), u), "+ O(u^8)")
    assert sp.expand(ser_b - (-u**2 + u**4 - sp.Rational(22, 15) * u**5 + sp.Rational(4, 3) * u**6
                             - sp.Rational(92, 105) * u**7)) == 0
    # partial fractions and the Laplace-type reductions I_n = Int t^n e^{-a t}/(1+t^2)
    assert sp.simplify(1 / (t**2 * (1 + t**2)) - (1 / t**2 - 1 / (1 + t**2))) == 0
    assert sp.simplify(t**2 / (1 + t**2) - (1 - 1 / (1 + t**2))) == 0
    for n in (0, 1, 2):
        assert sp.simplify(sp.integrate(t**n * sp.exp(-a * t), (t, 0, sp.oo)) - sp.factorial(n) / a**(n + 1)) == 0
    # c1 = Int_0^inf b(u)/u^2 du, from an elementary antiderivative
    F = sp.integrate(sp.expand(b / u**2), u)
    F = sp.simplify(F)
    assert sp.simplify(sp.diff(F, u) - b / u**2) == 0
    c1 = sp.limit(F, u, sp.oo) - sp.limit(F, u, 0, "+")
    say("   Int_0^inf b(u)/u^2 du =", c1, "  (the far-zone 11/4 of Kelsey and Spruch, with a minus sign)")
    assert c1 == -sp.Rational(11, 4)
    # closed form of B(x) against direct quadrature
    mp.mp.dps = 40
    worst = 0
    for xv in ("0.03", "0.4", "1", "3.7", "25"):
        xv = mp.mpf(xv)
        def bb(uu):       # b(u), with extra digits where e^{-2u} P(u) - 3 cancels (b ~ -u^2)
            extra = 10 + (2 * int(-mp.log10(uu)) if uu < 1 else 0)
            with mp.workdps(mp.mp.dps + extra):
                return +(mp.exp(-2 * uu) * (uu**4 + 2 * uu**3 + 5 * uu**2 + 6 * uu + 3) - 3)
        direct = mp.quad(lambda tt: bb(xv * tt) / (tt**2 * (1 + tt**2)),
                         sorted({mp.mpf(0), mp.mpf(1) / 10, mp.mpf(1), 1 / xv, 10 / xv, mp.mpf(10), mp.mpf(100), mp.mpf(1000)}) + [mp.inf])
        with mp.workdps(60):
            closed = B_closed(xv)
        worst = max(worst, abs(direct / closed - 1))
    say(f"   closed form of B(x) = Int dt b(xt)/(t^2(1+t^2)) against quadrature at five x: largest relative difference {mp.nstr(worst, 2)}")
    assert worst < mp.mpf(10)**-25
    # small-x series of g(x) = -B(x)/x^5 with SymPy's Ci, Si
    A = 2 * x
    i0 = sp.Ci(A) * sp.sin(A) + (sp.pi / 2 - sp.Si(A)) * sp.cos(A)
    i1 = -sp.Ci(A) * sp.cos(A) + (sp.pi / 2 - sp.Si(A)) * sp.sin(A)
    i2 = 1 / A - i0
    i3 = 1 / A**2 - i1
    i4 = 2 / A**3 - i2
    Bsym = -sp.Rational(11, 4) * x - (x**4 * i4 + 2 * x**3 * i3 + 5 * x**2 * i2 + 6 * x * i1 + 3 * i0 - 3 * sp.pi / 2)
    ser = sp.series(-Bsym / x**5, x, 0, 3).removeO()
    ser = sp.expand(ser)
    target = (sp.pi / 2 / x**3 - sp.Rational(7, 6) / x**2 + sp.pi / 2 / x
              + sp.Rational(22, 15) * (sp.log(2 * x) + sp.EulerGamma - sp.Rational(193, 165)))
    rest = sp.expand(sp.simplify(ser - sp.expand(target)))
    say("   g(x) = pi/(2x^3) - 7/(6x^2) + pi/(2x) + (22/15)[ln(2x) + gamma - 193/165] + rho(x)")
    say("   rho(x) =", rest, "+ O(x^3 ln x)")
    lead = rest.coeff(x, 1)
    assert sp.simplify(lead + 2 * sp.pi / 3) == 0, lead
    x2 = sp.simplify(rest - lead * x - x**2 * (-sp.Rational(92, 105) * (sp.log(2 * x) + sp.EulerGamma) + sp.Rational(17662, 11025)))
    assert x2 == 0, x2      # the two-term series used by rho() below x = 1e-12
    # N1's limits follow with the H(1s) sums S(-1) = 2, S(0) = 1, S(1) = 2/3, S(2) = 4/3
    say("   with S(-1) = 2, S(0) = 1, S(1) = 2/3, S(2) = 4/3:  U = pi/s^3 - (7/6)/s^2 + (pi/3)/s + (88/45)[ln s + ln k0 + gamma - 193/165] + ...")
    say("   (N1's alpha^4, alpha^5, alpha^6 and alpha^7 limits, P-054(c); here per core excitation)")
    say("   per oscillator the first term beyond alpha^7 is -(2 pi/3) f w^3 s: an ordinary alpha^8 term.  The half-integer")
    say("   power appears only after the sum over the spectrum, because Sum f w^3 diverges (photoabsorption tail w^(-7/2)).")
    coeffs = {"x^1": str(lead), "x^2": str(rest.coeff(x, 2))}
    return coeffs


# ----------------------------------------------------------------------------------------------------------
# B. H(1s) oscillator strengths (Z = 1; energies in hartree)
# ----------------------------------------------------------------------------------------------------------
def f_disc(n):
    n = mp.mpf(n)
    return 256 * n**5 * (n - 1)**(2 * n - 4) / (3 * (n + 1)**(2 * n + 4))


def w_disc(n):
    return (1 - 1 / mp.mpf(n)**2) / 2


def dfdw(k):
    """Continuum oscillator-strength density df/dw at w = (1 + k^2)/2 (photoelectron momentum k)."""
    k = mp.mpf(k)
    return 256 * mp.exp(-4 / k * mp.atan(k)) / (3 * (1 + k**2)**4 * (1 - mp.exp(-2 * mp.pi / k)))


NDIR = 300


def disc_sum(h):
    """Sum_{n>=2} f_n h(w_n): direct to NDIR, then the midpoint Euler-Maclaurin tail (error ~ NDIR^-8)."""
    tot = mp.fsum(f_disc(n) * h(w_disc(n)) for n in range(2, NDIR + 1))
    F = lambda nn: f_disc(nn) * h(w_disc(nn))
    n0 = mp.mpf(NDIR) + mp.mpf(1) / 2
    tail = mp.quad(F, [n0, 2 * n0, 10 * n0, 100 * n0, mp.inf])
    tail += mp.diff(F, n0) / 24 - 7 * mp.diff(F, n0, 3) / 5760
    return tot + tail


KBREAK = [0, mp.mpf(1) / 4, mp.mpf(1) / 2, 1, 2, 4, 8, 16, 40, 100, 300, 1000, 10**4, 10**5, 10**7, mp.inf]


def cont_int(h, kbreak=KBREAK):
    return mp.quad(lambda k: dfdw(k) * k * h((1 + k**2) / 2), kbreak)


def part_B():
    say()
    say("B. T(s) - Phi7(s) rebuilt from the H(1s) oscillator strengths and rho (estimates)")
    mp.mp.dps = 30
    checks = {}
    for name, p, exact in (("S(0)", 0, mp.mpf(1)), ("S(-1)", -1, mp.mpf(2)), ("S(-2)", -2, mp.mpf(9) / 2),
                           ("S(1)", 1, mp.mpf(2) / 3), ("S(2)", 2, mp.mpf(4) / 3)):
        val = disc_sum(lambda w: w**p) + cont_int(lambda w: w**p)
        checks[name] = mp.nstr(val - exact, 3)
        say(f"   {name} = {mp.nstr(val, 22)}   (exact {exact}; difference {mp.nstr(val - exact, 2)})")
        assert abs(val - exact) < mp.mpf(10)**-16
    lnk = (disc_sum(lambda w: w**2 * mp.log(2 * w)) + cont_int(lambda w: w**2 * mp.log(2 * w))) / (mp.mpf(4) / 3)
    say(f"   Bethe logarithm ln(k0/Ry) = {mp.nstr(lnk, 16)}   (known 2.984128555765498; difference {mp.nstr(lnk - LNK0, 2)})")
    assert abs(lnk - LNK0) < mp.mpf(10)**-13
    bound_S2 = disc_sum(lambda w: w**2)
    say(f"   share of S(2) carried by the bound excitations: {mp.nstr(bound_S2 / (mp.mpf(4) / 3), 6)}")
    grid = {r["k"]: r for r in json.load(open(os.path.join(HERE, "..", "n1", "n1_tgrid.json")))["grid"]}
    rows = []
    worst = 0
    for kk in (-32, -24, -16, -8, -4, 0, 8):
        s = mp.mpf(10)**(mp.mpf(kk) / 8)
        hb = lambda w: w**2 * rho(w * s)
        bound = 3 * mp.pi / 4 * disc_sum(hb)
        brk = sorted(set(KBREAK[:-1]) | {mp.sqrt(2 * c / s) for c in (mp.mpf(1) / 100, mp.mpf(1) / 10, 1, 10, 100, 1000) if 2 * c / s > 1}) + [mp.inf]
        cont = 3 * mp.pi / 4 * cont_int(hb, brk)
        mine = bound + cont
        ref = mp.mpf(grid[kk]["remainder_total"])
        worst = max(worst, abs(mine / ref - 1))
        rows.append({"s": mp.nstr(s, 8), "remainder_n6": mp.nstr(mine, 13), "remainder_n1_grid": mp.nstr(ref, 13),
                     "bound_part": mp.nstr(bound, 8), "rel_diff": mp.nstr(mine / ref - 1, 2)})
        say(f"   s = {mp.nstr(s, 6):>9}: remainder {mp.nstr(mine, 13):>18}   N1 grid {mp.nstr(ref, 13):>18}   rel. diff. {mp.nstr(mine / ref - 1, 2):>9}"
            f"   bound excitations {mp.nstr(bound, 5)} ({mp.nstr(100 * bound / mine, 3)}%)")
    say(f"   largest relative difference from N1's grid: {mp.nstr(worst, 2)}")
    assert worst < mp.mpf(10)**-9
    s = mp.mpf("0.0823")
    hb = lambda w: w**2 * rho(w * s)
    rem = 3 * mp.pi / 4 * (disc_sum(hb) + cont_int(hb))
    phi7 = 22 * mp.pi / 15 * (mp.log(s) + LNK0 + C7)
    say(f"   s = 0.0823: remainder {mp.nstr(rem, 12)}, Phi7 {mp.nstr(phi7, 12)}, T = {mp.nstr(rem + phi7, 12)}   (P-054(d): -5.949 944 761)")
    assert abs(rem + phi7 - mp.mpf("-5.949944761")) < mp.mpf(10)**-8
    return {"sum_rule_differences": checks, "bethe_log_difference": mp.nstr(lnk - LNK0, 3), "grid_comparison": rows,
            "T_at_0.0823": mp.nstr(rem + phi7, 13), "bound_share_of_S2": mp.nstr(bound_S2 / (mp.mpf(4) / 3), 8)}


# ----------------------------------------------------------------------------------------------------------
# C. the half-power coefficient from the photoabsorption tail
# ----------------------------------------------------------------------------------------------------------
def part_C():
    say()
    say("C. The half-power term comes from the w^(-7/2) photoabsorption tail alone")
    mp.mp.dps = 30
    Ctail = 2**mp.mpf(3.5) / (3 * mp.pi)       # df/dw -> Ctail w^(-7/2), from dfdw(k) at large k (checked below)
    kbig = mp.mpf(10)**7
    ratio = dfdw(kbig) * ((1 + kbig**2) / 2)**mp.mpf(3.5) / Ctail
    say(f"   df/dw * w^(7/2) at k = 1e7 over 2^(7/2)/(3 pi): {mp.nstr(ratio, 12)}  (-> 1 - pi/k + ...)")
    assert abs(ratio - 1) < mp.mpf(10)**-6
    integral = mp.quad(lambda xx: xx**mp.mpf(-1.5) * rho(xx), [0, mp.mpf(1) / 100, mp.mpf(1) / 10, 1, 10, 100, 10**4, 10**7, mp.inf])
    a_c = 3 * mp.pi / 4 * Ctail * integral
    exact = -848 * mp.sqrt(2) * mp.pi**mp.mpf(1.5) / 231
    say(f"   Int_0^inf x^(-3/2) rho(x) dx = {mp.nstr(integral, 15)}")
    say(f"   a_c = (3 pi/4) (2^(7/2)/(3 pi)) * integral = {mp.nstr(a_c, 15)}   (exact -848 sqrt2 pi^(3/2)/231 = {mp.nstr(exact, 15)})")
    assert abs(a_c / exact - 1) < mp.mpf(10)**-9      # slowly convergent x^(-3/2) ln x tail; an estimate
    say("   For any atom the tail is df/dw -> (2^(7/2)/3) Z^2 |psi(0)|^2 w^(-7/2) per electron (Born limit of the photoeffect;")
    say("   Z = 1, |psi(0)|^2 = 1/pi gives the value above), so the half-power term needs only the density at the nucleus.")
    return {"integral_x^-3/2_rho": mp.nstr(integral, 16), "a_c": mp.nstr(a_c, 16), "a_c_exact": mp.nstr(exact, 16)}


# ----------------------------------------------------------------------------------------------------------
# D. the 2^3S and 2^3P remainders split by core excitation energy
# ----------------------------------------------------------------------------------------------------------
LX0, LXH, NTAB = float(mp.log(mp.mpf(10)**-9)), 0.04, None
RHO_TAB = None


def build_rho_table():
    global RHO_TAB, NTAB
    mp.mp.dps = 25
    lx1 = float(mp.log(mp.mpf(10)**7))
    NTAB = int((lx1 - LX0) / LXH) + 1
    RHO_TAB = np.array([float(rho(mp.exp(LX0 + i * LXH))) for i in range(NTAB)])


def rho_np(xarr):
    """rho on a numpy array: 6-point Lagrange in ln x on the table; -(2 pi/3) x below it; -subtraction above it."""
    xarr = np.asarray(xarr, dtype=float)
    lx = np.log(xarr)
    tpos = (lx - LX0) / LXH
    j0 = np.clip(np.floor(tpos).astype(int) - 2, 0, NTAB - 6)
    tt = tpos - j0
    out = np.zeros_like(xarr)
    for i in range(6):
        wgt = np.ones_like(xarr)
        for m in range(6):
            if m != i:
                wgt *= (tt - m) / (i - m)
        out += wgt * RHO_TAB[j0 + i]
    low = tpos < 0
    out[low] = -2 * np.pi / 3 * xarr[low]
    high = tpos > NTAB - 1
    xh = xarr[high]
    out[high] = 2.75 / xh**4 - (np.pi / 2 / xh**3 - 7 / 6 / xh**2 + np.pi / 2 / xh + 22 / 15 * (np.log(2 * xh) + float(C7)))
    return out


def gl_panels(edges, npts):
    xs, ws = np.polynomial.legendre.leggauss(npts)
    X, W = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        X.append((hi - lo) / 2 * xs + (hi + lo) / 2)
        W.append((hi - lo) / 2 * ws)
    return np.concatenate(X), np.concatenate(W)


def part_D():
    say()
    say("D. The 2^3S and 2^3P remainders beyond alpha^7, split by core excitation energy (estimates)")
    say("   E_rem = (2Z/(3 pi^2)) (8/s_n) Int r D(r) [T - Phi7](Z^2 alpha r) dr   (N1's formula and weights), with")
    say("   [T - Phi7](s) = (3 pi/4) Sum f w^2 rho(w s).  w in units of Z^2 hartree (He+: 4 hartree = 108.8 eV).")
    wj = json.load(open(os.path.join(HERE, "n6_weights.json")))
    build_rho_table()
    # the table against direct evaluation
    mp.mp.dps = 25
    test = np.array([3e-7, 0.0123, 0.4567, 8.9, 4321.0])
    direct = np.array([float(rho(mp.mpf(float(v)))) for v in test])
    assert np.max(np.abs(rho_np(test) / direct - 1)) < 1e-9
    redges = [0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8, 10, 13, 17, 22, 30, 45, 70, 120]
    rr, rw = gl_panels(redges, 24)
    # core spectrum: discrete n = 2..NB individually (the rest lumped at threshold), continuum on panels in ln k
    NB = 80
    mp.mp.dps = 25
    wd = np.array([float(w_disc(n)) for n in range(2, NB + 1)])
    fd = np.array([float(f_disc(n)) for n in range(2, NB + 1)])
    f_rest = float(disc_sum(lambda w: mp.mpf(1))) - fd.sum()
    wd = np.append(wd, 0.5)
    fd = np.append(fd, f_rest)
    KMAX = 1e10
    lk, lkw = gl_panels(list(np.linspace(np.log(1e-3), np.log(KMAX), 151)), 8)
    kk = np.exp(lk)
    wc = (1 + kk**2) / 2
    fc = np.array([float(dfdw(mp.mpf(float(v)))) for v in kk]) * kk * kk * lkw      # df = (df/dw) k dk = (df/dw) k^2 dlnk
    f_below = float(cont_int(lambda w: mp.mpf(1), [0, mp.mpf(10)**-3]))
    f_above = 1 - fd.sum() - fc.sum() - f_below
    say(f"   quadrature of the spectrum: Sum f = {fd.sum() + fc.sum() + f_below:.12f} + {f_above:.2e} above k = {KMAX:g} (S(0) = 1)")
    # the spectrum above KMAX is left out: its share of the remainder is ~ ln(X)/sqrt(X), X = KMAX^2 s/2, below 1e-7
    wall = np.concatenate([wd, wc])
    fall = np.concatenate([fd, fc])
    order = np.argsort(wall)
    thresholds = [0.5, 1, 2, 5, 10, 20, 50, 100, 300, 1000, 1e4]
    res = {}
    pref0 = 2 * ZC / (3 * np.pi**2) * 8 * (3 * np.pi / 4)
    sfac = ZC**2 * float(ALPHA)
    for key in ("2^3S_omega10", "2^3P_omega10", "2^3S_omega8", "2^3P_omega8"):
        rec = wj[key]
        mp.mp.dps = 30
        terms = [(mp.mpf(c), n, mp.mpf(p) / q) for c, n, p, q in rec["g_terms"]]
        gv = np.array([float(mp.fsum(c * mp.mpf(float(r))**n * mp.exp(-lam * mp.mpf(float(r))) for c, n, lam in terms)) for r in rr])
        D = gv**2 if rec["sym"] == "S" else rr**2 * gv**2 / 3
        sn = float(mp.mpf(rec["s"]))
        q3 = 8 * np.sum(rw * rr * D) / sn
        q3x = float(mp.mpf(rec["Q3_exact"]))
        assert abs(q3 / q3x - 1) < 1e-8, (key, q3, q3x)
        # e_j = contribution of excitation j;  per-radius matrix M[j, i]
        X = np.outer(wall, sfac * rr)
        M = (fall * wall**2)[:, None] * rho_np(X) * (rw * rr * D)[None, :] * pref0 / sn
        e = M.sum(axis=1)
        total = e.sum()
        cum = np.cumsum(e[order])
        wsorted = wall[order]
        fr = {}
        for th in thresholds:
            idx = np.searchsorted(wsorted, th, side="right") - 1
            fr[th] = (cum[idx] / total) if idx >= 0 else 0.0
        med = wsorted[np.searchsorted(cum / total, 0.5)]
        p10 = wsorted[np.searchsorted(cum / total, 0.1)]
        p90 = wsorted[np.searchsorted(cum / total, 0.9)]
        # by region of r2
        regs = {}
        for lo, hi in ((0, 2), (2, 4), (4, 120)):
            sel = (rr >= lo) & (rr < hi)
            regs[f"{lo}-{hi}"] = M[:, sel].sum()
        # per radius: share of bound excitations and of w < 5, median w
        per_r = {}
        for r0 in (1.0, 2.0, 3.0, 4.0, 6.0, 10.0):
            col = fall * wall**2 * rho_np(wall * sfac * r0)
            c2 = np.cumsum(col[order])
            tot_r = col.sum()
            per_r[r0] = {"bound_share": float(col[:len(wd)].sum() / tot_r),
                         "share_w_below_5": float(c2[np.searchsorted(wsorted, 5.0, side='right') - 1] / tot_r),
                         "median_w": float(wsorted[np.searchsorted(c2 / tot_r, 0.5)]),
                         "remainder_T_minus_Phi7": float(3 * np.pi / 4 * tot_r)}
        # sizing of what the dipole, frozen-core form can miss, resolved by excitation energy (the law is a judgment):
        # a core excitation of energy w is formed within about 1/k of the nucleus, k = Z sqrt(2w - 1) (the photoelectron
        # momentum); bound excitations within the core radius, <r1^2> = 3/Z^2.  Relative size of the leading multipole,
        # penetration and exchange corrections: min(1, 1/(k r2)^2), or min(1, 3/(Z r2)^2) for bound excitations.
        eps = np.empty_like(M)
        nb = len(wd)
        eps[:nb, :] = np.minimum(1.0, 3.0 / (ZC * rr[None, :])**2)
        k2 = ZC**2 * np.maximum(2 * wall[nb:] - 1, 1e-300)
        eps[nb:, :] = np.minimum(1.0, 1.0 / (k2[:, None] * rr[None, :]**2))
        sized = float((np.abs(M) * eps).sum())
        sized_true = float((np.abs(M) * eps * (X < 10)).sum())     # excitations above 10 c/r2 give ~0 to the true energy
        xb = {}
        for lo, hi in ((0, 0.1), (0.1, 1), (1, 10), (10, np.inf)):
            sel = (X >= lo) & (X < hi)
            xb[f"{lo:g}-{hi:g}"] = float((M * sel).sum())
        # the leading (half-power) term alone: (2 Z^2 a_c/(3 pi^2)) alpha^(1/2) <4 pi delta^3(r1) r2^(-1/2)> alpha^7 m
        qhalf = 8 * np.sum(rw * rr**1.5 * D) / sn
        a_c = float(-848 * mp.sqrt(2) * mp.pi**mp.mpf(1.5) / 231)
        e_half = 2 * ZC**2 * a_c / (3 * np.pi**2) * float(mp.sqrt(ALPHA)) * qhalf
        res[key] = {"N": rec["N"], "Q3_quadrature": q3, "Q3_exact": q3x, "remainder_alpha7m": float(total),
                    "expect_4pi_delta_r1_r2^-1/2": float(qhalf), "halfpower_term_alone_alpha7m": float(e_half),
                    "by_x_band_alpha7m": xb, "sized_nonlocal_correction_alpha7m": sized,
                    "sized_nonlocal_correction_x_below_10_alpha7m": sized_true,
                    "bound_excitations_alpha7m": float(e[:len(wd)].sum()),
                    "cumulative_share_below_w": {str(th): float(v) for th, v in fr.items()},
                    "w_at_10_50_90_percent": [float(p10), float(med), float(p90)],
                    "by_region_r2_lt2_2to4_gt4": [float(regs["0-2"]), float(regs["2-4"]), float(regs["4-120"])],
                    "per_radius": {str(k): v for k, v in per_r.items()}}
        if key.endswith("omega10"):
            say(f"   {key[:4]} (Omega = 10, N = {rec['N']}; Q3 by quadrature {q3:.9f}, exact {q3x:.9f}):")
            say(f"      remainder beyond alpha^7 = {total:.6f} alpha^7 m   [N1: {'-3.6465' if 'S' in key else '-3.4026'}; N1c: {'-3.646487' if 'S' in key else '-3.402550'}]")
            say(f"      by r2 < 2 / 2-4 / > 4 a.u.: {regs['0-2']:.6f} / {regs['2-4']:.6f} / {regs['4-120']:.6f}")
            say(f"      <4 pi delta^3(r1) r2^(-1/2)> = {qhalf:.6f}; the half-power term alone, (2 Z^2 a_c/(3 pi^2)) alpha^(1/2) <...> = {e_half:.4f} alpha^7 m"
                f" (the remainder is {total / e_half:.3f} of it)")
            say(f"      from bound core excitations (1s -> np): {e[:len(wd)].sum():+.6f} ({100 * e[:len(wd)].sum() / total:.2f}%)")
            say("      by x = w R/c (core excitation energy over the photon energy c/r2), in alpha^7 m:")
            say("        " + ", ".join(f"x in [{k}): {v:+.4f}" for k, v in xb.items()))
            say(f"      sized non-local correction, Sum |contribution| x min(1, 1/(k r2)^2): {sized:.4f} alpha^7 m"
                f" ({sized_true:.4f} from x < 10); a scaling law, not a computation")
            say("      cumulative share from core excitation energies below w (Z^2 hartree):")
            say("        " + ", ".join(f"w<{th:g}: {100 * fr[th]:.1f}%" for th in thresholds))
            say(f"      10% / 50% / 90% of the remainder is reached at w = {p10:.1f} / {med:.1f} / {p90:.1f} Z^2 hartree"
                f" = {4 * p10 * 27.2114 / 1000:.2f} / {4 * med * 27.2114 / 1000:.2f} / {4 * p90 * 27.2114 / 1000:.2f} keV for He+;")
            kmed = [ZC * np.sqrt(2 * v - 1) for v in (p10, med, p90)]
            say(f"        photoelectron momentum {kmed[0]:.1f} / {kmed[1]:.1f} / {kmed[2]:.1f} a.u., wavelength/2pi = {1 / kmed[0]:.3f} / {1 / kmed[1]:.3f} / {1 / kmed[2]:.3f} a.u."
                " (the 1s core radius is 0.75 a.u.)")
            say("      at fixed r2:  r2 (a.u.) | T - Phi7 | bound share | share w < 5 | median w (Z^2 hartree)")
            for r0, v in per_r.items():
                say(f"        {r0:5.1f} | {v['remainder_T_minus_Phi7']:9.5f} | {100 * v['bound_share']:6.2f}% | {100 * v['share_w_below_5']:6.1f}% | {v['median_w']:7.1f}")
    d8 = {k[:4]: res[k[:4] + "_omega10"]["remainder_alpha7m"] - res[k[:4] + "_omega8"]["remainder_alpha7m"] for k in ("2^3S_omega10", "2^3P_omega10")}
    say(f"   basis: Omega 8 -> 10 changes the totals by {d8['2^3S']:.1e} (2^3S) and {d8['2^3P']:.1e} (2^3P)")
    assert abs(res["2^3S_omega10"]["remainder_alpha7m"] - (-3.646487)) < 2e-5
    assert abs(res["2^3P_omega10"]["remainder_alpha7m"] - (-3.402550)) < 2e-5
    return res


# ----------------------------------------------------------------------------------------------------------
# E. stress test of universality: a hydrogenic 2s core instead of 1s
# ----------------------------------------------------------------------------------------------------------
def f2s_disc(n):
    """2s -> np oscillator strength, f = (2/3) w R^2 with R^2 = 2^17 n^7 (n^2-1)(n-2)^(2n-6)/(n+2)^(2n+6) (checked by sum rules)."""
    n = mp.mpf(n)
    return mp.mpf(2) / 3 * w2s_disc(n) * 2**17 * n**7 * (n**2 - 1) * (n - 2)**(2 * n - 6) / (n + 2)**(2 * n + 6)


def w2s_disc(n):
    return (mp.mpf(1) / 4 - 1 / mp.mpf(n)**2) / 2


def dfdw_2s(k):
    """2s -> (k p) continuum, the n -> i/k continuation of f2s_disc; w = 1/8 + k^2/2."""
    k = mp.mpf(k)
    w = mp.mpf(1) / 8 + k**2 / 2
    return mp.mpf(2) / 3 * w * 2**17 * (1 + k**2) * mp.exp(-4 / k * mp.atan(2 * k)) / ((1 + 4 * k**2)**6 * (1 - mp.exp(-2 * mp.pi / k)))


def sum_2s(h, kbreak=KBREAK):
    tot = mp.fsum(f2s_disc(n) * h(w2s_disc(n)) for n in range(3, NDIR + 1))
    F = lambda nn: f2s_disc(nn) * h(w2s_disc(nn))
    n0 = mp.mpf(NDIR) + mp.mpf(1) / 2
    tail = mp.quad(F, [n0, 2 * n0, 10 * n0, 100 * n0, mp.inf]) + mp.diff(F, n0) / 24 - 7 * mp.diff(F, n0, 3) / 5760
    cont = mp.quad(lambda k: dfdw_2s(k) * k * h(mp.mpf(1) / 8 + k**2 / 2), kbreak)
    return tot + tail, cont


def part_E():
    say()
    say("E. Stress test: the same remainder for a hydrogenic 2s core (Z = 1), per unit density at the nucleus")
    mp.mp.dps = 30
    chk = {}
    for name, p, exact in (("S(0)", 0, mp.mpf(1)), ("S(-2)", -2, mp.mpf(120)), ("S(1)", 1, mp.mpf(1) / 6), ("S(2)", 2, mp.mpf(1) / 6)):
        b_, c_ = sum_2s(lambda w: w**p)
        chk[name] = mp.nstr(b_ + c_ - exact, 3)
        say(f"   2s {name} = {mp.nstr(b_ + c_, 20)}   (exact {mp.nstr(exact, 8)}; difference {mp.nstr(b_ + c_ - exact, 2)})")
        assert abs(b_ + c_ - exact) < mp.mpf(10)**-14 * max(1, abs(exact))
    say("   (2s -> 2p has zero excitation energy and drops out; S(2) = (4 pi/3)|psi(0)|^2 is 1/8 of the 1s value)")
    rows = []
    say("   s = Z^2 alpha R | 1s: T - Phi7 | 2s: 8 x (T - Phi7) | ratio | r2 for a He+ core (a.u.)")
    for sv in ("0.001", "0.01", "0.03", "0.06", "0.1", "0.2", "0.4"):
        s = mp.mpf(sv)
        brk = sorted(set(KBREAK[:-1]) | {mp.sqrt(2 * c / s) for c in (mp.mpf(1) / 100, mp.mpf(1) / 10, 1, 10, 100, 1000) if 2 * c / s > 1}) + [mp.inf]
        h = lambda w: w**2 * rho(w * s)
        r1 = 3 * mp.pi / 4 * (disc_sum(h) + cont_int(h, brk))
        b2, c2 = sum_2s(h, brk)
        r2 = 3 * mp.pi / 4 * 8 * (b2 + c2)
        rows.append({"s": sv, "rem_1s": mp.nstr(r1, 10), "rem_2s_times_8": mp.nstr(r2, 10), "ratio": mp.nstr(r2 / r1, 8)})
        say(f"   {sv:>6} | {mp.nstr(r1, 9):>12} | {mp.nstr(r2, 9):>12} | {mp.nstr(r2 / r1, 6)} | {mp.nstr(s / (4 * ALPHA), 4)}")
    say("   The two cores differ by a factor 4 in binding energy and in size, and have different bound spectra;")
    say("   the remainder per unit density at the nucleus changes by the amounts in the ratio column.")
    return {"sum_rule_differences_2s": chk, "rows": rows}


def main():
    t0 = time.time()
    say("N6 part 1: spectral decomposition of the retardation energy beyond alpha^7 (exploratory, D-010)")
    say("=" * 100)
    out = {"A_series": part_A()}
    out["B_rebuild"] = part_B()
    out["C_halfpower"] = part_C()
    out["D_split"] = part_D()
    out["E_2s_core"] = part_E()
    say()
    say(f"runtime {time.time() - t0:.0f} s")
    json.dump(out, open(os.path.join(HERE, "n6_spectral.json"), "w"), indent=1)
    open(os.path.join(HERE, "n6_spectral_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
