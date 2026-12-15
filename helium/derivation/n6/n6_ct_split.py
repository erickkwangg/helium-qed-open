#!/usr/bin/env python3
"""N6: class CT's part of the remainder beyond alpha^7, and where in the core's spectrum it comes from.

Exploratory (DEVIATIONS.md D-010).  The closed form and its series are exact (SymPy); the numbers are estimates.

N1's kernel is b(u) = e^{-2u}(u^4 + 2u^3 + 5u^2 + 6u + 3) - 3 (helium/derivation/n1/NOTES.md section 2), the sum of
    classes T and SS:  b_TS(u) = e^{-2u}(u^4 + 2u^3 + 5u^2 + 6u + 3) - 2 e^{-u}(u^2 + 3u + 3) + 3   (from Tr G_T^2),
    class CT:          b_CT(u) = 2 e^{-u}(u^2 + 3u + 3) - 6                                          (from 2 Tr G_T G_L).
Per core excitation (energy w, x = w R/c) the same steps as in n6_spectral.py give
    g_CT(x) = -x^-2 Int_0^inf du b_CT(u)/(u^2 (x^2 + u^2))
            = x^-4 [6 + 6 G(x) + 2 (3 - x^2) F(x)/x - 3 pi/x],
with the auxiliary functions F(x) = Int e^{-xt}/(1+t^2) dt and G(x) = Int t e^{-xt}/(1+t^2) dt (sine and cosine
integrals).  Its small-x series is
    g_CT(x) = pi/(2x^3) - 2/(3x^2) + pi/(8x) + (2/15)[ln x + gamma - 23/15] + rho_CT(x),   rho_CT(x) = -(pi/48) x + ...,
the alpha^4 to alpha^7 terms of class CT (N1's table: pi, -2/3, pi/12 and 8/45 with gamma - 23/15, in N1's units),
and rho_CT is its part beyond alpha^7.

Part A checks all of this.  Part B folds rho_CT with the exact H(1s) oscillator strengths and the project's
2^3S and 2^3P contact weights (the same folding as n6_spectral.py part D, repeated here and checked against it
with the total rho), and splits class CT's part of the remainder by core excitation energy.

Why: run 3 found that at alpha^6 the published class-CT operator and N1's model differ in the overlap region
(n6_alpha6_ct.py).  That mismatch comes from excitations of a few hartree.  This script says how much of class
CT's remainder such excitations carry.

Run:  python3 helium/derivation/n6/n6_ct_split.py        (about 1 minute)
"""
import json
import os
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import n6_spectral as ns  # noqa: E402  (run 1: exact H(1s) oscillator strengths, auxiliary functions, the total rho)

ZC = 2
OUT = []


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


def g_ct(x):
    x = mp.mpf(x)
    return (6 + 6 * ns.aux_g(x) + 2 * (3 - x**2) * ns.aux_f(x) / x - 3 * mp.pi / x) / x**4


def sub_ct(x):
    """The alpha^4 to alpha^7 terms of g_CT."""
    return (mp.pi / (2 * x**3) - mp.mpf(2) / 3 / x**2 + mp.pi / (8 * x)
            + mp.mpf(2) / 15 * (mp.log(x) + mp.euler - mp.mpf(23) / 15))       # constants at the working precision


def rho_ct(x):
    """Class CT's per-excitation remainder beyond alpha^7."""
    x = mp.mpf(x)
    lx = mp.log10(x)
    extra = int(6 * abs(lx)) + 15 if lx < 0 else 15          # the bracket cancels to ~x^5 at small x
    with mp.workdps(mp.mp.dps + extra):
        return +(g_ct(x) - sub_ct(x))


# ------------------------------------------------------------------------------------------------------------
def part_a():
    res = {}
    mp.mp.dps = 30
    u, x = sp.symbols("u x", positive=True)
    b = sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3
    b_ct = 2 * sp.exp(-u) * (u**2 + 3 * u + 3) - 6
    b_ts = sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 2 * sp.exp(-u) * (u**2 + 3 * u + 3) + 3
    assert sp.simplify(b - b_ct - b_ts) == 0
    ser = sp.series(b, u, 0, 7).removeO()
    ser_ct = sp.series(b_ct, u, 0, 7).removeO()
    shares = {n: sp.nsimplify(ser_ct.coeff(u, n) / ser.coeff(u, n)) for n in (2, 4, 5, 6)}
    assert shares == {2: 1, 4: sp.Rational(1, 4), 5: sp.Rational(1, 11), 6: sp.Rational(1, 32)}
    res["ct_share_of_u2_u4_u5_u6"] = [str(shares[n]) for n in (2, 4, 5, 6)]
    say("A1. b = b_TS + b_CT (SymPy).  Class CT's share of the u^2, u^4, u^5, u^6 coefficients of b: 1, 1/4, 1/11, 1/32")
    say("    (as in P-054(c) and P-065(a)).")
    # closed form against quadrature of the definition
    worst = mp.mpf(0)
    for xv in (mp.mpf("0.01"), mp.mpf("0.3"), mp.mpf(1), mp.mpf(7), mp.mpf(100)):
        bq = lambda t: 2 * mp.exp(-t) * (t**2 + 3 * t + 3) - 6          # noqa: E731
        num = -mp.quad(lambda t: bq(t) / (t**2 * (xv**2 + t**2)) if t > mp.mpf(10)**-8 else -1 / (xv**2 + t**2),
                       [0, xv / 10, xv, 1, 10, 100, mp.inf]) / xv**2
        with mp.workdps(60):
            cf = +g_ct(xv)
        worst = max(worst, abs(num / cf - 1))
    assert worst < mp.mpf(10)**-18, worst
    res["closed_form_vs_quadrature"] = float(worst)
    say(f"A2. closed form g_CT(x) = x^-4 [6 + 6 G + 2(3 - x^2) F/x - 3 pi/x] against quadrature of its definition at")
    say(f"    x = 0.01, 0.3, 1, 7, 100: largest relative difference {mp.nstr(worst, 2)}")
    # series (SymPy): Ci, Si expansions
    F = sp.Ci(x) * sp.sin(x) + (sp.pi / 2 - sp.Si(x)) * sp.cos(x)
    G = -sp.Ci(x) * sp.cos(x) + (sp.pi / 2 - sp.Si(x)) * sp.sin(x)
    expr = (6 + 6 * G + 2 * (3 - x**2) * F / x - 3 * sp.pi / x) / x**4
    s = sp.series(expr, x, 0, 2).removeO()
    target = (sp.pi / (2 * x**3) - sp.Rational(2, 3) / x**2 + sp.pi / (8 * x)
              + sp.Rational(2, 15) * (sp.log(x) + sp.EulerGamma - sp.Rational(23, 15)) - sp.pi / 48 * x)
    assert sp.simplify(sp.expand(s - target)) == 0
    res["series"] = "pi/(2x^3) - 2/(3x^2) + pi/(8x) + (2/15)(ln x + gamma - 23/15) - (pi/48) x"
    say("A3. series (SymPy): g_CT(x) = pi/(2x^3) - 2/(3x^2) + pi/(8x) + (2/15)[ln x + gamma - 23/15] - (pi/48) x + O(x^2 ln x).")
    say("    These are class CT's entries in N1's table of limits (pi, -2/3, pi/12, 8/45 with gamma - 23/15, after the")
    say("    H(1s) sums); -(pi/48) x is 1/32 of the total's -(2 pi/3) x.  (The alpha^5 term does not come from a u^3")
    say("    term of the kernel, which is absent, but from the moment Int (b_CT + u^2)/u^4 du = 2/3.)")
    # with the total: T+SS constant (4/3)[ln x + (11/10) ln 2 + gamma - 17/15] + CT = (22/15)[ln 2x + gamma - 193/165]
    lhs = sp.Rational(4, 3) * (sp.Rational(11, 10) * sp.log(2) + sp.EulerGamma - sp.Rational(17, 15)) \
        + sp.Rational(2, 15) * (sp.EulerGamma - sp.Rational(23, 15))
    rhs = sp.Rational(22, 15) * (sp.log(2) + sp.EulerGamma - sp.Rational(193, 165))
    assert sp.simplify(lhs - rhs) == 0
    # numerical: rho_CT/x -> -pi/48, and rho_CT + (T, SS part) = total rho
    for xv in (mp.mpf(10)**-6, mp.mpf(10)**-4):
        assert abs(rho_ct(xv) / xv + mp.pi / 48) < 20 * xv * abs(mp.log(xv))
    # large x: g_CT -> 4/x^4
    assert abs(g_ct(mp.mpf(10)**5) * mp.mpf(10)**20 - 4) < mp.mpf(10)**-3
    res["far_zone_ct"] = "4/x^4"
    say("A4. large x: g_CT -> 4/x^4 (the total's 11/4 is 4 from class CT and -5/4 from classes T and SS).")
    # A5. two more far-zone terms of the total, and a published coefficient.  With b = -3 + beta(u), beta decaying:
    #     g(x) = -x^-2 Int b/(u^2 (x^2+u^2)) du = (11/4)/x^4 - (3 pi/2)/x^5 + (Int beta du)/x^6 - ...
    m0 = sp.integrate(b / u**2, (u, 0, sp.oo))
    m2 = sp.integrate(b + 3, (u, 0, sp.oo))
    m2_ct = sp.integrate(b_ct + 6, (u, 0, sp.oo))
    assert sp.simplify(m0 + sp.Rational(11, 4)) == 0 and m2 == sp.Rational(23, 4) and m2_ct == 16
    xv = mp.mpf(400)
    with mp.workdps(60):
        gv = -ns.B_closed(xv) / xv**5
        c6 = (gv - mp.mpf(11) / 4 / xv**4 + 3 * mp.pi / 2 / xv**5) * xv**6
        c6_ct = (g_ct(xv) - 4 / xv**4 + 3 * mp.pi / xv**5) * xv**6
    assert abs(c6 - mp.mpf(23) / 4) < mp.mpf("1e-3") and abs(c6_ct - 16) < mp.mpf("3e-3")
    res["far_zone_total"] = "(11/4)/x^4 - (3 pi/2)/x^5 + (23/4)/x^6"
    res["far_zone_x6_numeric_at_400"] = float(c6)
    say("A5. two more far-zone terms of the total (SymPy; checked numerically at x = 400): g -> (11/4)/x^4 - (3 pi/2)/x^5")
    say("    + (23/4)/x^6, with 23/4 = Int_0^inf (b + 3) du (class CT alone: 4/x^4 - 3 pi/x^5 + 16/x^6).  In energy:")
    say("    (11/(4 pi)) alpha S(-2)/R^5 - (3/2) S(-3)/R^6 + (23/(4 pi)) S(-4)/(alpha R^7).  The last term is printed in")
    say("    arXiv:1007.1440v1 (LaTeX label ion-asymp, credited there to Feinberg and Sucher 1983) as")
    say("    (23/(4 pi)) (e^2 lambda_C/a0^2) gamma(0)/r^7.  The two agree if gamma(0) is the coefficient of k^2 in the")
    say("    core's polarizability, alpha_d(k) = alpha_d(0) + gamma(0) k^2 with k = omega/c, so gamma(0) = S(-4)/alpha^2 in")
    say("    atomic units (my reading: the paper does not define gamma(0)).  This is the dipole's next term, not the")
    say("    quadrupole far zone 91/(16 pi) of run 1, for which no published value was found.")
    return res


# ------------------------------------------------------------------------------------------------------------
class Table:
    """A function of x on a grid in ln x, 6-point Lagrange interpolation; asymptotic forms outside the grid."""

    def __init__(self, func, low, high, x0=1e-8, x1=1e7, h=0.04):
        self.l0, self.h = float(np.log(x0)), h
        self.n = int((np.log(x1) - self.l0) / h) + 1
        mp.mp.dps = 25
        self.tab = np.array([float(func(mp.exp(self.l0 + i * h))) for i in range(self.n)])
        self.low, self.high = low, high

    def __call__(self, xarr):
        xarr = np.asarray(xarr, dtype=float)
        tpos = (np.log(xarr) - self.l0) / self.h
        j0 = np.clip(np.floor(tpos).astype(int) - 2, 0, self.n - 6)
        tt = tpos - j0
        out = np.zeros_like(xarr)
        for i in range(6):
            wgt = np.ones_like(xarr)
            for m in range(6):
                if m != i:
                    wgt *= (tt - m) / (i - m)
            out += wgt * self.tab[j0 + i]
        lo = tpos < 0
        out[lo] = self.low(xarr[lo])
        hi = tpos > self.n - 1
        out[hi] = self.high(xarr[hi])
        return out


def part_b():
    say()
    say("B. Class CT's part of the n = 2 remainders, split by core excitation energy (estimates)")
    c_ct, c7 = float(mp.euler - mp.mpf(23) / 15), float(ns.C7)
    t_ct = Table(rho_ct, lambda v: -np.pi / 48 * v,
                 lambda v: 4 / v**4 - (np.pi / (2 * v**3) - 2 / (3 * v**2) + np.pi / (8 * v) + 2 / 15 * (np.log(v) + c_ct)))
    t_all = Table(ns.rho, lambda v: -2 * np.pi / 3 * v,
                  lambda v: 2.75 / v**4 - (np.pi / 2 / v**3 - 7 / 6 / v**2 + np.pi / 2 / v + 22 / 15 * (np.log(2 * v) + c7)))
    mp.mp.dps = 25
    test = np.array([3e-7, 0.0123, 0.4567, 8.9, 4321.0])
    for tab, fn in ((t_ct, rho_ct), (t_all, ns.rho)):
        direct = np.array([float(fn(mp.mpf(float(v)))) for v in test])
        assert np.max(np.abs(tab(test) / direct - 1)) < 1e-9
    # the spectrum and the radial weights, as in n6_spectral.py part D
    wj = json.load(open(os.path.join(HERE, "n6_weights.json")))
    redges = [0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8, 10, 13, 17, 22, 30, 45, 70, 120]
    rr, rw = ns.gl_panels(redges, 24)
    NB = 80
    wd = np.array([float(ns.w_disc(n)) for n in range(2, NB + 1)])
    fd = np.array([float(ns.f_disc(n)) for n in range(2, NB + 1)])
    f_rest = float(ns.disc_sum(lambda w: mp.mpf(1))) - fd.sum()
    wd, fd = np.append(wd, 0.5), np.append(fd, f_rest)
    lk, lkw = ns.gl_panels(list(np.linspace(np.log(1e-3), np.log(1e10), 151)), 8)
    kk = np.exp(lk)
    wc = (1 + kk**2) / 2
    fc = np.array([float(ns.dfdw(mp.mpf(float(v)))) for v in kk]) * kk * kk * lkw
    wall, fall = np.concatenate([wd, wc]), np.concatenate([fd, fc])
    order = np.argsort(wall)
    wsorted = wall[order]
    thresholds = [0.5, 1, 2, 5, 10, 20, 50, 100, 300, 1000, 1e4]
    pref0 = 2 * ZC / (3 * np.pi**2) * 8 * (3 * np.pi / 4)
    sfac = ZC**2 * float(ns.ALPHA)
    res = {}
    for key in ("2^3S_omega10", "2^3P_omega10", "2^3S_omega8", "2^3P_omega8"):
        rec = wj[key]
        mp.mp.dps = 30
        terms = [(mp.mpf(c), n, mp.mpf(p) / q) for c, n, p, q in rec["g_terms"]]
        gv = np.array([float(mp.fsum(c * mp.mpf(float(r))**n * mp.exp(-lam * mp.mpf(float(r))) for c, n, lam in terms)) for r in rr])
        D = gv**2 if rec["sym"] == "S" else rr**2 * gv**2 / 3
        sn = float(mp.mpf(rec["s"]))
        X = np.outer(wall, sfac * rr)
        base = (fall * wall**2)[:, None] * (rw * rr * D)[None, :] * pref0 / sn
        out = {}
        for label, tab in (("total", t_all), ("CT", t_ct)):
            M = base * tab(X)
            e = M.sum(axis=1)
            total = float(e.sum())
            cum = np.cumsum(e[order])
            fr = {}
            for th in thresholds:
                idx = np.searchsorted(wsorted, th, side="right") - 1
                fr[str(th)] = float(cum[idx] / total) if idx >= 0 else 0.0
            regs = [float(M[:, (rr >= lo) & (rr < hi)].sum()) for lo, hi in ((0, 2), (2, 4), (4, 120))]
            out[label] = {"remainder_alpha7m": total, "cumulative_share_below_w": fr, "by_region_r2_lt2_2to4_gt4": regs,
                          "below_10_alpha7m": float(cum[np.searchsorted(wsorted, 10.0, side='right') - 1]),
                          "below_2_alpha7m": float(cum[np.searchsorted(wsorted, 2.0, side='right') - 1])}
        res[key] = out
        if key.endswith("omega10"):
            t, c = out["total"], out["CT"]
            say(f"   {key[:4]} (Omega = 10): total remainder {t['remainder_alpha7m']:.6f} alpha^7 m (n6_spectral.py: "
                f"{'-3.646486' if 'S' in key else '-3.402550'});  class CT {c['remainder_alpha7m']:.6f}"
                f" ({100 * c['remainder_alpha7m'] / t['remainder_alpha7m']:.2f}% of it), classes T and SS"
                f" {t['remainder_alpha7m'] - c['remainder_alpha7m']:.6f}")
            say(f"      class CT by r2 < 2 / 2-4 / > 4 a.u.: " + " / ".join(f"{v:.5f}" for v in c["by_region_r2_lt2_2to4_gt4"]))
            say("      cumulative share of class CT's part from core excitation energies below w (Z^2 hartree); in brackets the total's:")
            say("        " + ", ".join(f"w<{float(th):g}: {100 * c['cumulative_share_below_w'][th]:.1f}% [{100 * t['cumulative_share_below_w'][th]:.1f}%]"
                                      for th in c["cumulative_share_below_w"]))
            say(f"      class CT from excitations below 2 / below 10 Z^2 hartree: {c['below_2_alpha7m']:+.5f} / {c['below_10_alpha7m']:+.5f} alpha^7 m")
    for st in ("2^3S", "2^3P"):
        d = res[st + "_omega10"]["CT"]["remainder_alpha7m"] - res[st + "_omega8"]["CT"]["remainder_alpha7m"]
        res[st + "_ct_change_omega_8_to_10"] = d
    say(f"   basis: Omega 8 -> 10 changes class CT's part by {res['2^3S_ct_change_omega_8_to_10']:.1e} (2^3S) and"
        f" {res['2^3P_ct_change_omega_8_to_10']:.1e} (2^3P)")
    assert abs(res["2^3S_omega10"]["total"]["remainder_alpha7m"] - (-3.646487)) < 2e-5
    assert abs(res["2^3P_omega10"]["total"]["remainder_alpha7m"] - (-3.402550)) < 2e-5
    return res


def main():
    t0 = time.time()
    say("N6: class CT's part of the remainder beyond alpha^7, by core excitation energy (exploratory, D-010)")
    say("=" * 100)
    res = {"A": part_a()}
    res["B"] = part_b()
    say()
    say(f"total time {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n6_ct_split.json"), "w"), indent=1)
    open(os.path.join(HERE, "n6_ct_split_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
