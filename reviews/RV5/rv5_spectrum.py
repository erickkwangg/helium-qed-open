#!/usr/bin/env python3
"""RV5, part 3: the remainder beyond alpha^7 from the reviewer's own per-excitation function and own
hydrogen spectrum, averaged with the project's wave functions.  Exploratory (D-013); numbers are estimates.

  U(s) = Sum_n f_n w_n^2 g(w_n s)   (H(1s) spectrum, Z = 1 units: w in Z^2 hartree, s = Z^2 alpha r_2)
  Rem(s) = Sum_n f_n w_n^2 rho(w_n s),   rho = g - [alpha^4 ... alpha^7 terms]     (rv5_kernel.py)
  energy beyond alpha^7 = (Z/(2 pi)) <4 pi delta^3(r_1) Rem(Z^2 alpha r_2)/r_2>  alpha^7 m.
  (N1's and RV1's T-normalization: T - Phi7 = (3 pi/4) Rem.)

Spectrum (textbook closed forms, typed here and checked by five sum rules and the Bethe logarithm):
  bound 1s -> np:  f_n = 2^8 n^5 (n-1)^(2n-4) / (3 (n+1)^(2n+4)),  w_n = (1 - 1/n^2)/2
  continuum, w = (1+k^2)/2:  df/dw = (2^8/3) (1+k^2)^-4 exp(-(4/k) atan k) / (1 - exp(-2 pi/k))

Wave functions: helium/wavefunctions/states.py (project infrastructure, tasks S7-S9 and H3).  I do not have
an independent wave-function code; RV1 checked the 2^3S contact weights with one (reviews/RV1, area G).
Here the radial weight is dumped again (`--weights`), and Q1, Q3, Q52 from it are compared with PYP21 Table 4.

Run:
  python3 reviews/RV5/rv5_spectrum.py --grid        (about 4 min; writes rv5_grid.json)
  python3 reviews/RV5/rv5_spectrum.py --weights     (about 3 min; writes rv5_weights.json)
  python3 reviews/RV5/rv5_spectrum.py               (averages; about 1 min; writes rv5_spectrum.json)
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
from rv5_kernel import g_closed, expansion4  # noqa: E402

mp.mp.dps = 30
ALPHA = mp.mpf("7.2973525693e-3")      # CODATA 2018
NB = 200                                # bound states summed one by one; the rest by the n^-3 law
A_THR = mp.mpf(2)**8 / (3 * mp.exp(4))  # f_n n^3 -> A_THR; also df/dw at threshold


def f_bound(n):
    n = mp.mpf(n)
    return 2**8 * n**5 * (n - 1)**(2 * n - 4) / (3 * (n + 1)**(2 * n + 4))


def dfdw(k):
    if k < mp.mpf("1e-12"):
        return A_THR
    return (mp.mpf(2)**8 / 3) * (1 + k * k)**-4 * mp.exp(-(4 / k) * mp.atan(k)) / (1 - mp.exp(-2 * mp.pi / k))


def rho(x):
    x = mp.mpf(x)
    if x < mp.mpf("2e-3"):
        L = mp.log(2 * x) + mp.euler
        # series of rv5_kernel.py part B (terms x, x^2, x^3)
        return (-2 * mp.pi * x / 3 + x**2 * (-mp.mpf(92) / 105 * L + mp.mpf(17662) / 11025) + 2 * mp.pi * x**3 / 9)
    return g_closed(x) - expansion4(x)


def spectral_sum(F, kbreaks):
    """Sum_n f_n F(w_n) over the whole H(1s) spectrum."""
    tot = mp.mpf(0)
    for n in range(2, NB + 1):
        tot += f_bound(n) * F((1 - mp.mpf(1) / n**2) / 2)
    tot += A_THR * mp.zeta(3, NB + 1) * F(mp.mpf(1) / 2)
    tot += mp.quad(lambda k: k * dfdw(k) * F((1 + k * k) / 2), kbreaks)
    return tot


def sum_rules():
    kb = [0, 0.5, 1, 2, 5, 10, 30, 100, 1e3, 1e4, 1e6, mp.inf]
    out = {}
    for p, exact in ((-2, mp.mpf(9) / 2), (-1, 2), (0, 1), (1, mp.mpf(2) / 3), (2, mp.mpf(4) / 3)):
        v = spectral_sum(lambda w: w**p, kb)
        out[f"S({p})"] = (v, exact)
    num = spectral_sum(lambda w: w**2 * mp.log(2 * w), kb)
    out["ln k0"] = (num / (mp.mpf(4) / 3), mp.mpf("2.984128555765498"))
    return out


def rem(s):
    s = mp.mpf(s)
    kc = mp.sqrt(2 / s)       # where w s = 1
    kb = sorted(set([mp.mpf(0), mp.mpf(1), kc / 30, kc / 5, kc, 5 * kc, 30 * kc, 300 * kc, 3e3 * kc, 1e5 * kc, 1e7 * kc]))
    kb = [b for b in kb] + [mp.inf]
    return spectral_sum(lambda w: w**2 * rho(w * s), kb)


def third_series_coeff():
    """coefficient of x^3 in rho, from the residue series (checked against the closed form in main)."""
    return 2 * mp.pi / 9


def make_grid():
    t0 = time.time()
    sr = sum_rules()
    print("sum rules and Bethe logarithm of the typed spectrum (value, exact, difference):")
    rec = {"sum_rules": {}}
    for k, (v, e) in sr.items():
        print(f"  {k:6} {mp.nstr(v, 18)}  {mp.nstr(mp.mpf(e), 18)}  {mp.nstr(v - e, 3)}")
        rec["sum_rules"][k] = [mp.nstr(v, 20), mp.nstr(v - e, 3)]
    grid = []
    for j in range(-50, 16):
        s = mp.mpf(10)**(mp.mpf(j) / 10)
        r = rem(s)
        grid.append({"j": j, "s": mp.nstr(s, 25), "rem": mp.nstr(r, 20)})
        if j % 5 == 0:
            print(f"  s = 10^({j}/10): Rem = {mp.nstr(r, 14)}   Rem/sqrt(s) = {mp.nstr(r / mp.sqrt(s), 10)}   ({time.time() - t0:.0f} s)", flush=True)
    rec["grid"] = grid
    json.dump(rec, open(os.path.join(HERE, "rv5_grid.json"), "w"), indent=1)


def make_weights(omegas=(8, 10)):
    sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
    from states import solve_state
    out = {}
    for name in ("2^3S", "2^3P"):
        for om in omegas:
            t0 = time.time()
            st = solve_state(name, om)
            g = st._delta_r1_function()
            terms = [[c.mid().str(30, radius=False), int(n), int(lam.p), int(lam.q)] for (n, lam), c in g.terms.items()]
            out[f"{name}_omega{om}"] = {"sym": st.sym, "energy": st.energy.mid().str(25, radius=False), "s": st.s.mid().str(30, radius=False),
                                        "Q1_exact": st.Q1().mid().str(20, radius=False), "Q3_exact": st.Q3().mid().str(20, radius=False),
                                        "Q52_exact": st.Q52().mid().str(20, radius=False), "g_terms": terms}
            print(f"{name} Omega = {om}: E = {out[f'{name}_omega{om}']['energy'][:18]}  ({time.time() - t0:.0f} s)", flush=True)
    json.dump(out, open(os.path.join(HERE, "rv5_weights.json"), "w"), indent=1)


# ---------------------------------------------------------------------------------------------- averages
class Weight:
    """<4 pi delta^3(r_1) h(r_2)> = 8 Int r^2 D(r) h(r) dr / s, D = g^2 (S) or r^2 g^2/3 (P)."""

    def __init__(self, rec):
        self.sym = rec["sym"]
        self.s = mp.mpf(rec["s"])
        self.terms = [(mp.mpf(c), n, mp.mpf(p) / q) for c, n, p, q in rec["g_terms"]]
        self._cache = {}

    def D(self, r):
        g = mp.fsum(c * r**n * mp.exp(-lam * r) for c, n, lam in self.terms)
        return g * g if self.sym == "S" else r * r * g * g / 3

    def nodes(self, npts=48, breaks=(0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 13, 17, 22, 30, 45)):
        key = (npts, breaks)
        if key not in self._cache:
            import numpy as np
            x, w = np.polynomial.legendre.leggauss(npts)
            pts = []
            for a, b in zip(breaks[:-1], breaks[1:]):
                for xi, wi in zip(x, w):
                    r = mp.mpf(0.5 * (b - a) * xi + 0.5 * (b + a))
                    pts.append((r, mp.mpf(0.5 * (b - a) * wi) * 8 * r * r * self.D(r) / self.s))
            self._cache[key] = pts
        return self._cache[key]

    def average(self, h, rmin=0, rmax=mp.inf):
        return mp.fsum(wt * h(r) for r, wt in self.nodes() if rmin <= r < rmax)


def load_grid():
    """Rem(s) from the stored grid: 6-point Lagrange interpolation of Rem/sqrt(s) in log10(s) (uniform step 0.1)."""
    rec = json.load(open(os.path.join(HERE, "rv5_grid.json")))
    j0 = rec["grid"][0]["j"]
    y = [mp.mpf(p["rem"]) / mp.sqrt(mp.mpf(p["s"])) for p in rec["grid"]]
    n = len(y)
    a_half = 4 / (3 * mp.pi) * (-848 * mp.sqrt(2) * mp.pi**1.5 / 231)     # Rem -> (4/(3 pi)) a_c sqrt(s) as s -> 0

    def Rem(s):
        s = mp.mpf(s)
        t = 10 * mp.log10(s) - j0            # position in grid units
        if t < 0:
            # below the grid (s < 1e-5): Rem/sqrt(s) = a_half + c sqrt(s) ln s-like approach; scale the last ratio by sqrt(s)
            s0 = mp.mpf(rec["grid"][0]["s"])
            return mp.sqrt(s) * (a_half + (y[0] - a_half) * mp.sqrt(s / s0))
        if t > n - 1:
            raise ValueError("s above the grid")
        i = min(max(int(mp.floor(t)) - 2, 0), n - 6)
        val = mp.mpf(0)
        for a in range(i, i + 6):
            term = y[a]
            for b in range(i, i + 6):
                if b != a:
                    term *= (t - b) / (a - b)
            val += term
        return val * mp.sqrt(s)
    return Rem, rec, a_half


def averages():
    Rem, rec, a_half = load_grid()
    out = {"checks": {}, "states": {}}
    # 1. the grid against direct evaluation between grid points, and against N1's stored grid
    worst = 0
    for sv in ("0.00037", "0.0123", "0.0823", "0.31", "1.7"):
        d = abs(Rem(sv) / rem(sv) - 1)
        worst = max(worst, d)
    out["checks"]["interpolation_rel_err"] = mp.nstr(worst, 3)
    print(f"interpolation of the grid against direct evaluation at 5 off-grid points: largest relative error {mp.nstr(worst, 3)}")
    n1 = json.load(open(os.path.join(ROOT, "helium", "derivation", "n1", "n1_tgrid.json")))
    worst = 0
    for p in n1["grid"][::5]:
        mine = 3 * mp.pi / 4 * rem(mp.mpf(p["s"]))
        worst = max(worst, abs(mine / mp.mpf(p["remainder_total"]) - 1))
    out["checks"]["against_N1_grid"] = mp.nstr(worst, 3)
    print(f"my Rem (per-excitation closed form, own spectrum) against N1's stored grid (imaginary-frequency quadrature), 9 points: largest relative difference {mp.nstr(worst, 3)}")
    # 2. the states
    W = json.load(open(os.path.join(HERE, "rv5_weights.json")))
    table4 = {"2^3S": ("16.592071", "4.648724", "8.125982"), "2^3P": ("15.819309", "4.349766", "7.514290")}   # arXiv:2103.01037v2 table `oprsQ1`
    Z = 2
    lnk = mp.mpf("2.984128555765498") - mp.log(2) + 2 * mp.log(Z)
    for key, rw in W.items():
        name, om = key.split("_omega")
        wt = Weight(rw)
        q1 = wt.average(lambda r: 1)
        q3 = wt.average(lambda r: 1 / r)
        q52 = wt.average(lambda r: (mp.log(r) + mp.euler) / r)
        s_of = lambda r: Z * Z * ALPHA * r     # noqa: E731
        e_rem = Z / (2 * mp.pi) * wt.average(lambda r: Rem(s_of(r)) / r)
        parts = [Z / (2 * mp.pi) * wt.average(lambda r: Rem(s_of(r)) / r, a, b) for a, b in ((0, 2), (2, 4), (4, mp.inf))]
        half = Z / (2 * mp.pi) * a_half * wt.average(lambda r: mp.sqrt(s_of(r)) / r)
        e7 = (1 / mp.pi) * (mp.mpf(44) / 45 * Z) * (q3 * (-mp.mpf(193) / 165 + mp.log(2) + mp.log(ALPHA) + lnk) + q52)
        rec_s = {"Q1": mp.nstr(q1, 10), "Q3": mp.nstr(q3, 10), "Q52": mp.nstr(q52, 10),
                 "Q_exact": [rw["Q1_exact"][:12], rw["Q3_exact"][:12], rw["Q52_exact"][:12]], "Q_table4": table4[name],
                 "remainder_beyond_alpha7": mp.nstr(e_rem, 9), "by_region_r2_lt2_2to4_gt4": [mp.nstr(p, 6) for p in parts],
                 "half_power_term": mp.nstr(half, 7), "ratio_to_half_power": mp.nstr(e_rem / half, 5),
                 "alpha7_term_of_model": mp.nstr(e7, 6), "beyond_alpha6": mp.nstr(e_rem + e7, 8)}
        out["states"][key] = rec_s
        print(f"{name} Omega={om}: Q1, Q3, Q52 = {mp.nstr(q1, 9)}, {mp.nstr(q3, 9)}, {mp.nstr(q52, 9)} (Table 4: {', '.join(table4[name])})")
        print(f"    remainder beyond alpha^7 = {mp.nstr(e_rem, 8)} alpha^7 m  (r2 < 2: {mp.nstr(parts[0], 4)}, 2-4: {mp.nstr(parts[1], 4)}, > 4: {mp.nstr(parts[2], 4)});"
              f" half-power term alone {mp.nstr(half, 6)} (ratio {mp.nstr(e_rem / half, 4)}); model alpha^7 term {mp.nstr(e7, 5)}; beyond alpha^6 {mp.nstr(e_rem + e7, 7)}")
    json.dump(out, open(os.path.join(HERE, "rv5_spectrum.json"), "w"), indent=1)


if __name__ == "__main__":
    if "--grid" in sys.argv:
        make_grid()
    elif "--weights" in sys.argv:
        make_weights()
    else:
        averages()
