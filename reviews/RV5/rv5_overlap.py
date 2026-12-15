#!/usr/bin/env python3
"""RV5, part 6 (item 4): where the remainder beyond alpha^7 comes from.  Exploratory (D-013); estimates.

N6's case for a model error of +-0.10 alpha^7 m rests on one statement: the remainder is carried by core
excitations far above the core's own energies, which see only the electron density at the nucleus, so the
long-range picture does not need to hold where the outer electron overlaps the core.  This script checks that
statement with the reviewer's own spectrum and weights, by splitting

    E = (Z/(2 pi)) <4 pi delta^3(r_1) (1/r_2) Sum_n f_n w_n^2 rho(w_n s)>,   s = Z^2 alpha r_2,

three ways: by the core excitation energy w, by the distance r_2, and by x = w s (x = 1: the photon's
wavelength over 2 pi equals r_2).  It also splits "beyond alpha^6" = alpha^7 term + remainder the same way.

Float arithmetic (rho from a table made with rv5_kernel.py's closed form; 200 points per decade, linear in
ln x; the totals reproduce rv5_spectrum.py's values, printed below).

Run:  python3 reviews/RV5/rv5_overlap.py     (about 1 min)
"""
import json
import os
import sys

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rv5_spectrum import rho, f_bound, A_THR, NB, ALPHA, Weight  # noqa: E402

mp.mp.dps = 30
Z = 2
AL = float(ALPHA)
EUL = float(mp.euler)

# ---- rho(x) as a float function
LX = np.linspace(-3, 3.5, 1301)
TAB = np.array([float(rho(mp.mpf(10)**mp.mpf(float(t)))) for t in LX])


def expansion4_f(x):
    return np.pi / (2 * x**3) - 7 / (6 * x**2) + np.pi / (2 * x) + 22 / 15 * (np.log(2 * x) + EUL - 193 / 165)


def rho_f(x):
    x = np.asarray(x, float)
    out = np.empty_like(x)
    lo, hi = x < 1e-3, x > 10**3.5
    mid = ~(lo | hi)
    xl = x[lo]
    L = np.log(2 * xl) + EUL
    out[lo] = -2 * np.pi * xl / 3 + xl**2 * (-92 / 105 * L + 17662 / 11025) + 2 * np.pi * xl**3 / 9
    xh = x[hi]
    out[hi] = 11 / (4 * xh**4) - 3 * np.pi / (2 * xh**5) + 23 / (4 * xh**6) - expansion4_f(xh)
    out[mid] = np.interp(np.log10(x[mid]), LX, TAB)
    return out


def u7_f(x):
    """the alpha^7 term per excitation, (22/15)[ln 2x + gamma - 193/165]"""
    return 22 / 15 * (np.log(2 * x) + EUL - 193 / 165)


# ---- the spectrum as nodes (w, weight) so that Sum_n f_n F(w_n) = Sum weight F(w)
def spectrum_nodes():
    w, c = [], []
    for n in range(2, NB + 1):
        w.append(float((1 - mp.mpf(1) / n**2) / 2))
        c.append(float(f_bound(n)))
    w.append(0.5)
    c.append(float(A_THR * mp.zeta(3, NB + 1)))
    # continuum: Int k df/dw F((1+k^2)/2) dk; Gauss-Legendre in k on [0, 0.3], then in ln k up to 1e9
    x, g = np.polynomial.legendre.leggauss(40)
    k = 0.15 * (x + 1)
    wk = 0.15 * g
    edges = np.linspace(np.log(0.3), np.log(1e9), 221)
    for a, b in zip(edges[:-1], edges[1:]):
        t = 0.5 * (b - a) * x + 0.5 * (a + b)
        k = np.concatenate([k, np.exp(t)])
        wk = np.concatenate([wk, 0.5 * (b - a) * g * np.exp(t)])
    df = (2.0**8 / 3) * (1 + k * k)**-4 * np.exp(-(4 / k) * np.arctan(k)) / (-np.expm1(-2 * np.pi / k))
    w = np.concatenate([np.array(w), (1 + k * k) / 2])
    c = np.concatenate([np.array(c), wk * k * df])
    return w, c


def main():
    w, c = spectrum_nodes()
    print("checks of the float spectrum: S(0) = %.9f (1), S(1) = %.9f (2/3), S(2) = %.8f (4/3), ln k0 = %.8f (2.98412856)"
          % (c.sum(), (c * w).sum(), (c * w * w).sum(), (c * w * w * np.log(2 * w)).sum() / (c * w * w).sum()))
    W = json.load(open(os.path.join(HERE, "rv5_weights.json")))
    ref = json.load(open(os.path.join(HERE, "rv5_spectrum.json")))["states"]
    out = {}
    wbins = [0, 0.5, 2, 10, 50, 172, 1000, 1e4, np.inf]
    rbins = [0, 0.5, 1, 2, 4, 8, np.inf]
    xbins = [0, 0.1, 0.3, 1, 3, 10, np.inf]
    for key in ("2^3S_omega10", "2^3P_omega10"):
        nodes = Weight(W[key]).nodes()
        r = np.array([float(a) for a, _ in nodes])
        wt = np.array([float(b) for _, b in nodes]) * Z / (2 * np.pi) / r        # energy weight per node, alpha^7 m
        s = Z * Z * AL * r
        X = np.outer(s, w)                                                       # x = w s, nodes x spectrum
        M_rem = wt[:, None] * (c * w * w)[None, :] * rho_f(X)
        M_a7 = wt[:, None] * (c * w * w)[None, :] * u7_f(X)        # x = w s already carries Z^2
        tot, tot7 = M_rem.sum(), M_a7.sum()
        name = key.split("_")[0]
        print(f"\n=== {name}: remainder beyond alpha^7 = {tot:.5f} (rv5_spectrum.py: {float(ref[key]['remainder_beyond_alpha7']):.5f}); "
              f"model alpha^7 term = {tot7:+.5f} ({float(ref[key]['alpha7_term_of_model']):+.5f}); beyond alpha^6 = {tot + tot7:.5f}")
        rec = {"total": tot, "alpha7_term": tot7}
        Wm = np.broadcast_to(w[None, :], X.shape)
        Rm = np.broadcast_to(r[:, None], X.shape)
        for label, arr, bins, unit in (("core excitation energy w (Z^2 hartree; x 27.2 Z^2 eV)", Wm, wbins, ""),
                                       ("distance r_2 (a.u.)", Rm, rbins, ""), ("x = w r_2 / c", X, xbins, "")):
            print(f"  by {label}:")
            print("      range                 remainder   share   cumulative     alpha^7 term   beyond alpha^6")
            cum = 0.0
            rows = []
            for a, b in zip(bins[:-1], bins[1:]):
                m = (arr >= a) & (arr < b)
                v, v7 = M_rem[m].sum(), M_a7[m].sum()
                cum += v
                rows.append({"lo": a, "hi": b if np.isfinite(b) else None, "remainder": v, "alpha7": v7})
                print(f"      {a:8.3g} .. {b:<8.3g}   {v:+9.4f}   {v / tot:6.1%}   {cum / tot:6.1%}        {v7:+9.4f}      {v + v7:+9.4f}")
            rec[label.split(" (")[0]] = rows
        # the part of the remainder that is the published alpha^7 term taken away again (x > 3: the true interaction is
        # (11/4)/x^4 there, so remainder = -(alpha^4..alpha^7 terms) to a few per cent)
        m = X >= 3
        gtrue = (wt[:, None] * (c * w * w)[None, :] * (rho_f(X) + expansion4_f(X)))[m].sum()
        print(f"  x >= 3: the true retarded interaction itself contributes {gtrue:+.4f}; the rest of the remainder there is minus the expansion's terms")
        # median excitation energy
        order = np.argsort(w)
        csum = np.cumsum(M_rem.sum(axis=0)[order]) / tot
        w_med = w[order][np.searchsorted(csum, 0.5)]
        print(f"  half of the remainder comes from w above {w_med:.0f} Z^2 hartree = {w_med * 4 * 27.2114 / 1000:.1f} keV for He+ "
              f"(photoelectron momentum {np.sqrt(2 * w_med) * Z:.0f} a.u. = {np.sqrt(2 * w_med) * Z * AL:.2f} mc)")
        rec["median_w"] = float(w_med)
        w_mc2 = 1 / (Z * AL)**2                 # the electron's rest energy in Z^2 hartree
        above = M_rem[:, w > w_mc2].sum() / tot
        print(f"  share of the remainder from w above the electron's rest energy ({w_mc2:.0f} Z^2 hartree): {above:.1%}")
        rec["share_above_mc2"] = float(above)
        # the cross part of the low-energy alpha^7 term (the model partner of the three-body term), by the energy of the
        # intermediate state: (Z/(2 pi)) <4 pi delta^3(r_1)/r_2> (22/15) Sum f w^2 ln(w in hartree)
        pref = wt.sum() * 22 / 15
        part = pref * c * w * w * np.log(Z * Z * w)
        print(f"  cross part of E_L in the model, total {part.sum():+.4f} alpha^7 m; by intermediate-state energy (Z^2 hartree):")
        rows = []
        for a, b in zip(wbins[:-1], wbins[1:]):
            m = (w >= a) & (w < b)
            rows.append({"lo": a, "hi": b if np.isfinite(b) else None, "EL_cross": float(part[m].sum())})
            print(f"      {a:8.3g} .. {b:<8.3g}   {part[m].sum():+9.4f}   above this bin's lower edge: {part[w >= a].sum():+9.4f}")
        rec["EL_cross_by_w"] = rows
        # stress numbers for the error budget
        for rc in (0.5, 1.0, 2.0):
            m = Rm < rc
            print(f"  if the model were wrong by 30% inside r_2 < {rc}: {0.3 * M_rem[m].sum():+.3f};  inside and for x < 3 only: {0.3 * M_rem[m & (X < 3)].sum():+.3f}")
        m = (X > 0.3) & (X < 3)
        print(f"  1% of the part with 0.3 < x < 3 (where relativistic and multipole corrections of the true interaction act): {0.01 * abs(M_rem[m].sum()):.3f}")
        out[name] = rec
    json.dump(out, open(os.path.join(HERE, "rv5_overlap.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
