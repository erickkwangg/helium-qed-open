"""N2, step 2: the vacuum-polarization group of the all-order data against T_VP from the alpha expansion.

Exploratory (DEVIATIONS.md D-007). ESTIMATES: weighted least squares with H1's linear per-point uncertainties
(published errors added linearly), so chi^2 values only rank forms (as in RV1's halfpower_by_group.py).

y_VP(Z) is the VP group's alpha^7 remainder, built exactly as RV1's halfpower_by_group.py builds it, from H1's
reconstruction (helium/allorder-crosscheck/h1/h1_analysis.py, function `points`, imported read-only; convention P-N):
    y_VP = (G_VP - a51 L - a50 - x a60)/x^2 - c72 L^2 - c71_VP L - c81_VP x L,   x = Z alpha, L = ln x^-2,
with H1's coefficients (c72 = 0 and, by H1's convention, c81_VP = 0: H1 puts all of c1^(8,1) in SE). So y_VP still
contains the VP group's own alpha^8 logarithm, if it has one. Fits of y_VP:
  A. free polynomials (RV1's F2, F3: intercepts 0.0544, 0.0552);
  B. intercept fixed at T_VP from n2_groups.py, polynomial rest;
  C. intercept fixed at T_VP plus a free x L term (an unsubtracted alpha^8 log of the VP group);
  D. free intercept plus a free x L term.
Run: python helium/derivation/n2/n2_vp_data.py   (a few seconds)
"""

import importlib.util
import pathlib
import sys

import mpmath as mp
import numpy as np
import sympy as sp
from sympy import Rational as R

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
T_VP = {"2^3S_1": 0.057431660}  # n2_groups_output.txt, section 4 (u 7e-7)


def load_h1():
    spec = importlib.util.spec_from_file_location("h1_for_n2", ROOT / "helium/allorder-crosscheck/h1/h1_analysis.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def wls(A, y, u):
    Aw, yw = A / u[:, None], y / u
    c, *_ = np.linalg.lstsq(Aw, yw, rcond=None)
    cov = np.linalg.inv(Aw.T @ Aw)
    return c, np.sqrt(np.diag(cov)), float(np.sum((Aw @ c - yw) ** 2))


def vp_points(H1, state):
    R2 = H1.R2
    mp.mp.dps = 30
    alpha = 1 / mp.mpf(R2.ALPHA_INV["CODATA 2018"])
    eh = mp.mpf(R2.E_H_EV)
    pts, P = H1.params(state)
    rows, coefs, _ = H1.points(state, pts, P, alpha, eh, "P-N", 0)
    x = np.array([float(r["x"]) for r in rows])
    L = np.log(1 / x**2)
    c = coefs["VP"]
    g7 = np.array([float(r["g7"]["VP"]) for r in rows])
    u = np.array([float(r["U"]["VP"] / r["x"] ** 2) for r in rows])
    y = g7 - float(c["c72"]) * L**2 - float(c["c71"]) * L - float(c["c81"]) * x * L
    zz = x / float(alpha)
    return x, zz, L, y, u, {k: float(v) for k, v in c.items() if k in ("c72", "c71", "c81")}


def se_points(H1, state, c71_n=-0.0708894205):
    """SE-group remainder as RV1's halfpower_by_group.py builds it (c71_SE = total - VP - assumed c71_N)."""
    R2 = H1.R2
    mp.mp.dps = 30
    alpha = 1 / mp.mpf(R2.ALPHA_INV["CODATA 2018"])
    eh = mp.mpf(R2.E_H_EV)
    pts, P = H1.params(state)
    rows, coefs, _ = H1.points(state, pts, P, alpha, eh, "P-N", 0)
    x = np.array([float(r["x"]) for r in rows])
    L = np.log(1 / x**2)
    c = coefs["SE"]
    c71 = float(coefs["TOT"]["c71"]) - float(coefs["VP"]["c71"]) - c71_n
    g7 = np.array([float(r["g7"]["SE"]) for r in rows])
    u = np.array([float(r["U"]["SE"] / r["x"] ** 2) for r in rows])
    y = g7 - float(c["c72"]) * L**2 - c71 * L - float(c["c81"]) * x * L
    return (x, L, y, u), coefs


def main():
    H1 = load_h1()
    out = []
    w = out.append
    w("N2 step 2: the all-order VP group against T_VP from the alpha expansion (exploratory, D-007; estimates)")
    for state, tvp in T_VP.items():
        x, zz, L, y, u, c = vp_points(H1, state)
        w(f"=== {state}: H1's VP coefficients {c}; {len(x)} points, Z = {zz[0]:.0f}-{zz[-1]:.0f}")
        w("    Z     x        y_VP      u")
        for zi, xi, yi, ui in zip(zz, x, y, u):
            w(f"   {zi:4.0f}  {xi:.5f}  {yi:+.5f}  {ui:.5f}")
        one, xx, x2, x3, xL = np.ones_like(x), x, x**2, x**3, x * L
        forms = [
            ("A F2  free: 1, x, x^2", np.array([one, xx, x2]).T, y),
            ("A F3  free: 1, x, x^2, x^3", np.array([one, xx, x2, x3]).T, y),
            ("D     free: 1, xL, x", np.array([one, xL, xx]).T, y),
            ("D     free: 1, xL, x, x^2", np.array([one, xL, xx, x2]).T, y),
        ]
        for name, A, yy in forms:
            cf, sg, chi2 = wls(A, yy, u)
            w(f"   {name:30s} intercept {cf[0]:+.5f} +- {sg[0]:.5f}  chi2 {chi2:6.2f}/{len(x) - A.shape[1]}  "
              + "  ".join(f"{a:+.4f}+-{b:.4f}" for a, b in zip(cf[1:], sg[1:])))
        yf = y - tvp
        fixed = [
            ("B     T_VP fixed; x, x^2", np.array([xx, x2]).T),
            ("B     T_VP fixed; x, x^2, x^3", np.array([xx, x2, x3]).T),
            ("C     T_VP fixed; xL, x", np.array([xL, xx]).T),
            ("C     T_VP fixed; xL, x, x^2", np.array([xL, xx, x2]).T),
        ]
        for name, A in fixed:
            cf, sg, chi2 = wls(A, yf, u)
            w(f"   {name:30s} intercept {tvp:+.5f} (fixed)  chi2 {chi2:6.2f}/{len(x) - A.shape[1]}  "
              + "  ".join(f"{a:+.4f}+-{b:.4f}" for a, b in zip(cf, sg)))
        # E. the VP group's own alpha^8 log subtracted. YPP23 (arXiv:2211.17062v1, helike_ma7_4.tex lines 553-563):
        # c1^(8,1) = (427/192 - ln 2) delta_1, delta_1(2^3S) = -0.211484 (line 562), "from the one-loop self-energy
        # and vacuum-polarization contribution ~ alpha (Z alpha)^6 ln(Z alpha)", known for hydrogen. JUDGMENT (not a
        # transcription): 427/192 - ln 2 = 2 (139/128 - ln2/2) + 2 (5/192), the hydrogenic one-loop A71 of the self-energy
        # pi(139/128 - ln2/2) and of the vacuum polarization 5 pi/192 (Karshenboim 1997; Mohr 1975, as cited there),
        # so the VP group's share is (5/96) delta_1. Only the sum is checked here: 417/192 + 10/192 = 427/192.
        delta1 = {"2^3S_1": -0.211484}[state]
        c81_vp = 5 / 96 * delta1
        assert abs((2 * 139 / 128 + 2 * 5 / 192) - 427 / 192) < 1e-15
        # Same rule as H1's alpha^6 split (h1_analysis.split: se60 = (139/32 - 2 ln 2) delta_1, vp60 = (5/48) delta_1):
        # the total c1^(8,1) coefficient is exactly half of the total a60 coefficient, and the VP share used here is
        # exactly half of vp60 (hydrogen: A71 = A50/4 for both self-energy and vacuum polarization; L = -2 ln(Z alpha)).
        ln2 = sp.log(2)
        assert sp.simplify((R(427, 192) - ln2) - (R(139, 32) - 2 * ln2 + R(5, 48)) / 2) == 0
        assert R(5, 96) == R(5, 48) / 2
        ye = y - c81_vp * xL
        w(f"   E: VP share of c1^(8,1) subtracted, c81_VP = (5/96) delta_1 = {c81_vp:+.6f} (judgment, see comment)")
        for name, A in (("E F2  free: 1, x, x^2", np.array([one, xx, x2]).T),
                        ("E F3  free: 1, x, x^2, x^3", np.array([one, xx, x2, x3]).T)):
            cf, sg, chi2 = wls(A, ye, u)
            w(f"   {name:30s} intercept {cf[0]:+.5f} +- {sg[0]:.5f}  chi2 {chi2:6.2f}/{len(x) - A.shape[1]}  "
              + "  ".join(f"{a:+.4f}+-{b:.4f}" for a, b in zip(cf[1:], sg[1:])))
        for name, A in (("E     T_VP fixed; x, x^2", np.array([xx, x2]).T),
                        ("E     T_VP fixed; x, x^2, x^3", np.array([xx, x2, x3]).T)):
            cf, sg, chi2 = wls(A, ye - tvp, u)
            w(f"   {name:30s} intercept {tvp:+.5f} (fixed)  chi2 {chi2:6.2f}/{len(x) - A.shape[1]}  "
              + "  ".join(f"{a:+.4f}+-{b:.4f}" for a, b in zip(cf, sg)))
        # The SE group mirrors this: H1 subtracted all of c1^(8,1) there, so the VP share must be added back.
        rows, _ = se_points(H1, state)
        xs, Ls, ys, us = rows
        assert np.allclose(xs, x)
        for lab, yy in (("SE as H1/RV1 (all of c1^(8,1) in SE)", ys),
                        ("SE with the VP share moved out", ys + c81_vp * xs * Ls)):
            for name, A in (("F2", np.array([one, xx, x2]).T), ("F3", np.array([one, xx, x2, x3]).T)):
                cf, sg, chi2 = wls(A, yy, us)
                w(f"   {lab:38s} {name} intercept {cf[0]:+.5f} +- {sg[0]:.5f}  chi2 {chi2:6.2f}/{len(x) - A.shape[1]}")
    w("Reading (judgment): see NOTES.md section 1.")
    print("\n".join(out))


if __name__ == "__main__":
    main()
