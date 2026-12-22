#!/usr/bin/env python3
"""W3 run 10 (E_L1): the estimator planned for E_L1 of helium, on a case whose answer is known exactly, BEFORE any
helium row of E_L1 exists. Every number is an **estimate** (floats from ball arithmetic); no helium number is
used or formed, and nothing is compared with a published number. This is el3_estimator_test.py for the first part.

    python helium/w3/el1_estimator_test.py            # writes helium/w3/el1_estimator_test.txt and .json

THE CASE. For one electron k P_L1(k; Z) = Z^4 g(k/Z^2) (A_1 = -2 Z^4, B_1 = sqrt 2 Z^5, C_1 = Z^6). With
lam = 4/Z'^2, the response of a 1s state of charge Z' is
    kP_lam(k) = lam^-2 kP_H(lam k)                  (kP_H: He+(1s), el1_tail.kp_h),
with constants A' = lam^-2 A, B' = lam^-5/2 B, C' = lam^-3 C, D' = lam^-3 (D + C ln lam), and
    F_lam(K) = lam^-3 [F_H(lam K) + (C/2) ln^2 lam + D ln lam],
    E_lam    = lam^-3 [E_L1(He+) + (2/3 pi) ((C/2) ln^2 lam + D ln lam)]             (exact).
Treat the charge-Z' ion as "helium" and He+ as the model of its tail, as the rules for E_L2 and E_L3 do:
    rho' = B'/B = lam^-5/2,      E0(K) = (2/3 pi) [F_lam(K) + rho' T_H(K)],
fit the forms of rules E2a (L, Q) and E3b (LW, QW, with the linear term m K/1000) on their grids, and compare
with E_lam. This does NOT prove that helium's remainder has the same shape: it differs from He+ by the second
electron, not by a change of scale. It measures how well the forms extrapolate a remainder of the shape that the
one-electron expansion in 1/sqrt k produces, and what the linear term costs when no weight is missing (exact
m = 0). Also E0(K) - exact at single K: how much the fit has to find.
"""
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el1_tail  # noqa: E402

PREF = el1_tail.PREF
# the grids of rules E2a/E3a ("M", "lo", "hi") and E3b ("G9", "wide"), typed again so that this file imports no rule
GRIDS = {"M": [200, 300, 500, 700, 1000, 1500, 2000], "lo": [150, 200, 300, 500, 700, 1000, 1500],
         "hi": [300, 500, 700, 1000, 1500, 2000, 3000], "G9": [150, 200, 300, 500, 700, 1000, 1500, 2000, 3000],
         "low9": [30, 50, 70, 100, 150, 200, 300, 500, 700]}


def exact_e(lam):
    h = el1_tail.hydrogen_constants()
    return lam**-3 * (el1_tail.el1_hydrogen() + PREF * (h["C"] / 2 * math.log(lam) ** 2 + h["D"] * math.log(lam)))


def e0(lam, K):
    h = el1_tail.hydrogen_constants()
    f_lam = lam**-3 * (el1_tail.f_hydrogen(float(lam * K)) + h["C"] / 2 * math.log(lam) ** 2 + h["D"] * math.log(lam))
    return PREF * (f_lam + lam**-2.5 * el1_tail.t_hydrogen(float(K)))


def fit(Ks, y, form):
    """Least squares with equal weights. L: E - p x - x^2 (q + s ln K); Q: E - p x - q x^2 - r x^3 (x = K^-1/2);
    P: E - x (p + t ln K) - q x^2; N: E - x (p + t ln K) - x^2 (q + s ln K) (the two forms with a term x ln K,
    added after the first run of this test, see the text file); a final W adds m K/1000.
    Returns (E, p, m or None, largest residual)."""
    Ks, y = np.asarray(Ks, float), np.asarray(y, float)
    x = Ks ** -0.5
    cols = [np.ones_like(x), -x, -x**2]
    if form[0] in "LN":
        cols.append(-x**2 * np.log(Ks))
    if form[0] == "Q":
        cols.append(-x**3)
    if form.endswith("W"):
        cols.append(Ks / 1000.0)
    if form[0] in "PN":
        cols.append(-x * np.log(Ks))
    M = np.stack(cols, axis=1)
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    m = float(coef[len(cols) - 1 - (form[0] in "PN")]) if form.endswith("W") else None
    return float(coef[0]), float(coef[1]), m, float(np.max(np.abs(M @ coef - y)))


VARIANTS = (("M", "L"), ("M", "Q"), ("lo", "L"), ("hi", "L"), ("G9", "LW"), ("G9", "QW"), ("M", "LW"), ("hi", "LW"),
            ("low9", "L"), ("low9", "LW"),
            ("G9", "P"), ("G9", "N"), ("G9", "PW"), ("M", "P"), ("hi", "P"), ("low9", "P"), ("low9", "N"))


def main():
    L = ["W3 run 10: the estimator planned for E_L1 on an exactly known one-electron case (estimates; no helium number)",
         "lam = 4/Z'^2; 'helium' = the 1s state of charge Z', its tail model = He+(1s) scaled by rho' = lam^-5/2", ""]
    store = {}
    for lam in (1.01, 1.02, 0.98, 1.05):
        ex = exact_e(lam)
        L.append("lam = %.2f (Z' = %.4f): exact E = %.6f;  E0(K) - exact at K = 30, 100, 300, 1000, 3000: %s"
                 % (lam, 2 / math.sqrt(lam), ex, ", ".join("%+.5f" % (e0(lam, K) - ex) for K in (30, 100, 300, 1000, 3000))))
        res = {}
        for grid, form in VARIANTS:
            E, p, m, r = fit(GRIDS[grid], [e0(lam, K) for K in GRIDS[grid]], form)
            res[f"{form} on {grid}"] = E - ex
            L.append("    %-10s E - exact = %+.6f   p = %+.4f   %s   largest residual %.1e"
                     % (f"{form} on {grid}", E - ex, p, ("m = %+.6f (exact 0)" % m) if m is not None else " " * 22, r))
        vals = list(res.values())
        L.append("    the first ten variants (no term x ln K): spread %.6f; largest |E - exact| %.6f"
                 % (max(vals[:10]) - min(vals[:10]), max(abs(v) for v in vals[:10])))
        L.append("    the seven variants with a term x ln K:      spread %.6f; largest |E - exact| %.6f"
                 % (max(vals[10:]) - min(vals[10:]), max(abs(v) for v in vals[10:])))
        store["%.2f" % lam] = {"exact": ex, "variants minus exact": res,
                               "E0 minus exact": {str(K): e0(lam, K) - ex for K in (30, 100, 300, 1000, 3000)}}
    text = "\n".join(L) + "\n"
    print(text)
    (HERE / "el1_estimator_test.txt").write_text(text)
    (HERE / "el1_estimator_test.json").write_text(json.dumps(store, indent=1) + "\n")


def weights(Ks, form):
    """The fitted E is linear in the data, E = sum_i w_i y_i. The weights w_i, from `fit` itself on unit vectors."""
    n = len(Ks)
    return np.array([fit(Ks, np.eye(n)[i], form)[0] for i in range(n)])


WEIGHT_VARIANTS = (("M", "L"), ("M", "Q"), ("hi", "L"), ("M", "P"), ("hi", "P"), ("G9", "P"), ("G10", "P"), ("G9", "N"),
                   ("M", "LW"), ("hi", "LW"), ("G9", "LW"), ("G10", "LW"), ("G9", "QW"),
                   ("M", "PW"), ("hi", "PW"), ("G9", "PW"), ("G10", "PW"), ("G9", "NW"))


def weights_table():
    """How each variant carries errors of its input into E (added at the end of run 10; no helium number).
    sum |w| bounds the effect of errors of unit size at every K (noise of the rows); the other columns are the
    shift of E when the data contain a term of that shape with unit coefficient: K/1000 is what a slope left in
    k P_L1 by the basis does (the basis's own A_1 is not the exact A_1), ln K what an error of D_1 does, and
    x ln K the shape the forms L and Q do not have."""
    grids = dict(GRIDS)
    grids["G10"] = [100] + GRIDS["G9"]
    L = ["W3 run 10: the weights of the fits of el1_estimator_test.py (E = sum_i w_i E0(K_i); no helium number)",
         "grids: " + "; ".join("%s = %s" % (g, grids[g]) for g in ("M", "hi", "G9", "G10")), "",
         "%-11s %9s %14s %12s %14s" % ("variant", "sum |w|", "from K/1000", "from ln K", "from x ln K")]
    out = {}
    for grid, form in WEIGHT_VARIANTS:
        Ks = np.array(grids[grid], float)
        w = weights(Ks, form)
        row = (float(np.sum(np.abs(w))), float(w @ (Ks / 1000)), float(w @ np.log(Ks)), float(w @ (Ks**-0.5 * np.log(Ks))))
        out[f"{form} on {grid}"] = row
        L.append("%-11s %9.1f %+14.4f %+12.4f %+14.4f" % ((f"{form} on {grid}",) + row))
    text = "\n".join(L) + "\n"
    print(text)
    (HERE / "el1_fit_weights.txt").write_text(text)
    return out


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "weights":
        weights_table()
    else:
        main()
