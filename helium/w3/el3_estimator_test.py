#!/usr/bin/env python3
"""W3 run 7 (E_L3): a test of the estimator of rules E3a and E3b, and of check C5's fit, on a case whose answer is
known exactly. Every number is an **estimate** (floats from ball arithmetic); no helium number is used or formed.

    python helium/w3/el3_estimator_test.py            # writes helium/w3/el3_estimator_test.txt

THE CASE. For one electron, kPt(k; Z) = Z^4 g(k/Z^2). With lam = 4/Z'^2, the response of a 1s state of charge Z' is
    kPt_lam(k) = lam^-2 kPt_H(lam k)         (kPt_H: He+(1s), el3_tail._kpt_h),
with constants A' = lam^-2 A, B' = lam^-5/2 B, C' = lam^-3 C, D' = lam^-3 (D + C ln lam), and
    F_lam(K) = lam^-3 [F_H(lam K) + (C/2) ln^2 lam + D ln lam],
    E_lam    = lam^-3 [E_L3(He+) + (2/3 pi) ((C/2) ln^2 lam + D ln lam)]             (exact).
Treat the charge-Z' ion as "helium" and He+ as the model of its tail, exactly as the rules do for helium:
    rho' = B'/B = lam^-5/2,      E0(K) = (2/3 pi) [F_lam(K) + rho' T_H(K)],
fit rule E2a's forms L and Q on its three grids, and compare with E_lam. The remainder that the fit must find is
known here: its k^-3/2 coefficient is c3' - rho' c3 with c3' = lam^-7/2 c3. For helium the fitted p of form L is
between 9 and 44 on the rows seen so far (p = (4/3 pi) |c3 difference|), which lam near 1.01 to 1.02 mimics in
size. This does NOT prove that helium's remainder has the same shape: it differs from He+ by the second
electron, not by a change of scale. It measures how well the forms extrapolate a remainder of this size and of a
shape that the one-electron expansion in 1/sqrt k produces.

Also: check C5's fit (el3_rule.c5's seven terms on 24 points in [100, 2000]) applied to
kPt_lam - rho' kPt_H, whose A, B, C, D differences are known exactly.

Added for rule E3b (el3_rule_b.py): the forms with a linear term m K/1000 (LW, QW) on that rule's grids. No weight
is missing in this case, so the exact m is zero and the error shows what the extra parameter costs. The numbers
rule E3b reads are written to el3_estimator_test.json.
"""
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_rule  # noqa: E402
import el3_rule_b  # noqa: E402
import el3_tail  # noqa: E402

PREF = el3_tail.C3PREF


def exact_e(lam):
    h = el3_tail.hydrogen_constants()
    return lam**-3 * (float(el3_tail.el3_hydrogen()) + PREF * (h["C"] / 2 * math.log(lam) ** 2 + h["D"] * math.log(lam)))


def e0(lam, K):
    h = el3_tail.hydrogen_constants()
    f_lam = lam**-3 * (el3_tail.f_hydrogen(float(lam * K)) + h["C"] / 2 * math.log(lam) ** 2 + h["D"] * math.log(lam))
    return PREF * (f_lam + lam**-2.5 * el3_tail.t_hydrogen(float(K)))


def fits(lam):
    out = {}
    for grid, form in (("M", "L"), ("M", "Q"), ("lo", "L"), ("hi", "L")):
        Ks = np.array(el3_rule.GRIDS[grid], float)
        y = np.array([e0(lam, K) for K in Ks])
        x = Ks ** -0.5
        M = np.stack([np.ones_like(x), -x, -x**2, -x**2 * np.log(Ks) if form == "L" else -x**3], axis=1)
        coef, *_ = np.linalg.lstsq(M, y, rcond=None)
        out[f"{form} on {grid}"] = (float(coef[0]), float(coef[1]), float(np.max(np.abs(M @ coef - y))))
    return out


def fits_w(lam):
    """Rule E3b's forms (with the linear term) on its grids."""
    out = {}
    for grid, form in (("G9", "LW"), ("G9", "QW"), ("M", "LW"), ("hi", "LW"), ("wide", "LW")):
        Ks = el3_rule_b.GRIDS[grid]
        E, coef, res = el3_rule_b.fit_w(Ks, [e0(lam, K) for K in Ks], form)
        out[f"{form} on {grid}"] = (E, coef[4], max(abs(v) for v in res))
    return out


def c5(lam, drop_last=False):
    h = el3_tail.hydrogen_constants()
    ks = np.geomspace(100, 2000, 24)
    rho = lam**-2.5
    d = np.array([lam**-2 * el3_tail._kpt_h(float(lam * k)) - rho * el3_tail._kpt_h(float(k)) for k in ks])
    exact = [h["A"] * (lam**-2 - rho), 0.0, h["C"] * (lam**-3 - rho), lam**-3 * (h["D"] + h["C"] * math.log(lam)) - rho * h["D"]]
    cols = [np.ones_like(ks), ks**-0.5, np.log(ks) / ks, 1 / ks, ks**-1.5, np.log(ks) / ks**2, ks**-2.0]
    if drop_last:
        cols = cols[:-1]
    M = np.stack(cols, axis=1)
    scale = np.max(np.abs(M), axis=0)
    coef, *_ = np.linalg.lstsq(M / scale, d, rcond=None)
    coef = coef / scale
    return [float(coef[i] - exact[i]) for i in range(4)], float(coef[4])


def main():
    L = ["W3 run 7: the estimator of rules E3a/E3b and check C5's fit on an exactly known one-electron case (estimates)",
         "lam = 4/Z'^2; 'helium' = the 1s state of charge Z', its tail model = He+(1s) scaled by rho' = lam^-5/2", ""]
    store = {}
    for lam in (1.01, 1.02, 0.98, 1.05):
        ex = exact_e(lam)
        f = fits(lam)
        vals = [v[0] for v in f.values()]
        L.append("lam = %.2f (Z' = %.4f): exact E = %.6f" % (lam, 2 / math.sqrt(lam), ex))
        for k, (e, p, res) in f.items():
            L.append("    %-8s E = %.6f   E - exact = %+.4f   p = %+.3f   largest residual %.1e" % (k, e, e - ex, p, res))
        L.append("    spread of the four variants %.4f; est (L on M) - exact = %+.4f; E0(K) - exact at K = 200, 1000, 2000: %s"
                 % (max(vals) - min(vals), f["L on M"][0] - ex, ", ".join("%+.4f" % (e0(lam, K) - ex) for K in (200, 1000, 2000))))
        d7, c7 = c5(lam)
        d6, c6 = c5(lam, drop_last=True)
        L.append("    check C5's fit, fit - exact: J = 7: A %+.1e, B %+.4f, C %+.4f, D %+.4f (k^-3/2 coefficient %+.1f);  J = 6: D %+.4f"
                 % (*d7, c7, d6[3]))
        fw = fits_w(lam)
        for k, (e, m, res) in fw.items():
            L.append("    with the linear term: %-10s E - exact = %+.4f   m = %+.5f (exact 0)   largest residual %.1e" % (k, e - ex, m, res))
        wv = [v[0] for v in fw.values()]
        L.append("    with the linear term: spread of the five variants %.4f" % (max(wv) - min(wv)))
        store["%.2f" % lam] = {"exact": ex, "L on M minus exact": f["L on M"][0] - ex, "LW on G9 minus exact": fw["LW on G9"][0] - ex,
                               "W variants minus exact": {k: v[0] - ex for k, v in fw.items()},
                               "c5_joint_fit_minus_exact_ABCD": d7, "c5_six_terms_D": d6[3], "c5_k32_coefficient": c7}
    text = "\n".join(L) + "\n"
    print(text)
    (HERE / "el3_estimator_test.txt").write_text(text)
    (HERE / "el3_estimator_test.json").write_text(json.dumps(store, indent=1) + "\n")


if __name__ == "__main__":
    main()
