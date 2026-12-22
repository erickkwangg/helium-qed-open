#!/usr/bin/env python3
"""W3 run 15 (E_L2): the estimator of rule E2P (el2_p_rule.py) on a case whose answer is known exactly. Every number
is an **estimate** (floats from ball arithmetic); no helium number is used or formed. It is el3_estimator_test.py
(run 7) for the response of E_L2, written and run BEFORE rule E2P was pushed; the rule reads its JSON.

    python helium/w3/el2_estimator_test.py            # writes helium/w3/el2_estimator_test.txt and .json
    python helium/w3/el2_estimator_test.py --lams 0.85 0.9 --stem el2_estimator_test_after
        # added AFTER rule E2P was applied and compared: other lam, written to other files; the rule's files
        # (el2_estimator_test.txt and .json) are not touched by this form

THE CASE. For one electron, k P_L2(k; Z) = Z^4 g(k/Z^2). With lam = 4/Z'^2, the response of a 1s state of charge Z' is
    kP_lam(k) = lam^-2 kP_H(lam k)         (kP_H: He+(1s), el2_tail._kp_h),
with constants A' = lam^-2 A, B' = lam^-5/2 B, C' = lam^-3 C, D' = lam^-3 (D + C ln lam), and
    F_lam(K) = lam^-3 [F_H(lam K) + (C/2) ln^2 lam + D ln lam],
    E_lam    = lam^-3 [E_L2(He+) + (4/3 pi) ((C/2) ln^2 lam + D ln lam)]             (exact).
Treat the charge-Z' ion as "helium" and He+ as the model of its tail, exactly as the rules do for helium:
    rho' = B'/B = lam^-5/2,      E0(K) = (4/3 pi) [F_lam(K) + rho' T_H(K)],
fit the forms of el2_p_pl2.fit on the grids of rule E2P, and compare with E_lam. No weight is missing in this case,
so the exact m of the forms LW and QW is zero and the error shows what the extra parameter costs. This does NOT
prove that helium's remainder has the same shape: helium differs from He+ by the second electron, not by a change
of scale; and the case is a 1s state, not a 2p one. The fitted p of each case is stored, so that a rule can say
whether its row's remainder is of the size tested here.

Also: check C5's fit (el2_rule.c5's seven terms on 24 points in [100, 2000]) applied to kP_lam - rho' kP_H, whose
A, B, C, D differences are known exactly, with all four free and with A alone free (the two fits that rule E2P's
estimates "A7" and "A1" take the missing weight from), and those two estimates themselves.
"""
import json
import math
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_p_pl2  # noqa: E402
import el2_tail  # noqa: E402

PREF = el2_tail.C2PREF
GRIDS = dict(el2_p_pl2.GRIDS, wide=[300, 500, 700, 1000, 1500, 2000, 3000, 5000])
VARIANTS = (("LW", "G9"), ("QW", "G9"), ("LW", "M"), ("LW", "hi"), ("LW", "wide"), ("L", "M"), ("Q", "M"))
LAMS = (1.01, 1.02, 0.98, 1.05)


def exact_e(lam):
    h = el2_tail.hydrogen_constants()
    return lam**-3 * (float(el2_tail.el2_hydrogen()) + PREF * (h["C"] / 2 * math.log(lam) ** 2 + h["D"] * math.log(lam)))


def e0(lam, K, d_a=0.0):
    """E0(K) of the case; d_a: a constant added to the A of the bracket (the estimates A1 and A7)."""
    h = el2_tail.hydrogen_constants()
    f_lam = lam**-3 * (el2_tail.f_hydrogen(float(lam * K)) + h["C"] / 2 * math.log(lam) ** 2 + h["D"] * math.log(lam))
    return PREF * (f_lam - d_a * K + lam**-2.5 * el2_tail.t_hydrogen(float(K)))


def c5(lam, drop_last=False, free=(0, 1, 2, 3)):
    """fit - exact for the free constants among (A, B, C, D), and the fitted k^-3/2 coefficient."""
    h = el2_tail.hydrogen_constants()
    ks = np.geomspace(100, 2000, 24)
    rho = lam**-2.5
    d = np.array([lam**-2 * el2_tail._kp_h(float(lam * k)) - rho * el2_tail._kp_h(float(k)) for k in ks])
    exact = [h["A"] * (lam**-2 - rho), 0.0, h["C"] * (lam**-3 - rho), lam**-3 * (h["D"] + h["C"] * math.log(lam)) - rho * h["D"]]
    basis = [np.ones_like(ks), ks**-0.5, np.log(ks) / ks, 1 / ks]
    tail = [ks**-1.5, np.log(ks) / ks**2, ks**-2.0]
    if drop_last:
        tail = tail[:-1]
    rhs = d - sum(exact[i] * basis[i] for i in range(4) if i not in free)
    M = np.stack([basis[i] for i in free] + tail, axis=1)
    scale = np.max(np.abs(M), axis=0)
    coef, *_ = np.linalg.lstsq(M / scale, rhs, rcond=None)
    coef = coef / scale
    return {"ABCD"[i]: float(coef[n] - exact[i]) for n, i in enumerate(free)}, float(coef[len(free)])


def main(lams=LAMS, stem="el2_estimator_test"):
    L = ["W3 run 15: the estimator of rule E2P and check C5's fit on an exactly known one-electron case (estimates)",
         "lam = 4/Z'^2; 'helium' = the 1s state of charge Z', its tail model = He+(1s) scaled by rho' = lam^-5/2", ""]
    store = {}
    for lam in lams:
        ex = exact_e(lam)
        L.append("lam = %.2f (Z' = %.4f): exact E = %.6f" % (lam, 2 / math.sqrt(lam), ex))
        rec = {"exact": ex}
        for form, grid in VARIANTS:
            Ks = GRIDS[grid]
            E, coef, res = el2_p_pl2.fit(Ks, [e0(lam, K) for K in Ks], form)
            m = coef[4] if form in ("LW", "QW") else None
            L.append("    %-10s E - exact = %+.4f   p = %+.3f   %s largest residual %.1e" % (
                f"{form} on {grid}", E - ex, coef[1], "" if m is None else "m = %+.5f (exact 0)  " % m, max(abs(v) for v in res)))
            rec[f"{form} on {grid} minus exact"] = E - ex
            rec[f"{form} on {grid} p"] = coef[1]
        d7, c7 = c5(lam)
        d6, _ = c5(lam, drop_last=True)
        d1, _ = c5(lam, free=(0,))
        L.append("    check C5's fit, fit - exact: J = 7: A %+.1e, B %+.4f, C %+.4f, D %+.4f (k^-3/2 coefficient %+.1f);  J = 6: D %+.4f;"
                 "  A alone free: A %+.1e" % (d7["A"], d7["B"], d7["C"], d7["D"], c7, d6["D"], d1["A"]))
        for name, d_a in (("A1", d1["A"]), ("A7", d7["A"])):
            Ks = GRIDS["M"]
            E = el2_p_pl2.fit(Ks, [e0(lam, K, d_a) for K in Ks], "L")[0]
            rec[f"{name} minus exact"] = E - ex
            L.append("    %-10s E - exact = %+.4f   (form L on M with A moved by the fit's %+.1e)" % (name, E - ex, d_a))
        rec["c5_joint_fit_minus_exact"] = d7
        seven = [rec[f"{f} on {g} minus exact"] for f, g in VARIANTS[:5]] + [rec["A1 minus exact"], rec["A7 minus exact"]]
        rec["spread of the rule's seven estimates"] = max(seven) - min(seven)
        L.append("    spread of rule E2P's seven estimates (the five with the linear term, A1, A7): %.4f" % rec["spread of the rule's seven estimates"])
        store["%.2f" % lam] = rec
    text = "\n".join(L) + "\n"
    (HERE / f"{stem}.txt").write_text(text)
    (HERE / f"{stem}.json").write_text(json.dumps(store, indent=1) + "\n")
    print(text)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--lams", nargs="*", type=float)
    ap.add_argument("--stem", default="el2_estimator_test")
    a = ap.parse_args()
    if a.lams and a.stem == "el2_estimator_test":
        sys.exit("other lam go to other files: give --stem")
    main(tuple(a.lams) if a.lams else LAMS, a.stem)
