#!/usr/bin/env python3
"""W3 run 23 (E_L3 of 2^3P): the estimator of rule E3P (el3_p_rule.py) on a case whose answer is known exactly.
Every number is an **estimate** (floats from ball arithmetic); no helium number is used or formed. It is
el3_estimator_test.py (run 7) and el2_estimator_test.py (run 15) again, for the response of E_L3 and for
remainders of the SIZE that a 2^3P row is expected to have, written and run BEFORE rule E3P was pushed; the rule
reads its JSON.

    python helium/w3/el3_p_estimator_test.py            # writes helium/w3/el3_p_estimator_test.txt and .json

THE CASE (el3_estimator_test.py's). For one electron, kPt(k; Z) = Z^4 g(k/Z^2). With lam = 4/Z'^2, the response
of a 1s state of charge Z' is kPt_lam(k) = lam^-2 kPt_H(lam k) (kPt_H: He+(1s), el3_tail._kpt_h), and
    E_lam = lam^-3 [E_L3(He+) + (2/3 pi) ((C/2) ln^2 lam + D ln lam)]             (exact).
Treat the charge-Z' ion as "helium" and He+ as the model of its tail, exactly as the rule does for helium:
    rho' = lam^-5/2,      E0(K) = (2/3 pi) [F_lam(K) + rho' T_H(K)],
fit the rule's forms on the rule's grids, and compare with E_lam. No weight is missing in this case, so the exact
m of the forms LW and QW is zero and the error shows what the extra parameter costs.

WHY THESE lam (run 15's lesson, NOTES.md 23e (i)). Rule E2P took this term from cases whose fitted p was ten times
smaller than its row's, and so understated it sixfold. Here the cases run from |p| of about 2 to about 38, the
fitted p of each is stored, and the rule scales the error with the p of its own row (el3_p_rule.py, term (t)):
the error of form LW on G9 is very nearly proportional to p (`error_per_unit_p` below; printed for every case).
What a 2^3P row will show is not known: no E0(K) of a 2^3P row has been formed. Run 18's pointwise look
(NOTES.md 26h) suggests a k^-3/2 coefficient within about 1 of the scaled He+ one, which would be |p| below 1.

This does NOT prove that helium's remainder has the same shape: helium differs from He+ by the second electron,
not by a change of scale; and the case is a 1s state, not a 2p one.
"""
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_p_pl2  # noqa: E402
import el3_estimator_test as case  # noqa: E402   (exact_e, e0: the case itself, written in run 7)

GRIDS = dict(el2_p_pl2.GRIDS, wide=[300, 500, 700, 1000, 1500, 2000, 3000, 5000])
VARIANTS = (("LW", "G9"), ("QW", "G9"), ("LW", "M"), ("LW", "hi"), ("LW", "wide"))
REPORTED = (("L", "M"), ("Q", "M"))                    # without the linear term: reported, never read by the rule
LAMS = ("0.98", "0.99", "0.995", "0.999", "1.001", "1.005", "1.01", "1.02")


def record(lam):
    ex = case.exact_e(lam)
    rec = {"exact": ex}
    for form, grid in VARIANTS + REPORTED:
        Ks = GRIDS[grid]
        E, coef, res = el2_p_pl2.fit(Ks, [case.e0(lam, K) for K in Ks], form)
        rec[f"{form} on {grid} minus exact"] = E - ex
        rec[f"{form} on {grid} p"] = coef[1]
        rec[f"{form} on {grid} largest residual"] = max(abs(v) for v in res)
        if form in ("LW", "QW"):
            rec[f"{form} on {grid} m"] = coef[4]
    five = [rec[f"{f} on {g} minus exact"] for f, g in VARIANTS]
    rec["spread of the rule's five estimates"] = max(five) - min(five)
    rec["error_per_unit_p"] = rec["LW on G9 minus exact"] / rec["LW on G9 p"]
    rec["spread_per_unit_p"] = rec["spread of the rule's five estimates"] / abs(rec["LW on G9 p"])
    return rec


def main():
    L = ["W3 run 23: the estimator of rule E3P on an exactly known one-electron case (estimates; no helium number)",
         "lam = 4/Z'^2; 'helium' = the 1s state of charge Z', its tail model = He+(1s) scaled by rho' = lam^-5/2", ""]
    store = {}
    for text in LAMS:
        lam = float(text)
        rec = record(lam)
        L.append("lam = %s (Z' = %.5f): exact E = %.6f" % (text, 2 / math.sqrt(lam), rec["exact"]))
        for form, grid in VARIANTS + REPORTED:
            key = f"{form} on {grid}"
            m = rec.get(f"{key} m")
            L.append("    %-10s E - exact = %+.5f   p = %+.3f   %s largest residual %.1e%s" % (
                key, rec[f"{key} minus exact"], rec[f"{key} p"], "" if m is None else "m = %+.6f (exact 0)  " % m,
                rec[f"{key} largest residual"], "" if (form, grid) in VARIANTS else "   (reported; not read by the rule)"))
        L.append("    spread of the rule's five estimates %.5f; LW on G9: error per unit of p %+.3e; spread per unit of |p| %.3e"
                 % (rec["spread of the rule's five estimates"], rec["error_per_unit_p"], rec["spread_per_unit_p"]))
        store[text] = rec
    kappa = max(abs(r["error_per_unit_p"]) for r in store.values())
    L += ["", "largest |error of LW on G9| per unit of |p| over the cases: %.3e" % kappa]
    text = "\n".join(L) + "\n"
    (HERE / "el3_p_estimator_test.txt").write_text(text)
    (HERE / "el3_p_estimator_test.json").write_text(json.dumps(store, indent=1) + "\n")
    print(text)


if __name__ == "__main__":
    main()
