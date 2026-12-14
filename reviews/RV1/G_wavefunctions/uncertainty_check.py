#!/usr/bin/env python3
"""RV1 area G: H3's uncertainty estimates against the preregistered rule.

PREREGISTRATION.md section 2: "Estimated: from convergence with basis size. u is twice the change
between the two largest bases, or the spread between extrapolation methods if that is larger."
Agree: |ours - reference| <= U = u(ours) + u(reference).
H3 (assemble_h3.basis_uncertainty) uses instead: geometric tail d2*q/(1-q) if q=d2/d1<0.8 (never
below d2), else 3*d2.  This script recomputes both from the project's results JSON (read as data)
and applies the Agree test against PYP21 Table 4 with u(reference) = 1e-6 (PYP21, main.tex lines
669-670: "The numerical uncertainties for Q_i's are smaller than the last digit shown") plus the
half-unit rounding 0.5e-6 of a 6-decimal print.  All numbers are estimates.
"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
H3 = os.path.join(HERE, "..", "..", "..", "helium", "checks", "h3")
T4 = {"2^3S": {"Q1": 16.592071, "Q3": 4.648724, "Q6T": 0.028099, "Q7": 0.268198, "Q9": 0.038861, "Q10": 0.026567,
               "Q18": 0.011331, "Q25": 0.062031, "Q52": 8.125982, "Q53": 1.154664, "Q54": 0.015481, "Q55": 0.017580,
               "Q58": 0.026515, "Q59": 0.051914, "Q60": 0.072885, "Q61": 0.211990, "Q62": -0.017688, "Q63": -0.045609},
      "2^3P": {"Q1": 15.819309, "Q3": 4.349766, "Q6T": 0.077524, "Q7": 0.266641, "Q9": 0.047927, "Q10": 0.043348,
               "Q18": 0.030284, "Q25": -0.060473, "Q52": 7.514290, "Q53": 1.133242, "Q54": 0.009473, "Q55": 0.027240,
               "Q58": 0.038795, "Q59": 0.069729, "Q60": 0.093877, "Q61": 0.226284, "Q62": -0.051696, "Q63": -0.045395}}
EXACT = ("Q1", "Q3", "Q52", "Q6T", "Q7", "Q53")
UREF = 1.5e-6


def proj_u(v):
    d2 = abs(v[-1] - v[-2]); d1 = abs(v[-2] - v[-3])
    if d1 > 0 and d2 / d1 < 0.8:
        q = d2 / d1
        return max(d2, d2 * q / (1 - q))
    return 3 * d2


for st, fn in (("2^3S", "results_23S.json"), ("2^3P", "results_23P.json")):
    d = json.load(open(os.path.join(H3, fn)))
    runs = d["runs"]
    print("== %s  (Omega = %s)" % (st, [r["omega"] for r in runs]))
    print("%-4s %16s %10s %10s %6s %10s %10s %11s %s" % ("op", "value(last)", "d1", "d2(last)", "q", "u_H3", "u_prereg", "ours-T4", "Agree? H3-u / prereg-u"))
    for op in T4[st]:
        src = "exact" if op in EXACT else "quadrature"
        v = [float(r[src][op]) for r in runs]
        d2 = abs(v[-1] - v[-2]); d1 = abs(v[-2] - v[-3])
        q = d2 / d1 if d1 > 0 else float("nan")
        uh, up = proj_u(v), 2 * d2
        diff = v[-1] - T4[st][op]
        a1 = abs(diff) <= uh + UREF
        a2 = abs(diff) <= up + UREF
        flag = "" if uh >= up else "  u_H3 < 2*d2"
        print("%-4s %16.10f %10.1e %10.1e %6.2f %10.1e %10.1e %+11.2e %s / %s%s" % (op, v[-1], d1, d2, q, uh, up, diff, "yes" if a1 else "NO", "yes" if a2 else "NO", flag))
    print()
