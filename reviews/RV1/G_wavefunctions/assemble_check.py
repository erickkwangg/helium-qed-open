#!/usr/bin/env python3
"""RV1 area G: reviewer's own assembly of E_exch (PYP21, arXiv:2103.01037v2, main.tex).

Formula transcribed by the reviewer from main.tex lines 245-258 (first order) and 272-275
(second-order part); Table 4 values from lines 754-832; second-order sums from Table 2 (line 501,
-0.030546) and Table 3 (line 548, 0.000059(2)); Table 5 from line 851.  1/alpha from line 865.
The project's values are read (as data) from helium/checks/h3/assemble_h3.json.
All numbers are estimates (double precision; inputs are 6-decimal table values or variational).
"""
import json, math, os
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
PROJ = os.path.join(HERE, "..", "..", "..", "helium", "checks", "h3", "assemble_h3.json")
ALPHA_INV = 137.035999206
Z = 2
LN = math.log(ALPHA_INV ** 2 / 2)        # ln(alpha^-2 / 2)
L2 = math.log(2)

# reviewer's transcription of Table 4 (2^3S, 2^3P)
T4 = {
    "Q3": (4.648724, 4.349766), "Q6T": (0.028099, 0.077524), "Q7": (0.268198, 0.266641),
    "Q9": (0.038861, 0.047927), "Q10": (0.026567, 0.043348), "Q18": (0.011331, 0.030284),
    "Q25": (0.062031, -0.060473), "Q52": (8.125982, 7.514290), "Q53": (1.154664, 1.133242),
    "Q54": (0.015481, 0.009473), "Q55": (0.017580, 0.027240), "Q58": (0.026515, 0.038795),
    "Q59": (0.051914, 0.069729), "Q60": (0.072885, 0.093877), "Q61": (0.211990, 0.226284),
    "Q62": (-0.017688, -0.051696), "Q63": (-0.045609, -0.045395),
}
SEX = (-0.030546, 0.000059)      # sum' <H5exch|n><n|H_R>/(E0-En), Tables 2 and 3
TABLE5 = (-10.639, -9.950)


def first_order_coeffs():
    """Coefficient of each Q in E_exch (first-order part), in alpha^7 m."""
    c = {
        "Q3": Z * (LN * (-22 / 45) + (-772 / 675 + 22 / 45 * L2)),
        "Q6T": LN * (-19 / 90) + (7937 / 2700 - 9 / 10 * L2),
        "Q10": LN * (-4 / 15) + (-617 / 1800 - 8 / 15 * L2),
        "Q18": Z * (LN * (2 / 15) + (841 / 1800 + 2 / 3 * L2)),
        "Q62": Z * (LN * (-1 / 15) + (14 / 225 + 1 / 15 * L2)),
        "Q25": 31 / 240, "Q52": Z * 44 / 45, "Q54": 8 / 15, "Q55": -33 / 10, "Q58": -Z * 4 / 15,
        "Q60": -7 / 10, "Q61": 7 / 24, "Q63": Z * 2 / 15,
    }
    return {k: v / math.pi for k, v in c.items()}


def e_exch(Q, sex):
    c = first_order_coeffs()
    first = sum(c[k] * Q[k] for k in c)
    sec = 2 * sex + 7 / (6 * math.pi) * (Q["Q9"] * (Z * Q["Q53"] - Q["Q7"]) + Q["Q10"] - Z * Q["Q59"])
    return first, sec, first + sec


def main():
    proj = json.load(open(PROJ))
    c = first_order_coeffs()
    print("coefficients (alpha^7 m per unit of Q):")
    for k, v in c.items():
        print("   %-4s % .10f" % (k, v))
    print("   Q63 coefficient 2Z/(15 pi) = %.8f" % c["Q63"])
    for idx, st in enumerate(("2^3S", "2^3P")):
        Qt = {k: v[idx] for k, v in T4.items()}
        Qp = {k: proj[st]["operators"][k]["ours"] for k in T4}
        f_t, s_t, e_t = e_exch(Qt, SEX[idx])
        f_p, s_p, e_p = e_exch(Qp, SEX[idx])
        print("\n%s" % st)
        print("   Table 4 values:   first %.6f  sec %.6f  E_exch %.6f" % (f_t, s_t, e_t))
        print("   project values:   first %.6f  sec %.6f  E_exch %.6f   (project prints %.6f)" %
              (f_p, s_p, e_p, proj[st]["E_exch_ours"]))
        print("   PYP21 Table 5:    %.3f" % TABLE5[idx])
        print("   Table-4 assembly - Table 5 = %+.6f ;  project - Table 5 = %+.6f ; project - Table-4 assembly = %+.6f" %
              (e_t - TABLE5[idx], e_p - TABLE5[idx], e_p - e_t))
        dq = Qp["Q63"] - Qt["Q63"]
        print("   Q63: project - Table 4 = %+.6f  -> effect %+.6f alpha^7 m" % (dq, c["Q63"] * dq))
        print("   part of E_exch NOT recomputed by the project (2 x S_EX from PYP21): %+.6f = %.2f%% of E_exch" %
              (2 * SEX[idx], 100 * 2 * SEX[idx] / e_p))
        big = sorted(((abs(c[k] * Qp[k]), k, c[k] * Qp[k]) for k in c), reverse=True)
        print("   largest terms: " + ", ".join("%s %+.4f" % (k, v) for _, k, v in big[:6]))
        # which Q63 would make the printed formula + Table 4 hit Table 5 exactly?
        need = Qt["Q63"] + (TABLE5[idx] - e_t) / c["Q63"]
        print("   Q63 that would reproduce Table 5's central value with all other Table 4 entries: %.4f (+-%.4f for +-0.0005)" %
              (need, 0.0005 / c["Q63"]))
    # hybrid: reviewer's own 2^3S values (indep_hyl.py Omega=11, indep_q63.py Omega=10) for the operators I computed
    mine = {"Q3": 4.64872424720763, "Q52": 8.12598291777407, "Q7": 0.268197855066967, "Q53": 1.1546641518171,
            "Q9": 0.038861499414, "Q10": 0.026566995338, "Q18": 0.011331052317, "Q58": 0.026515544961,
            "Q62": -0.017687820842, "Q63": -0.034594377796}
    Qh = {k: v[0] for k, v in T4.items()}
    Qh.update(mine)
    f_h, s_h, e_h = e_exch(Qh, SEX[0])
    print("\n2^3S hybrid: reviewer's own Q3,Q52,Q7,Q53,Q9,Q10,Q18,Q58,Q62,Q63; Table 4 for Q6T,Q25,Q54,Q55,Q59,Q60,Q61; S_EX from Table 2")
    print("   first %.6f  sec %.6f  E_exch %.6f" % (f_h, s_h, e_h))
    cs = {k: c[k] * mine[k] for k in mine if k in c}
    print("   reviewer's own share of the first-order sum: %.6f of %.6f" % (sum(cs.values()), f_h))


if __name__ == "__main__":
    main()
