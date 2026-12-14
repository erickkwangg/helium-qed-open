"""H2 run 5: our own J-dependent log terms assembled; c1^(7,1) for 2^3P_0 and 2^3P_2 compared with YPP23 Table 2.

Exploratory (D-003). No physics here: the script reads the committed outputs of
  fs_log_terms.py  (leading order (2/3) A0 per level, exact; the first-order pieces (2/3) A1 - B0/4 - (3/2) C0),
  fs_log_d1.py     (kappa_1: one-body spin-orbit part of the second-order term's first-order coefficient S_D,1),
  fs_log_t3.py     (kappa_SOO and tau: the two-body part T3 of S_D,1),
  c1_71_result.py  (our 2^3P centroid c1^(7,1), run 4),
and forms, per level J, the 1/Z expansion of E7_log / [Z^6 ln (Z alpha)^-2] (arXiv:1001.5116v2 eq. E7log):
  c0(J) = (2/3) A0(J),   c1(J) = (2/3) A1 - B0/4 - (3/2) C0 + (8/3) [kappa_1 <L.S>_J + T3(J)],
  T3(J) = kappa_SOO <L.S>_J - (3/2) tau <sum_ij T^ij {S^i,S^j}/2>_J (J factors printed by fs_log_t3.py).
Comparisons:
  (i) the intervals (0,1), (0,2) against the 1/Z coefficient of fits of that paper's Table tab:E7 (Z = 2..10, a0 fixed
      to the exact Z -> infinity value; fs_log_compare.py's fit; an ESTIMATE whose spread over K = 4..6 terms is shown);
  (ii) YPP23 builds 2^3P_0,2 as centroid + fine-structure corrections (arXiv:2211.17062v1 lines 494-499), so
      c1^(7,1)(P_J) = our centroid c1^(7,1) + [c1(J) - centroid of c1], centroid = sum_J (2J+1) c1(J) / 9, compared with
      Table 2 (checked CSV, S5/S6). Same at leading order for c0.
Uncertainties (ESTIMATES, added linearly): centroid u (c1_71_result.py) + (8/3)(|<L.S>| (u_kappa1 + u_SOO) +
(3/2)|<T.SS>| u_tau) for the level, doubled for the offset from the centroid (conservative), plus Q51_1's share.
"""

import csv
import math
import pathlib
import re

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
CSV = HERE.parents[1] / "allorder-crosscheck" / "data" / "YPP23_table2_malpha7_coefficients.csv"
LS = {0: -2.0, 1: -1.0, 2: 1.0}


def read_terms():
    txt = (HERE / "fs_log_terms_output.txt").read_text()
    lead, known = {}, {}
    for J in (0, 1, 2):
        m = re.search(rf"P_{J}: \(2/3\) A0 = \S+ = (-?[0-9.]+)", txt)
        lead[J] = float(m.group(1))
        m = re.search(rf"P_{J}: \(2/3\)A1 = .*?sum = ([+-][0-9.]+) \+ \(8/3\) D1", txt)
        known[J] = float(m.group(1))
    m = re.search(r"Q51_1 = (-?[0-9.]+) \(u = ([0-9.e+-]+);", txt)
    return lead, known, float(m.group(2))


def read_d1():
    m = re.search(r"kappa_1 \(one-body part of S_D,1 per unit <L.S>_J\) = ([0-9.e+-]+) \(u = ([0-9.e+-]+);",
                  (HERE / "fs_log_d1_output.txt").read_text())
    return float(m.group(1)), float(m.group(2))


def read_t3():
    txt = (HERE / "fs_log_t3_output.txt").read_text()
    m = re.search(r"RESULT kappa_SOO (\S+) (\S+) tau (\S+) (\S+)", txt)
    fac = {}
    for J in (0, 1, 2):
        f = re.search(rf"J = {J}: <L.S> = ([+-][0-9.]+), <sum_ij T\^ij {{S\^i,S\^j}}/2> = ([+-][0-9.]+)", txt)
        assert abs(float(f.group(1)) - LS[J]) < 1e-9
        fac[J] = float(f.group(2))
    return float(m.group(1)), float(m.group(2)), float(m.group(3)), float(m.group(4)), fac


def read_centroid():
    txt = (HERE / "c1_71_result_output.txt").read_text()
    m = re.search(r"2\^3P centroid: known part .*?c1\^\(7,1\) = (-?[0-9.]+) \(u = ([0-9.e+-]+)\)", txt)
    return float(m.group(1)), float(m.group(2))


def published(row, col):
    with open(CSV, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["row"] == row and r["column"] == col:
                return float(r["value"]), float(r["uncertainty"] or 0), r["printed"]
    raise KeyError((row, col))


def table_fits():
    import fs_log_terms as ft  # the hand transcription of Table tab:E7 (same numbers as fs_log_compare.py)
    return {K: {k: ft.fit_a1(ft.LOG[k], ft.LOG_INF_EXACT[k], K) for k in ft.LOG} for K in (4, 5, 6)}


def main():
    print("H2 run 5: J-dependent log terms (eq. E7log) at first order in 1/Z, assembled. Exploratory (D-003); ESTIMATES.")
    lead, known, uq = read_terms()
    k1, uk1 = read_d1()
    ks, uks, tau, utau, fac = read_t3()
    cc, ucc = read_centroid()
    c1, u1 = {}, {}
    for J in (0, 1, 2):
        t3 = ks * LS[J] - 1.5 * tau * fac[J]
        c1[J] = known[J] + 8 / 3 * (k1 * LS[J] + t3)
        u1[J] = 8 / 3 * (abs(LS[J]) * (uk1 + uks) + 1.5 * abs(fac[J]) * utau) + 2 / 3 * abs(LS[J]) * uq / (4 * math.pi)
        print(f"  P_{J}: c0 = {lead[J]:+.7f}; c1 = known {known[J]:+.9f} + (8/3)[kappa_1 <L.S> {k1 * LS[J]:+.9f}"
              f" + T3 {t3:+.9f}] = {c1[J]:+.7f} (u = {u1[J]:.1e})")
    cen1 = sum((2 * J + 1) * c1[J] for J in c1) / 9
    cen0 = sum((2 * J + 1) * lead[J] for J in lead) / 9
    print(f"  J-centroid of c1: {cen1:+.7f} (the J-independent part of the (sigma1.grad)(sigma2.grad) delta term);"
          f" of c0: {cen0:+.1e}")
    print("\n(i) intervals (J, J') = E(P_J) - E(P_J'), 1/Z coefficient: ours against fits of Table tab:E7")
    fits = table_fits()
    for a, b in ((0, 1), (0, 2)):
        ours = c1[a] - c1[b]
        uo = u1[a] + u1[b]
        f = [fits[K][f"{a}{b}"] for K in (4, 5, 6)]
        print(f"  ({a},{b}): ours {ours:+.6f} (u = {uo:.1e}); fits K = 4, 5, 6: {f[0]:+.6f}, {f[1]:+.6f}, {f[2]:+.6f}"
              f" (spread {max(f) - min(f):.1e}); ours - K=6 fit {ours - f[2]:+.1e}")
    print("\n(ii) c^(7,1) for 2^3P_0 and 2^3P_2 = our centroid + our fine-structure offset; YPP23 Table 2 (checked CSV)")
    c0cent = 1.6987354  # s_hr_dl.py exact S0 with run 3's exact values (NOTES 4d; fs_log_compare.py)
    for J, col in ((0, "2^3P_0 E(7,1)/Z^6"), (2, "2^3P_2 E(7,1)/Z^6")):
        off1 = c1[J] - cen1
        uoff = 2 * u1[J]
        val = cc + off1
        u = ucc + uoff
        pv, pu, pr = published("c_1", col)
        print(f"  P_{J}: c1^(7,1) = {cc:.6f} {off1:+.7f} = {val:.6f} (u = {u:.1e}); Table 2 {pr};"
              f" difference {val - pv:+.1e} ({abs(val - pv) / (u + pu):.2f} combined u)")
        p0, _, pr0 = published("c_0", col)
        v0 = c0cent + (lead[J] - cen0)
        print(f"        c0^(7,1) = {c0cent:.7f} {lead[J] - cen0:+.7f} = {v0:.7f}; Table 2 {pr0}; difference {v0 - p0:+.1e}")
    print("  Our 2^3P_0 and 2^3P_2 values now use no published fine-structure number (the run 4 route borrowed them).")


if __name__ == "__main__":
    main()
