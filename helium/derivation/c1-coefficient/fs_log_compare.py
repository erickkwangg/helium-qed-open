"""H2 run 4: 2^3P_0 and 2^3P_2 = our centroid + the published J-dependent log terms (exploratory, D-003).

YPP23 (arXiv:2211.17062v1, lines 494-499) obtains its 2^3P_0,2 values by adding "the corresponding corrections to the
fine structure from Ref. pachucki:10:hefs" to the centroid. That reference is Pachucki & Yerokhin, PRL 104, 070403
(2010), arXiv:1001.5116v2 (main.tex): Table `tab:E7` (lines 167-215) lists E^(7)_log / [Z^6 ln (Z alpha)^-2] for the
intervals (J, J') = (0,1), (0,2) at Z = 2..10 and its exact Z -> infinity value; eq. `E7log` (lines 240-253) is the
operator formula. Interval (J, J') = E(P_J) - E(P_J') (judgment from the table caption "2^3P_J - 2^3P_J'").

Levels relative to the centroid E_c = (E_0 + 3 E_1 + 5 E_2)/9, with v01 = E_0 - E_1, v02 = E_0 - E_2, v12 = v02 - v01:
  E_0 - E_c = (3 v01 + 5 v02)/9,   E_2 - E_c = -(v02 + 3 v12)/9.
Leading order: c0(P_J) = our exact centroid c0 (s_hr_dl.py with run 3's exact values) + the exact Z -> inf values;
compared with YPP23 Table 2 (checked CSV). First order: c1(P_J) = our centroid c1 (c1_71_result.py) + a1(J), where
a1 is the 1/Z coefficient of a fit of the PRL table, y(Z) = a0 + a1/Z + ... + a_K/Z^K with a0 fixed to the exact value
(an ESTIMATE: the spread over K = 3..6 terms is printed). This is not our computation of the J-dependent terms; it uses
published numbers (an unchecked hand transcription, confirmed by a mechanical reading of the LaTeX rows when --source
is given), so it is a consistency check of our centroid against Table 2's 2^3P_0 and 2^3P_2, conditional on that input.
"""

import argparse
import csv
import pathlib
import re

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
CSV = HERE.parents[1] / "allorder-crosscheck" / "data" / "YPP23_table2_malpha7_coefficients.csv"

# hand transcription, arXiv:1001.5116v2 main.tex Table tab:E7, column E^(7)_log/[Z^6 ln (Z alpha)^-2]
ZS = list(range(2, 11))
LOG = {
    "01": [0.0011053, -0.0011490, -0.0018464, -0.0018362, -0.0015932, -0.0012877, -0.0009806, -0.0006931, -0.0004315],
    "02": [0.0010256, -0.0023658, -0.0029478, -0.0024164, -0.0015874, -0.0007315, 0.0000661, 0.0007834, 0.0014207],
}
LOG_INF_EXACT = {"01": 0.003316, "02": 0.009947}
CENTROID_C0 = 1.6987354  # 1.067641887 + (2/(3 pi)) * 571/192 (s_hr_lo.py known part; s_hr_dl.py S0), printed by NOTES 4d


def mechanical(source):
    """Read the same column from the LaTeX rows (second number after Z; the 'x' marks the decimal alignment)."""
    txt = pathlib.Path(source).read_text()
    out, cur = {}, None
    for line in txt.splitlines():
        m = re.match(r"\((\d),(\d)\)\s*$", line.strip())
        if m:
            cur = m.group(1) + m.group(2)
            out[cur] = {}
            continue
        if cur is None:
            continue
        m = re.match(r"\s*&\s*(\d+)\s*&(.*)\\\\", line)
        if m:
            cols = [c.strip() for c in m.group(2).split("&")]
            num = cols[1].replace("x", "").replace("\\,", "").replace(" ", "")
            out[cur][int(m.group(1))] = float(num)
        if "end{tabular}" in line:
            break
    return out


def ypp23_c(row, col):
    with open(CSV, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["row"] == row and r["column"] == col:
                return float(r["value"]), float(r["uncertainty"] or 0)
    raise KeyError((row, col))


def fit_a1(y, a0, K):
    Z = np.array(ZS, float)
    A = np.array([[1 / z**k for k in range(1, K + 1)] for z in Z])
    coef, *_ = np.linalg.lstsq(A, np.array(y) - a0, rcond=None)
    return coef[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", help="path to arXiv:1001.5116v2 main.tex for the mechanical reading")
    args = ap.parse_args()
    print("H2 run 4: 2^3P_0, 2^3P_2 = our centroid + PRL 104, 070403 (arXiv:1001.5116v2) log terms. Exploratory (D-003).")
    if args.source:
        mech = mechanical(args.source)
        same = all(abs(mech[k][z] - LOG[k][i]) < 1e-12 for k in LOG for i, z in enumerate(ZS))
        print(f"  mechanical reading of Table tab:E7 agrees with the hand transcription: {same}")
    v = {k: LOG_INF_EXACT[k] for k in LOG}
    d0 = {0: (3 * v["01"] + 5 * v["02"]) / 9, 2: -(v["02"] + 3 * (v["02"] - v["01"])) / 9}
    print("  leading order: c0(P_J) = our exact centroid c0 + exact Z -> inf fine-structure log terms")
    for J, col in ((0, "2^3P_0 E(7,1)/Z^6"), (2, "2^3P_2 E(7,1)/Z^6")):
        pub, _ = ypp23_c("c_0", col)
        print(f"    P_{J}: {CENTROID_C0:.7f} + {d0[J]:+.7f} = {CENTROID_C0 + d0[J]:.7f}; YPP23 Table 2 {pub:.6f};"
              f" difference {CENTROID_C0 + d0[J] - pub:+.1e} (printed values have 6-7 digits)")
    c1c = float(re.search(r"2\^3P centroid: known part .*?c1\^\(7,1\) = (-?[0-9.]+)",
                          (HERE / "c1_71_result_output.txt").read_text()).group(1))
    print(f"  first order: our centroid c1^(7,1) = {c1c:.6f} (c1_71_result.py) + a1 from fits of the PRL table")
    for K in (3, 4, 5, 6):
        a1 = {k: fit_a1(LOG[k], LOG_INF_EXACT[k], K) for k in LOG}
        d1 = {0: (3 * a1["01"] + 5 * a1["02"]) / 9, 2: -(a1["02"] + 3 * (a1["02"] - a1["01"])) / 9}
        parts = []
        for J, col in ((0, "2^3P_0 E(7,1)/Z^6"), (2, "2^3P_2 E(7,1)/Z^6")):
            pub, upub = ypp23_c("c_1", col)
            parts.append(f"P_{J}: {c1c + d1[J]:.5f} (Table 2 {pub:.5f}({upub * 1e5:.0f}); diff {c1c + d1[J] - pub:+.5f})")
        print(f"    K = {K} terms: " + "; ".join(parts))


if __name__ == "__main__":
    main()
