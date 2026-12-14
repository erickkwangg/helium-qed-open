"""H2 run 3: compare E4_1 (breit_first_order.py) with the published 1/Z coefficient of E^(4) (exploratory, D-003).

Source: YP10 = V. A. Yerokhin and K. Pachucki, Phys. Rev. A 81, 022507 (2010), arXiv:1001.0406v1
(helike7.tex, e-print SHA-256 45b3aa18...7365), Table `tab:E4` (lines 1132-1186): "The leading relativistic
corrections E^(4)_inf ... and their 1/Z-expansion coefficients", rows c_0 (line 1166) and c_1 (line 1167).
The caption says c_1 of E^(4)_inf for 1^1S, 2^3S, 2^3P_0 and 2^3P_2 is analytic, from Ref. mohr:85:pra, and was
"evaluated numerically to high accuracy" for the other states (so 2^3P_1). Their E^(4)_inf/Z^4 = c0 + c1/Z + ...
is our Z-scaled E4_0 + E4_1/Z (infinite nuclear mass, atomic units).

These values are an UNCHECKED transcription (typed by hand from the LaTeX; a mechanical reading of the same row
is run when the source file is given with --source). They have not been re-transcribed blind by a checker task.

The 2^3P J-centroid is the (2J+1)-weighted mean (1 P0 + 3 P1 + 5 P2)/9: the trace of <H^(4)> over the M_L, M_S
states of the 3P term, which is what our spin-independent E4 is. Check: the c0 centroid is exactly -55/384.
"""

import argparse
import pathlib
import re

from sympy import Rational as R

HERE = pathlib.Path(__file__).resolve().parent

COLUMNS = ["1^1S", "2^1S", "2^3S", "2^1P_1", "2^3P_0", "2^3P_1", "2^3P_2"]
# hand transcription of YP10 Table tab:E4, rows c_0 and c_1 of E^(4)_inf (only the columns used here)
YP10_C0 = {"2^3S": R(-21, 128), "2^3P_0": R(-21, 128), "2^3P_1": R(-59, 384), "2^3P_2": R(-17, 128)}
YP10_C1 = {"2^3S": 0.07693523, "2^3P_0": 0.21976822, "2^3P_1": 0.13042876, "2^3P_2": 0.04063872}
LAST_DIGIT = 1e-8  # the printed values have 8 decimals


def mechanical_reading(path):
    """Rows c_0 and c_1 of the first coefficient block after \\label{tab:E4}, parsed from the LaTeX source."""
    text = pathlib.Path(path).read_text()
    block = text.split(r"\label{tab:E4}")[1].split(r"\end{table*}")[0]
    rows = {}
    for line in block.splitlines():
        m = re.match(r"\s*\$c_\{([01])\}\$\s*&(.*?)(\\\\)?\s*$", line)
        if m and m.group(1) not in rows:
            cells = [c.replace(r"\,", "").replace("x", "").strip() for c in m.group(2).split("&")]
            rows[m.group(1)] = dict(zip(COLUMNS, cells))
    return rows


def read_ours():
    text = (HERE / "breit_first_order_output.txt").read_text()
    out = {}
    for st in ("3S", "3P"):
        m = re.search(rf"  {st}: E4_1 = (-?\d+\.\d+) \(u = ([\d.e+-]+)\)", text)
        out[st] = (float(m.group(1)), float(m.group(2)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", help="path to YP10's helike7.tex (arXiv:1001.0406v1) for the mechanical reading")
    args = ap.parse_args()
    print("H2 run 3: E4_1 against YP10 (arXiv:1001.0406v1) Table tab:E4, c_1 of E^(4)_inf. Exploratory (D-003).")
    print("YP10 values: unchecked hand transcription (no blind checker yet).")
    if args.source:
        rows = mechanical_reading(args.source)
        for k, col in (("0", YP10_C0), ("1", YP10_C1)):
            for st, v in col.items():
                cell = rows[k][st]
                got = R(*map(int, cell.split("/"))) if "/" in cell else float(cell)
                same = (got == v) if "/" in cell else abs(got - v) < 1e-12
                print(f"  mechanical reading c_{k} {st}: '{cell}'  equal to the hand transcription: {same}")
                assert same, (k, st, cell, v)
    c0_centroid = (YP10_C0["2^3P_0"] + 3 * YP10_C0["2^3P_1"] + 5 * YP10_C0["2^3P_2"]) / 9
    c1_centroid = (YP10_C1["2^3P_0"] + 3 * YP10_C1["2^3P_1"] + 5 * YP10_C1["2^3P_2"]) / 9
    print(f"  2^3P centroid c_0 = {c0_centroid} (our E4_0 = -55/384: {c0_centroid == R(-55, 384)})")
    ours = read_ours()
    pub = {"3S": (YP10_C1["2^3S"], LAST_DIGIT / 2), "3P": (c1_centroid, LAST_DIGIT / 2)}
    for st, label in (("3S", "2^3S"), ("3P", "2^3P centroid")):
        (v, u), (p, up) = ours[st], pub[st]
        print(f"  {label}: ours E4_1 = {v:.10f} (u = {u:.1e});  YP10 c_1 = {p:.10f} (rounding {up:.0e});"
              f"  difference {v - p:+.2e} = {abs(v - p) / u:.2f} u")


if __name__ == "__main__":
    main()
