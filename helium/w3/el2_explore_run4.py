#!/usr/bin/env python3
"""W3 run 4, AFTER rule E2b was applied and compared: exploratory tables on the stored rows of el2_pl2.py.
Every number is an **estimate**. Nothing here is a rule, a value of E_L2 or a comparison that counts; these
tables change neither rule E2b's value nor its u. They are here to help the next rule's design (NOTES.md
section 12), and a later rule must list them among the things it knew.

    python helium/w3/el2_explore_run4.py --out helium/w3/el2_explore_run4.txt

Tables
 1. Rule E2a's estimate (form L on grid M) of every row, with its fitted p, beside the same fit with p held at
    the value fitted on row S10/P8 (three free parameters E, q, s). If the rows scatter less with p held, the
    scatter of the estimates comes mostly from the freedom of p, that is from the tail and not from the part
    of the integral below K = 2000.
 2. E0(K) of each row minus E0(K) of its base, at fixed K: where in K each extension of the basis acts.
 3. Check C5 with one constant free, every row (rule E2b reports it for S10/P8 only).
 4. YPP22b's beta_L2 turned back into E_L2 with our own constants (the inverse of el2_beta.py), beside
    YPP18's E_L2: do the two papers print the same E_L2?
"""
import argparse
import json
import math
import pathlib
import sys
from decimal import Decimal

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "w2"))
import el2_beta  # noqa: E402
import el2_rule as e2a  # noqa: E402

BASES = {"S10_P7": "S10_P6", "S10_P8": "S10_P7", "S12_P6": "S10_P6", "S8_P7": "S8_P6", "S8_P6_a2": "S8_P6",
         "S8_P6_c2": "S8_P6", "S8_P6_half": "S8_P6", "S8_P6_r12": "S8_P6", "S8_P6_r14": "S8_P6_r12",
         "S10_P7_a2_r12": "S10_P7", "S8_P6_low": "S8_P6", "S8_P6_sp4": "S8_P6", "S8_P6_x": "S8_P6",
         "S8_P6_low3": "S8_P6_low", "S8_P6_low_a2": "S8_P6_low", "S8_P7_low": "S8_P6_low",
         "S8_P6_low_r12": "S8_P6_low",
         "S8_P5_a2": "S8_P5", "S8_P5_half": "S8_P5", "S8_P6": "S8_P5"}


def fit_p_fixed(row, c, p, grid="M"):
    Ks = np.array(e2a.GRIDS[grid], float)
    x = Ks ** -0.5
    y = np.array([e2a.e0(row, K, c) for K in Ks]) + p * x
    M = np.stack([np.ones_like(x), -x**2, -x**2 * np.log(Ks)], axis=1)
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(coef[0]), float(np.max(np.abs(M @ coef - y)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rows", default=str(HERE / "el2_pl2_rows"))
    ap.add_argument("--out")
    args = ap.parse_args()
    rows = {p.stem: json.loads(p.read_text()) for p in sorted(pathlib.Path(args.rows).glob("*.json"))}
    c, _ = e2a.load_constants()
    p_ref = e2a.fit(rows["S10_P8"], c)[1][1]
    L = ["W3 run 4, exploratory tables made AFTER rule E2b's comparison (el2_explore_run4.py); estimates; no rule, "
         "no value", "",
         f"1. Form L on grid M, p free and p held at row S10/P8's {p_ref:.4f}",
         "%-16s %5s %11s %9s %13s %9s" % ("row", "N_P", "E, p free", "p", "E, p held", "resid")]
    for name, r in rows.items():
        E, coef, _ = e2a.fit(r, c)
        Eh, res = fit_p_fixed(r, c, p_ref)
        L.append("%-16s %5d %11.4f %9.3f %13.4f %9.0e" % (name, r["N_P"], E, coef[1], Eh, res))
    Ks = [100, 200, 500, 1000, 2000, 3000, 5000, 10000]
    L += ["", "2. E0(K) of a row minus E0(K) of its base, and the same for the estimate",
          "%-16s %-10s" % ("row", "base") + "".join("%9g" % K for K in Ks) + "%10s" % "estimate"]
    for name, base in BASES.items():
        if name in rows and base in rows:
            L.append("%-16s %-10s" % (name, base)
                     + "".join("%9.4f" % (e2a.e0(rows[name], K, c) - e2a.e0(rows[base], K, c)) for K in Ks)
                     + "%10.4f" % (e2a.est(rows[name], c) - e2a.est(rows[base], c)))
    L += ["", "3. Check C5 with one constant free (fit minus exact), k = 100 ... 2000",
          "%-16s %11s %11s %11s %11s" % ("row", "A_2", "B_2", "C_2", "D_2")]
    for name, r in rows.items():
        s = [e2a.c5(r, c, free=(i,))[n] for i, n in enumerate("ABCD")]
        L.append("%-16s %11.1e %11.1e %11.1e %11.1e" % (name, *s))
    import compare_w2
    t = compare_w2.load_targets()
    b22 = Decimal(compare_w2.find(t, "YPP22b", "Table 1 (tab:S), row '2', column 'beta_L2'", state="2^3S")["value"])
    e18 = compare_w2.find(t, "YPP18", "row '$E_{L2}$', column '2^3S'", "2^3S")
    d2 = json.loads((HERE / "el2_d2_23S.json").read_text())
    delta = el2_beta.delta_from_b2(d2["B2"]["value"], 2)
    lz = math.log(4.0)
    logs = el2_beta.PREF * (d2["C2"]["value"] / 2 * lz * lz + d2["D2"]["value"] * lz)
    back = float(b22) * 8 * delta - logs
    L += ["", "4. YPP22b Table 1's beta_L2 (Z = 2, 2^3S) turned back into E_L2 with our C_2, D_2 and <delta>",
          f"   beta_L2 = {b22}  ->  E_L2 = {back:.4f}   (half a unit of beta's last digit is {0.5e-5 * 8 * delta:.4f} in E_L2)",
          f"   YPP18 Table 1: E_L2 = {e18['value']} (u {e18['uncertainty']});  YPP22b's minus YPP18's = "
          f"{back - float(e18['value']):+.4f}"]
    text = "\n".join(L) + "\n"
    print(text)
    if args.out:
        pathlib.Path(args.out).write_text(text)


if __name__ == "__main__":
    main()
