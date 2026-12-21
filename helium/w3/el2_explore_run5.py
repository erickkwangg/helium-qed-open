#!/usr/bin/env python3
"""W3 run 5, EXPLORATORY, made after rule E2c's value was pushed and compared (it changes neither the value nor its
u; no rule; no value). Every number is an estimate.

    python helium/w3/el2_explore_run5.py > helium/w3/el2_explore_run5.txt

Question: rule E2c's largest term of u is the spread between the two fit forms on K = 200 ... 2000 (0.0095: form
Q, without the logarithm, lies 0.0094 below form L). The rows of the repaired family agree with one another up to
K = 10^4, so the same two forms can be fitted on windows that reach higher. Does the spread shrink there?
Table: for each row of the repaired family at Omega_S >= 10, E of form L and of form Q (el2_rule.py's forms, 4
parameters each) on three windows of seven K each; and E0(K) of the row minus E0(K) of rule E2c's row V.
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el2_rule as e2a  # noqa: E402
import el2_rule_c as rc  # noqa: E402

WINDOWS = {"M (rule)": [200, 300, 500, 700, 1000, 1500, 2000],
           "500-5000": [500, 700, 1000, 1500, 2000, 3000, 5000],
           "1000-10000": [1000, 1500, 2000, 3000, 5000, 7000, 10000]}


def main():
    c, _ = e2a.load_constants()
    rows = {k: json.loads((HERE / "el2_pl2_rows" / (rc.NEED[k] + ".json")).read_text()) for k in rc.NEW}
    print(__doc__.split("Question:")[0].strip().splitlines()[0])
    print("%-22s" % "row" + "".join("%13s L %9s Q" % (w, "") for w in WINDOWS) + "   L - Q per window")
    for k, r in rows.items():
        out, gaps = "%-22s" % rc.NEED[k], []
        for name, grid in WINDOWS.items():
            e2a.GRIDS["_x"] = grid
            L, Q = e2a.fit(r, c, "_x", "L")[0], e2a.fit(r, c, "_x", "Q")[0]
            out += "   %10.4f %10.4f" % (L, Q)
            gaps.append(L - Q)
        print(out + "   " + " ".join("%.4f" % g for g in gaps))
    e2a.GRIDS.pop("_x")
    Ks = [1000, 2000, 5000, 10000, 20000]
    print("\nE0(K) of a row minus E0(K) of row V (S10_P7_low_r12)")
    print("%-22s" % "row" + "".join("%10d" % K for K in Ks))
    for k, r in rows.items():
        print("%-22s" % rc.NEED[k] + "".join("%10.4f" % (e2a.e0(r, K, c) - e2a.e0(rows["V"], K, c)) for K in Ks))


if __name__ == "__main__":
    main()
