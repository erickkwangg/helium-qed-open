#!/usr/bin/env python3
"""W3 run 7 (E_L3 of 2^3S), EXPLORATORY: what the 3D basis lacked. Every number is an estimate; nothing here is a
value of E_L3 and nothing is compared with a published number (the lead has not seen the published E_L3).

    python helium/w3/el3_explore_run7.py      # writes helium/w3/el3_explore_run7.txt

THE IDEA TESTED. The 2^3S state is a double basis: exponent pairs (5/2, 4/5) and (4, 4) (states.STATE_SETUPS). The
source S = (H - E) t of the 3D channel therefore has terms with exp(-4 r1 - 4 r2). The 3D family of run 6
(el3_pl3.d_family) had bulk sets for (5/2, 4/5) only, so those terms were reached only through high powers: the
slow 'bulk' direction of run 6's exploratory rows (NOTES.md 14f, 14i). el3_pl3.py's new option --bulk44 adds the
bulk sets of kinds '11' and '12' with the pair (4, 4).

WHY A SMALL GAP IN THE BULK MATTERS SO MUCH. For k far above the energies where a missing smooth part dS of S
lives, k <S|G|S> is short by the constant |dS|^2, so kPt_N(k) is off by a constant dm = -(3/10 s)|dS|^2-like
"missing weight", and E0(K) is off by (2/3 pi) dm K: linear in K. The fit forms in K^-1/2 cannot follow a linear
term and turn it into a large shift of the extrapolated value. The column 'D weight' is the total weight of the
3D channel, -(3/10 s) sum_m sigma_m^2; a complete basis gives -(3/10) <S|S>/<psi|psi>.

Each line pairs the 3P channel of run 6's trial row T (S8/P5/D5) with one 3D row of the same state (Omega_S = 8),
so only the 3D basis changes. Rows of run 6 are repeated for reference. Names: D<Omega_D>[_r<rung Omega>][_b<Omega
of the (4, 4) sets>][_x].
Columns: E0(K) of el3_rule.py at five K; est = form L on grid M; the spread of rule E3a's four fit variants; check
C5's joint fit minus exact for D_3 (run 6's guard G3 failed on this number).
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_pl3  # noqa: E402
import el3_rule  # noqa: E402

OLD = ["S8_D4", "S8_D7_r4", "S8_D8_r4", "S8_D9_r4", "S8_D7_r5", "S8_P5_D5", "S8_D4_x"]
KS = [50, 200, 1000, 2000, 5000]


def line(name, T, r, c):
    pair = el3_pl3.weights(T, r)
    forms = [el3_rule.fit(pair, c, g, f)[0] for g, f in (("M", "L"), ("M", "Q"), ("lo", "L"), ("hi", "L"))]
    mass = float(-3 * np.sum(np.array(r["sigma"]) ** 2) / (10 * r["s"]))
    c5 = el3_rule.c5(pair, c)
    return ("%-16s %5d %8.1e %12.6f" % (name, r["N_D"], max(abs(v) for v in r["check3_D_spectrum_minus_solve_relative"]), mass)
            + "".join("%11.4f" % el3_rule.e0(pair, K, c) for K in KS)
            + "  %10.4f %7.4f  %+8.4f %+8.3f" % (forms[0], max(forms) - min(forms), c5["C"], c5["D"])), forms[0]


def main():
    rows = {p.stem: json.loads(p.read_text()) for p in sorted((HERE / "el3_pl3_rows").glob("*.json"))}
    c, _ = el3_rule.load_constants()
    T = rows["S8_P5_D5"]
    new = sorted(n for n, r in rows.items() if r.get("bulk44") is not None and r["omega_s"] == 8 and r["N_D"])
    head = ("%-16s %5s %8s %12s" % ("3D row", "N_D", "check 3", "D weight") + "".join("%11g" % K for K in KS)
            + "         est  spread   C5: C_3      D_3")
    L = ["W3 run 7, exploratory: the 3D basis varied under the 3P channel of S8/P5/D5; estimates; no value of E_L3",
         "", "rows of run 6 (no (4, 4) bulk sets)", head]
    est = {}
    for name in OLD:
        if name in rows:
            text, est[name] = line(name, T, rows[name], c)
            L.append(text)
    L += ["", "rows of run 7 (with the (4, 4) bulk sets, option --bulk44)", head]
    for name in new:
        text, est[name] = line(name, T, rows[name], c)
        L.append(text)
    text = "\n".join(L) + "\n"
    print(text)
    (HERE / "el3_explore_run7.txt").write_text(text)


if __name__ == "__main__":
    main()
