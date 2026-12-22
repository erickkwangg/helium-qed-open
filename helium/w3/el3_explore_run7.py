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
C5's joint fit minus exact for C_3 and D_3 (run 6's guard G3 failed on D_3), with seven terms (J = 7, the rule's
form) and with six (J = 6, without the k^-2 term); 'est with m K' is rule E3b's estimator (el3_rule_b.est: form LW
on its grid G9), a column added after that rule was pushed.

Second table: one step in each direction from the base B = D5_b5 (Omega_D = 5, rungs as at 5, the (4, 4) sets to
5; 662 functions). Third: the other channels ('x') with the (4, 4) sets present, and the 3P channel with its own
(4, 4) set (S8_P5_pb5). Fourth: the 'missing weight' picture tested on pairs of rows.
"""
import json
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import el3_pl3  # noqa: E402
import el3_rule  # noqa: E402
import el3_rule_b  # noqa: E402

OLD = ["S8_D4", "S8_D7_r4", "S8_D8_r4", "S8_D9_r4", "S8_D7_r5", "S8_P5_D5", "S8_D4_x"]
KS = [50, 200, 1000, 2000, 5000]


def mass(r):
    return float(-3 * np.sum(np.array(r["sigma"]) ** 2) / (10 * r["s"]))


def line(name, T, r, c):
    pair = el3_pl3.weights(T, r)
    forms = [el3_rule.fit(pair, c, g, f)[0] for g, f in (("M", "L"), ("M", "Q"), ("lo", "L"), ("hi", "L"))]
    c5, c56 = el3_rule.c5(pair, c), el3_rule.c5(pair, c, drop_last=True)
    return ("%-16s %5d %8.1e %12.6f" % (name, r["N_D"], max(abs(v) for v in r["check3_D_spectrum_minus_solve_relative"]), mass(r))
            + "".join("%11.4f" % el3_rule.e0(pair, K, c) for K in KS)
            + "  %10.4f %7.4f  %+8.4f %+8.3f %+8.3f  %10.4f" % (forms[0], max(forms) - min(forms), c5["C"], c5["D"], c56["D"],
                                                                  el3_rule_b.est(pair, c))), forms[0]


STEPS = [("S8_D6_r5_b5", "bulk sets (5/2, 4/5) to Omega_D = 6"), ("S8_D5_r6_b5", "rungs as at Omega_D = 6"),
         ("S8_D5_b7", "(4, 4) sets to 7"), ("S8_D5_b5_a2", "a <= 2 on the rungs"), ("S8_D5_b5_c2", "c <= 2 on the rungs"),
         ("S8_D5_b5_s4", "a third spectator exponent, 4, on the rungs"),
         ("S8_D5_b5_x4", "the other channels on the four lowest rungs (5 to 40)"),
         ("S8_D7_r5_b6", "bulk sets to 7 and (4, 4) sets to 6 (two steps and one)")]


def main():
    rows = {p.stem: json.loads(p.read_text()) for p in sorted((HERE / "el3_pl3_rows").glob("*.json"))}
    c, _ = el3_rule.load_constants()
    T = rows["S8_P5_D5"]
    new = sorted(n for n, r in rows.items() if r.get("bulk44") is not None and r["omega_s"] == 8 and r["N_D"])
    head = ("%-16s %5s %8s %12s" % ("3D row", "N_D", "check 3", "D weight") + "".join("%11g" % K for K in KS)
            + "         est  spread   C5: C_3      D_3  D_3(J=6)  est with m K")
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
    if "S8_D5_b5" in est:
        L += ["", "one step from the base B = S8_D5_b5 (est %.4f, N_D = %d); 'with m K': rule E3b's estimator, 3P channel S8_P5_pb5"
              % (est["S8_D5_b5"], rows["S8_D5_b5"]["N_D"])]
        PB = rows.get("S8_P5_pb5", T)
        wb = el3_rule_b.est(el3_pl3.weights(PB, rows["S8_D5_b5"]), c)
        L.append("   %-58s N_D = %4d   with m K: %.4f" % ("the base B", rows["S8_D5_b5"]["N_D"], wb))
        for name, what in STEPS:
            if name in est:
                L.append("   %-58s N_D = %4d   est - est(B) = %+.4f   weight - weight(B) = %+.2e   with m K: %+.4f"
                         % (what, rows[name]["N_D"], est[name] - est["S8_D5_b5"], mass(rows[name]) - mass(rows["S8_D5_b5"]),
                            el3_rule_b.est(el3_pl3.weights(PB, rows[name]), c) - wb))
    L += ["", "the (4, 4) sets on the smallest family (Omega_D = 4): est"]
    chain = [n for n in ("S8_D4", "S8_D4_b4", "S8_D4_b6", "S8_D4_b8", "S8_D4_b10") if n in est]
    L.append("   " + ", ".join("%s %.4f" % (n[3:], est[n]) for n in chain)
             + ";  steps " + ", ".join("%+.4f" % (est[b] - est[a]) for a, b in zip(chain[:-1], chain[1:])))
    for a, b, what in (("S8_D4", "S8_D4_x", "the other channels on all rungs, without the (4, 4) sets (run 6)"),
                       ("S8_D4_b4", "S8_D4_b4_x", "the other channels on all rungs, with the (4, 4) sets to 4"),
                       ("S8_D4_b4", "S8_D4_b4_x4", "the other channels on the four lowest rungs, with the (4, 4) sets to 4")):
        if a in est and b in est:
            L.append("   %-72s %+.4f  (N_D %d -> %d)" % (what, est[b] - est[a], rows[a]["N_D"], rows[b]["N_D"]))
    if "S8_P5_pb5" in rows:
        L += ["", "the 3P channel with its own (4, 4) set to 5 (S8_P5_pb5, N_P = %d) in place of T's (N_P = %d)"
              % (rows["S8_P5_pb5"]["N_P"], T["N_P"])]
        for name in ("S8_D5_b5", "S8_D7_r5_b6"):
            if name in rows:
                e2 = el3_rule.est(el3_pl3.weights(rows["S8_P5_pb5"], rows[name]), c)
                w2 = el3_rule_b.est(el3_pl3.weights(rows["S8_P5_pb5"], rows[name]), c)
                w1 = el3_rule_b.est(el3_pl3.weights(T, rows[name]), c)
                L.append("   with %-12s est %.4f   change %+.4f;   with m K: %.4f   change %+.4f" % (name, e2, e2 - est[name], w2, w2 - w1))
    L += ["", "the missing-weight picture: E0(1000) of two rows against (2/3 pi) x (difference of the D weights) x 1000"]
    for a, b in (("S8_D4", "S8_D4_b4"), ("S8_D4_b4", "S8_D4_b6"), ("S8_D4", "S8_D9_r4"), ("S8_P5_D5", "S8_D5_b5"), ("S8_D5_b5", "S8_D7_r5_b6")):
        if a in rows and b in rows:
            dE = el3_rule.e0(el3_pl3.weights(T, rows[a]), 1000, c) - el3_rule.e0(el3_pl3.weights(T, rows[b]), 1000, c)
            L.append("   %-10s minus %-12s E0(1000): %+.4f    from the weights: %+.4f"
                     % (a[3:], b[3:], dE, el3_rule.PREF * (mass(rows[a]) - mass(rows[b])) * 1000))
    L += ["", "run 6's rule pairs at Omega_S = 10 (no (4, 4) sets): rule E3a's form, and with m K"]
    for pn, dn in (("S10_P7", "S10_D7"), ("S10_P6", "S10_D6"), ("S10_P5_D5", "S10_P5_D5")):
        if pn in rows and dn in rows:
            pair = el3_pl3.weights(rows[pn], rows[dn])
            L.append("   %-10s with %-10s %.4f   %.4f" % (pn, dn, el3_rule.est(pair, c), el3_rule_b.est(pair, c)))
    text = "\n".join(L) + "\n"
    print(text)
    (HERE / "el3_explore_run7.txt").write_text(text)


if __name__ == "__main__":
    main()
