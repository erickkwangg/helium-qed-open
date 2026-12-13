#!/usr/bin/env python3
"""R2c, step 2: compare the checker's blind results (r2c_results.json, committed
in 860d766 before R2's files were opened) with R2's
helium/allorder-crosscheck/analysis/r2_results.json, entry by entry.
EXPLORATORY (DEVIATIONS.md D-002).

Numbers are compared as decimal strings converted exactly (mpmath, 60 digits,
set locally in main()).
Both runs work at 50 significant digits; R2 stores about 25, the checker 30.
A number "agrees" if |ours - R2| <= 1e-20 * max(1, |R2|), the plan's gate-I5
tolerance. Classifications (verdicts, gap tests, outcome, V, booleans) must be
identical.

Run: python3 helium/allorder-crosscheck/check-r2/compare_with_r2.py
Writes compare_with_r2_output.txt next to this file.
"""
import json
import re
import sys
from pathlib import Path

import mpmath as mp

HERE = Path(__file__).resolve().parent
OURS = HERE / "r2c_results.json"
THEIRS = HERE.parent / "analysis" / "r2_results.json"
STATES = ["2^3S_1", "2^3P_0", "2^3P_2"]
VARIANTS = [f"{r}-{f}" for r in "ABC" for f in ("F1", "F2", "F3", "F4", "G1", "G2")]
ZS = [10, 12, 14, 16, 18, 20, 24, 28, 30, 32, 36, 40]
TOL = mp.mpf("1e-20")


class Tally:
    def __init__(self):
        self.rows, self.n_num, self.n_cls = [], 0, 0
        self.bad, self.worst, self.worst_where = [], mp.mpf(0), None

    def num(self, where, ours, theirs):
        a, b = mp.mpf(ours), mp.mpf(theirs)
        d = abs(a - b) / max(1, abs(b))
        self.n_num += 1
        if d > self.worst:
            self.worst, self.worst_where = d, where
        ok = d <= TOL
        if not ok:
            self.bad.append((where, ours, theirs, d))
        return ok

    def cls(self, where, ours, theirs):
        self.n_cls += 1
        ok = ours == theirs
        if not ok:
            self.bad.append((where, ours, theirs, None))
        return ok


def main():
    with mp.workdps(60):
        return _main()


def _main():
    o = json.loads(OURS.read_text())
    t = json.loads(THEIRS.read_text())
    T = Tally()
    out = []
    w = out.append
    w("# Output of compare_with_r2.py (task R2c, checker), EXPLORATORY (D-002)")
    w(f"# ours: {OURS.relative_to(HERE.parents[2])} (blind, committed in 860d766)")
    w(f"# R2's: {THEIRS.relative_to(HERE.parents[2])} (plan_commit {t.get('plan_commit')}, dps {t.get('dps')})")
    w(f"# numbers agree if |ours - R2| <= {mp.nstr(TOL, 2)} * max(1, |R2|); classifications must be identical")
    w("")

    # ---- admissible sets
    T.cls("V", o["V"], t["V"])
    T.cls("V_X1", o["V_X1"], t["V_X1"])
    w(f"V:     ours {o['V']}; R2 {t['V']}; same: {o['V'] == t['V']}")
    w(f"V(X1): ours {o['V_X1']}; R2 {t['V_X1']}; same: {o['V_X1'] == t['V_X1']}")
    w("")

    # ---- the headline table: per-state D, U, verdict and gap test
    w("## Primary result, per state (plan 6.2, 6.3)")
    w(f"{'state':<7} {'quantity':<9} {'ours':>28} {'R2':>28} {'|diff|':>9}")
    for s in STATES:
        op, tp = o["primary"]["per_state"][s], t["states"][s]["primary"]
        for k_o, k_t in (("b0", "b0"), ("u_data", "u_data"), ("u_coef", "u_coef"),
                         ("u_model", "u_model"), ("u_T", "u_T"), ("U", "U"), ("D", "D")):
            T.num(f"{s} primary {k_t}", op[k_o], tp[k_t])
            w(f"{s:<7} {k_t:<9} {op[k_o][:28]:>28} {tp[k_t][:28]:>28} "
              f"{mp.nstr(abs(mp.mpf(op[k_o]) - mp.mpf(tp[k_t])), 2):>9}")
        for k in ("verdict", "gap"):
            T.cls(f"{s} primary {k}", op[k], tp[k])
            w(f"{s:<7} {k:<9} {op[k]:>28} {tp[k]:>28} {'same' if op[k] == tp[k] else 'DIFFERENT':>9}")
    w("")
    w("## X1 (quadrature u_data), per state")
    for s in STATES:
        op, tp = o["X1"]["per_state"][s], t["states"][s]["X1"]
        for k in ("U", "D", "u_model"):
            T.num(f"{s} X1 {k}", op[k], tp[k])
        for k in ("verdict", "gap"):
            T.cls(f"{s} X1 {k}", op[k], tp[k])
        w(f"{s}: U ours {op['U'][:12]} R2 {tp['U'][:12]}; D ours {op['D'][:12]} R2 {tp['D'][:12]}; "
          f"verdicts {op['verdict']} / {tp['verdict']}; gap {op['gap']} / {tp['gap']}")
    w("")

    # ---- joint values and outcome
    for rule, tkey in (("primary", "joint"), ("X1", "joint_X1")):
        oj, tj = o[rule]["joint"], t[tkey]
        for k_o, k_t in (("Dbar", "D"), ("Ubar", "U"), ("Dstar_bar", "dstar"), ("ustar_bar", "udstar")):
            T.num(f"{tkey} {k_t}", oj[k_o], tj[k_t])
        for k in ("verdict", "gap", "outcome", "same_sign"):
            T.cls(f"{tkey} {k}", oj[k], tj[k])
        w(f"## Joint ({rule}): Dbar ours {oj['Dbar'][:14]} R2 {tj['D'][:14]}; Ubar ours {oj['Ubar'][:14]} "
          f"R2 {tj['U'][:14]}; D*bar ours {oj['Dstar_bar'][:12]} R2 {tj['dstar'][:12]}; u*bar ours "
          f"{oj['ustar_bar'][:12]} R2 {tj['udstar'][:12]}")
        w(f"   verdict {oj['verdict']} / {tj['verdict']}; gap test {oj['gap']} / {tj['gap']}; "
          f"OUTCOME {oj['outcome']} / {tj['outcome']}; same sign {oj['same_sign']} / {tj['same_sign']}")
    w("")

    # ---- targets, D*, points, fits, X2, X7, WK
    for s in STATES:
        ot, ts = o["targets"][s], t["states"][s]
        T.num(f"{s} T", ot["T"], ts["T"])
        T.num(f"{s} u_T", ot["u_T"], ts["u_T"])
        T.num(f"{s} D*", ot["Dstar"], ts["D_star"])
        T.num(f"{s} u(D*)", ot["ustar"], ts["u_D_star"])
        tpts = {p["Z"]: p for p in ts["points"]}
        assert sorted(tpts) == ZS
        for z in ZS:
            op = o["points"][s][str(z)]
            for k_o, k_t in (("x", "x"), ("G2ph", "G_2ph"), ("G2elQED", "G_2elQED"),
                             ("G7p", "G_7plus"), ("Gnlog", "G_nlog"), ("u", "u")):
                T.num(f"{s} Z={z} {k_t}", op[k_o], tpts[z][k_t])
        for v in VARIANTS:
            of, tf = o["X3"][s][v], ts["fits"][v]
            for k_o, k_t in (("b0", "b0"), ("u_data", "u_data"), ("u_quad", "sigma"),
                             ("u_coef", "u_coef"), ("chi2", "chi2")):
                T.num(f"{s} {v} {k_t}", of[k_o], tf[k_t])
            T.cls(f"{s} {v} dof", of["dof"], tf["dof"])
        ox, tx = o["X2"][s], ts["X2"]
        for k_o, k_t in (("b_L", "bL"), ("u_data_lin", "u_data"), ("u_data_quad", "sigma"),
                         ("b_L_minus_c71", "diff"), ("u_c71", "u_c71")):
            T.num(f"{s} X2 {k_t}", ox[k_o], tx[k_t])
        T.cls(f"{s} X2 consistent", ox["consistent"], tx["consistent"])
        for K in ("2", "3", "4"):
            o7, t7 = o["X7"][s][K], ts["X7"][K]
            for k in ("c1", "u_data", "chi2"):
                T.num(f"{s} X7 K={K} {k}", o7[k], t7[k])
            T.cls(f"{s} X7 K={K} dof", o7["dof"], t7["dof"])
            T.cls(f"{s} X7 K={K} overlaps", o7["overlaps_printed"], t7["overlaps"])
        T.num(f"{s} WK worst case", o["wk"][s]["worst"], ts["WK_worst_case"])
    w("## Every other entry of r2_results.json")
    w("Targets T, u_T, D*, u(D*); the 12 points (x, G_2ph, G_2elQED, G7+, G_nlog, u_i) per state;")
    w("the 18 fits per state (b0, u_data, quadrature u_data, u_coef, chi2, dof); X2; X7; WK worst case.")
    w("")
    w("## Summary")
    w(f"numbers compared: {T.n_num}; classifications and counts compared: {T.n_cls}")
    w(f"largest |ours - R2| / max(1, |R2|): {mp.nstr(T.worst, 3)} (at {T.worst_where})")
    w(f"entries outside tolerance or different: {len(T.bad)}")
    for where, a, b, d in T.bad:
        w(f"   {where}: ours {a} R2 {b}" + (f" (scaled diff {mp.nstr(d, 3)})" if d is not None else ""))
    # entries of R2's JSON this script did not look at
    used_state_keys = {"T", "u_T", "c1_70", "c1_70_2loop", "D_star", "u_D_star", "points", "fits",
                       "primary", "X1", "X2", "X7", "WK_worst_case"}
    extra = [k for k in t["states"]["2^3S_1"] if k not in used_state_keys]
    extra += [k for k in t if k not in {"plan_commit", "dps", "label", "V", "V_X1", "states", "joint", "joint_X1"}]
    w(f"R2 JSON keys not compared: {extra or 'none'}; also not compared: c1_70 and c1_70_2loop "
      f"(inputs of T, which is compared), X2 chi2 (the plan does not ask for it)")
    # ---- part 2: entries that R2 prints only in its text output (rounded)
    w("")
    w("## Part 2: entries only in R2's text output (r2_analysis_output.txt), compared at R2's printed rounding")
    w("(agree if |ours - printed| <= half a unit of the printed last digit, plus 1e-12 relative slack)")
    R = Tally()
    txt = (HERE.parent / "analysis" / "r2_analysis_output.txt").read_text()

    def near(where, ours, printed):
        a, p = mp.mpf(ours), mp.mpf(printed)
        m = re.fullmatch(r"[-+]?\d+(?:\.(\d*))?(?:e([-+]?\d+))?", printed)
        nd = len(m.group(1) or "") if m else 0
        ex = int(m.group(2)) if m and m.group(2) else 0
        h = mp.mpf(5) * mp.power(10, ex - nd - 1)
        R.n_num += 1
        if abs(a - p) > h + abs(p) * mp.mpf("1e-12"):
            R.bad.append((where, ours, printed, None))

    # gates
    for g in ("I1", "I2", "I3", "I4", "I5"):
        m = re.search(rf"^- {g} \([^)]*\): (PASS|FAIL)", txt, re.M)
        R.cls(f"gate {g}", o["gates"][g]["pass"], bool(m and m.group(1) == "PASS"))
    # X4: the 54 changes of b0 and the 3 changes of D
    sec = txt.split("### X4", 1)[1].split("### X5", 1)[0]
    for v in VARIANTS:
        m = re.search(rf"^\| {v} \| (\S+) \| (\S+) \| (\S+) \|$", sec, re.M)
        assert m, v
        for s, pr in zip(STATES, m.groups()):
            near(f"X4 {s} {v} change of b0", o["X4"][s]["delta_b0"][v], pr)
    for s in STATES:
        m = re.search(rf"^- {re.escape(s)}: .*change of D \(primary\) = (\S+)$", sec, re.M)
        near(f"X4 {s} change of D", o["X4"][s]["delta_D_primary"], m.group(1))
    n_over = sum(1 for s in STATES for v in VARIANTS if abs(mp.mpf(o["X4"][s]["delta_b0"][v])) >= mp.mpf("1e-6"))
    m = re.search(r"(\d+) of the 54 b0 changes exceed it", sec)
    R.cls("X4 number of b0 changes above 1e-6", n_over, int(m.group(1)))
    # X5
    sec = txt.split("### X5", 1)[1].split("### X6", 1)[0]
    m1 = re.search(r"same sign: (yes|no)", sec)
    m2 = re.search(r"<= 3 for all three states: (yes|no)", sec)
    R.cls("X5 same sign", o["X5"]["same_sign"], m1.group(1) == "yes")
    R.cls("X5 1 < |D|/U <= 3", o["X5"]["all_1_lt_absD_over_U_le_3"], m2.group(1) == "yes")
    # X6
    sec = txt.split("### X6", 1)[1].split("### X7", 1)[0]
    for s in STATES:
        m = re.search(rf"^- {re.escape(s)}: b0\(A-F2\) = (\S+) \(change (\S+)\); D = (\S+) \(change (\S+)\)$", sec, re.M)
        near(f"X6 {s} b0", o["X6"][s]["b0_A_F2"], m.group(1))
        near(f"X6 {s} change of b0", o["X6"][s]["change_b0"], m.group(2))
        near(f"X6 {s} D", o["X6"][s]["D"], m.group(3))
        near(f"X6 {s} change of D", o["X6"][s]["change_b0"], m.group(4))
    # Wichmann-Kroll: worst cases, mean, and whether a classification changes
    m = re.search(r"U_s larger by 2\^3S_1 (\S+), 2\^3P_0 (\S+), 2\^3P_2 (\S+); U_bar by (\S+)$", txt, re.M)
    for s, pr in zip(STATES, m.groups()[:3]):
        near(f"WK {s} worst case", o["wk"][s]["worst"], pr.rstrip(","))
    near("WK mean worst case", mp.fsum(mp.mpf(o["wk"][s]["worst"]) for s in STATES) / 3, m.group(4))
    m = re.search(r"classifications that would change: (\S+)", txt)
    R.cls("WK classifications changed", o["WK"]["changed"] or "none", m.group(1))
    w(f"gates I1-I5 pass/fail, X4 (54 + 3 changes, count above 1e-6), X5 (2 answers), X6 (4 numbers per state), "
      f"WK (4 numbers, changed classifications): {R.n_num} numbers and {R.n_cls} classifications compared")
    w(f"entries outside the printed rounding or different: {len(R.bad)}")
    for where, a, b, _ in R.bad:
        w(f"   {where}: ours {a} R2 printed {b}")
    w("Not compared: R2's own I5 count (1838 numbers) and ours (1912) cover different sets of quantities; "
      "both pass. Design thresholds of plan section 8: R2 re-ran a3_design.py; ours are in r2c_output.txt "
      "and equal the plan's printed table.")
    text = "\n".join(out) + "\n"
    (HERE / "compare_with_r2_output.txt").write_text(text)
    if R.bad:
        print(text)
        return 1
    print(text)
    return 0 if not T.bad else 1


if __name__ == "__main__":
    sys.exit(main())
