#!/usr/bin/env python3
"""W5 task step 5, part 9: rules S12 (2^3P) and S9 (2^3S) re-applied with one input changed in each state, S_HR
from rule SQ1. Rule S13 (below) was pushed in this file before any value of S13 existed. Rule SQ1's values (W5 run
50) did exist.

    python helium/w5/s13_shr_sq1.py              # applies rule S13 once: writes s13_values.json and s13_values_output.txt
    python helium/w5/s13_shr_sq1.py --dry-run    # the same code with made-up SQ1 values (machinery only; no file)

Rule S13
--------
- What changes: for each helium state, the input S_HR (value and u). Rule S12 takes S_HR of 2^3P from rule SP5
  (sp5_value.json); rule S9 takes S_HR of 2^3S from rule SH2 (sh2_value.json, through s5_vp_rad.helium_inputs, as
  its stored strings 203.051122898 and 4.88e-04). What replaces them was fixed in rule SQ1's docstring (sq1_order.py,
  pushed in 2f00c4b before any of its rows): for each state, SQ1's S_HR (sq1_value.json) replaces the one the current
  assembly uses if and only if its u is smaller; u is widened by |SQ1 - current| if the two differ by more than their
  u's added. S13 applies that use rule in code (use_rule below), state by state. A state whose S_HR is not replaced
  keeps rule S12's (2^3P) or rule S9's (2^3S) values, and S13 writes none for it; if neither state is replaced, S13
  gives no value and writes nothing.
- Nothing else changes. 2^3P: S_spin is rule S11's (built by S11's own functions, s11_spin_p.pt1_input, spin_parts,
  spin_sum, imported unchanged) and Q57 is rule QP2's, as in rule S12. 2^3S: S_spin is rule S6's (rule SO1, through
  s6_se.spin_input) and Q57 is rule QS1's, as in rule S9. Every other input, every expression, the form of u and the
  guards are those of rules S5, S6 and S7, used by importing their code unchanged (s5_vp_rad.helium_inputs,
  s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with rule S8's and rule S10's helpers, as rules S8 to
  S12 did. He+(1s) has no input that changes; S13 copies its exact values from s7_values.json.
- Values for each replaced state (units alpha^7 m): E_VP (rule S5's expression; S_HR with coefficient -2/(15 pi)),
  E_SE = A + B h2 (rule S6's; S_HR with coefficient (5/9 + (2/3) ln(alpha^-2/2))/pi), E_rad2 and E_rad3 (rule S5's;
  they do not contain S_HR, so they come out as rules S12's and S9's), and the total E_rad = A_T + B h2 (rule S7's).
  h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S12: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written):
  (1) sq1_value.json is rule SQ1's, all its guards pass, and for each state its error list is empty, its value and
      u are finite, its u is the sum of its u parts (to 1e-15), and its value is s_v plus its correction, the
      correction being D8 + d10 + d12 (to 1e-12 relative); the S_HR SQ1 records as "old" is the one the current
      assembly uses: for 2^3P, SP5's stored value and u, which are also the S_HR S12 stored as used (exactly), with
      SP5's six checks passing; for 2^3S, SH2's (all its checks passing), equal to the stored strings that rule S5's
      helium_inputs gives to their printed digits (value within 5e-10, u within 5e-7);
  (2) the use rule above, for each state: SQ1 replaces the current S_HR if and only if u(SQ1) < u(current); the
      widening is applied if and only if |SQ1 - current| > u(SQ1) + u(current), and the output says which; at least
      one state is replaced;
  (3) s5_values.json to s12_values.json passed all their guards; qp2_value.json and qs1_value.json are rules QP2's
      and QS1's with all their checks passing (read by rule S10's helper); pt1_value.json passes rule S11's guard (1);
      S12 did not widen SP5's u;
  (4) S11's functions on the committed rule files give S11's stored S_spin of 2^3P (value and u) exactly, and S12
      stored that same S_spin;
  (5) 2^3P: with S12's S_HR (SP5's), S11's S_spin and QP2's Q57 the code reproduces rule S12's stored values (E_VP,
      E_rad2, E_rad3, A, A_T) to 1e-12 relative; 2^3S: with SH2's S_HR (rule S5's input), rule S6's S_spin and QS1's
      Q57 it reproduces rule S9's stored values likewise;
  (6) for each replaced state, the inputs differ from those of (5) in S_HR only;
  (7) S_HR enters E_SE with coefficient exactly (5/9 + (2/3) ln(alpha^-2/2))/pi, E_VP with exactly -2/(15 pi), and
      no other term (in SymPy), so every term and the total are linear in it; and each value of a replaced state
      changes from the one reproduced in (5) by its derivative times (S13's S_HR - the current S_HR), to 1e-12
      relative (E_rad2 and E_rad3 not at all);
  (8) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative, for both states;
  (9) for each replaced state, the joint u_num of the total is not larger than the sum of the four terms' u_num.
- Output: s13_values.json and s13_values_output.txt: for each state S_HR as used (with the use rule's two tests)
  and the S_HR it replaces, the values with u, the values they replace (rule S12's for 2^3P, rule S9's for 2^3S)
  and the changes, the kHz values (rule S5's constants), the largest parts of u; He+ as stored.
- Use: from S13's push on, S13's values of E_VP, E_SE and the total of each replaced state replace rule S12's
  (2^3P) and rule S9's (2^3S) wherever W5 compares them. The per-term table (table_w5.py) needs a change for that;
  it is not made in this file. The same change lets the table's section 2 list SQ1's S_HR rows in place of SP5's
  (2^3P) and SH2's (2^3S), with those rows kept on record; no script has compared SQ1's values with Tables 2 and 3
  before, so the table is the first to. The rows of S5 to S12 stay on record. The comparison of E_SE and the totals
  with PYP21 Table 5 still waits for the owner's decision on E_2. If S13 gives no value for a state, the table keeps
  that state's values.
What I knew when I wrote this rule: rule SQ1's values and u (2^3P 190.798614871, u 2.72e-4; 2^3S 203.051205918, u
3.32e-4), the values in use (SP5's 190.798524876, u 4.41e-4; SH2's 203.051122898, u 4.88e-4), so the use rule's
outcome (both replaced, no widening; NOTES 59e); NOTES 59e's reading of S13's effect (each total moves by about
+1.9e-4 and +1.7e-4 alpha^7 m, and their u fall to about 1.8e-3 and 7.5e-4); the printed S_HR of both states (Table 3:
190.798218(3); Table 2: 203.050945, in table_w5_output.txt) and every earlier comparison. From those, by hand before
writing this rule: SQ1's S_HR(2^3P) lies 3.97e-4 above the printed value, 1.44 times U (u(SQ1) + 3e-6), so the
table's S_HR(2^3P) row will read "in between" where SP5's row reads "agree" (0.69); SQ1's S_HR(2^3S) lies 2.61e-4
above, 0.79 U, "agree" (SH2's: 0.36). The use rule was fixed by SQ1 before its rows existed and is applied here as
fixed, whatever the comparison shows. So S13's change of each value is known in advance as arithmetic on committed
numbers; the rule fixes which inputs change and nothing else.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import s5_vp_rad as s5  # noqa: E402  (rule S5: inputs, constants, evaluation)
import s6_se as s6  # noqa: E402  (rule S6: the spin input)
import s7_total as s7  # noqa: E402  (rule S7: the four expressions and B)
import s11_spin_p as s11  # noqa: E402  (rule S11: the S_spin of 2^3P it used)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
STATES = ("2^3S", "2^3P")
TERMS = s7.TERMS
NEW = "S13 (rule SQ1)"
CURRENT = {"2^3P": "S12 (rule SP5)", "2^3S": "S9 (rule SH2)"}
REPLACES_RULE = {"2^3P": "S12", "2^3S": "S9"}
DRY = {"2^3P": (190.90, 2.0e-4), "2^3S": (203.00, 6.0e-4)}  # made up, far from any real value: widen; SH2 stays


def sq1_inputs(dry_run=False):
    """{state: (value, u)} of S_HR by rule SQ1 and {state: (value, u)} of the S_HR in use, with guard (1)'s parts."""
    g = {}
    sp5 = json.loads((HERE / "sp5_value.json").read_text())
    sh2 = json.loads((HERE / "sh2_value.json").read_text())
    s12 = json.loads((HERE / "s12_values.json").read_text())
    c5 = sp5.get("checks", {})
    g["(1) SP5's six checks pass"] = (sp5.get("rule") == "SP5" and len(c5) == 6
                                      and all(c is True for c in c5.values()))
    g["(1) SH2's checks pass"] = sh2.get("rule") == "SH2" and sh2.get("all_checks_pass") is True
    used12 = s12["values"]["2^3P"]["S_HR"]["S12 (rule SP5)"]
    cur = {"2^3P": (float(sp5["value"]), float(sp5["u"]))}
    g["(1) 2^3P: the S_HR S12 used is SP5's stored value and u"] = (
        (float(used12["value"]), float(used12["u"])) == cur["2^3P"])
    vals_s, _ = s5.helium_inputs("2^3S")
    cur["2^3S"] = vals_s["S_HR"]
    g["(1) 2^3S: rule S5's input S_HR is SH2's stored strings"] = (
        cur["2^3S"] == (float(sh2["S_HR"]), float(sh2["u"])))
    if dry_run:
        g["(1) SQ1 values (made up: dry run)"] = True
        return dict(DRY), cur, g
    d = json.loads((HERE / "sq1_value.json").read_text())
    g["(1) SQ1's file: rule SQ1, all its guards pass"] = d.get("rule") == "SQ1" and d.get("all_guards_pass") is True
    new = {}
    for st in STATES:
        r = d["states"][st]
        v, u = r.get("value"), r.get("u")
        ok = (r.get("errors") == [] and v is not None and u is not None and math.isfinite(v) and math.isfinite(u))
        if ok:
            stp = r["steps"]
            corr = stp["D8"] + stp["d10"] + stp["d12"]
            ok = (abs(math.fsum(r["u_parts"].values()) - u) <= 1e-15
                  and rel_close(r["correction"], corr) and rel_close(v, r["s_v"] + r["correction"]))
        g[f"(1) {st}: SQ1's value and u finite, u the sum of its parts, value s_v + D8 + d10 + d12"] = ok
        new[st] = (float(v), float(u)) if ok else (float("nan"), float("nan"))
    op, os_ = d["states"]["2^3P"]["old"], d["states"]["2^3S"]["old"]
    g["(1) 2^3P: SQ1's old S_HR is SP5's (value and u)"] = (
        op.get("rule") == "SP5" and (float(op["value"]), float(op["u"])) == cur["2^3P"])
    g["(1) 2^3S: SQ1's old S_HR is SH2's, to the stored digits"] = (
        os_.get("rule") == "SH2" and abs(os_["value"] - cur["2^3S"][0]) <= 5e-10
        and abs(os_["u"] - cur["2^3S"][1]) <= 5e-7)
    return new, cur, g


def use_rule(new, cur):
    """Rule SQ1's use rule for one state: (the S_HR to use or None if the current one stays, replaced?, widened?)."""
    (vn, un), (vc, uc) = new, cur
    if not (un < uc):  # also False when SQ1 has no value (NaN)
        return None, False, False
    widen = abs(vn - vc) > un + uc
    return (vn, un + abs(vn - vc) if widen else un), True, widen


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text())
            for k in ("s5", "s6", "s7", "s8", "s9", "s10", "s11", "s12")}


def state_record(st, used, cur, new_in, replaced, widened, per, aT, u_joint, ub_T, budget, per0, a0, sv0, b, q10,
                 deriv, const, extra):
    mhz = const["unit_MHz"]
    u_sum = sum(p["u_num"] for p in per.values())
    rec = {
        "S_HR": {NEW: {"value": used[0], "u": used[1]},
                 CURRENT[st]: {"value": cur[0], "u": cur[1]},
                 "rule SQ1 as stored": {"value": new_in[0], "u": new_in[1]},
                 "use rule": {"u_SQ1_below_u_current": replaced, "abs_SQ1_minus_current": abs(new_in[0] - cur[0]),
                              "u_SQ1_plus_u_current": new_in[1] + cur[1], "widened": widened},
                 "change": used[0] - cur[0],
                 "dE_dS_HR": deriv},
        "terms": {k: {"value": mp.nstr(p["value"], 15), "u_num": f"{p['u_num']:.3e}",
                      "replaces": mp.nstr(per0[k]["value"], 15),
                      "replaces_u_num": f"{per0[k]['u_num']:.3e}",
                      "change": mp.nstr(p["value"] - per0[k]["value"], 6)} for k, p in per.items()},
        "E_SE": {"A": mp.nstr(per["E_SE"]["value"], 15), "u_num_A": f"{per['E_SE']['u_num']:.3e}",
                 "B": mp.nstr(b, 15), "u_B": f"{q10[1] / math.pi:.2e}",
                 "A_kHz": mp.nstr(per["E_SE"]["value"] * mhz * 1000, 10),
                 "u_num_A_kHz": f"{per['E_SE']['u_num'] * float(mhz) * 1000:.3e}"},
        "total": {"A_T": mp.nstr(aT, 15), "u_num_A_T_joint": f"{u_joint:.3e}",
                  "u_num_sum_of_terms": f"{u_sum:.3e}", "u_B50": f"{ub_T:.2e}", "B": mp.nstr(b, 15),
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": sv0["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": REPLACES_RULE[st],
    }
    rec.update(extra)
    return rec, u_sum


def main(argv):
    dry = "--dry-run" in argv
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.SYM["S_HR"]
    guards = {}
    new_in, cur_in, g1 = sq1_inputs(dry)
    guards.update(g1)
    decided = {st: use_rule(new_in[st], cur_in[st]) for st in STATES}
    any_replaced = any(decided[st][1] for st in STATES)
    guards["(2) the use rule replaces at least one state's S_HR"] = any_replaced
    lines = ["W5 task step 5, part 9 (rule S13, s13_shr_sq1.py): rules S12 (2^3P) and S9 (2^3S) with S_HR from rule SQ1",
             "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        lines.append("DRY RUN: made-up SQ1 values; a test of the machinery; no value of rule S13.")
    if not any_replaced:
        lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
        lines.append("No value: by rule SQ1's use rule the current S_HR stays in both states.")
        print("\n".join(lines))
        return 1
    sv = stored()
    guards["(3) S5 to S12 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    guards["(3) S12 did not widen SP5's u"] = sv["s12"]["values"]["2^3P"]["S_HR"]["use rule"]["widened"] is False
    qp2 = stored_q57("qp2", "QP2")
    qs1 = stored_q57("qs1", "QS1")
    pt1, gp = s11.pt1_input()
    guards["(3) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    spin11 = s11.spin_sum(s11.spin_parts(pt1, ps1, ps2))
    st11 = sv["s11"]["values"]["2^3P"]["S_spin"]["S11"]
    st12 = sv["s12"]["values"]["2^3P"]["S_spin"]["rule S11 (as stored)"]
    guards["(4) S11's functions give S11's stored S_spin of 2^3P, and S12 stored the same"] = (
        spin11[0] == st11["value"] and spin11[1] == st11["u"] and spin11[0] == st12["value"]
        and spin11[1] == st12["u"])
    alpha = s5.SYM["alpha"]
    c_se = (sp.Rational(5, 9) + sp.Rational(2, 3) * sp.log(alpha**-2 / 2)) / sp.pi
    c_vp = -sp.Rational(2, 15) / sp.pi
    guards["(7) S_HR enters E_SE and E_VP with the stated coefficients, and no other term"] = (
        sp.simplify(sp.diff(terms["E_SE"], sym) - c_se) == 0 and sp.simplify(sp.diff(terms["E_VP"], sym) - c_vp) == 0
        and sp.simplify(sp.diff(total, sym) - c_se - c_vp) == 0
        and all(sym not in terms[t].free_symbols for t in TERMS if t not in ("E_SE", "E_VP")))
    guards["(8) h2 enters only through E_SE"] = all(s6.H2 not in e.free_symbols for e in terms.values())
    results = {}
    for st in STATES:
        vals, g = s5.helium_inputs(st)
        spin, sg = s6.spin_input(st)
        vals["S_spin"] = spin
        guards.update({f"{st}: {k}": v for k, v in list(g.items()) + list(sg.items())})
        s6v = sv["s6"]["values"][st]
        q10 = vals["Q10"]
        b = -mp.mpf(q10[0]) / mp.pi
        guards[f"(8) {st}: B is rule S6's stored B"] = rel_close(b, s6v["B"])
        p0 = dict(vals)
        if st == "2^3P":
            p0["Q57"] = qp2
            p0["S_spin"] = spin11
            p0["S_HR"] = cur_in[st]
            sv0 = sv["s12"]["values"][st]
            extra = {"S_spin": {"rule S11 (as S12)": {"value": spin11[0], "u": spin11[1]}},
                     "Q57": {"rule QP2 (as S10 to S12)": {"value": qp2[0], "u": qp2[1]}}}
            label5 = "(5) 2^3P: rule S12's stored values are reproduced with SP5's S_HR, S11's S_spin and QP2's Q57"
        else:
            p0["Q57"] = qs1
            guards["(5) 2^3S: rule S5's input S_HR is the one in use"] = vals["S_HR"] == cur_in[st]
            sv0 = sv["s9"]["values"][st]
            extra = {"S_spin": {"rule S6 (rule SO1, as S9)": {"value": spin[0], "u": spin[1]}},
                     "Q57": {"rule QS1 (as S9)": {"value": qs1[0], "u": qs1[1]}}}
            label5 = "(5) 2^3S: rule S9's stored values are reproduced with SH2's S_HR, S6's S_spin and QS1's Q57"
        per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
        guards[label5] = reproduces(per0, a0, sv0)
        used, replaced, widened = decided[st]
        if not replaced:
            results[st] = f"unchanged: rule {REPLACES_RULE[st]} (the use rule keeps the current S_HR)"
            continue
        new = dict(p0)
        new["S_HR"] = used
        guards[f"(6) {st}: only S_HR changes from the inputs of (5)"] = sorted(
            k for k in p0 if new[k] != p0[k]) == ["S_HR"]
        per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
        dx = mp.mpf(used[0]) - mp.mpf(p0["S_HR"][0])
        lin, deriv = True, {}
        for name, expr in list(terms.items()) + [("total", total)]:
            v_new = per[name]["value"] if name != "total" else aT
            v_old = per0[name]["value"] if name != "total" else a0
            _, _, _, bud = s5.evaluate(expr, p0, const)
            dd = mp.mpf(bud["S_HR"]["dE_dx"]) if "S_HR" in bud else mp.mpf(0)
            deriv[name] = float(dd)
            lin = lin and rel_close(v_new, v_old + dd * dx)
        guards[f"(7) {st}: each change from the reproduced values is the derivative times the change of S_HR"] = lin
        rec, u_sum = state_record(st, used, cur_in[st], new_in[st], replaced, widened, per, aT, u_joint, ub_T,
                                  budget, per0, a0, sv0, b, q10, deriv, const, extra)
        guards[f"(9) {st}: joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
        results[st] = rec
    ok = all(bool(v) for v in guards.values())
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        for st in STATES:
            r = results[st]
            if isinstance(r, str):
                lines.append(f"{st}: {r}")
                continue
            s = r["S_HR"]
            lines.append(f"{st} S_HR: {s[NEW]['value']:.9f} (u {s[NEW]['u']:.3e}; rule SQ1), replacing "
                         f"{s[CURRENT[st]]['value']:.9f} (u {s[CURRENT[st]]['u']:.3e}; {CURRENT[st]}); "
                         f"change {s['change']:+.6e}")
            ur = s["use rule"]
            lines.append(f"  use rule (SQ1): u(SQ1) < u(current): {ur['u_SQ1_below_u_current']}; |SQ1 - current| = "
                         f"{ur['abs_SQ1_minus_current']:.3e} against u(SQ1) + u(current) = "
                         f"{ur['u_SQ1_plus_u_current']:.3e}, widened: {ur['widened']}")
            lines.append("  dE/dS_HR: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_HR"].items()))
            for k in TERMS:
                t = r["terms"][k]
                lines.append(f"{st} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                             f"rule {r['replaces_rule']}); change {t['change']}")
            e = r["E_SE"]
            lines.append(f"{st} E_SE = A + B h2: A = {e['A']} (u {e['u_num_A']}), B = {e['B']} (u {e['u_B']}); "
                         f"A = {e['A_kHz']} kHz (u {e['u_num_A_kHz']})")
            t = r["total"]
            lines.append(f"{st} E_rad = A_T + B h2: A_T = {t['A_T']} (joint u {t['u_num_A_T_joint']}; was "
                         f"{t['replaces_A_T']}, u {t['replaces_u_num_joint']}); A_T = {t['A_T_kHz']} kHz "
                         f"(u {t['u_num_A_T_kHz']}; change {t['change_kHz']} kHz)")
            lines.append(f"{st} largest u parts of A_T: " +
                         ", ".join(f"{k} {v:.2e}" for k, v in r["largest_u_parts_of_A_T"].items()))
        lines.append("He+(1S): rules S5 to S7 (no input changes).")
    else:
        lines.append("No value (a guard failed).")
    text = "\n".join(lines)
    print(text)
    if not dry and ok:
        out = {"rule": "S13",
               "label": "estimates; rules S12 (2^3P) and S9 (2^3S) with S_HR from rule SQ1; h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {"2^3P": results["2^3P"], "2^3S": results["2^3S"],
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s13_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s13_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
