#!/usr/bin/env python3
"""W5 task step 5, part 13: rule S16 re-applied for 2^3P with one input changed, the 3F^o (Q_D) spin row of S_spin
from rule PS6 in place of rule PS5's. Rule S17 (below) was pushed in this file before any value of S17 existed.
Rule PS6's value (W5 run 66) did exist.

    python helium/w5/s17_spin_ps6.py              # applies rule S17 once: writes s17_values.json and s17_values_output.txt
    python helium/w5/s17_spin_ps6.py --dry-run    # the same code with a made-up PS6 row (machinery only; no file)

Rule S17
--------
- What changes: for 2^3P only, the input S_spin (value and u), in one of its seven parts. Rule S16 took S_spin of
  2^3P as rule S11's seven parts with the 3F^o (Q_D) part, value and u, from rule PS5 (ps5_value.json, W5 run 65:
  Omega_F = 10), counted twice, and u combined linearly (s16_values.json, key "S16 (rule PS5's 3Fo row)"). S17
  takes that part, value and u, from rule PS6 (ps6_value.json, W5 run 66: PS3's row code, unchanged, at
  Omega_F = 11, N_f = 2,184) in place of PS5's, still counted twice. This is the use PS6's docstring allows
  (ps6_fo_omega11_p.py, pushed in 88f90df before its row existed): "If it gives a value, a later rule, pushed
  before its values, may put PS6's value and u in place of PS5's 3F^o row in the 2^3P assembly (S_spin, the Q_D
  rows counted twice; the row rule S16 uses), as S16 did with PS5's." PS6 gave a value (all seven checks pass).
  Its clause sets no further condition (no comparison of u, no widening), and S17 adds none: the other six parts
  stay as S16 (and S11) built them, and u is still combined linearly, u(S_spin) = the sum of the four Q_B and Q_C
  rows' u + 2 x the sum of the three Q_D rows' u.
- Nothing else changes. 2^3P: S_HR is rule SP7's and Q57 rule QP2's, as rules S15 and S16 used them (S16's stored
  entries "rule SP7 (as S14)" and "rule QP2 (as S10 to S14)"). Every other input, every expression, the form of u and
  the guards' arithmetic are those of rules S5, S6 and S7, used by importing their code unchanged
  (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with rule S8's and rule
  S10's helpers, rule S11's spin_parts and spin_sum, rule S15's replace_row and as_parts and rule S16's replace_row,
  as rule S16 did. 2^3S is not touched: its values stay rule S13's, and S17 writes none for it. He+(1s) has no input
  that changes; S17 copies its exact values from s7_values.json, as S13 to S16 did.
- Values for 2^3P (units alpha^7 m): E_SE = A + B h2 (rule S6's expression; S_spin enters with coefficient 1) and
  the total E_rad = A_T + B h2 (rule S7's). E_VP, E_rad2 and E_rad3 (rule S5's) do not contain S_spin, so they come
  out as rule S16's (and S14's), exactly. h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours
  or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S16: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written; a failure of guard (1) stops the rule before any evaluation):
  (1) ps6_value.json is rule PS6's: all seven of its checks pass and it has a value; its value and u are finite;
      its value is its row at the value row (10, 11, 8) and the last of its 3F^o sequence; its u is exactly the
      sum of its basis, state, order and noise terms (in that order, as PS6 adds them), and its basis term the
      largest of its three tails; its state term and its order term are rule PS5's stored ones, exactly (PS6
      carries both); its sequence is PS5's stored sequence followed by its value; the value and u it records as
      PS5's are PS5's stored ones; and the second-last entry of its sequence is PS5's stored value, the 3F^o row
      rule S16 used;
  (2) s5_values.json to s16_values.json passed all their guards; qp2_value.json is rule QP2's with all its checks
      passing (read by rule S10's helper) and is S16's stored Q57; pt1_value.json passes rule S11's guard (1); the
      S_HR of 2^3P that S16 stored as used ("rule SP7 (as S14)") is sp7_value.json's value and u, exactly, and S14
      stored it as not widened;
  (3) the split: S11's functions on the committed rule files, with S15's replace_row and PS3's stored row and then
      S16's replace_row and PS5's stored row, give S16's stored parts and S_spin of 2^3P (value and u) exactly;
      among those parts exactly one is "3Fo (Q_D)", rule PS5, factor 2, with PS5's stored value and u; S17's parts
      equal S16's but in that one part, which is PS6's value and u with factor 2;
  (4) with S16's inputs (SP7's S_HR, S16's S_spin and QP2's Q57) the code reproduces rule S16's stored 2^3P values
      (E_VP, E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (5) the inputs differ from those of (4) in S_spin only;
  (6) S_spin enters E_SE and the total with coefficient exactly 1 and no other term (in SymPy), so every term and
      the total are linear in it; each value changes from the one reproduced in (4) by its derivative times
      (S17's S_spin - S16's S_spin), to 1e-12 relative; and E_VP, E_rad2 and E_rad3, value and u_num, are exactly
      those reproduced in (4);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (8) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- As information only (no part of a value, u or guard): PS6 - PS5 for the 3F^o row against u(PS6) + u(PS5), and
  whether u(PS6) < u(PS5).
- Output: s17_values.json and s17_values_output.txt: the parts of S_spin (each row, its rule, factor, value and u)
  for S17 and for S16, S_spin as used and as replaced and the change; the 2^3P values with u, the values they
  replace (rule S16's) and the changes, the kHz values (rule S5's constants), the largest parts of u; 2^3S marked
  unchanged; He+ as stored.
- Use: from S17's push on, S17's values of E_SE and the total of 2^3P replace rule S16's wherever W5 compares them;
  2^3P's E_VP stays rule S14's (neither S15, S16 nor S17 changes it; guard 6). The per-term table (table_w5.py)
  needs a change for that; it is not made in this file. The same change lets the table's section 2 list PS6's
  3F^o (Q_D) row of 2^3P in place of PS5's, with PS5's row kept on record; no script has compared PS6's value with
  Table 3 before, so the table is the first to. The rows of S5 to S16 stay on record. The comparison of E_SE and
  the totals with PYP21 Table 5 still waits for the owner's decision on E_2. If S17 gives no value, the table keeps
  rule S16's.
What I knew when I wrote this rule: rule PS6's value and u (-0.000456968967, u 5.20e-5), PS5's (-0.000453612949,
u 5.97e-5) and PS3's (-0.000444908521, u 8.58e-5); rule S16's values; NOTES 75g's reading of S17's effect (S_spin of
2^3P moves by -6.71e-6 alpha^7 m, i.e. twice PS6 - PS5, and its u falls from 4.41e-4 to 4.25e-4; the 2^3P total's
joint u falls from 1.116e-3 to about 1.100e-3); the printed 3F^o row (Table 3: -0.000495) and NOTES 75g's arithmetic
from it: the table's 3F^o row goes from 0.69 U (PS5's) to 0.72 U, "agree" either way. So S17's change of each value
is known in advance as arithmetic on committed numbers; the rule fixes which input changes and nothing else.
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
import s11_spin_p as s11  # noqa: E402  (rule S11: the parts and the sum of S_spin of 2^3P)
import s15_spin_ps3 as s15  # noqa: E402  (rule S15: replace_row with PS3's row, as_parts)
import s16_spin_ps5 as s16  # noqa: E402  (rule S16: replace_row with PS5's row, the step S17 repeats with PS6's)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
ROW = s16.ROW  # "3Fo (Q_D)", the one part of S_spin that S17 replaces
NEW = "S17 (rule PS6's 3Fo row)"
CURRENT = s16.NEW  # "S16 (rule PS5's 3Fo row)", the key of the S_spin rule S16 used
SP7_KEY = s16.SP7_KEY  # "rule SP7 (as S14)", the S_HR of 2^3P as rules S15 and S16 stored it
QP2_KEY = s16.QP2_KEY  # "rule QP2 (as S10 to S14)", the Q57 of 2^3P as rules S15 and S16 stored it
DRY = (-0.00052, 2.0e-5)  # made up, far from any real value
PS6_CHECKS = ("1_quadrature_norm", "2_split", "3_negative", "4_noise_small", "5_inputs", "6_radius",
              "7_power_law")
STORED = ("s5", "s6", "s7", "s8", "s9", "s10", "s11", "s12", "s13", "s14", "s15", "s16")


def ps6_input(dry_run=False):
    """(value, u) of the 3F^o (Q_D) row of 2^3P by rule PS6, and guard (1)'s parts; None if guard (1) fails."""
    if dry_run:
        return DRY, {"(1) PS6 row (made up: dry run)": True}
    g = {}
    d = json.loads((HERE / "ps6_value.json").read_text())
    ps5 = json.loads((HERE / "ps5_value.json").read_text())
    c = d.get("checks", {})
    g["(1) PS6's file: rule PS6, all seven of its checks pass, it has a value"] = (
        d.get("rule") == "PS6" and sorted(c) == sorted(PS6_CHECKS) and all(c[k] is True for k in PS6_CHECKS)
        and d.get("has_value") is True)
    v, u = d.get("value"), d.get("u")
    seq = d.get("sequence")
    ok = (isinstance(v, float) and isinstance(u, float) and math.isfinite(v) and math.isfinite(u)
          and isinstance(seq, list) and len(seq) >= 3 and v == d.get("row_at_value_row") and v == seq[-1])
    p = d.get("parts", {})
    ok = ok and all(isinstance(p.get(k), float) for k in ("basis", "state", "order", "noise", "twice_step",
                                                          "one_over_omega_tail", "power_tail"))
    ok = ok and u == p["basis"] + p["state"] + p["order"] + p["noise"]
    ok = ok and p["basis"] == max(p["twice_step"], p["one_over_omega_tail"], p["power_tail"])
    g["(1) PS6's value and u finite, value its value row's, u the sum of its four terms"] = bool(ok)
    p5 = ps5.get("parts", {})
    carried = ok and p["state"] == p5.get("state") and p["order"] == p5.get("order")
    g["(1) PS6's state and order terms are PS5's, exactly"] = bool(carried)
    chain = (isinstance(seq, list) and seq == ps5.get("sequence", []) + [v]
             and d.get("ps5_value") == {"value": ps5.get("value"), "u": ps5.get("u")}
             and len(seq) >= 3 and seq[-2] == ps5.get("value"))
    g["(1) PS6's sequence is PS5's plus its value; PS5's value and u as stored; PS5's value second-last"] = bool(chain)
    good = all(g.values())
    return ((float(v), float(u)) if good else None), g


def replace_row(parts, row):
    """S16's parts of S_spin with the 3F^o (Q_D) part replaced by row = (value, u) from rule PS6, still counted twice."""
    return [(r, "PS6", 2, row[0], row[1]) if r == ROW else (r, ru, f, x, y) for r, ru, f, x, y in parts]


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in STORED}


def from_record(parts):
    return [(p["row"], p["rule"], p["factor"], p["value"], p["u"]) for p in parts]


def main(argv):
    dry = "--dry-run" in argv
    guards = {}
    row, g1 = ps6_input(dry)
    guards.update(g1)
    head = ["W5 task step 5, part 13 (rule S17, s17_spin_ps6.py): rule S16 for 2^3P with the 3F^o (Q_D) spin row",
            "from rule PS6",
            "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        head.append("DRY RUN: a made-up PS6 row; a test of the machinery; no value of rule S17.")
    if row is None:
        text = "\n".join(head + ["Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()),
                                 "All guards pass: False", "No value (guard (1) failed; nothing evaluated)."])
        print(text)
        return 1
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.q_symbol("S_spin")
    sv = stored()
    guards["(2) S5 to S16 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    s16v = sv["s16"]["values"][ST]
    qp2 = stored_q57("qp2", "QP2")
    guards["(2) QP2's checks pass and its value and u are S16's stored Q57"] = (
        s16v["Q57"][QP2_KEY] == {"value": qp2[0], "u": qp2[1]})
    pt1, gp = s11.pt1_input()
    guards["(2) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    sp7 = json.loads((HERE / "sp7_value.json").read_text())
    shr16 = s16v["S_HR"][SP7_KEY]
    guards["(2) the S_HR of 2^3P S16 used is SP7's stored value and u, which S14 stored as not widened"] = (
        shr16 == {"value": sp7["value"], "u": sp7["u"]}
        and sv["s14"]["values"][ST]["S_HR"]["use rule"]["widened"] is False)
    shr_used = (float(shr16["value"]), float(shr16["u"]))
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    ps3 = json.loads((HERE / "ps3_value.json").read_text())
    ps5 = json.loads((HERE / "ps5_value.json").read_text())
    ps3_row = (float(ps3["value"]), float(ps3["u"]))
    ps5_row = (float(ps5["value"]), float(ps5["u"]))
    parts11 = s11.spin_parts(pt1, ps1, ps2)
    parts16 = s16.replace_row(s15.replace_row(parts11, ps3_row), ps5_row)
    spin16 = s11.spin_sum(parts16)
    st16 = s16v["S_spin"][CURRENT]
    hit = [p for p in parts16 if p[0] == ROW]
    parts17 = replace_row(parts16, row)
    guards["(3) S16's stored parts and S_spin are reproduced; one 3Fo (Q_D) part, PS5's x2; only it changes"] = (
        from_record(st16["parts"]) == parts16 and spin16[0] == st16["value"] and spin16[1] == st16["u"]
        and hit == [(ROW, "PS5", 2, ps5_row[0], ps5_row[1])]
        and [p for p in parts17 if p[0] != ROW] == [p for p in parts16 if p[0] != ROW]
        and [p for p in parts17 if p[0] == ROW] == [(ROW, "PS6", 2, row[0], row[1])]
        and [p[0] for p in parts17] == [p[0] for p in parts16])
    spin17 = s11.spin_sum(parts17)
    guards["(6) S_spin enters E_SE and the total with coefficient 1, and no other term"] = (
        sp.simplify(sp.diff(terms["E_SE"], sym) - 1) == 0 and sp.simplify(sp.diff(total, sym) - 1) == 0
        and all(sym not in terms[t].free_symbols for t in TERMS if t != "E_SE"))
    guards["(7) h2 enters only through E_SE"] = all(s6.H2 not in e.free_symbols for e in terms.values())
    vals, g = s5.helium_inputs(ST)
    spin, sg = s6.spin_input(ST)
    vals["S_spin"] = spin
    guards.update({f"{ST}: {k}": v for k, v in list(g.items()) + list(sg.items())})
    q10 = vals["Q10"]
    b = -mp.mpf(q10[0]) / mp.pi
    guards[f"(7) {ST}: B is rule S6's stored B"] = rel_close(b, sv["s6"]["values"][ST]["B"])
    p0 = dict(vals)
    p0["Q57"] = qp2
    p0["S_spin"] = spin16
    p0["S_HR"] = shr_used
    per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
    guards["(4) rule S16's stored 2^3P values are reproduced with SP7's S_HR, S16's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, s16v))
    new = dict(p0)
    new["S_spin"] = spin17
    guards["(5) only S_spin changes from the inputs of (4)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["S_spin"]
    per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
    ds = mp.mpf(spin17[0]) - mp.mpf(spin16[0])
    lin, deriv = True, {}
    for name, expr in list(terms.items()) + [("total", total)]:
        v_new = per[name]["value"] if name != "total" else aT
        v_old = per0[name]["value"] if name != "total" else a0
        _, _, _, bud = s5.evaluate(expr, p0, const)
        dd = mp.mpf(bud["S_spin"]["dE_dx"]) if "S_spin" in bud else mp.mpf(0)
        deriv[name] = float(dd)
        lin = lin and rel_close(v_new, v_old + dd * ds)
    same = all(per[t]["value"] == per0[t]["value"] and per[t]["u_num"] == per0[t]["u_num"]
               for t in ("E_VP", "E_rad2", "E_rad3"))
    guards["(6) each change is the derivative times the change of S_spin; E_VP, E_rad2, E_rad3 exactly (4)'s"] = (
        lin and same)
    u_sum = sum(p["u_num"] for p in per.values())
    guards["(8) joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
    ok = all(bool(v) for v in guards.values())
    mhz = const["unit_MHz"]
    info = {"PS6_minus_PS5": row[0] - ps5_row[0], "u_PS6_plus_u_PS5": row[1] + ps5_row[1],
            "u_PS6_below_u_PS5": row[1] < ps5_row[1]}
    rec = {
        "S_spin": {NEW: {"value": spin17[0], "u": spin17[1], "parts": s15.as_parts(parts17)},
                   CURRENT: {"value": spin16[0], "u": spin16[1], "parts": s15.as_parts(parts16)},
                   "rule PS6 as stored (the 3Fo (Q_D) row, counted twice)": {"value": row[0], "u": row[1]},
                   "replaced 3Fo (Q_D) row (rule PS5)": {"value": ps5_row[0], "u": ps5_row[1]},
                   "information (not a guard)": info,
                   "change": spin17[0] - spin16[0], "change_u": spin17[1] - spin16[1],
                   "dE_dS_spin": deriv},
        "S_HR": {SP7_KEY: {"value": shr_used[0], "u": shr_used[1]}},
        "Q57": {QP2_KEY: {"value": qp2[0], "u": qp2[1]}},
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
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": s16v["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": "S16",
    }
    lines = list(head)
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        s = rec["S_spin"]
        lines.append(f"{ST} S_spin, the parts (row, rule, factor, value, u): rule S17 | rule S16")
        for a, c in zip(s[NEW]["parts"], s[CURRENT]["parts"]):
            lines.append(f"  {a['row']:<11} {a['rule']} x{a['factor']}: {a['value']:.12f} (u {a['u']:.2e}) | "
                         f"{c['rule']} x{c['factor']}: {c['value']:.12f} (u {c['u']:.2e})")
        lines.append(f"{ST} S_spin: {s[NEW]['value']:.12f} (u {s[NEW]['u']:.3e}), replacing "
                     f"{s[CURRENT]['value']:.12f} (u {s[CURRENT]['u']:.3e}); change {s['change']:+.6e} "
                     f"(u {s['change_u']:+.3e})")
        lines.append(f"  information (not a guard): PS6 - PS5 for the 3Fo (Q_D) row = {info['PS6_minus_PS5']:+.3e} "
                     f"against u(PS6) + u(PS5) = {info['u_PS6_plus_u_PS5']:.3e}; u(PS6) < u(PS5): "
                     f"{info['u_PS6_below_u_PS5']}")
        lines.append("  dE/dS_spin: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_spin"].items()))
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S16); change {t['change']}")
        e = rec["E_SE"]
        lines.append(f"{ST} E_SE = A + B h2: A = {e['A']} (u {e['u_num_A']}), B = {e['B']} (u {e['u_B']}); "
                     f"A = {e['A_kHz']} kHz (u {e['u_num_A_kHz']})")
        t = rec["total"]
        lines.append(f"{ST} E_rad = A_T + B h2: A_T = {t['A_T']} (joint u {t['u_num_A_T_joint']}; was "
                     f"{t['replaces_A_T']}, u {t['replaces_u_num_joint']}); A_T = {t['A_T_kHz']} kHz "
                     f"(u {t['u_num_A_T_kHz']}; change {t['change_kHz']} kHz)")
        lines.append(f"{ST} largest u parts of A_T: " +
                     ", ".join(f"{k} {v:.2e}" for k, v in rec["largest_u_parts_of_A_T"].items()))
        lines.append("2^3S: unchanged, rule S13 (s13_values.json).")
        lines.append("He+(1S): rules S5 to S7 (no input changes).")
    else:
        lines.append("No value (a guard failed).")
    text = "\n".join(lines)
    print(text)
    if not dry and ok:
        out = {"rule": "S17",
               "label": "estimates; rule S16 for 2^3P with the 3Fo (Q_D) spin row from rule PS6; h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s17_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s17_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
