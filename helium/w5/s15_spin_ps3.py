#!/usr/bin/env python3
"""W5 task step 5, part 11: rule S14 re-applied for 2^3P with one input changed, the 3F^o (Q_D) spin row of S_spin
from rule PS3. Rule S15 (below) was pushed in this file before any value of S15 existed. Rule PS3's value (W5 run 64)
did exist.

    python helium/w5/s15_spin_ps3.py              # applies rule S15 once: writes s15_values.json and s15_values_output.txt
    python helium/w5/s15_spin_ps3.py --dry-run    # the same code with a made-up PS3 row (machinery only; no file)

Rule S15
--------
- What changes: for 2^3P only, the input S_spin (value and u), in one of its seven parts. Rule S14 takes S_spin of
  2^3P from rule S11 (s11_spin_p.spin_parts and spin_sum on the committed rule files; S14's entry "rule S11 (as S12,
  S13)"): PT1's 3P^o (Q_B) and 1P^o (Q_C) rows, PS1's 3D^o (Q_B) and 1D^o (Q_C) rows, and PS2's three Q_D rows
  (3P^o, 3D^o, 3F^o) counted twice (Q'_D = 2 Q_D, NOTES 15e), with u combined linearly. S15 takes the 3F^o (Q_D)
  row, value and u, from rule PS3 (ps3_value.json, W5 run 64: PS2's 3F^o code path on 3F^o bases up to Omega_F = 8)
  in place of PS2's 3F^o row, still counted twice. This is the use PS3's docstring allows (ps3_fo_rows_p.py, pushed
  in 97b9a94 before any PS3 row existed): "a later rule, pushed before its values, may put PS3's value and u in place
  of PS2's 3F^o row in the 2^3P assembly (S_spin, the Q_D rows counted twice), as rule S11 did with PT1's rows. PS2's
  3P^o and 3D^o rows of Q_D stay as they are." PS3's clause sets no further condition (no comparison of u, no
  widening), and S15 adds none: the other six parts stay as S11 built them, and u is still combined linearly,
  u(S_spin) = the sum of the four Q_B and Q_C rows' u + 2 x the sum of the three Q_D rows' u.
- Nothing else changes. 2^3P: S_HR is rule SP7's, as rule S14 used it (S14's stored entry "S14 (rule SP7)"), and
  Q57 is rule QP2's, as in rules S10 to S14. Every other input, every expression, the form of u and the guards are
  those of rules S5, S6 and S7, used by importing their code unchanged (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate,
  s6_se.spin_input, s7_total.expressions), with rule S8's and rule S10's helpers and rule S11's spin_parts and
  spin_sum, as rules S8 to S14 did. 2^3S is not touched: its values stay rule S13's, and S15 writes none for it.
  He+(1s) has no input that changes; S15 copies its exact values from s7_values.json, as S13 and S14 did.
- Values for 2^3P (units alpha^7 m): E_SE = A + B h2 (rule S6's expression; S_spin enters with coefficient 1) and
  the total E_rad = A_T + B h2 (rule S7's). E_VP, E_rad2 and E_rad3 (rule S5's) do not contain S_spin, so they come
  out as rule S14's, exactly. h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours or the
  paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S14: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written):
  (1) ps3_value.json is rule PS3's: all seven of its checks pass and it has a value; its value and u are finite;
      its value is its row at the value row (10, 8, 8) and the last of its 3F^o sequence; its u is exactly the sum
      of its basis, state, order and noise terms (in that order, as PS3 adds them), and its basis term is the
      largest of its three tails; the first row of its sequence, (10, 4, 8), and the PS2 row its check (5) compared
      are PS2's stored 3F^o value, exactly;
  (2) s5_values.json to s14_values.json passed all their guards; qp2_value.json is rule QP2's with all its checks
      passing (read by rule S10's helper); pt1_value.json passes rule S11's guard (1); the S_HR of 2^3P that S14
      stored as used ("S14 (rule SP7)") is sp7_value.json's value and u, exactly, not widened;
  (3) the split: S11's functions on the committed rule files give S14's stored S_spin of 2^3P (value and u)
      exactly; among S11's seven parts exactly one is "3Fo (Q_D)", rule PS2, factor 2, with PS2's stored 3F^o
      value and u; S15's parts equal S11's but in that one part, which is PS3's value and u with factor 2;
  (4) with S14's inputs (SP7's S_HR, S11's S_spin and QP2's Q57) the code reproduces rule S14's stored 2^3P values
      (E_VP, E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (5) the inputs differ from those of (4) in S_spin only;
  (6) S_spin enters E_SE and the total with coefficient exactly 1 and no other term (in SymPy), so every term and
      the total are linear in it; each value changes from the one reproduced in (4) by its derivative times
      (S15's S_spin - S14's S_spin), to 1e-12 relative; and E_VP, E_rad2 and E_rad3, value and u_num, are exactly
      those reproduced in (4);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (8) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- As information only (no part of a value, u or guard): |PS3 - PS2| for the 3F^o row against u(PS3) + u(PS2), and
  whether u(PS3) < u(PS2).
- Output: s15_values.json and s15_values_output.txt: the parts of S_spin (each row, its rule, factor, value and u)
  for S15 and for S14 (rule S11's), S_spin as used and as replaced and the change; the 2^3P values with u, the
  values they replace (rule S14's) and the changes, the kHz values (rule S5's constants), the largest parts of u;
  2^3S marked unchanged; He+ as stored.
- Use: from S15's push on, S15's values of E_SE and the total of 2^3P replace rule S14's wherever W5 compares them;
  2^3P's E_VP stays rule S14's (S15 does not change it; guard 6). The per-term table (table_w5.py) needs a change
  for that; it is not made in this file. The same change lets the table's section 2 list PS3's 3F^o (Q_D) row of
  2^3P in place of PS2's, with PS2's row kept on record; no script has compared PS3's value with Table 3 before, so
  the table is the first to. The rows of S5 to S14 stay on record. The comparison of E_SE and the totals with PYP21
  Table 5 still waits for the owner's decision on E_2. If S15 gives no value, the table keeps rule S14's.
What I knew when I wrote this rule: rule PS3's value and u (-0.000444908521, u 8.58e-5) and PS2's 3F^o row
(-0.000411191181, u 1.75e-4); NOTES 73d's reading of S15's effect (S_spin of 2^3P moves by -6.74e-5 alpha^7 m and
its u falls from 6.72e-4 to 4.93e-4; the 2^3P total's joint u falls by about 1.8e-4, from 1.347e-3); the printed
3F^o row (Table 3: -0.000495, read in table_w5_output.txt in W5 run 64 after PS3's push) and NOTES 73d's arithmetic
from it: the table's 3F^o row goes from 0.48 U (PS2's) to 0.58 U, "agree" either way. So S15's change of each value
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
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
ROW = "3Fo (Q_D)"  # the one part of S_spin that S15 replaces (s11_spin_p.spin_parts' label)
NEW = "S15 (rule PS3's 3Fo row)"
CURRENT = "rule S11 (as S12 to S14)"
SP7_KEY = "S14 (rule SP7)"  # the S_HR of 2^3P as rule S14 used it
DRY = (-0.00050, 1.0e-5)  # made up, far from any real value
PS3_CHECKS = ("1_quadrature_norm", "2_split", "3_negative", "4_noise_small", "5_reproduces_ps2", "6_radius",
              "7_power_law")


def ps3_input(dry_run=False):
    """(value, u) of the 3F^o (Q_D) row of 2^3P by rule PS3, and guard (1)'s parts."""
    if dry_run:
        return DRY, {"(1) PS3 row (made up: dry run)": True}
    g = {}
    d = json.loads((HERE / "ps3_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    c = d.get("checks", {})
    g["(1) PS3's file: rule PS3, all seven of its checks pass, it has a value"] = (
        d.get("rule") == "PS3" and sorted(c) == sorted(PS3_CHECKS) and all(c[k] is True for k in PS3_CHECKS)
        and d.get("has_value") is True)
    v, u = d.get("value"), d.get("u")
    ok = (isinstance(v, float) and isinstance(u, float) and math.isfinite(v) and math.isfinite(u)
          and v == d.get("row_at_value_row") and v == d.get("sequence", [None])[-1])
    p = d.get("parts", {})
    ok = ok and all(isinstance(p.get(k), float) for k in ("basis", "state", "order", "noise", "twice_step",
                                                          "one_over_omega_tail", "power_tail"))
    ok = ok and u == p["basis"] + p["state"] + p["order"] + p["noise"]
    ok = ok and p["basis"] == max(p["twice_step"], p["one_over_omega_tail"], p["power_tail"])
    g["(1) PS3's value and u finite, value its value row's, u the sum of its four terms"] = bool(ok)
    v2 = ps2["rows"]["3Fo"]["value"]
    g["(1) PS3's first row and the PS2 row of its check (5) are PS2's stored 3F^o value"] = (
        d.get("sequence", [None])[0] == v2 and d.get("reproduction", {}).get("ps2_row") == v2)
    new = (float(v), float(u)) if ok else (float("nan"), float("nan"))
    return new, g


def replace_row(parts, row):
    """S11's parts of S_spin with the 3F^o (Q_D) part replaced by row = (value, u), still counted twice."""
    return [(r, "PS3", 2, row[0], row[1]) if r == ROW else (r, ru, f, x, y) for r, ru, f, x, y in parts]


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text())
            for k in ("s5", "s6", "s7", "s8", "s9", "s10", "s11", "s12", "s13", "s14")}


def as_parts(parts):
    return [{"row": r, "rule": ru, "factor": f, "value": x, "u": y} for r, ru, f, x, y in parts]


def main(argv):
    dry = "--dry-run" in argv
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.q_symbol("S_spin")
    guards = {}
    row, g1 = ps3_input(dry)
    guards.update(g1)
    sv = stored()
    guards["(2) S5 to S14 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    qp2 = stored_q57("qp2", "QP2")
    pt1, gp = s11.pt1_input()
    guards["(2) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    sp7 = json.loads((HERE / "sp7_value.json").read_text())
    s14v = sv["s14"]["values"][ST]
    shr = s14v["S_HR"]
    guards["(2) the S_HR of 2^3P S14 used is SP7's stored value and u, not widened"] = (
        shr[SP7_KEY] == {"value": sp7["value"], "u": sp7["u"]} and shr["use rule"]["widened"] is False)
    shr_used = (float(shr[SP7_KEY]["value"]), float(shr[SP7_KEY]["u"]))
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    parts11 = s11.spin_parts(pt1, ps1, ps2)
    spin11 = s11.spin_sum(parts11)
    st14 = s14v["S_spin"]["rule S11 (as S12, S13)"]
    r2 = ps2["rows"]["3Fo"]
    hit = [p for p in parts11 if p[0] == ROW]
    parts15 = replace_row(parts11, row)
    guards["(3) S11's functions give S14's stored S_spin; one 3Fo (Q_D) part, PS2's x2; only it changes"] = (
        spin11[0] == st14["value"] and spin11[1] == st14["u"]
        and hit == [(ROW, "PS2", 2, float(r2["value"]), float(r2["u"]))]
        and [p for p in parts15 if p[0] != ROW] == [p for p in parts11 if p[0] != ROW]
        and [p for p in parts15 if p[0] == ROW] == [(ROW, "PS3", 2, row[0], row[1])]
        and [p[0] for p in parts15] == [p[0] for p in parts11])
    spin15 = s11.spin_sum(parts15)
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
    p0["S_spin"] = spin11
    p0["S_HR"] = shr_used
    per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
    guards["(4) rule S14's stored 2^3P values are reproduced with SP7's S_HR, S11's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, s14v))
    new = dict(p0)
    new["S_spin"] = spin15
    guards["(5) only S_spin changes from the inputs of (4)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["S_spin"]
    per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
    ds = mp.mpf(spin15[0]) - mp.mpf(spin11[0])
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
    info = {"PS3_minus_PS2": row[0] - float(r2["value"]), "u_PS3_plus_u_PS2": row[1] + float(r2["u"]),
            "u_PS3_below_u_PS2": row[1] < float(r2["u"])}
    rec = {
        "S_spin": {NEW: {"value": spin15[0], "u": spin15[1], "parts": as_parts(parts15)},
                   CURRENT: {"value": spin11[0], "u": spin11[1], "parts": as_parts(parts11)},
                   "rule PS3 as stored (the 3Fo (Q_D) row, counted twice)": {"value": row[0], "u": row[1]},
                   "replaced 3Fo (Q_D) row (rule PS2)": {"value": float(r2["value"]), "u": float(r2["u"])},
                   "information (not a guard)": info,
                   "change": spin15[0] - spin11[0], "change_u": spin15[1] - spin11[1],
                   "dE_dS_spin": deriv},
        "S_HR": {"rule SP7 (as S14)": {"value": shr_used[0], "u": shr_used[1]}},
        "Q57": {"rule QP2 (as S10 to S14)": {"value": qp2[0], "u": qp2[1]}},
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
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": s14v["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": "S14",
    }
    lines = ["W5 task step 5, part 11 (rule S15, s15_spin_ps3.py): rule S14 for 2^3P with the 3F^o (Q_D) spin row",
             "from rule PS3",
             "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        lines.append("DRY RUN: a made-up PS3 row; a test of the machinery; no value of rule S15.")
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        s = rec["S_spin"]
        lines.append(f"{ST} S_spin, the parts (row, rule, factor, value, u): rule S15 | rule S11 (as in S12 to S14)")
        for a, c in zip(s[NEW]["parts"], s[CURRENT]["parts"]):
            lines.append(f"  {a['row']:<11} {a['rule']} x{a['factor']}: {a['value']:.12f} (u {a['u']:.2e}) | "
                         f"{c['rule']} x{c['factor']}: {c['value']:.12f} (u {c['u']:.2e})")
        lines.append(f"{ST} S_spin: {s[NEW]['value']:.12f} (u {s[NEW]['u']:.3e}), replacing "
                     f"{s[CURRENT]['value']:.12f} (u {s[CURRENT]['u']:.3e}); change {s['change']:+.6e} "
                     f"(u {s['change_u']:+.3e})")
        lines.append(f"  information (not a guard): PS3 - PS2 for the 3Fo (Q_D) row = {info['PS3_minus_PS2']:+.3e} "
                     f"against u(PS3) + u(PS2) = {info['u_PS3_plus_u_PS2']:.3e}; u(PS3) < u(PS2): "
                     f"{info['u_PS3_below_u_PS2']}")
        lines.append("  dE/dS_spin: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_spin"].items()))
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S14); change {t['change']}")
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
        out = {"rule": "S15",
               "label": "estimates; rule S14 for 2^3P with the 3Fo (Q_D) spin row from rule PS3; h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s15_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s15_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
