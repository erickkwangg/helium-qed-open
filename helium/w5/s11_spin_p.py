#!/usr/bin/env python3
"""W5 task step 5, part 7: rules S5 to S10 re-applied with one more input changed, two spin rows of 2^3P from
rule PT1. Rule S11 (below) was pushed in this file before any value of S11 existed. Rule PT1's values (W5 run 44)
did exist, and so did its comparison.

    python helium/w5/s11_spin_p.py              # applies rule S11 once: writes s11_values.json and s11_values_output.txt
    python helium/w5/s11_spin_p.py --dry-run    # the same code with made-up PT1 rows (machinery only; no file)

Rule S11
--------
- What changes: for 2^3P only, rule S6's input S_spin (value and u). Rule S6 takes it as rule PS1's sum of the four
  Q_B and Q_C rows (3P^o, 3D^o, 1P^o, 1D^o; ps1_value.json) plus twice the sum of rule PS2's three Q_D rows
  (ps2_value.json), with u combined linearly (NOTES 15e). S11 takes the 3P^o (Q_B) and 1P^o (Q_C) rows, value and u,
  from rule PT1 (pt1_value.json: a transformed second-order sum, W5 run 44), each row as PT1 states it (the variant
  PT1 chose), in place of PS1's. The 3D^o and 1D^o rows stay PS1's, the three Q_D rows stay PS2's (counted twice),
  and u is still combined linearly: u(S_spin) = sum of the four Q_B and Q_C rows' u + 2 x the sum of PS2's three u.
  Nothing else changes: Q57 of 2^3P is rule QP2's, as in rule S10; every other input, every expression, the form of
  u and the guards are those of rules S5, S6 and S7, used by importing their code unchanged
  (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with rule S8's and rule
  S10's helpers, as rules S8 to S10 did. 2^3S keeps rule S9's values: S11 recomputes them with QS1's Q57 only as a
  guard. He+(1s) has no input that changes; S11 copies its exact values from s7_values.json.
- Values for 2^3P (units alpha^7 m): E_VP (rule S5's expression), E_SE = A + B h2 (rule S6's), E_rad2 and E_rad3
  (rule S5's), and the total E_rad = A_T + B h2 (rule S7's). Only E_SE and the total contain S_spin (guard 6), so
  E_VP, E_rad2 and E_rad3 come out as rule S10's. h2 (E_2's coefficient) stays a symbol; no value of it is used
  here, ours or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S10: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written):
  (1) pt1_value.json is rule PT1's: its six global checks (1) to (6) pass; for each of the two rows the variant PT1
      chose has checks (7) and (8) passing, check (9) passes, the row's value and u are that variant's, and both
      are finite;
  (2) s5_values.json to s10_values.json passed all their guards; qp2_value.json and qs1_value.json are rules QP2's
      and QS1's with all their checks passing (read by rule S10's helper);
  (3) the split: with PS1's rows in all four places, this rule's sum gives rule S6's S_spin of 2^3P (value and u,
      from s6_se.spin_input) to 1e-12 relative, and PS1's stored sum is the sum of its four rows (value and u) to
      1e-12 relative; so S11 replaces exactly PS1's 3P^o and 1P^o rows;
  (4) for 2^3P the inputs differ from rule S10's (rule S5's helium_inputs, S6's S_spin, QP2's Q57) in S_spin only;
  (5) with S6's S_spin and QP2's Q57 the code reproduces rule S10's stored 2^3P values (E_VP, E_rad2, E_rad3, A,
      A_T) to 1e-12 relative; for 2^3S, with QS1's Q57 it reproduces rule S9's stored values likewise;
  (6) S_spin enters E_SE and the total with coefficient exactly 1 and no other term (in SymPy), so every term and
      the total are linear in it; and each 2^3P value changes from rule S10's by its derivative times
      (S11's S_spin - S6's S_spin), to 1e-12 relative (E_VP, E_rad2 and E_rad3 not at all);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative, for both states;
  (8) the joint u_num of the 2^3P total is not larger than the sum of the four terms' u_num.
- Output: s11_values.json and s11_values_output.txt: the parts of S_spin (each row, its rule, factor, value and u)
  for S11 and for rule S6; the 2^3P values with u, the values they replace (rule S10's) and the changes, the kHz
  values (rule S5's constants), the largest parts of u; 2^3S as rule S9's; He+ as stored.
- Use: from S11's push on, S11's 2^3P values of E_SE and the total replace rule S10's wherever W5 compares them;
  2^3P's E_VP stays rule S10's (S11 does not change it). The per-term table (table_w5.py) needs a change for that;
  it is not made in this file. The same change lets the table's section 2 list PT1's 3P^o and 1P^o rows in place
  of PS1's, with PS1's kept on record. The rows of S5 to S10 stay on record. The comparison of E_SE and the total
  with PYP21 Table 5 still waits for the owner's decision on E_2. If PT1's file fails guard (1), S11 gives no
  value, and the table keeps rule S10's 2^3P values.
What I knew when I wrote this rule: rule PT1's rows and values, pushed in W5 run 44, and its comparison
(compare_pt1_output.txt: both rows agree with PS1's and with twice the printed rows); NOTES 53f's reading of what
S11 will do (2^3P's E_SE and total move by -1.94e-3 alpha^7 m, and the total's u falls from 6.67e-3 to about
4.3e-3); Table 5 and every earlier comparison. So S11's change of each 2^3P value is known in advance, as
arithmetic on committed numbers; the rule fixes which inputs change and nothing else.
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
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
STATES = ("2^3S", "2^3P")
TERMS = s7.TERMS
CHANGED = ("2^3P", "S_spin")
PT1_ROWS = ("3Po", "1Po")  # the two rows rule PT1 supplies, in PS1's labels
PS1_ROWS = ("3Po", "3Do", "1Po", "1Do")  # Q_B: 3Po, 3Do; Q_C: 1Po, 1Do (factor 1, NOTES 15e)
PS2_ROWS = ("3Po", "3Do", "3Fo")  # Q_D (factor 2, NOTES 15e)
FAMILY = {"3Po": "Q_B", "3Do": "Q_B", "1Po": "Q_C", "1Do": "Q_C"}
OLD = "S10 (rule S6's: rules PS1 and PS2)"  # the key of the S_spin that rules S6 to S10 used


def pt1_input(dry_run=False):
    """{label: (value, u)} of PT1's 3P^o and 1P^o rows, and guard (1)."""
    if dry_run:
        return {"3Po": (-0.0160, 1.0e-4), "1Po": (-0.0570, 1.0e-6)}, {"(1) PT1 rows (made up: dry run)": True}
    d = json.loads((HERE / "pt1_value.json").read_text())
    checks = d.get("checks", {})
    ok = d.get("rule") == "PT1" and len(checks) == 6 and all(c[0] is True for c in checks.values())
    out = {}
    for lab in PT1_ROWS:
        r = d.get("rows", {}).get(lab, {})
        var = r.get("variant")
        vd = r.get("variants", {}).get(var, {})
        v, u = r.get("value"), r.get("u")
        good = (var in ("nuclear", "full") and r.get("check9") is True and vd.get("check7") is True
                and vd.get("check8") is True and v is not None and u is not None
                and math.isfinite(v) and math.isfinite(u) and vd.get("value") == v and vd.get("u") == u)
        ok = ok and good
        out[lab] = (float(v), float(u)) if good else (float("nan"), float("nan"))
    return out, {"(1) PT1's two rows: its checks (1) to (9) pass, values finite": ok}


def spin_parts(pt1, ps1, ps2):
    """The parts of S_spin(2^3P): [(row, rule, factor, value, u)], PT1's rows where given, else PS1's and PS2's."""
    parts = []
    for lab in PS1_ROWS:
        if lab in pt1:
            parts.append((f"{lab} ({FAMILY[lab]})", "PT1", 1, pt1[lab][0], pt1[lab][1]))
        else:
            r = ps1["rows"][lab]
            parts.append((f"{lab} ({FAMILY[lab]})", "PS1", 1, float(r["value"]), float(r["u"])))
    for lab in PS2_ROWS:
        r = ps2["rows"][lab]
        parts.append((f"{lab} (Q_D)", "PS2", 2, float(r["value"]), float(r["u"])))
    return parts


def spin_sum(parts):
    """(value, u) of S_spin from its parts: u combined linearly, as rule S6."""
    v = math.fsum(f * x for _, _, f, x, _ in parts)
    u = math.fsum(f * y for _, _, f, _, y in parts)
    return v, u


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in ("s5", "s6", "s7", "s8", "s9", "s10")}


def main(argv):
    dry = "--dry-run" in argv
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.q_symbol("S_spin")
    guards = {}
    pt1, g1 = pt1_input(dry)
    guards.update(g1)
    sv = stored()
    guards["(2) S5 to S10 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    qp2 = stored_q57("qp2", "QP2")
    qs1 = stored_q57("qs1", "QS1")
    guards["(6) S_spin enters E_SE and the total with coefficient 1, and no other term"] = (
        sp.simplify(sp.diff(terms["E_SE"], sym) - 1) == 0 and sp.simplify(sp.diff(total, sym) - 1) == 0
        and all(sym not in terms[t].free_symbols for t in TERMS if t != "E_SE"))
    guards["(7) h2 enters only through E_SE"] = all(s6.H2 not in e.free_symbols for e in terms.values())
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    old_parts, new_parts = spin_parts({}, ps1, ps2), spin_parts(pt1, ps1, ps2)
    old_sum, new_sum = spin_sum(old_parts), spin_sum(new_parts)
    s6_spin, _ = s6.spin_input("2^3P")
    ps1_rows_sum = (math.fsum(float(ps1["rows"][k]["value"]) for k in PS1_ROWS),
                    math.fsum(float(ps1["rows"][k]["u"]) for k in PS1_ROWS))
    guards["(3) with PS1's rows the split gives rule S6's S_spin of 2^3P; PS1's sum is its four rows"] = (
        rel_close(old_sum[0], s6_spin[0]) and rel_close(old_sum[1], s6_spin[1])
        and rel_close(ps1_rows_sum[0], ps1["sum"]["value"]) and rel_close(ps1_rows_sum[1], ps1["sum"]["u"])
        and [p[1] for p in new_parts].count("PT1") == len(PT1_ROWS))
    results = {}
    for st in STATES:
        vals, g = s5.helium_inputs(st)
        spin, sg = s6.spin_input(st)
        vals["S_spin"] = spin
        guards.update({f"{st}: {k}": v for k, v in list(g.items()) + list(sg.items())})
        s6v = sv["s6"]["values"][st]
        q10 = vals["Q10"]
        b = -mp.mpf(q10[0]) / mp.pi
        guards[f"(7) {st}: B is rule S6's stored B"] = rel_close(b, s6v["B"])
        if st != CHANGED[0]:
            p9 = dict(vals)
            p9["Q57"] = qs1
            per9, a9, _, _, _ = evaluate_state(terms, total, p9, const)
            guards[f"(5) {st}: rule S9's stored values are reproduced with QS1's Q57"] = reproduces(
                per9, a9, sv["s9"]["values"][st])
            continue
        p10 = dict(vals)
        p10["Q57"] = qp2
        per10, a10, _, _, _ = evaluate_state(terms, total, p10, const)
        s10v = sv["s10"]["values"][st]
        guards[f"(5) {st}: rule S10's stored values are reproduced with S6's S_spin and QP2's Q57"] = reproduces(
            per10, a10, s10v)
        new = dict(p10)
        new["S_spin"] = new_sum
        guards[f"(4) {st}: only S_spin changes from rule S10's inputs"] = sorted(
            k for k in p10 if new[k] != p10[k]) == ["S_spin"]
        per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
        ds = mp.mpf(new_sum[0]) - mp.mpf(spin[0])
        lin = True
        for name, expr in list(terms.items()) + [("total", total)]:
            v_new = per[name]["value"] if name != "total" else aT
            v_old = per10[name]["value"] if name != "total" else a10
            _, _, _, bud = s5.evaluate(expr, p10, const)
            d = mp.mpf(bud["S_spin"]["dE_dx"]) if "S_spin" in bud else mp.mpf(0)
            lin = lin and rel_close(v_new, v_old + d * ds)
        guards[f"(6) {st}: each change from rule S10 is the derivative times the change of S_spin"] = lin
        u_sum = sum(p["u_num"] for p in per.values())
        guards[f"(8) {st}: joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
        mhz = const["unit_MHz"]
        results[st] = {
            "S_spin": {"S11": {"value": new_sum[0], "u": new_sum[1],
                               "parts": [{"row": r, "rule": ru, "factor": f, "value": x, "u": y}
                                         for r, ru, f, x, y in new_parts]},
                       OLD: {"value": spin[0], "u": spin[1],
                             "parts": [{"row": r, "rule": ru, "factor": f, "value": x, "u": y}
                                       for r, ru, f, x, y in old_parts]},
                       "change": new_sum[0] - spin[0]},
            "Q57": {"rule QP2 (as S10)": {"value": qp2[0], "u": qp2[1]}},
            "terms": {k: {"value": mp.nstr(p["value"], 15), "u_num": f"{p['u_num']:.3e}",
                          "replaces": mp.nstr(per10[k]["value"], 15),
                          "replaces_u_num": f"{per10[k]['u_num']:.3e}",
                          "change": mp.nstr(p["value"] - per10[k]["value"], 6)} for k, p in per.items()},
            "E_SE": {"A": mp.nstr(per["E_SE"]["value"], 15), "u_num_A": f"{per['E_SE']['u_num']:.3e}",
                     "B": mp.nstr(b, 15), "u_B": f"{q10[1] / math.pi:.2e}",
                     "A_kHz": mp.nstr(per["E_SE"]["value"] * mhz * 1000, 10),
                     "u_num_A_kHz": f"{per['E_SE']['u_num'] * float(mhz) * 1000:.3e}"},
            "total": {"A_T": mp.nstr(aT, 15), "u_num_A_T_joint": f"{u_joint:.3e}",
                      "u_num_sum_of_terms": f"{u_sum:.3e}", "u_B50": f"{ub_T:.2e}", "B": mp.nstr(b, 15),
                      "replaces_A_T": mp.nstr(a10, 15), "replaces_u_num_joint": s10v["total"]["u_num_A_T_joint"],
                      "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                      "change_kHz": mp.nstr((aT - a10) * mhz * 1000, 6)},
            "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                       sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        }
    ok = all(bool(v) for v in guards.values())
    lines = ["W5 task step 5, part 7 (rule S11, s11_spin_p.py): rules S5 to S10 with the 3P^o and 1P^o spin rows of",
             "2^3P from rule PT1",
             "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        lines.append("DRY RUN: made-up PT1 rows; a test of the machinery; no value of rule S11.")
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        r = results["2^3P"]
        s = r["S_spin"]
        lines.append("2^3P S_spin, the parts (row, rule, factor, value, u): rule S11 | rule S6 (as in S10)")
        for a, c in zip(s["S11"]["parts"], s[OLD]["parts"]):
            lines.append(f"  {a['row']:<11} {a['rule']} x{a['factor']}: {a['value']:.12f} (u {a['u']:.2e}) | "
                         f"{c['rule']} x{c['factor']}: {c['value']:.12f} (u {c['u']:.2e})")
        lines.append(f"2^3P S_spin: {s['S11']['value']:.12f} (u {s['S11']['u']:.3e}), replacing "
                     f"{s[OLD]['value']:.12f} (u {s[OLD]['u']:.3e}); change {s['change']:.6e}")
        for k in TERMS:
            t = r["terms"][k]
            lines.append(f"2^3P {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}); "
                         f"change {t['change']}")
        e = r["E_SE"]
        lines.append(f"2^3P E_SE = A + B h2: A = {e['A']} (u {e['u_num_A']}), B = {e['B']} (u {e['u_B']}); "
                     f"A = {e['A_kHz']} kHz (u {e['u_num_A_kHz']})")
        t = r["total"]
        lines.append(f"2^3P E_rad = A_T + B h2: A_T = {t['A_T']} (joint u {t['u_num_A_T_joint']}; was {t['replaces_A_T']}, "
                     f"u {t['replaces_u_num_joint']}); A_T = {t['A_T_kHz']} kHz (u {t['u_num_A_T_kHz']}; "
                     f"change {t['change_kHz']} kHz)")
        lines.append("2^3P largest u parts of A_T: " + ", ".join(f"{k} {v:.2e}" for k, v in r["largest_u_parts_of_A_T"].items()))
        lines.append("2^3S: unchanged from rule S9 (s9_values.json; reproduced with QS1's Q57). He+(1S): rules S5 to S7.")
    else:
        lines.append("No value (a guard failed).")
    text = "\n".join(lines)
    print(text)
    if not dry and ok:
        out = {"rule": "S11",
               "label": "estimates; rules S5 to S10 with the 3P^o and 1P^o spin rows of 2^3P from rule PT1; h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {"2^3P": results["2^3P"],
                          "2^3S": "unchanged: rule S9 (s9_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s11_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s11_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
