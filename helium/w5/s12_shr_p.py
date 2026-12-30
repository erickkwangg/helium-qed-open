#!/usr/bin/env python3
"""W5 task step 5, part 8: rules S5 to S11 re-applied with one more input changed, S_HR of 2^3P from rule SP5.
Rule S12 (below) was pushed in this file before any value of S12 existed. Rule SP5's value (W5 run 48) did exist.

    python helium/w5/s12_shr_p.py              # applies rule S12 once: writes s12_values.json and s12_values_output.txt
    python helium/w5/s12_shr_p.py --dry-run    # the same code with a made-up SP5 value (machinery only; no file)

Rule S12
--------
- What changes: for 2^3P only, the input S_HR (value and u). Rules S5 to S11 take it from rule SP3 (sp3_value.json,
  through s5_vp_rad.helium_inputs). What replaces it was fixed in rule SP4's docstring (sp4_shr_p.py, pushed in
  2a47f7a before any of its rows) and carried word for word by rule SP5 (same file, pushed in 72e556f): if SP5 gives
  a value (sp5_value.json: rule SP5, its six checks passing; rule SP4 gives none, sp4_value.json), S12 puts SP5's
  value and u in place of SP3's if and only if u(SP5) < u(SP3); and if |SP5 - SP3| > u(SP5) + u(SP3), it adds
  |SP5 - SP3| to the u it uses. Otherwise SP3 stays, and S12 gives no value (it writes nothing). S12 applies that
  use rule in code (use_rule below), on the two committed files.
- Nothing else changes. S_spin of 2^3P is rule S11's (rule PT1's 3P^o and 1P^o rows, rule PS1's 3D^o and 1D^o rows,
  rule PS2's three Q_D rows counted twice, u combined linearly), built by S11's own functions (s11_spin_p.pt1_input,
  spin_parts, spin_sum, imported unchanged). Q57 of 2^3P is rule QP2's, as in rules S10 and S11. Every other input,
  every expression, the form of u and the guards are those of rules S5, S6 and S7, used by importing their code
  unchanged (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with rule S8's
  and rule S10's helpers, as rules S8 to S11 did. 2^3S keeps rule S9's values: S12 recomputes them with QS1's Q57
  only as a guard. He+(1s) has no input that changes; S12 copies its exact values from s7_values.json.
- Values for 2^3P (units alpha^7 m): E_VP (rule S5's expression; it contains S_HR with coefficient -2/(15 pi)),
  E_SE = A + B h2 (rule S6's; S_HR with coefficient (5/9 + (2/3) ln(alpha^-2/2))/pi), E_rad2 and E_rad3 (rule S5's;
  they do not contain S_HR, so they come out as rule S11's), and the total E_rad = A_T + B h2 (rule S7's). h2 (E_2's
  coefficient) stays a symbol; no value of it is used here, ours or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S11: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written):
  (1) sp5_value.json is rule SP5's, its six checks pass, and its value and u are finite; sp4_value.json is rule
      SP4's and has no value; sp3_value.json is rule SP3's with all its checks passing, and its S_HR (value and u)
      is the one rule S5's helium_inputs gives for 2^3P;
  (2) the use rule above holds for a replacement: u(SP5) < u(SP3) (if not, SP3 stays and nothing is written); the
      widening is applied if and only if |SP5 - SP3| > u(SP5) + u(SP3), and the output says which;
  (3) s5_values.json to s11_values.json passed all their guards; qp2_value.json and qs1_value.json are rules
      QP2's and QS1's with all their checks passing (read by rule S10's helper); pt1_value.json passes rule S11's
      guard (1);
  (4) S11's functions on the committed rule files give S11's stored S_spin of 2^3P (value and u) exactly;
  (5) with SP3's S_HR, S11's S_spin and QP2's Q57 the code reproduces rule S11's stored 2^3P values (E_VP, E_rad2,
      E_rad3, A, A_T) to 1e-12 relative; for 2^3S, with QS1's Q57 it reproduces rule S9's stored values likewise;
  (6) for 2^3P the inputs differ from those of (5) in S_HR only;
  (7) S_HR enters E_SE with coefficient exactly (5/9 + (2/3) ln(alpha^-2/2))/pi, E_VP with exactly -2/(15 pi), and
      no other term (in SymPy), so every term and the total are linear in it; and each 2^3P value changes from
      rule S11's by its derivative times (S12's S_HR - SP3's S_HR), to 1e-12 relative (E_rad2 and E_rad3 not at
      all);
  (8) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative, for both states;
  (9) the joint u_num of the 2^3P total is not larger than the sum of the four terms' u_num.
- Output: s12_values.json and s12_values_output.txt: S_HR as used (with the use rule's two tests) and SP3's, the
  2^3P values with u, the values they replace (rule S11's) and the changes, the kHz values (rule S5's constants),
  the largest parts of u; 2^3S as rule S9's; He+ as stored.
- Use: from S12's push on, S12's 2^3P values of E_VP, E_SE and the total replace rule S11's E_SE and total and rule
  S10's E_VP (which S11 kept) wherever W5 compares them. The per-term table (table_w5.py) needs a change for that;
  it is not made in this file. The same change lets the table's section 2 list SP5's S_HR of 2^3P in place of
  SP3's, with SP3's row kept on record; no script has compared SP5's value with Table 3 before, so the table is the
  first to. The rows of S5 to S11 stay on record. The comparison of E_SE and the total with PYP21 Table 5 still
  waits for the owner's decision on E_2. If S12 gives no value, the table keeps rule S11's and S10's 2^3P values.
What I knew when I wrote this rule: rule SP5's value and u (190.798524876, u 4.41e-4) and SP3's (190.797771735,
u 1.47e-3), their difference (+7.5e-4, within the sum of the two u); NOTES 57f's reading of what S12 will do (2^3P's
total moves by about +1.6e-3 alpha^7 m, +0.21 kHz, and its u falls from 4.31e-3 to about 2.2e-3); the printed S_HR of
2^3P (Table 3, 190.798218(3), in table_w5_output.txt), so also that SP5's row agrees with it under the section 2
rule, as SP3's does; Table 5 and every earlier comparison. So S12's change of each 2^3P value is known in advance,
as arithmetic on committed numbers; the rule fixes which input changes and nothing else.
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
CHANGED = ("2^3P", "S_HR")
NEW = "S12 (rule SP5)"
OLD = "S11 (rule SP3)"


def sp_inputs(dry_run=False):
    """(value, u) of S_HR(2^3P) by rule SP5 and by rule SP3, and guard (1)'s parts on the files."""
    sp3 = json.loads((HERE / "sp3_value.json").read_text())
    ok3 = sp3.get("rule") == "SP3" and sp3.get("all_checks_pass") is True
    old = (float(sp3["S_HR"]), float(sp3["u"]))
    if dry_run:
        return (190.70, 1.0e-3), old, {"(1) SP5 value (made up: dry run)": True,
                                         "(1) SP3's record: rule SP3, all its checks pass": ok3}
    d = json.loads((HERE / "sp5_value.json").read_text())
    d4 = json.loads((HERE / "sp4_value.json").read_text())
    checks = d.get("checks", {})
    v, u = d.get("value"), d.get("u")
    ok = (d.get("rule") == "SP5" and len(checks) == 6 and all(c is True for c in checks.values())
          and v is not None and u is not None and math.isfinite(v) and math.isfinite(u))
    ok4 = d4.get("rule") == "SP4" and d4.get("value") is None
    new = (float(v), float(u)) if ok else (float("nan"), float("nan"))
    return new, old, {"(1) SP5's value: its six checks pass, value and u finite": ok,
                      "(1) SP4 gives no value": ok4,
                      "(1) SP3's record: rule SP3, all its checks pass": ok3}


def use_rule(new, old):
    """Rule SP4's use rule, carried by SP5: (the S_HR to use or None if SP3 stays, replaced?, widened?)."""
    (v5, u5), (v3, u3) = new, old
    if not (u5 < u3):  # also False when SP5 has no value (NaN)
        return None, False, False
    widen = abs(v5 - v3) > u5 + u3
    return (v5, u5 + abs(v5 - v3) if widen else u5), True, widen


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text())
            for k in ("s5", "s6", "s7", "s8", "s9", "s10", "s11")}


def main(argv):
    dry = "--dry-run" in argv
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.SYM["S_HR"]
    guards = {}
    new_in, old_in, g1 = sp_inputs(dry)
    guards.update(g1)
    used, replaced, widened = use_rule(new_in, old_in)
    guards["(2) the use rule: u(SP5) < u(SP3), so SP5 replaces SP3"] = replaced
    lines = ["W5 task step 5, part 8 (rule S12, s12_shr_p.py): rules S5 to S11 with S_HR of 2^3P from rule SP5",
             "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        lines.append("DRY RUN: a made-up SP5 value; a test of the machinery; no value of rule S12.")
    if not replaced:
        lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
        lines.append("No value: by rule SP4's use rule SP3 stays (SP5 has no value, or its u is not smaller).")
        print("\n".join(lines))
        return 1
    sv = stored()
    guards["(3) S5 to S11 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    qp2 = stored_q57("qp2", "QP2")
    qs1 = stored_q57("qs1", "QS1")
    pt1, gp = s11.pt1_input()
    guards["(3) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    spin11 = s11.spin_sum(s11.spin_parts(pt1, ps1, ps2))
    st11 = sv["s11"]["values"]["2^3P"]["S_spin"]["S11"]
    guards["(4) S11's functions give S11's stored S_spin of 2^3P"] = (spin11[0] == st11["value"]
                                                                      and spin11[1] == st11["u"])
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
        if st != CHANGED[0]:
            p9 = dict(vals)
            p9["Q57"] = qs1
            per9, a9, _, _, _ = evaluate_state(terms, total, p9, const)
            guards[f"(5) {st}: rule S9's stored values are reproduced with QS1's Q57"] = reproduces(
                per9, a9, sv["s9"]["values"][st])
            continue
        guards[f"(1) {st}: rule S5's input S_HR is SP3's"] = vals["S_HR"] == old_in
        p11 = dict(vals)
        p11["Q57"] = qp2
        p11["S_spin"] = spin11
        per11, a11, _, _, _ = evaluate_state(terms, total, p11, const)
        s11v = sv["s11"]["values"][st]
        guards[f"(5) {st}: rule S11's stored values are reproduced with SP3's S_HR, S11's S_spin and QP2's Q57"] = (
            reproduces(per11, a11, s11v))
        new = dict(p11)
        new["S_HR"] = used
        guards[f"(6) {st}: only S_HR changes from rule S11's inputs"] = sorted(
            k for k in p11 if new[k] != p11[k]) == ["S_HR"]
        per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
        dx = mp.mpf(used[0]) - mp.mpf(p11["S_HR"][0])
        lin, deriv = True, {}
        for name, expr in list(terms.items()) + [("total", total)]:
            v_new = per[name]["value"] if name != "total" else aT
            v_old = per11[name]["value"] if name != "total" else a11
            _, _, _, bud = s5.evaluate(expr, p11, const)
            d = mp.mpf(bud["S_HR"]["dE_dx"]) if "S_HR" in bud else mp.mpf(0)
            deriv[name] = float(d)
            lin = lin and rel_close(v_new, v_old + d * dx)
        guards[f"(7) {st}: each change from rule S11 is the derivative times the change of S_HR"] = lin
        u_sum = sum(p["u_num"] for p in per.values())
        guards[f"(9) {st}: joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
        mhz = const["unit_MHz"]
        results[st] = {
            "S_HR": {NEW: {"value": used[0], "u": used[1]},
                     OLD: {"value": old_in[0], "u": old_in[1]},
                     "rule SP5 as stored": {"value": new_in[0], "u": new_in[1]},
                     "use rule": {"u_SP5_below_u_SP3": replaced, "abs_SP5_minus_SP3": abs(new_in[0] - old_in[0]),
                                  "u_SP5_plus_u_SP3": new_in[1] + old_in[1], "widened": widened},
                     "change": used[0] - old_in[0],
                     "dE_dS_HR": deriv},
            "S_spin": {"rule S11 (as stored)": {"value": spin11[0], "u": spin11[1]}},
            "Q57": {"rule QP2 (as S10, S11)": {"value": qp2[0], "u": qp2[1]}},
            "terms": {k: {"value": mp.nstr(p["value"], 15), "u_num": f"{p['u_num']:.3e}",
                          "replaces": mp.nstr(per11[k]["value"], 15),
                          "replaces_u_num": f"{per11[k]['u_num']:.3e}",
                          "change": mp.nstr(p["value"] - per11[k]["value"], 6)} for k, p in per.items()},
            "E_SE": {"A": mp.nstr(per["E_SE"]["value"], 15), "u_num_A": f"{per['E_SE']['u_num']:.3e}",
                     "B": mp.nstr(b, 15), "u_B": f"{q10[1] / math.pi:.2e}",
                     "A_kHz": mp.nstr(per["E_SE"]["value"] * mhz * 1000, 10),
                     "u_num_A_kHz": f"{per['E_SE']['u_num'] * float(mhz) * 1000:.3e}"},
            "total": {"A_T": mp.nstr(aT, 15), "u_num_A_T_joint": f"{u_joint:.3e}",
                      "u_num_sum_of_terms": f"{u_sum:.3e}", "u_B50": f"{ub_T:.2e}", "B": mp.nstr(b, 15),
                      "replaces_A_T": mp.nstr(a11, 15), "replaces_u_num_joint": s11v["total"]["u_num_A_T_joint"],
                      "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                      "change_kHz": mp.nstr((aT - a11) * mhz * 1000, 6)},
            "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                       sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        }
    ok = all(bool(v) for v in guards.values())
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        r = results["2^3P"]
        s = r["S_HR"]
        lines.append(f"2^3P S_HR: {s[NEW]['value']:.9f} (u {s[NEW]['u']:.3e}; rule SP5), replacing "
                     f"{s[OLD]['value']:.9f} (u {s[OLD]['u']:.3e}; rule SP3); change {s['change']:+.6e}")
        ur = s["use rule"]
        lines.append(f"  use rule (SP4, carried by SP5): u(SP5) < u(SP3): {ur['u_SP5_below_u_SP3']}; |SP5 - SP3| = "
                     f"{ur['abs_SP5_minus_SP3']:.3e} against u(SP5) + u(SP3) = {ur['u_SP5_plus_u_SP3']:.3e}, "
                     f"widened: {ur['widened']}")
        lines.append("  dE/dS_HR: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_HR"].items()))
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
        out = {"rule": "S12",
               "label": "estimates; rules S5 to S11 with S_HR of 2^3P from rule SP5; h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {"2^3P": results["2^3P"],
                          "2^3S": "unchanged: rule S9 (s9_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s12_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s12_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
