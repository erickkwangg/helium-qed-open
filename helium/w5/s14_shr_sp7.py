#!/usr/bin/env python3
"""W5 task step 5, part 10: rule S13 re-applied for 2^3P with one input changed, S_HR from rule SP7. Rule S14 (below)
was pushed in this file before any value of S14 existed. Rule SP7's value (W5 run 52) did exist.

    python helium/w5/s14_shr_sp7.py              # applies rule S14 once: writes s14_values.json and s14_values_output.txt
    python helium/w5/s14_shr_sp7.py --dry-run    # the same code with a made-up SP7 value (machinery only; no file)

Rule S14
--------
- What changes: for 2^3P only, the input S_HR (value and u). Rule S13 takes S_HR of 2^3P from rule SQ1
  (sq1_value.json; the entry "S13 (rule SQ1)" of s13_values.json). What replaces it was fixed in rule SP6's docstring
  (sp6_shr_p_ld.py, pushed in 389a53a before SP6's row existed) and carried to rule SP7 word for word, with SP7 in
  place of SP6 (pushed in c6b085d before SP7's row was combined): SP7's S_HR (sp7_value.json) replaces SQ1's if and
  only if its u is smaller than SQ1's; u is widened by |SP7 - SQ1| if the two differ by more than their u's added.
  Otherwise SQ1 stays, S14 gives no value and writes nothing. S14 applies that use rule with rule S13's own function
  (s13_shr_sq1.use_rule, imported unchanged: the rule's words are the same as SQ1's).
- Why SP7 and not SP6: SP7 is SP6 with its noise factor formed in long double, as SP6's text says (NOTES 61e); the two
  have the same value, and SP7's u is the one SP6's text describes (and the larger, by 2.8e-8). W5 run 52 recorded
  that S14 takes SP7's value (NOTES 61j). S14 checks that SP6 and SP7 differ in the noise part of u only (guard 1).
- Nothing else changes. 2^3P: S_spin is rule S11's (s11_spin_p.pt1_input, spin_parts, spin_sum, imported unchanged)
  and Q57 is rule QP2's, as in rules S12 and S13. Every other input, every expression, the form of u and the guards
  are those of rules S5, S6 and S7, used by importing their code unchanged (s5_vp_rad.helium_inputs,
  s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with rule S8's and rule S10's helpers, as rules S8 to
  S13 did. 2^3S is not touched: its values stay rule S13's, and S14 writes none for it. He+(1s) has no input that
  changes; S14 copies its exact values from s7_values.json, as S13 did.
- Values for 2^3P (units alpha^7 m): E_VP (rule S5's expression; S_HR with coefficient -2/(15 pi)), E_SE = A + B h2
  (rule S6's; S_HR with coefficient (5/9 + (2/3) ln(alpha^-2/2))/pi), E_rad2 and E_rad3 (rule S5's; they do not
  contain S_HR, so they come out as rule S13's), and the total E_rad = A_T + B h2 (rule S7's). h2 (E_2's
  coefficient) stays a symbol; no value of it is used here, ours or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S13: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written):
  (1) sp7_value.json is rule SP7's and all nine of its checks pass; its value and u are finite, its u is the sum of
      its u parts (to 1e-15), and its value is s_LD plus its stored SQ1 correction (to 1e-12 relative); the SQ1
      value, u and correction SP7 stored are SQ1's stored 2^3P value, u and correction, exactly; sp6_value.json is
      rule SP6's with all eight of its checks passing, its value is SP7's exactly, and every part of its u but the
      noise term is SP7's, exactly; SQ1's file passes its guards; the S_HR SQ1 gives for 2^3P is the one S13 used
      (S13's "S13 (rule SQ1)" entry, exactly, not widened);
  (2) the use rule above: SP7 replaces SQ1's S_HR if and only if u(SP7) < u(SQ1); the widening is applied if and
      only if |SP7 - SQ1| > u(SP7) + u(SQ1), and the output says which; if SQ1 stays, there is no value;
  (3) s5_values.json to s13_values.json passed all their guards; qp2_value.json is rule QP2's with all its checks
      passing (read by rule S10's helper); pt1_value.json passes rule S11's guard (1);
  (4) S11's functions on the committed rule files give S11's stored S_spin of 2^3P (value and u) exactly, and S13
      stored that same S_spin;
  (5) with S13's S_HR (SQ1's), S11's S_spin and QP2's Q57 the code reproduces rule S13's stored 2^3P values (E_VP,
      E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (6) the inputs differ from those of (5) in S_HR only;
  (7) S_HR enters E_SE with coefficient exactly (5/9 + (2/3) ln(alpha^-2/2))/pi, E_VP with exactly -2/(15 pi), and
      no other term (in SymPy), so every term and the total are linear in it; and each value changes from the one
      reproduced in (5) by its derivative times (S14's S_HR - S13's S_HR), to 1e-12 relative (E_rad2 and E_rad3 not
      at all);
  (8) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (9) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- Output: s14_values.json and s14_values_output.txt: S_HR as used (with the use rule's two tests) and the S_HR it
  replaces, the values with u, the values they replace (rule S13's) and the changes, the kHz values (rule S5's
  constants), the largest parts of u; 2^3S marked unchanged; He+ as stored.
- Use: from S14's push on, S14's values of E_VP, E_SE and the total of 2^3P replace rule S13's wherever W5 compares
  them. The per-term table (table_w5.py) needs a change for that; it is not made in this file. The same change lets
  the table's section 2 list SP7's S_HR(2^3P) row in place of SQ1's, with SQ1's row kept on record; no script has
  compared SP7's value with Table 3 before, so the table is the first to. The rows of S5 to S13 stay on record. The
  comparison of E_SE and the totals with PYP21 Table 5 still waits for the owner's decision on E_2. If S14 gives no
  value, the table keeps rule S13's.
What I knew when I wrote this rule: rule SP7's value and u (190.798615831, u 4.34e-5) and SP6's (the same value, u
4.337e-5), SQ1's (190.798614871, u 2.72e-4), so the use rule's outcome (replaced, no widening; NOTES 61d); NOTES
61f's reading of S14's effect (the 2^3P total moves by about +2.0e-6 alpha^7 m, and its joint u falls from 1.82e-3
to about 1.35e-3); the printed S_HR of 2^3P (Table 3: 190.798218(3), in table_w5_output.txt) and NOTES 61f's
arithmetic from it: SP7's S_HR lies 3.98e-4 above the printed value, about 8.6 times U (u(SP7) + 3e-6), so the
table's S_HR(2^3P) row will read "more than 3U apart (unconfirmed)" where SQ1's row reads "in between" (1.44). The
use rule was fixed by SP6 before its row existed and is applied here as fixed, whatever the comparison shows. So
S14's change of each value is known in advance as arithmetic on committed numbers; the rule fixes which input
changes and nothing else.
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
from s13_shr_sq1 import use_rule  # noqa: E402  (rule S13's use rule, unchanged: SP6's words are SQ1's)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
NEW = "S14 (rule SP7)"
CURRENT = "S13 (rule SQ1)"
DRY = (190.70, 1.0e-4)  # made up, far from any real value: replaced and widened
SP7_CHECKS = ("1_parts", "2_norm", "3_double_row_reproduced", "4_c3_c4", "5_d2_ortho", "6_noise_asymmetry",
              "7_scaled_rounding", "8_sq1", "9_same_as_sp6")
SP6_CHECKS = SP7_CHECKS[:-1]


def sp7_input(dry_run=False):
    """(value, u) of S_HR(2^3P) by rule SP7, (value, u) of the S_HR S13 used, and guard (1)'s parts."""
    g = {}
    sq1 = json.loads((HERE / "sq1_value.json").read_text())
    s13 = json.loads((HERE / "s13_values.json").read_text())
    r = sq1["states"][ST]
    g["(1) SQ1's file: rule SQ1, all its guards pass, no error for 2^3P"] = (
        sq1.get("rule") == "SQ1" and sq1.get("all_guards_pass") is True and r.get("errors") == [])
    cur = (float(r["value"]), float(r["u"]))
    s = s13["values"][ST]["S_HR"]
    g["(1) the S_HR SQ1 gives for 2^3P is the one S13 used, not widened"] = (
        s13.get("rule") == "S13" and s[CURRENT] == {"value": cur[0], "u": cur[1]}
        and s["use rule"]["widened"] is False)
    if dry_run:
        g["(1) SP7 value (made up: dry run)"] = True
        return DRY, cur, g
    d = json.loads((HERE / "sp7_value.json").read_text())
    c = d.get("checks", {})
    g["(1) SP7's file: rule SP7, all nine of its checks pass"] = (
        d.get("rule") == "SP7" and sorted(c) == sorted(SP7_CHECKS) and all(c[k] is True for k in SP7_CHECKS))
    v, u = d.get("value"), d.get("u")
    ok = v is not None and u is not None and math.isfinite(v) and math.isfinite(u)
    ok = ok and abs(math.fsum(d["u_parts"].values()) - u) <= 1e-15 and rel_close(v, d["s_LD"] + d["sq1_correction"])
    g["(1) SP7's value and u finite, u the sum of its parts, value s_LD + SQ1's correction"] = ok
    g["(1) the SQ1 value, u and correction SP7 stored are SQ1's stored 2^3P ones"] = (
        d.get("sq1_value") == r["value"] and d.get("sq1_u") == r["u"] and d.get("sq1_correction") == r["correction"])
    d6 = json.loads((HERE / "sp6_value.json").read_text())
    c6 = d6.get("checks", {})
    g["(1) SP6's file: rule SP6, all eight of its checks pass"] = (
        d6.get("rule") == "SP6" and sorted(c6) == sorted(SP6_CHECKS) and all(c6[k] is True for k in SP6_CHECKS))
    g["(1) SP6's value is SP7's; their u differ in the noise term only"] = (
        d6.get("value") == v and sorted(d6["u_parts"]) == sorted(d["u_parts"])
        and all(d6["u_parts"][k] == d["u_parts"][k] for k in d["u_parts"] if k != "noise_ld"))
    new = (float(v), float(u)) if ok else (float("nan"), float("nan"))
    return new, cur, g


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text())
            for k in ("s5", "s6", "s7", "s8", "s9", "s10", "s11", "s12", "s13")}


def state_record(used, cur, new_in, replaced, widened, per, aT, u_joint, ub_T, budget, per0, a0, sv0, b, q10, deriv,
                 const, extra):
    mhz = const["unit_MHz"]
    u_sum = sum(p["u_num"] for p in per.values())
    rec = {
        "S_HR": {NEW: {"value": used[0], "u": used[1]},
                 CURRENT: {"value": cur[0], "u": cur[1]},
                 "rule SP7 as stored": {"value": new_in[0], "u": new_in[1]},
                 "use rule": {"u_SP7_below_u_current": replaced, "abs_SP7_minus_current": abs(new_in[0] - cur[0]),
                              "u_SP7_plus_u_current": new_in[1] + cur[1], "widened": widened},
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
        "replaces_rule": "S13",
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
    new_in, cur_in, g1 = sp7_input(dry)
    guards.update(g1)
    used, replaced, widened = use_rule(new_in, cur_in)
    lines = ["W5 task step 5, part 10 (rule S14, s14_shr_sp7.py): rule S13 for 2^3P with S_HR from rule SP7",
             "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        lines.append("DRY RUN: a made-up SP7 value; a test of the machinery; no value of rule S14.")
    if not replaced:
        lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
        lines.append("No value: by rule SP6's use rule (carried to SP7) SQ1's S_HR stays.")
        print("\n".join(lines))
        return 1
    sv = stored()
    guards["(3) S5 to S13 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    qp2 = stored_q57("qp2", "QP2")
    pt1, gp = s11.pt1_input()
    guards["(3) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    spin11 = s11.spin_sum(s11.spin_parts(pt1, ps1, ps2))
    st11 = sv["s11"]["values"][ST]["S_spin"]["S11"]
    st13 = sv["s13"]["values"][ST]["S_spin"]["rule S11 (as S12)"]
    guards["(4) S11's functions give S11's stored S_spin of 2^3P, and S13 stored the same"] = (
        spin11[0] == st11["value"] and spin11[1] == st11["u"] and spin11[0] == st13["value"]
        and spin11[1] == st13["u"])
    alpha = s5.SYM["alpha"]
    c_se = (sp.Rational(5, 9) + sp.Rational(2, 3) * sp.log(alpha**-2 / 2)) / sp.pi
    c_vp = -sp.Rational(2, 15) / sp.pi
    guards["(7) S_HR enters E_SE and E_VP with the stated coefficients, and no other term"] = (
        sp.simplify(sp.diff(terms["E_SE"], sym) - c_se) == 0 and sp.simplify(sp.diff(terms["E_VP"], sym) - c_vp) == 0
        and sp.simplify(sp.diff(total, sym) - c_se - c_vp) == 0
        and all(sym not in terms[t].free_symbols for t in TERMS if t not in ("E_SE", "E_VP")))
    guards["(8) h2 enters only through E_SE"] = all(s6.H2 not in e.free_symbols for e in terms.values())
    vals, g = s5.helium_inputs(ST)
    spin, sg = s6.spin_input(ST)
    vals["S_spin"] = spin
    guards.update({f"{ST}: {k}": v for k, v in list(g.items()) + list(sg.items())})
    s6v = sv["s6"]["values"][ST]
    q10 = vals["Q10"]
    b = -mp.mpf(q10[0]) / mp.pi
    guards[f"(8) {ST}: B is rule S6's stored B"] = rel_close(b, s6v["B"])
    p0 = dict(vals)
    p0["Q57"] = qp2
    p0["S_spin"] = spin11
    p0["S_HR"] = cur_in
    sv0 = sv["s13"]["values"][ST]
    extra = {"S_spin": {"rule S11 (as S12, S13)": {"value": spin11[0], "u": spin11[1]}},
             "Q57": {"rule QP2 (as S10 to S13)": {"value": qp2[0], "u": qp2[1]}}}
    per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
    guards["(5) rule S13's stored 2^3P values are reproduced with SQ1's S_HR, S11's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, sv0))
    new = dict(p0)
    new["S_HR"] = used
    guards["(6) only S_HR changes from the inputs of (5)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["S_HR"]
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
    guards["(7) each change from the reproduced values is the derivative times the change of S_HR"] = lin
    rec, u_sum = state_record(used, cur_in, new_in, replaced, widened, per, aT, u_joint, ub_T, budget, per0, a0, sv0,
                              b, q10, deriv, const, extra)
    guards["(9) joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
    ok = all(bool(v) for v in guards.values())
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        s = rec["S_HR"]
        lines.append(f"{ST} S_HR: {s[NEW]['value']:.9f} (u {s[NEW]['u']:.3e}; rule SP7), replacing "
                     f"{s[CURRENT]['value']:.9f} (u {s[CURRENT]['u']:.3e}; {CURRENT}); change {s['change']:+.6e}")
        ur = s["use rule"]
        lines.append(f"  use rule (SP6, carried to SP7): u(SP7) < u(current): {ur['u_SP7_below_u_current']}; "
                     f"|SP7 - current| = {ur['abs_SP7_minus_current']:.3e} against u(SP7) + u(current) = "
                     f"{ur['u_SP7_plus_u_current']:.3e}, widened: {ur['widened']}")
        lines.append("  dE/dS_HR: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_HR"].items()))
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S13); change {t['change']}")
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
        out = {"rule": "S14",
               "label": "estimates; rule S13 for 2^3P with S_HR from rule SP7; h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s14_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s14_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
