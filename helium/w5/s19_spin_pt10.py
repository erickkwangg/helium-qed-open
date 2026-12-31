#!/usr/bin/env python3
"""W5 task step 5, part 15: rule S18 re-applied for 2^3P with two inputs changed, the 3P^o (Q_B) and 1P^o (Q_C)
spin rows of S_spin from rule PT10 in place of rule PT1's. Rule S19 (below) was pushed in this file before any
value of S19 existed. Rule PT10's values (W5 run 76) did exist.

    python helium/w5/s19_spin_pt10.py              # applies rule S19 once: writes s19_values.json and s19_values_output.txt
    python helium/w5/s19_spin_pt10.py --dry-run    # the same code with made-up PT10 rows (machinery only; no file)

Rule S19
--------
- What changes: for 2^3P only, the input S_spin (value and u), in two of its seven parts. Rule S18 took S_spin of
  2^3P as rule S11's seven parts with the 3P^o (Q_B) and 1P^o (Q_C) parts, value and u, from rule PT1
  (pt1_value.json, W5 run 44: PT1's transformed sum, value row (Omega, order) = (10, 8)), each counted once, the
  3F^o (Q_D) part from rule PS6, the 3D^o (Q_B) part from rule PS7, and u combined linearly (s18_values.json, key
  "S18 (rule PS7's 3Do row)"). S19 takes the 3P^o (Q_B) and 1P^o (Q_C) parts, value and u, from rule PT10
  (pt10_value.json, W5 run 76: PT1's transformed sum at (12, 10), formed in four parts with check D's test vector
  Y1 of rule PT9) in place of PT1's, each still counted once. This is the use PT10's docstring allows
  (pt10_spin_rows_y1_p.py, pushed in 0963b53 before any of its parts existed): "If it gives a value for a row, a
  later rule, pushed before its values, may put PT10's value and u in place of PT1's for that row in the 2^3P
  assembly (S_spin: the 3P^o (Q_B) and 1P^o (Q_C) rows, each counted once, as rule S11 put PT1's there), and the
  per-term table may then list PT10's rows. If PT10 gives no value for a row, PT1's stays the one in use." PT10
  gave a value for both rows (all eleven of its checks pass). Its clause sets no further condition (no comparison
  of u, no widening), and S19 adds none: both rows are replaced together, the other five parts stay as S18 built
  them (PS7's 3D^o row, PS1's 1D^o row, PS2's 3P^o and 3D^o (Q_D) rows, PS6's 3F^o row), and u is still combined
  linearly, u(S_spin) = the sum of the four Q_B and Q_C rows' u + 2 x the sum of the three Q_D rows' u.
- Nothing else changes. 2^3P: S_HR is rule SP7's and Q57 rule QP2's, as rules S15 to S18 used them (S18's stored
  entries "rule SP7 (as S14)" and "rule QP2 (as S10 to S14)"). Every other input, every expression, the form of u and
  the guards' arithmetic are those of rules S5, S6 and S7, used by importing their code unchanged
  (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with rule S8's and rule
  S10's helpers, rule S11's pt1_input, spin_parts and spin_sum, rule S15's replace_row and as_parts, rule S16's and
  rule S17's replace_row, and rule S18's ps7_input and replace_row, as rule S18 did. 2^3S is not touched: its values
  stay rule S13's, and S19 writes none for it. He+(1s) has no input that changes; S19 copies its exact values from
  s7_values.json, as S13 to S18 did.
- Values for 2^3P (units alpha^7 m): E_SE = A + B h2 (rule S6's expression; S_spin enters with coefficient 1) and
  the total E_rad = A_T + B h2 (rule S7's). E_VP, E_rad2 and E_rad3 (rule S5's) do not contain S_spin, so they come
  out as rule S18's (and S14's), exactly. h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours
  or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S18: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written; a failure of guard (1) stops the rule before any evaluation):
  (1) pt10_value.json is rule PT10's: its eleven checks (1) to (5) and (6a) to (6f) are exactly those and all pass;
      for each of the two rows (3Po, 1Po) the variant PT10 names is its rule's choice ('nuclear' for 1Po; for 3Po
      the variant with the smaller u), that variant's checks (7) and (8) pass, the row's check (9) passes, and the
      row's value and u are that variant's and finite; and PT10's record of PT1's row ("pt1_value": value, u and
      variant) is, for each row, PT1's stored row exactly, and pt1_value.json passes rule S11's guard (1) with those
      same values (so the rows S19 replaces are the ones S11 to S18 used);
  (2) s5_values.json to s18_values.json passed all their guards; qp2_value.json is rule QP2's with all its checks
      passing (read by rule S10's helper) and is S18's stored Q57; ps7_value.json passes rule S18's guard (1); the
      S_HR of 2^3P that S18 stored as used ("rule SP7 (as S14)") is sp7_value.json's value and u, exactly, and S14
      stored it as not widened;
  (3) the split: S11's functions on the committed rule files, with S15's replace_row and PS3's stored row, then
      S16's with PS5's, S17's with PS6's and S18's with PS7's, give S18's stored parts and S_spin of 2^3P (value and
      u) exactly; among those parts exactly one is "3Po (Q_B)" and one "1Po (Q_C)", each rule PT1, factor 1, with
      PT1's stored value and u; S19's parts equal S18's but in those two, which are PT10's value and u with factor
      1, rule PT10, in the same order;
  (4) with S18's inputs (SP7's S_HR, S18's S_spin and QP2's Q57) the code reproduces rule S18's stored 2^3P values
      (E_VP, E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (5) the inputs differ from those of (4) in S_spin only;
  (6) S_spin enters E_SE and the total with coefficient exactly 1 and no other term (in SymPy), so every term and
      the total are linear in it; each value changes from the one reproduced in (4) by its derivative times
      (S19's S_spin - S18's S_spin), to 1e-12 relative; and E_VP, E_rad2 and E_rad3, value and u_num, are exactly
      those reproduced in (4);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (8) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- As information only (no part of a value, u or guard): for each of the two rows, PT10 - PT1 against
  u(PT10) + u(PT1), and whether u(PT10) < u(PT1).
- Output: s19_values.json and s19_values_output.txt: the parts of S_spin (each row, its rule, factor, value and u)
  for S19 and for S18, S_spin as used and as replaced and the change; the 2^3P values with u, the values they
  replace (rule S18's) and the changes, the kHz values (rule S5's constants), the largest parts of u; 2^3S marked
  unchanged; He+ as stored.
- Use: from S19's push on, S19's values of E_SE and the total of 2^3P replace rule S18's wherever W5 compares them;
  2^3P's E_VP stays rule S14's (neither S15 to S18 nor S19 changes it; guard 6). The per-term table (table_w5.py)
  needs a change for that; it is not made in this file. The same change lets the table's section 2 list PT10's
  3P^o (Q_B) and 1P^o (Q_C) rows of 2^3P in place of PT1's, with PT1's rows kept on record, and compare them, as
  PT1's, with the printed values and with twice the printed values (M3); no script has compared PT10's values with
  Table 3 before, so the table is the first to. The rows of S5 to S18 stay on record. The comparison of E_SE and the
  totals with PYP21 Table 5 still waits for the owner's decision on E_2. If S19 gives no value, the table keeps
  rule S18's.
What I knew when I wrote this rule: rule PT10's values and u (3P^o -0.015992641179, u 6.29e-5, variant 'full';
1P^o -0.057030349120, u 3.32e-7) and PT1's (3P^o -0.015961474493, u 1.29e-4; 1P^o -0.057030328319, u 1.75e-7);
rule S18's values; NOTES 85d's arithmetic of S19's effect (S_spin of 2^3P moves by -3.12e-5 alpha^7 m, i.e. PT10 -
PT1 for the two rows once each, and its u falls from 3.85e-4 to about 3.19e-4) and mine from it (the 2^3P total's
joint u falls from 1.060e-3 to about 0.994e-3; the total moves by about -0.0042 kHz); the printed 3P^o (Q_B) and
1P^o (Q_C) rows (Table 3: -0.008025 and -0.028515, as the committed table lists them beside PT1's rows) and my
arithmetic from them: against twice the printed values, PT10's 3P^o row gives d = +5.74e-5 against U = 6.39e-5,
0.90 U, "agree" (PT1's: 0.68 U, "agree"), and its 1P^o row d = -3.49e-7 against U = 1.33e-6, 0.26 U, "agree"
(PT1's: 0.28 U); against the printed values both are "more than 3U apart (unconfirmed)", as PT1's. So S19's change
of each value is known in advance as arithmetic on committed numbers; the rule fixes which inputs change and
nothing else.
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
import s11_spin_p as s11  # noqa: E402  (rule S11: PT1's rows, the parts and the sum of S_spin of 2^3P)
import s15_spin_ps3 as s15  # noqa: E402  (rule S15: replace_row with PS3's row, as_parts)
import s16_spin_ps5 as s16  # noqa: E402  (rule S16: replace_row with PS5's row)
import s17_spin_ps6 as s17  # noqa: E402  (rule S17: replace_row with PS6's row)
import s18_spin_ps7 as s18  # noqa: E402  (rule S18: PS7's row and its guard (1), replace_row with PS7's row)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
ROWS = {"3Po (Q_B)": "3Po", "1Po (Q_C)": "1Po"}  # the two parts of S_spin that S19 replaces (S11's labels), PT10's keys
NEW = "S19 (rule PT10's 3Po and 1Po rows)"
CURRENT = s18.NEW  # "S18 (rule PS7's 3Do row)", the key of the S_spin rule S18 used
SP7_KEY = s18.SP7_KEY  # "rule SP7 (as S14)", the S_HR of 2^3P as rules S15 to S18 stored it
QP2_KEY = s18.QP2_KEY  # "rule QP2 (as S10 to S14)", the Q57 of 2^3P as rules S15 to S18 stored it
DRY = {"3Po": (-0.0158, 9.0e-5), "1Po": (-0.0571, 5.0e-7)}  # made up, far from any real value
PT10_CHECKS = ("(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5) check D", "(6a) PT1's file",
               "(6b) PT1's committed rows", "(6c) PT3's file and row", "(6d) settings and parts",
               "(6e) the plain sum continues", "(6f) the vectors")
STORED = ("s5", "s6", "s7", "s8", "s9", "s10", "s11", "s12", "s13", "s14", "s15", "s16", "s17", "s18")


def pt10_input(dry_run=False):
    """{"3Po": (value, u), "1Po": (value, u)} of the two rows of 2^3P by rule PT10, and guard (1)'s parts; None if
    guard (1) fails."""
    if dry_run:
        return dict(DRY), {"(1) PT10 rows (made up: dry run)": True}
    g = {}
    d = json.loads((HERE / "pt10_value.json").read_text())
    p1 = json.loads((HERE / "pt1_value.json").read_text())
    c = d.get("checks", {})
    g["(1) PT10's file: rule PT10, its eleven checks (1) to (5) and (6a) to (6f) all pass"] = (
        d.get("rule") == "PT10" and isinstance(c, dict) and sorted(c) == sorted(PT10_CHECKS)
        and all(isinstance(c[k], list) and len(c[k]) == 2 and c[k][0] is True for k in PT10_CHECKS))
    rows = d.get("rows", {})
    out, ok_rows, ok_chain = {}, True, True
    for lab in ROWS.values():
        r = rows.get(lab, {}) if isinstance(rows, dict) else {}
        var = r.get("variant")
        vs = r.get("variants", {}) if isinstance(r.get("variants"), dict) else {}
        vd = vs.get(var, {}) if isinstance(vs.get(var), dict) else {}
        v, u = r.get("value"), r.get("u")
        if lab == "1Po":
            choice = var == "nuclear"
        else:
            have = {n: x for n, x in vs.items() if isinstance(x, dict) and isinstance(x.get("u"), float)
                    and x.get("value") is not None}
            choice = var in have and have[var]["u"] == min(x["u"] for x in have.values())
        good = (var in ("nuclear", "full") and choice and r.get("check9") is True and vd.get("check7") is True
                and vd.get("check8") is True and isinstance(v, float) and isinstance(u, float)
                and math.isfinite(v) and math.isfinite(u) and vd.get("value") == v and vd.get("u") == u)
        ok_rows = ok_rows and bool(good)
        if good:
            out[lab] = (float(v), float(u))
        old = p1.get("rows", {}).get(lab, {})
        rec = r.get("pt1_value", {})
        ok_chain = ok_chain and isinstance(old.get("value"), float) and rec == {
            "value": old.get("value"), "u": old.get("u"), "variant": old.get("variant")}
    g["(1) PT10's two rows: the variant its rule chooses, checks (7) to (9) pass, value and u that variant's, finite"] = (
        bool(ok_rows))
    pt1, gp = s11.pt1_input()
    ok_chain = ok_chain and all(gp.values()) and all(
        pt1[lab] == (float(p1["rows"][lab]["value"]), float(p1["rows"][lab]["u"])) for lab in ROWS.values())
    g["(1) PT10's record of PT1's rows is PT1's stored rows, which pass S11's guard (1), exactly"] = bool(ok_chain)
    good = all(g.values())
    return (out if good else None), g


def replace_rows(parts, rows):
    """S18's parts of S_spin with the 3P^o (Q_B) and 1P^o (Q_C) parts replaced by rows = {"3Po": (value, u),
    "1Po": (value, u)} from rule PT10, each still counted once."""
    return [(r, "PT10", 1, rows[ROWS[r]][0], rows[ROWS[r]][1]) if r in ROWS else (r, ru, f, x, y)
            for r, ru, f, x, y in parts]


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in STORED}


def from_record(parts):
    return [(p["row"], p["rule"], p["factor"], p["value"], p["u"]) for p in parts]


def main(argv):
    dry = "--dry-run" in argv
    guards = {}
    rows, g1 = pt10_input(dry)
    guards.update(g1)
    head = ["W5 task step 5, part 15 (rule S19, s19_spin_pt10.py): rule S18 for 2^3P with the 3P^o (Q_B) and 1P^o (Q_C)",
            "spin rows from rule PT10",
            "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        head.append("DRY RUN: made-up PT10 rows; a test of the machinery; no value of rule S19.")
    if rows is None:
        text = "\n".join(head + ["Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()),
                                 "All guards pass: False", "No value (guard (1) failed; nothing evaluated)."])
        print(text)
        return 1
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.q_symbol("S_spin")
    sv = stored()
    guards["(2) S5 to S18 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    s18v = sv["s18"]["values"][ST]
    qp2 = stored_q57("qp2", "QP2")
    guards["(2) QP2's checks pass and its value and u are S18's stored Q57"] = (
        s18v["Q57"][QP2_KEY] == {"value": qp2[0], "u": qp2[1]})
    pt1, gp = s11.pt1_input()
    guards["(2) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    ps7_row, g7 = s18.ps7_input()
    guards["(2) PS7's file passes rule S18's guard (1)"] = ps7_row is not None and all(g7.values())
    sp7 = json.loads((HERE / "sp7_value.json").read_text())
    shr18 = s18v["S_HR"][SP7_KEY]
    guards["(2) the S_HR of 2^3P S18 used is SP7's stored value and u, which S14 stored as not widened"] = (
        shr18 == {"value": sp7["value"], "u": sp7["u"]}
        and sv["s14"]["values"][ST]["S_HR"]["use rule"]["widened"] is False)
    shr_used = (float(shr18["value"]), float(shr18["u"]))
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    ps3 = json.loads((HERE / "ps3_value.json").read_text())
    ps5 = json.loads((HERE / "ps5_value.json").read_text())
    ps6 = json.loads((HERE / "ps6_value.json").read_text())
    ps7 = json.loads((HERE / "ps7_value.json").read_text())
    ps3_row = (float(ps3["value"]), float(ps3["u"]))
    ps5_row = (float(ps5["value"]), float(ps5["u"]))
    ps6_row = (float(ps6["value"]), float(ps6["u"]))
    ps7_stored = (float(ps7["value"]), float(ps7["u"]))
    parts11 = s11.spin_parts(pt1, ps1, ps2)
    parts18 = s18.replace_row(s17.replace_row(s16.replace_row(s15.replace_row(parts11, ps3_row), ps5_row), ps6_row),
                              ps7_stored)
    spin18 = s11.spin_sum(parts18)
    st18 = s18v["S_spin"][CURRENT]
    hit = [p for p in parts18 if p[0] in ROWS]
    parts19 = replace_rows(parts18, rows)
    guards["(3) S18's stored parts and S_spin are reproduced; one 3Po (Q_B) and one 1Po (Q_C) part, PT1's x1; only "
           "they change"] = (
        from_record(st18["parts"]) == parts18 and spin18[0] == st18["value"] and spin18[1] == st18["u"]
        and ps7_row == ps7_stored
        and hit == [(r, "PT1", 1, pt1[k][0], pt1[k][1]) for r, k in ROWS.items()]
        and [p for p in parts19 if p[0] not in ROWS] == [p for p in parts18 if p[0] not in ROWS]
        and [p for p in parts19 if p[0] in ROWS] == [(r, "PT10", 1, rows[k][0], rows[k][1]) for r, k in ROWS.items()]
        and [p[0] for p in parts19] == [p[0] for p in parts18])
    spin19 = s11.spin_sum(parts19)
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
    p0["S_spin"] = spin18
    p0["S_HR"] = shr_used
    per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
    guards["(4) rule S18's stored 2^3P values are reproduced with SP7's S_HR, S18's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, s18v))
    new = dict(p0)
    new["S_spin"] = spin19
    guards["(5) only S_spin changes from the inputs of (4)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["S_spin"]
    per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
    ds = mp.mpf(spin19[0]) - mp.mpf(spin18[0])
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
    info = {k: {"PT10_minus_PT1": rows[k][0] - pt1[k][0], "u_PT10_plus_u_PT1": rows[k][1] + pt1[k][1],
                "u_PT10_below_u_PT1": rows[k][1] < pt1[k][1]} for k in ROWS.values()}
    rec = {
        "S_spin": {NEW: {"value": spin19[0], "u": spin19[1], "parts": s15.as_parts(parts19)},
                   CURRENT: {"value": spin18[0], "u": spin18[1], "parts": s15.as_parts(parts18)},
                   "rule PT10 as stored (the 3Po (Q_B) and 1Po (Q_C) rows, each counted once)": {
                       k: {"value": rows[k][0], "u": rows[k][1]} for k in ROWS.values()},
                   "replaced 3Po (Q_B) and 1Po (Q_C) rows (rule PT1)": {
                       k: {"value": pt1[k][0], "u": pt1[k][1]} for k in ROWS.values()},
                   "information (not a guard)": info,
                   "change": spin19[0] - spin18[0], "change_u": spin19[1] - spin18[1],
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
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": s18v["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": "S18",
    }
    lines = list(head)
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        s = rec["S_spin"]
        lines.append(f"{ST} S_spin, the parts (row, rule, factor, value, u): rule S19 | rule S18")
        for a, c in zip(s[NEW]["parts"], s[CURRENT]["parts"]):
            lines.append(f"  {a['row']:<11} {a['rule']} x{a['factor']}: {a['value']:.12f} (u {a['u']:.2e}) | "
                         f"{c['rule']} x{c['factor']}: {c['value']:.12f} (u {c['u']:.2e})")
        lines.append(f"{ST} S_spin: {s[NEW]['value']:.12f} (u {s[NEW]['u']:.3e}), replacing "
                     f"{s[CURRENT]['value']:.12f} (u {s[CURRENT]['u']:.3e}); change {s['change']:+.6e} "
                     f"(u {s['change_u']:+.3e})")
        for k, x in info.items():
            lines.append(f"  information (not a guard): PT10 - PT1 for the {k} row = {x['PT10_minus_PT1']:+.3e} "
                         f"against u(PT10) + u(PT1) = {x['u_PT10_plus_u_PT1']:.3e}; u(PT10) < u(PT1): "
                         f"{x['u_PT10_below_u_PT1']}")
        lines.append("  dE/dS_spin: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_spin"].items()))
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S18); change {t['change']}")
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
        out = {"rule": "S19",
               "label": "estimates; rule S18 for 2^3P with the 3Po (Q_B) and 1Po (Q_C) spin rows from rule PT10; "
                        "h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s19_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s19_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
