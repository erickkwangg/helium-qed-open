#!/usr/bin/env python3
"""W5 task step 5, part 16: rule S19 re-applied for 2^3P with one input changed, the 3P^o (Q_D) spin row of S_spin
from rule PQ1 in place of rule PS2's. Rule S20 (below) was pushed in this file before any value of S20 existed.
Rule PQ1's value (W5 run 79) did exist.

    python helium/w5/s20_spin_pq1.py              # applies rule S20 once: writes s20_values.json and s20_values_output.txt
    python helium/w5/s20_spin_pq1.py --dry-run    # the same code with a made-up PQ1 row (machinery only; no file)

Rule S20
--------
- What changes: for 2^3P only, the input S_spin (value and u), in one of its seven parts. Rule S19 took S_spin of
  2^3P as rule S18's seven parts with the 3P^o (Q_B) and 1P^o (Q_C) parts from rule PT10, each counted once
  (s19_values.json, key "S19 (rule PT10's 3Po and 1Po rows)"), and with the 3P^o (Q_D) part from rule PS2
  (ps2_value.json, row "3Po": PS2's plain sum, value row (Omega, order) = (10, 8)), counted twice, as rules S6 to
  S19 all did. S20 takes the 3P^o (Q_D) part, value and u, from rule PQ1 (pq1_value.json, W5 run 79: PT1's
  transformed sum with stage D12's u = T1(u_D), value row (10, 8)) in place of PS2's, still counted twice. This is
  the use PQ1's docstring allows (pq1_qd_row_p.py, pushed in de6df2d before any of its production rows existed):
  "if PQ1 gives a value, a later rule, pushed before its values, may put PQ1's value and u in place of PS2's 3P^o
  (Q_D) row in the 2^3P assembly (S_spin, still counted twice, as PS2's), whatever RA reads; it must report RA."
  PQ1 gave a value (all nine of its checks pass). S20 adds no further condition (no comparison of u, no widening):
  RA is reported, read from PQ1's file and formed again from the stored numbers, and it decides nothing. The other
  six parts stay as S19 built them (PT10's 3P^o (Q_B) and 1P^o (Q_C) rows, PS7's 3D^o row, PS1's 1D^o row, PS2's
  3D^o (Q_D) row, PS6's 3F^o row), and u is still combined linearly, u(S_spin) = the sum of the four Q_B and Q_C
  rows' u + 2 x the sum of the three Q_D rows' u.
- Nothing else changes. 2^3P: S_HR is rule SP7's and Q57 rule QP2's, as rules S15 to S19 used them (S19's stored
  entries "rule SP7 (as S14)" and "rule QP2 (as S10 to S14)"). Every other input, every expression, the form of u and
  the guards' arithmetic are those of rules S5, S6 and S7, used by importing their code unchanged
  (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with rule S8's and rule
  S10's helpers, rule S11's pt1_input, spin_parts and spin_sum, rule S15's replace_row and as_parts, rule S16's and
  rule S17's replace_row, rule S18's ps7_input and replace_row, and rule S19's pt10_input and replace_rows, as rule
  S19 did. 2^3S is not touched: its values stay rule S13's, and S20 writes none for it. He+(1s) has no input that
  changes; S20 copies its exact values from s7_values.json, as S13 to S19 did.
- Values for 2^3P (units alpha^7 m): E_SE = A + B h2 (rule S6's expression; S_spin enters with coefficient 1) and
  the total E_rad = A_T + B h2 (rule S7's). E_VP, E_rad2 and E_rad3 (rule S5's) do not contain S_spin, so they come
  out as rule S19's (and S14's), exactly. h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours
  or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S19: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written; a failure of guard (1) stops the rule before any evaluation):
  (1) pq1_value.json is rule PQ1's: its row is "3Po (Q_D)"; its nine checks (1) to (9) are exactly those and all
      pass; its value and u are finite, u > 0, and equal to its candidate value and u; its record of PS2's row
      ("ps2_value", "ps2_u") is ps2_value.json's 3Po row exactly, and that row has a value; its RA is formed
      ('consistent' or 'inconsistent') and equals RA formed again from those four numbers (|PQ1 - PS2| <= u(PQ1)
      + u(PS2): 'consistent'), and its "minus_ps2" is PQ1 - PS2 exactly. (This tests that the file is what PQ1
      wrote; it sets no condition on what RA reads.)
  (2) s5_values.json to s19_values.json passed all their guards; qp2_value.json is rule QP2's with all its checks
      passing (read by rule S10's helper) and is S19's stored Q57; pt10_value.json passes rule S19's guard (1) and
      its two rows are the ones S19 used; ps7_value.json passes rule S18's guard (1); pt1_value.json passes rule
      S11's guard (1); the S_HR of 2^3P that S19 stored as used ("rule SP7 (as S14)") is sp7_value.json's value and
      u, exactly, and S14 stored it as not widened; PS2's file passes rule S6's checks (s6_se.spin_input's guards);
  (3) the split: S11's functions on the committed rule files, with S15's replace_row and PS3's stored row, then
      S16's with PS5's, S17's with PS6's, S18's with PS7's and S19's replace_rows with PT10's, give S19's stored
      parts and S_spin of 2^3P (value and u) exactly; among those parts exactly one is "3Po (Q_D)", rule PS2,
      factor 2, with PS2's stored value and u; S20's parts equal S19's but in that one, which is PQ1's value and u
      with factor 2, rule PQ1, in the same order;
  (4) with S19's inputs (SP7's S_HR, S19's S_spin and QP2's Q57) the code reproduces rule S19's stored 2^3P values
      (E_VP, E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (5) the inputs differ from those of (4) in S_spin only;
  (6) S_spin enters E_SE and the total with coefficient exactly 1 and no other term (in SymPy), so every term and
      the total are linear in it; each value changes from the one reproduced in (4) by its derivative times
      (S20's S_spin - S19's S_spin), to 1e-12 relative; and E_VP, E_rad2 and E_rad3, value and u_num, are exactly
      those reproduced in (4);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (8) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- Reported, as PQ1's use clause asks (no part of a value, u or guard): RA, with PQ1 - PS2 against u(PQ1) + u(PS2),
  and whether u(PQ1) < u(PS2).
- Output: s20_values.json and s20_values_output.txt: the parts of S_spin (each row, its rule, factor, value and u)
  for S20 and for S19, S_spin as used and as replaced and the change; RA; the 2^3P values with u, the values they
  replace (rule S19's) and the changes, the kHz values (rule S5's constants), the largest parts of u; 2^3S marked
  unchanged; He+ as stored.
- Use: from S20's push on, S20's values of E_SE and the total of 2^3P replace rule S19's wherever W5 compares them;
  2^3P's E_VP stays rule S14's (neither S15 to S19 nor S20 changes it; guard 6). The per-term table (table_w5.py)
  needs a change for that; it is not made in this file. The same change lets the table's section 2 list PQ1's
  3P^o (Q_D) row of 2^3P in place of PS2's, with PS2's row kept on record, and compare it, as PS2's, with the
  printed value (the table's entry for this row has no M3 comparison, as for every Q_D row); no script has compared
  PQ1's value with Table 3 before, so the table is the first to. The rows of S5 to S19 stay on record. The
  comparison of E_SE and the totals with PYP21 Table 5 still waits for the owner's decision on E_2. If S20 gives
  no value, the table keeps rule S19's.
What I knew when I wrote this rule: rule PQ1's value and u (3P^o (Q_D) -0.002424650901, u 6.09e-6) and its RA
('consistent': PQ1 - PS2 = -2.67e-5 against u(PQ1) + u(PS2) = 4.35e-5); PS2's row (-0.002397970948, u 3.74e-5);
rule S19's values (S_spin of 2^3P -0.080017403, u 3.18e-4; the total's joint u 0.993e-3); NOTES 88d's arithmetic of
S20's effect (S_spin of 2^3P and the 2^3P total move by 2 x (PQ1 - PS2) = -5.34e-5 alpha^7 m, -0.0073 kHz, and
S_spin's u falls from 3.18e-4 to about 2.56e-4) and mine from it (the total's joint u falls by 2 x (u(PS2) -
u(PQ1)) = 6.26e-5, to about 0.930e-3, as S_spin enters with coefficient 1). So S20's change of each value is known
in advance as arithmetic on committed numbers; the rule fixes which input changes and nothing else. Not looked at
in this run before the push: the printed 3P^o (Q_D) row of Table 3 and every comparison of PS2's row with it
(compare_ps2_output.txt and the table's line for that row); so I made no comparison of PQ1's row with Table 3.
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
import s19_spin_pt10 as s19  # noqa: E402  (rule S19: PT10's rows and its guard (1), replace_rows with PT10's rows)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
ROW = "3Po (Q_D)"  # the part of S_spin that S20 replaces (S11's label)
PS2_KEY = "3Po"  # that row's key in ps2_value.json
NEW = "S20 (rule PQ1's 3Po (Q_D) row)"
CURRENT = s19.NEW  # "S19 (rule PT10's 3Po and 1Po rows)", the key of the S_spin rule S19 used
SP7_KEY = s19.SP7_KEY  # "rule SP7 (as S14)", the S_HR of 2^3P as rules S15 to S19 stored it
QP2_KEY = s19.QP2_KEY  # "rule QP2 (as S10 to S14)", the Q57 of 2^3P as rules S15 to S19 stored it
DRY = (-0.0031, 9.0e-6)  # made up, far from any real value
PQ1_CHECKS = ("(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5) check D", "(6) check E",
              "(7) negative, rho < 1", "(8) helps, noise small", "(9) below the plain bound")
STORED = s19.STORED + ("s19",)


def ra_of(value, u, ps2_value, ps2_u):
    """PQ1's reading RA formed again: 'consistent' if |PQ1 - PS2| <= u(PQ1) + u(PS2), else 'inconsistent'."""
    return "consistent" if abs(value - ps2_value) <= u + ps2_u else "inconsistent"


def ra_record(value, u, ps2_value, ps2_u, stored_ra):
    return {"RA": ra_of(value, u, ps2_value, ps2_u), "RA_stored": stored_ra, "PQ1_minus_PS2": value - ps2_value,
            "u_PQ1_plus_u_PS2": u + ps2_u, "u_PQ1_below_u_PS2": u < ps2_u}


def pq1_input(dry_run=False):
    """((value, u), RA record) of the 3P^o (Q_D) row of 2^3P by rule PQ1, and guard (1)'s parts; None if guard (1)
    fails."""
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    old = ps2.get("rows", {}).get(PS2_KEY, {}) if isinstance(ps2.get("rows"), dict) else {}
    if dry_run:
        return (DRY, ra_record(DRY[0], DRY[1], old["value"], old["u"], None)), {"(1) PQ1 row (made up: dry run)": True}
    g = {}
    d = json.loads((HERE / "pq1_value.json").read_text())
    c = d.get("checks", {})
    g["(1) PQ1's file: rule PQ1, row 3Po (Q_D), its nine checks (1) to (9) all pass"] = (
        d.get("rule") == "PQ1" and d.get("row") == ROW and isinstance(c, dict) and sorted(c) == sorted(PQ1_CHECKS)
        and all(isinstance(c[k], list) and len(c[k]) == 2 and c[k][0] is True for k in PQ1_CHECKS))
    r = d.get("result", {}) if isinstance(d.get("result"), dict) else {}
    v, u = r.get("value"), r.get("u")
    good = (isinstance(v, float) and isinstance(u, float) and math.isfinite(v) and math.isfinite(u) and u > 0
            and r.get("candidate_value") == v and r.get("candidate_u") == u)
    g["(1) PQ1's value and u: finite, u > 0, its candidate value and u"] = bool(good)
    chain = (isinstance(old.get("value"), float) and isinstance(old.get("u"), float) and old.get("has_value") is True
             and r.get("ps2_value") == old.get("value") and r.get("ps2_u") == old.get("u"))
    g["(1) PQ1's record of PS2's 3Po (Q_D) row is ps2_value.json's, exactly"] = bool(chain)
    ra = ra_record(v, u, old["value"], old["u"], r.get("RA")) if good and chain else None
    g["(1) PQ1's RA is formed and equals RA formed again from the stored values; minus_ps2 is PQ1 - PS2"] = (
        ra is not None and r.get("RA") in ("consistent", "inconsistent") and ra["RA"] == r.get("RA")
        and r.get("minus_ps2") == v - old["value"])
    ok = all(g.values())
    return (((float(v), float(u)), ra) if ok else None), g


def replace_row(parts, row):
    """S19's parts of S_spin with the 3P^o (Q_D) part replaced by row = (value, u) from rule PQ1, still counted
    twice."""
    return [(r, "PQ1", 2, row[0], row[1]) if r == ROW else (r, ru, f, x, y) for r, ru, f, x, y in parts]


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in STORED}


def from_record(parts):
    return [(p["row"], p["rule"], p["factor"], p["value"], p["u"]) for p in parts]


def main(argv):
    dry = "--dry-run" in argv
    guards = {}
    got, g1 = pq1_input(dry)
    guards.update(g1)
    head = ["W5 task step 5, part 16 (rule S20, s20_spin_pq1.py): rule S19 for 2^3P with the 3P^o (Q_D) spin row from",
            "rule PQ1 (counted twice, as PS2's)",
            "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        head.append("DRY RUN: a made-up PQ1 row; a test of the machinery; no value of rule S20.")
    if got is None:
        text = "\n".join(head + ["Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()),
                                 "All guards pass: False", "No value (guard (1) failed; nothing evaluated)."])
        print(text)
        return 1
    row, ra = got
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.q_symbol("S_spin")
    sv = stored()
    guards["(2) S5 to S19 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    s19v = sv["s19"]["values"][ST]
    qp2 = stored_q57("qp2", "QP2")
    guards["(2) QP2's checks pass and its value and u are S19's stored Q57"] = (
        s19v["Q57"][QP2_KEY] == {"value": qp2[0], "u": qp2[1]})
    pt1, gp = s11.pt1_input()
    guards["(2) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    ps7_row, g7 = s18.ps7_input()
    guards["(2) PS7's file passes rule S18's guard (1)"] = ps7_row is not None and all(g7.values())
    pt10_rows, g10 = s19.pt10_input()
    pt10 = json.loads((HERE / "pt10_value.json").read_text())
    pt10_stored = {k: (float(pt10["rows"][k]["value"]), float(pt10["rows"][k]["u"])) for k in s19.ROWS.values()}
    guards["(2) PT10's file passes rule S19's guard (1), and its rows are the stored ones"] = (
        pt10_rows is not None and all(g10.values()) and pt10_rows == pt10_stored)
    sp7 = json.loads((HERE / "sp7_value.json").read_text())
    shr19 = s19v["S_HR"][SP7_KEY]
    guards["(2) the S_HR of 2^3P S19 used is SP7's stored value and u, which S14 stored as not widened"] = (
        shr19 == {"value": sp7["value"], "u": sp7["u"]}
        and sv["s14"]["values"][ST]["S_HR"]["use rule"]["widened"] is False)
    shr_used = (float(shr19["value"]), float(shr19["u"]))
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
    ps2_row = (float(ps2["rows"][PS2_KEY]["value"]), float(ps2["rows"][PS2_KEY]["u"]))
    parts11 = s11.spin_parts(pt1, ps1, ps2)
    parts18 = s18.replace_row(s17.replace_row(s16.replace_row(s15.replace_row(parts11, ps3_row), ps5_row), ps6_row),
                              ps7_stored)
    parts19 = s19.replace_rows(parts18, pt10_stored)
    spin19 = s11.spin_sum(parts19)
    st19 = s19v["S_spin"][CURRENT]
    hit = [p for p in parts19 if p[0] == ROW]
    parts20 = replace_row(parts19, row)
    guards["(3) S19's stored parts and S_spin are reproduced; one 3Po (Q_D) part, PS2's x2; only it changes"] = (
        from_record(st19["parts"]) == parts19 and spin19[0] == st19["value"] and spin19[1] == st19["u"]
        and ps7_row == ps7_stored
        and hit == [(ROW, "PS2", 2, ps2_row[0], ps2_row[1])]
        and [p for p in parts20 if p[0] != ROW] == [p for p in parts19 if p[0] != ROW]
        and [p for p in parts20 if p[0] == ROW] == [(ROW, "PQ1", 2, row[0], row[1])]
        and [p[0] for p in parts20] == [p[0] for p in parts19])
    spin20 = s11.spin_sum(parts20)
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
    p0["S_spin"] = spin19
    p0["S_HR"] = shr_used
    per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
    guards["(4) rule S19's stored 2^3P values are reproduced with SP7's S_HR, S19's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, s19v))
    new = dict(p0)
    new["S_spin"] = spin20
    guards["(5) only S_spin changes from the inputs of (4)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["S_spin"]
    per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
    ds = mp.mpf(spin20[0]) - mp.mpf(spin19[0])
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
    rec = {
        "S_spin": {NEW: {"value": spin20[0], "u": spin20[1], "parts": s15.as_parts(parts20)},
                   CURRENT: {"value": spin19[0], "u": spin19[1], "parts": s15.as_parts(parts19)},
                   "rule PQ1 as stored (the 3Po (Q_D) row, counted twice)": {"value": row[0], "u": row[1]},
                   "replaced 3Po (Q_D) row (rule PS2)": {"value": ps2_row[0], "u": ps2_row[1]},
                   "RA (PQ1's reading, reported as its use clause asks; not a guard)": ra,
                   "change": spin20[0] - spin19[0], "change_u": spin20[1] - spin19[1],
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
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": s19v["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": "S19",
    }
    lines = list(head)
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        s = rec["S_spin"]
        lines.append(f"{ST} S_spin, the parts (row, rule, factor, value, u): rule S20 | rule S19")
        for a, c in zip(s[NEW]["parts"], s[CURRENT]["parts"]):
            lines.append(f"  {a['row']:<11} {a['rule']} x{a['factor']}: {a['value']:.12f} (u {a['u']:.2e}) | "
                         f"{c['rule']} x{c['factor']}: {c['value']:.12f} (u {c['u']:.2e})")
        lines.append(f"{ST} S_spin: {s[NEW]['value']:.12f} (u {s[NEW]['u']:.3e}), replacing "
                     f"{s[CURRENT]['value']:.12f} (u {s[CURRENT]['u']:.3e}); change {s['change']:+.6e} "
                     f"(u {s['change_u']:+.3e})")
        lines.append(f"  RA (PQ1's reading, reported as its use clause asks; not a guard): {ra['RA']} (as stored: "
                     f"{ra['RA_stored']}); PQ1 - PS2 = {ra['PQ1_minus_PS2']:+.3e} against u(PQ1) + u(PS2) = "
                     f"{ra['u_PQ1_plus_u_PS2']:.3e}; u(PQ1) < u(PS2): {ra['u_PQ1_below_u_PS2']}")
        lines.append("  dE/dS_spin: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_spin"].items()))
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S19); change {t['change']}")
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
        out = {"rule": "S20",
               "label": "estimates; rule S19 for 2^3P with the 3Po (Q_D) spin row from rule PQ1 (counted twice); "
                        "h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s20_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s20_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
