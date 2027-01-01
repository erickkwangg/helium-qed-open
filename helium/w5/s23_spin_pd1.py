#!/usr/bin/env python3
"""W5 task step 5, part 19: rule S22 re-applied for 2^3P with two inputs changed, the 3D^o (Q_B) and 1D^o (Q_C) spin
rows of S_spin from rule PD1 in place of rule PS7's and rule PS1's. Rule S23 (below) was pushed in this file before
any value of S23 existed. Rule PD1's values (W5 run 88) did exist.

    python helium/w5/s23_spin_pd1.py              # applies rule S23 once: writes s23_values.json and s23_values_output.txt
    python helium/w5/s23_spin_pd1.py --dry-run    # the same code with made-up PD1 rows (machinery only; no file)

Rule S23
--------
- What changes: for 2^3P only, the input S_spin (value and u), in two of its seven parts. Rule S22 took S_spin of
  2^3P as rule S21's seven parts (s22_values.json, key "S21 (rule PQ2's 3Fo (Q_D) row)"), among them the 3D^o (Q_B)
  part from rule PS7 (ps7_value.json: PS1's plain sum at Omega_D = 12) and the 1D^o (Q_C) part from rule PS1
  (ps1_value.json: a plain sum at Omega_D = 8), each counted once. S23 takes those two parts, value and u each, from
  rule PD1 (pd1_value.json, W5 run 88: PT1's transformed sum by run 87's tool do_transformed_p.py, value row
  (Omega, Omega_D, order) = (10, 6, 8)) in place of PS7's and PS1's, each still counted once. This is the use PD1's
  docstring allows (pd1_do_rows_p.py, pushed in bc4b2ff before any of its production rows existed): "for each row
  separately: if PD1 gives that row a value and its u is below the u of the row in use (PS7's 5.71e-5 for 3D^o,
  PS1's 1.42e-5 for 1D^o), a later rule, pushed before its values, may put PD1's value and u in place of that row
  in the 2^3P assembly (S_spin, entering once, as PS7's and PS1's), whatever RA reads; it must report RA. Otherwise
  the row in use stays." PD1 gave both rows a value (all eleven of its checks pass), and its file records each
  row's u as below the u of the row in use. S23 tests that condition again for each row from the stored numbers
  (guard 1) and adds no other (no widening). S23 replaces both rows or neither: if guard (1) fails for either row,
  S23 gives no value and rule S22's values stay in use (a later rule could then take one row alone). RA is reported
  for each row, read from PD1's file and formed again from the stored numbers, and it decides nothing. The other
  five parts stay as S22 used them (PT10's 3P^o (Q_B) and 1P^o (Q_C) rows, PQ1's 3P^o (Q_D) row, PS2's 3D^o (Q_D)
  row, PQ2's 3F^o (Q_D) row), and u is still combined linearly, u(S_spin) = the sum of the four Q_B and Q_C rows'
  u + 2 x the sum of the three Q_D rows' u.
- Nothing else changes. 2^3P: E4 is rule EP1's, S_HR rule SP7's and Q57 rule QP2's, as rule S22 used them (S22's
  stored entries "S22 (rule EP1's E4)", "rule SP7 (as S14)" and "rule QP2 (as S10 to S14)"). Every other input,
  every expression, the form of u and the guards' arithmetic are those of rules S5, S6 and S7, used by importing
  their code unchanged (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate, s6_se.spin_input, s7_total.expressions), with
  rule S8's and rule S10's helpers, rule S11's spin_sum, rule S15's as_parts, and rule S22's ep1_input and
  spin_parts_s21 (which rebuilds S21's parts from the committed rule files by the functions of rules S11 and S15 to
  S21), as rule S22 did. 2^3S is not touched: its values stay rule S13's, and S23 writes none for it. He+(1s) has no
  input that changes; S23 copies its exact values from s7_values.json, as S13 to S22 did.
- Values for 2^3P (units alpha^7 m): E_SE = A + B h2 (rule S6's expression; S_spin enters with coefficient 1) and
  the total E_rad = A_T + B h2 (rule S7's). E_VP, E_rad2 and E_rad3 (rule S5's) do not contain S_spin, so they come
  out as rule S22's, exactly. h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours or the
  paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S22: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written; a failure of guard (1) stops the rule before any evaluation):
  (1) pd1_value.json is rule PD1's: its rows are "3Do (Q_B), 1Do (Q_C)"; its eleven checks ((0) to (6) for both
      rows, (7) and (8) for each) are exactly those and all pass; and for each row, 3D^o and 1D^o: its value and u
      are finite, u > 0, and equal to its candidate value and u; its record of the row in use ("in_use_rule",
      "in_use_value", "in_use_u") names PS7 (3D^o) or PS1 (1D^o) and is ps7_value.json's value and u (3D^o) or
      ps1_value.json's 1Do value and u (1D^o), exactly, and that row has a value; its RA is formed ('consistent' or
      'inconsistent') and equals RA formed again from those four numbers (|PD1 - in use| <= u(PD1) + u(in use):
      'consistent'), and its "minus_in_use" is PD1 - in use, exactly; and PD1's use clause is met: u(PD1) <
      u(in use), formed again from those numbers, and PD1's own record of it ("u_below_in_use") is True. (The first
      parts test that the file is what PD1 wrote; the last is PD1's condition for this use. No condition is set on
      what RA or PD1's reading RB reads.)
  (2) s5_values.json to s22_values.json passed all their guards; S22's file is rule S22's and holds 2^3P values;
      qp2_value.json is rule QP2's with all its checks passing (read by rule S10's helper) and is S22's stored Q57;
      ep1_value.json passes rule S22's guard (1), and its value and u are S22's stored E4; the rule files that
      S22's S_spin was built from pass the guards S22 applied to them (S22's spin_parts_s21: PT1's, PS7's, PT10's,
      PQ1's, PS6's and PQ2's); the S_HR of 2^3P that S22 stored as used ("rule SP7 (as S14)") is sp7_value.json's
      value and u, exactly, and S14 stored it as not widened; PS2's file passes rule S6's checks
      (s6_se.spin_input's guards);
  (3) the split: S22's spin_parts_s21 on the committed rule files gives S22's stored parts and S_spin of 2^3P
      (value and u) exactly; among those parts exactly one is "3Do (Q_B)", rule PS7, factor 1, with PS7's stored
      value and u, and exactly one is "1Do (Q_C)", rule PS1, factor 1, with PS1's stored 1Do value and u; S23's
      parts equal S22's but in those two, which are PD1's values and u with factor 1, rule PD1, in the same order;
  (4) with S22's inputs (EP1's E4, SP7's S_HR, S22's S_spin and QP2's Q57) the code reproduces rule S22's stored
      2^3P values (E_VP, E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (5) the inputs differ from those of (4) in S_spin only;
  (6) S_spin enters E_SE and the total with coefficient exactly 1 and no other term (in SymPy), so every term and
      the total are linear in it; each value changes from the one reproduced in (4) by its derivative times
      (S23's S_spin - S22's S_spin), to 1e-12 relative; and E_VP, E_rad2 and E_rad3, value and u_num, are exactly
      those reproduced in (4);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (8) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- Reported, as PD1's use clause asks (no part of a value, u or guard): RA for each row, with PD1 - in use against
  u(PD1) + u(in use). Also reported: u(PD1) < u(in use) for each row (a guard, above).
- Output: s23_values.json and s23_values_output.txt: the parts of S_spin (each row, its rule, factor, value and u)
  for S23 and for S22, S_spin as used and as replaced and the change; RA for each row; E4, S_HR and Q57 as used
  (S22's); the 2^3P values with u, the values they replace (rule S22's) and the changes, the kHz values (rule S5's
  constants), the largest parts of u; 2^3S marked unchanged; He+ as stored.
- Use: from S23's push on, S23's values of E_SE and the total of 2^3P replace rule S22's wherever W5 compares them;
  2^3P's E_VP stays rule S22's (S23 does not change it; guard 6). The per-term table (table_w5.py) needs a change
  for that; it is not made in this file. The same change lets the table's section 2 list PD1's 3D^o (Q_B) and 1D^o
  (Q_C) rows of 2^3P in place of PS7's and PS1's, with those rows kept on record, and compare them, as PS7's and
  PS1's, with the printed values (with twice the printed value too, M3, as for every Q_B and Q_C row); no script
  has compared PD1's values with Table 3 before, so the table is the first to. The rows of S5 to S22 stay on
  record. The comparison of E_SE and the totals with PYP21 Table 5 still waits for the owner's decision on E_2. If
  S23 gives no value, the table keeps rule S22's.
What I knew when I wrote this rule: rule PD1's values and u (3D^o (Q_B) -0.001095239520, u 1.76e-5; 1D^o (Q_C)
-0.000210891080, u 2.36e-7), its RA for each row ('consistent' for both: PD1 - PS7 = -3.62e-5 against u(PD1) +
u(PS7) = 7.47e-5; PD1 - PS1 = -1.19e-5 against 1.44e-5) and its record that each row's u is below the u of the row
in use; PS7's row (-0.001059056158, u 5.71e-5) and PS1's 1D^o row (-0.000198981406, u 1.42e-5); rule S22's values
(S_spin of 2^3P -0.080140692, u 1.596e-4; E_SE -359.259904 + B h2, u 0.555e-3; E_VP -34.383876; the total
-462.527120 + B h2, joint u 0.553e-3); and NOTES 97d's arithmetic of S23's effect (S_spin of 2^3P and the 2^3P
total move by (PD1 - PS7) + (PD1 - PS1) = -4.81e-5 alpha^7 m, -0.0065 kHz; S_spin's u falls by (u(PS7) - u(PD1,
3D^o)) + (u(PS1) - u(PD1, 1D^o)), from 1.60e-4 to about 1.06e-4; the total's joint u falls to about 0.499e-3, 0.068
kHz, as S_spin enters with coefficient 1). So S23's change of each value is known in advance as arithmetic on
committed numbers; the rule fixes which inputs change and nothing else. Not looked at in this run before the push:
the printed 3D^o (Q_B) and 1D^o (Q_C) rows of Table 3 and every comparison of PS7's or PS1's rows with them (the
table's output, table_w5_output.txt, and compare_ps1_output.txt); so I made no comparison of PD1's rows with Table 3.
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
import s11_spin_p as s11  # noqa: E402  (rule S11: spin_sum)
import s15_spin_ps3 as s15  # noqa: E402  (rule S15: as_parts)
import s22_e4_ep1 as s22  # noqa: E402  (rule S22: EP1's E4 and its guard (1), S21's parts rebuilt from the rule files)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
ROWS = {"3Do (Q_B)": "3Do", "1Do (Q_C)": "1Do"}  # the two parts of S_spin that S23 replaces (S11's labels), PD1's keys
IN_USE = {"3Do": "PS7", "1Do": "PS1"}  # the rules of the rows in use, as PD1 names them
NEW = "S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"
CURRENT = s22.SPIN_KEY  # "S21 (rule PQ2's 3Fo (Q_D) row)", the key of the S_spin rule S22 used
E4_KEY = s22.NEW  # "S22 (rule EP1's E4)", the E4 of 2^3P as rule S22 stored it
SP7_KEY = s22.SP7_KEY  # "rule SP7 (as S14)", the S_HR of 2^3P as rules S15 to S22 stored it
QP2_KEY = s22.QP2_KEY  # "rule QP2 (as S10 to S14)", the Q57 of 2^3P as rules S15 to S22 stored it
DRY = {"3Do": (-0.00125, 1.0e-5), "1Do": (-0.00031, 1.0e-6)}  # made up, far from any real value
PD1_CHECKS = ("(0) rows", "(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5) check D", "(6) check E",
              "3Do (7) diagonal forms, rho < 1", "3Do (8) helps, noise small",
              "1Do (7) diagonal forms, rho < 1", "1Do (8) helps, noise small")
STORED = s22.STORED + ("s22",)
RA_KEY = "RA (PD1's reading, reported as its use clause asks; not a guard)"


def ra_of(value, u, ref_value, ref_u):
    """PD1's reading RA formed again: 'consistent' if |PD1 - in use| <= u(PD1) + u(in use), else 'inconsistent'."""
    return "consistent" if abs(value - ref_value) <= u + ref_u else "inconsistent"


def ra_record(lb, value, u, ref_value, ref_u, stored_ra):
    return {"RA": ra_of(value, u, ref_value, ref_u), "RA_stored": stored_ra, "in_use_rule": IN_USE[lb],
            "PD1_minus_in_use": value - ref_value, "u_PD1_plus_u_in_use": u + ref_u,
            "u_PD1_below_u_in_use": u < ref_u}


def in_use_rows():
    """The rows in use as the committed files give them: label -> (value, u, has a value): PS7's 3D^o row and PS1's
    1D^o row."""
    ps7 = json.loads((HERE / "ps7_value.json").read_text())
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    r1 = ps1.get("rows", {}).get("1Do", {}) if isinstance(ps1.get("rows"), dict) else {}
    return {"3Do": (ps7.get("value"), ps7.get("u"), ps7.get("has_value") is True),
            "1Do": (r1.get("value"), r1.get("u"), r1.get("has_value") is True)}


def pd1_input(dry_run=False):
    """(({label: (value, u)}, {label: RA record}) of the 3D^o (Q_B) and 1D^o (Q_C) rows of 2^3P by rule PD1, and
    guard (1)'s parts; None if guard (1) fails for either row."""
    ref = in_use_rows()
    if dry_run:
        ras = {lb: ra_record(lb, DRY[lb][0], DRY[lb][1], ref[lb][0], ref[lb][1], None) for lb in DRY}
        return (dict(DRY), ras), {"(1) PD1 rows (made up: dry run)": True}
    g = {}
    d = json.loads((HERE / "pd1_value.json").read_text())
    c = d.get("checks", {})
    g["(1) PD1's file: rule PD1, rows 3Do (Q_B) and 1Do (Q_C), its eleven checks all pass"] = (
        d.get("rule") == "PD1" and d.get("rows_label") == "3Do (Q_B), 1Do (Q_C)" and isinstance(c, dict)
        and sorted(c) == sorted(PD1_CHECKS)
        and all(isinstance(c[k], list) and len(c[k]) == 2 and c[k][0] is True for k in PD1_CHECKS))
    res = d.get("result", {}) if isinstance(d.get("result"), dict) else {}
    rows, ras = {}, {}
    for lb in ("3Do", "1Do"):
        r = res.get(lb, {}) if isinstance(res.get(lb), dict) else {}
        v, u = r.get("value"), r.get("u")
        good = (isinstance(v, float) and isinstance(u, float) and math.isfinite(v) and math.isfinite(u) and u > 0
                and r.get("candidate_value") == v and r.get("candidate_u") == u)
        g[f"(1) PD1's {lb} value and u: finite, u > 0, its candidate value and u"] = bool(good)
        rv, ru, has = ref[lb]
        chain = (has and isinstance(rv, float) and isinstance(ru, float) and r.get("in_use_rule") == IN_USE[lb]
                 and r.get("in_use_value") == rv and r.get("in_use_u") == ru)
        g[f"(1) PD1's record of the {lb} row in use is {IN_USE[lb]}'s stored row, exactly, and it has a value"] = (
            bool(chain))
        ra = ra_record(lb, v, u, rv, ru, r.get("RA")) if good and chain else None
        g[f"(1) PD1's {lb} RA is formed and equals RA formed again; minus_in_use is PD1 - {IN_USE[lb]}"] = (
            ra is not None and r.get("RA") in ("consistent", "inconsistent") and ra["RA"] == r.get("RA")
            and r.get("minus_in_use") == v - rv)
        g[f"(1) PD1's use clause is met for {lb}: u(PD1) < u({IN_USE[lb]}), formed again, and its u_below_in_use "
          "is True"] = ra is not None and ra["u_PD1_below_u_in_use"] is True and r.get("u_below_in_use") is True
        if ra is not None:
            rows[lb], ras[lb] = (float(v), float(u)), ra
    ok = all(g.values())
    return ((rows, ras) if ok else None), g


def replace_rows(parts, rows):
    """S22's parts of S_spin with the 3D^o (Q_B) and 1D^o (Q_C) parts replaced by rows[label] = (value, u) from rule
    PD1, each still counted once."""
    return [(r, "PD1", 1, rows[ROWS[r]][0], rows[ROWS[r]][1]) if r in ROWS else (r, ru, f, x, y)
            for r, ru, f, x, y in parts]


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in STORED}


def from_record(parts):
    return [(p["row"], p["rule"], p["factor"], p["value"], p["u"]) for p in parts]


def main(argv):
    dry = "--dry-run" in argv
    guards = {}
    got, g1 = pd1_input(dry)
    guards.update(g1)
    head = ["W5 task step 5, part 19 (rule S23, s23_spin_pd1.py): rule S22 for 2^3P with the 3D^o (Q_B) and 1D^o (Q_C)",
            "spin rows from rule PD1 (each counted once, as PS7's and PS1's)",
            "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        head.append("DRY RUN: made-up PD1 rows; a test of the machinery; no value of rule S23.")
    if got is None:
        text = "\n".join(head + ["Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()),
                                 "All guards pass: False", "No value (guard (1) failed; nothing evaluated)."])
        print(text)
        return 1
    rows, ras = got
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.q_symbol("S_spin")
    sv = stored()
    guards["(2) S5 to S22 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    s22v = sv["s22"]["values"][ST]
    guards["(2) S22's file is rule S22's and holds 2^3P values"] = sv["s22"]["rule"] == "S22" and isinstance(s22v, dict)
    qp2 = stored_q57("qp2", "QP2")
    guards["(2) QP2's checks pass and its value and u are S22's stored Q57"] = (
        s22v["Q57"][QP2_KEY] == {"value": qp2[0], "u": qp2[1]})
    e4_rec = s22v["E4"][E4_KEY]
    e4_used = (float(e4_rec["value"]), float(e4_rec["u"]))
    e4_got, ge = s22.ep1_input()
    guards["(2) EP1's file passes rule S22's guard (1), and its value and u are S22's stored E4"] = (
        e4_got is not None and all(ge.values()) and e4_got[0] == e4_used)
    parts22, gs = s22.spin_parts_s21()
    guards.update(gs)
    sp7 = json.loads((HERE / "sp7_value.json").read_text())
    shr22 = s22v["S_HR"][SP7_KEY]
    guards["(2) the S_HR of 2^3P S22 used is SP7's stored value and u, which S14 stored as not widened"] = (
        shr22 == {"value": sp7["value"], "u": sp7["u"]}
        and sv["s14"]["values"][ST]["S_HR"]["use rule"]["widened"] is False)
    shr_used = (float(shr22["value"]), float(shr22["u"]))
    spin22 = s11.spin_sum(parts22)
    st22 = s22v["S_spin"][CURRENT]
    ref = in_use_rows()
    hit = [p for p in parts22 if p[0] in ROWS]
    parts23 = replace_rows(parts22, rows)
    guards["(3) S22's stored parts and S_spin are reproduced; one 3Do (Q_B) part, PS7's x1, and one 1Do (Q_C) "
           "part, PS1's x1; only they change"] = (
        from_record(st22["parts"]) == parts22 and spin22[0] == st22["value"] and spin22[1] == st22["u"]
        and hit == [("3Do (Q_B)", "PS7", 1, ref["3Do"][0], ref["3Do"][1]),
                    ("1Do (Q_C)", "PS1", 1, ref["1Do"][0], ref["1Do"][1])]
        and [p for p in parts23 if p[0] not in ROWS] == [p for p in parts22 if p[0] not in ROWS]
        and [p for p in parts23 if p[0] in ROWS] == [(r, "PD1", 1, rows[k][0], rows[k][1]) for r, k in ROWS.items()]
        and [p[0] for p in parts23] == [p[0] for p in parts22])
    spin23 = s11.spin_sum(parts23)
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
    p0["E4"] = e4_used
    p0["Q57"] = qp2
    p0["S_spin"] = spin22
    p0["S_HR"] = shr_used
    per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
    guards["(4) rule S22's stored 2^3P values are reproduced with EP1's E4, SP7's S_HR, S22's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, s22v))
    new = dict(p0)
    new["S_spin"] = spin23
    guards["(5) only S_spin changes from the inputs of (4)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["S_spin"]
    per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
    ds = mp.mpf(spin23[0]) - mp.mpf(spin22[0])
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
        "S_spin": {NEW: {"value": spin23[0], "u": spin23[1], "parts": s15.as_parts(parts23)},
                   CURRENT: {"value": spin22[0], "u": spin22[1], "parts": s15.as_parts(parts22)},
                   "rule PD1 as stored (the 3Do (Q_B) and 1Do (Q_C) rows, each counted once)":
                       {lb: {"value": rows[lb][0], "u": rows[lb][1]} for lb in ("3Do", "1Do")},
                   "replaced rows (rule PS7's 3Do (Q_B), rule PS1's 1Do (Q_C))":
                       {lb: {"rule": IN_USE[lb], "value": ref[lb][0], "u": ref[lb][1]} for lb in ("3Do", "1Do")},
                   RA_KEY: ras,
                   "change": spin23[0] - spin22[0], "change_u": spin23[1] - spin22[1],
                   "dE_dS_spin": deriv},
        "E4": {E4_KEY: {"value": e4_used[0], "u": e4_used[1]}},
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
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": s22v["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": "S22",
    }
    lines = list(head)
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        s = rec["S_spin"]
        lines.append(f"{ST} S_spin, the parts (row, rule, factor, value, u): rule S23 | rule S22")
        for a, c in zip(s[NEW]["parts"], s[CURRENT]["parts"]):
            lines.append(f"  {a['row']:<11} {a['rule']} x{a['factor']}: {a['value']:.12f} (u {a['u']:.2e}) | "
                         f"{c['rule']} x{c['factor']}: {c['value']:.12f} (u {c['u']:.2e})")
        lines.append(f"{ST} S_spin: {s[NEW]['value']:.12f} (u {s[NEW]['u']:.3e}), replacing "
                     f"{s[CURRENT]['value']:.12f} (u {s[CURRENT]['u']:.3e}); change {s['change']:+.6e} "
                     f"(u {s['change_u']:+.3e})")
        for lb in ("3Do", "1Do"):
            ra = ras[lb]
            lines.append(f"  RA for {lb} (PD1's reading, reported as its use clause asks; not a guard): {ra['RA']} "
                         f"(as stored: {ra['RA_stored']}); PD1 - {ra['in_use_rule']} = {ra['PD1_minus_in_use']:+.3e} "
                         f"against u(PD1) + u({ra['in_use_rule']}) = {ra['u_PD1_plus_u_in_use']:.3e}; u(PD1) < "
                         f"u({ra['in_use_rule']}) (PD1's use clause, guard 1): {ra['u_PD1_below_u_in_use']}")
        lines.append("  dE/dS_spin: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_spin"].items()))
        lines.append(f"{ST} E4 (rule EP1's, as S22): {e4_used[0]:.12f} (u {e4_used[1]:.3e}); S_HR (rule SP7's): "
                     f"{shr_used[0]:.9f} (u {shr_used[1]:.3e}); Q57 (rule QP2's): {qp2[0]} (u {qp2[1]:.3e})")
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S22); change {t['change']}")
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
        out = {"rule": "S23",
               "label": "estimates; rule S22 for 2^3P with the 3Do (Q_B) and 1Do (Q_C) spin rows from rule PD1 "
                        "(each counted once); h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s23_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s23_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
