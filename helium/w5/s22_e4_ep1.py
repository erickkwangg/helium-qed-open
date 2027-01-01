#!/usr/bin/env python3
"""W5 task step 5, part 18: rule S21 re-applied for 2^3P with one input changed, E4 (the spin-independent Breit-Pauli
energy <H'^(4)>) from rule EP1 in place of W3's rule D1P input. Rule S22 (below) was pushed in this file before any
value of S22 existed. Rule EP1's value (W5 run 84) did exist.

    python helium/w5/s22_e4_ep1.py              # applies rule S22 once: writes s22_values.json and s22_values_output.txt
    python helium/w5/s22_e4_ep1.py --dry-run    # the same code with a made-up EP1 value (machinery only; no file)

Rule S22
--------
- What changes: for 2^3P only, the input E4 (value and u). Rules S5 to S21 took E4 of 2^3P from W3's rule D1P
  (helium/w3/el1_d1_23P.json, rule.inputs.E4: <H_A> on rule S2P's value row at Omega = 10, u twice its step from
  Omega = 8), by rule S5's helium_inputs. S22 takes E4, value and u, from rule EP1 (ep1_value.json, W5 run 84: R3's
  regularized formula w2_formulas.e4_triplet_s on H3's and H5's operators with R3's orbit-orbit quadrature, value at
  Omega = 14) in place of W3's. This is the use EP1's docstring allows (ep1_e4_p.py, pushed in eb70231 before any of
  its production rows existed): "if EP1 gives a value and its u is below W3's (1.60e-5), a later rule, pushed before
  its values, may put EP1's value and u in place of W3's D1P E4 of 2^3P in the 2^3P assembly (rules S5 to S21),
  whatever RA and RB read; it must report RA. If not, W3's stays in use. E4 of 2^3S (R3's) is not touched. W3's own
  rules are not touched either." EP1 gave a value (all eight of its checks pass), and its file records its u as below
  W3's. S22 tests that condition again from the stored numbers (guard 1) and adds no other: no condition on what RA
  or RB reads, no widening. RA is reported, read from EP1's file and formed again from the stored numbers, and it
  decides nothing. RB is not used.
- Nothing else changes. 2^3P: S_spin is rule S21's (s21_values.json, key "S21 (rule PQ2's 3Fo (Q_D) row)": its seven
  parts, value and u, rebuilt here from the committed rule files by the functions rules S11 and S15 to S21 used), S_HR
  is rule SP7's and Q57 rule QP2's, as rules S15 to S21 used them (S21's stored entries "rule SP7 (as S14)" and "rule
  QP2 (as S10 to S14)"). Every other input, every expression, the form of u and the guards' arithmetic are those of
  rules S5, S6 and S7, used by importing their code unchanged (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate,
  s6_se.spin_input, s7_total.expressions), with rule S8's and rule S10's helpers and the functions of rules S11 and
  S15 to S21 named above, as rule S21 did. 2^3S is not touched: its values stay rule S13's (its E4 is R3's), and S22
  writes none for it. He+(1s) has no input that changes; S22 copies its exact values from s7_values.json, as S13 to
  S21 did. W3's files are read, not changed.
- Values for 2^3P (units alpha^7 m): E_SE = A + B h2 (rule S6's expression; E4 enters through E0 E4 and E4 Q7, with
  dE_SE/dE4 = 2 (6 ln(alpha^-2/2) + 5)(Q7 - 2 E0)/(9 pi)), E_VP (rule S5's; dE_VP/dE4 = 4 (2 E0 - Q7)/(15 pi)), and the
  total E_rad = A_T + B h2 (rule S7's). E_rad2, E_rad3 and B do not contain E4, so they come out as rule S21's,
  exactly. Every term is linear in E4. h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours or the
  paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S21: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart. (The
  parts of u that come from E0 and Q7 move too, very slightly, because their derivatives contain E4; that is the same
  code, not a new choice.)
- Guards (any failure: no value is written; a failure of guard (1) stops the rule before any evaluation):
  (1) ep1_value.json is rule EP1's: its rule is "EP1" and its state "2^3P"; its eight checks (1) to (8) are exactly
      those and all pass, and all_checks_pass is True; its value and u are finite and u > 0; its record of W3's D1P
      E4 ("w3_D1P_E4") is el1_d1_23P.json's rule.inputs.E4 value and u, exactly, and W3's rule D1P passed its guards;
      its RA is formed ('consistent' or 'inconsistent') and equals RA formed again from those four numbers
      (|EP1 - W3| <= u(EP1) + u(W3): 'consistent'), its "minus_w3" is EP1 - W3 and its "sum_u" u(EP1) + u(W3),
      exactly; and EP1's use clause is met: u(EP1) < u(W3), formed again, and EP1's own record of it ("u_below_w3")
      is True. (The first four test that the file is what EP1 wrote; the last is EP1's condition for this use. No
      condition is set on what RA or RB reads.)
  (2) s5_values.json to s21_values.json passed all their guards; qp2_value.json is rule QP2's with all its checks
      passing (read by rule S10's helper) and is S21's stored Q57; pt1_value.json passes rule S11's guard (1);
      ps7_value.json passes rule S18's guard (1); pt10_value.json passes rule S19's guard (1) and its two rows are the
      stored ones; pq1_value.json passes rule S20's guard (1) and its row is the stored one; ps6_value.json passes
      rule S17's guard (1) and its row is the stored one; pq2_value.json passes rule S21's guard (1) and its row is
      the stored one; the S_HR of 2^3P that S21 stored as used ("rule SP7 (as S14)") is sp7_value.json's value and u,
      exactly, and S14 stored it as not widened; PS2's file passes rule S6's checks (s6_se.spin_input's guards);
  (3) S_spin: S11's functions on the committed rule files, with S15's replace_row and PS3's stored row, then S16's
      with PS5's, S17's with PS6's, S18's with PS7's, S19's replace_rows with PT10's, S20's replace_row with PQ1's and
      S21's replace_row with PQ2's, give S21's stored parts and S_spin of 2^3P (value and u) exactly;
  (4) E4: the E4 of 2^3P that rule S5's helium_inputs gives (the one S5 to S21 used) is W3's D1P E4 as EP1 recorded
      it, exactly; with it, SP7's S_HR, S21's S_spin and QP2's Q57 the code reproduces rule S21's stored 2^3P values
      (E_VP, E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (5) the inputs differ from those of (4) in E4 only;
  (6) in SymPy: E4 enters only E_SE and E_VP, each linearly (second derivative zero), and not B; so each value changes
      from the one reproduced in (4) by its derivative times (EP1's E4 - W3's E4), to 1e-12 relative; and E_rad2 and
      E_rad3, value and u_num, are exactly those reproduced in (4);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (8) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- Reported, as EP1's use clause asks (no part of a value, u or guard): RA, with EP1 - W3 against u(EP1) + u(W3).
  Also reported: u(EP1) < u(W3) (a guard, above).
- Output: s22_values.json and s22_values_output.txt: E4 as used and as replaced, the change, RA and each term's
  derivative in E4; S_spin, S_HR and Q57 as used (S21's); the 2^3P values with u, the values they replace (rule
  S21's) and the changes, the kHz values (rule S5's constants), the largest parts of u; 2^3S marked unchanged; He+ as
  stored.
- Use: from S22's push on, S22's values of E_VP, E_SE and the total of 2^3P replace rule S21's (E_SE and total) and
  rule S14's (E_VP, which S15 to S21 did not change) wherever W5 compares them. The per-term table (table_w5.py) needs
  a change for that; it is not made in this file. E4 is an input, not a row of PYP21's Tables 2, 3 or 5, so the table
  gets no new row. The rows of S5 to S21 stay on record. The comparison of E_SE and the totals with PYP21 Table 5
  still waits for the owner's decision on E_2. If S22 gives no value, the table keeps rule S21's (and S14's E_VP).
What I knew when I wrote this rule: rule EP1's value and u (E4(2^3P) = -1.967358294568, u 1.04e-6), its RA
('consistent': EP1 - W3 = -2.16e-6 against u(EP1) + u(W3) = 1.71e-5), its RB (against PYP16 Table II's printed
-1.967358377: 0.08 U, agree) and its record that its u is below W3's; W3's D1P E4 (-1.967356133484, u 1.60e-5);
rule S21's values (E_SE -359.259862 + B h2, u 0.842e-3; E_VP -34.383876, u 1.06e-5, S14's; the total
-462.527080 + B h2, joint u 0.835e-3, of which E4's part 3.02e-4); and NOTES 93d's arithmetic of S22's effect, from
the exact derivatives of rule S7's expressions at S21's inputs (dE_SE/dE4 = 19.201, dE_VP/dE4 = -0.385, so 18.817
for the total): E_SE moves by -4.15e-5, E_VP by +8.3e-7 and the total by -4.07e-5 alpha^7 m (-0.0055 kHz); E4's part
of the total's u falls to about 1.96e-5 and the joint u to about 0.553e-3 (0.075 kHz). So S22's change of each value
is known in advance as arithmetic on committed numbers; the rule fixes which input changes and nothing else. Also
known: the table's verdicts for 2^3P's E_VP (more than 3U apart, unconfirmed, through VP3's 26/63: d = -2.876e-3,
U = 5.11e-4, mostly the printed value's half unit), E_SE and the total (pending: they contain h2); changes near 1e-6
cannot move them.
"""

import json
import math
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
import s5_vp_rad as s5  # noqa: E402  (rule S5: inputs, constants, evaluation)
import s6_se as s6  # noqa: E402  (rule S6: the spin input)
import s7_total as s7  # noqa: E402  (rule S7: the four expressions and B)
import s11_spin_p as s11  # noqa: E402  (rule S11: PT1's rows, the parts and the sum of S_spin of 2^3P)
import s15_spin_ps3 as s15  # noqa: E402  (rule S15: replace_row with PS3's row, as_parts)
import s16_spin_ps5 as s16  # noqa: E402  (rule S16: replace_row with PS5's row)
import s17_spin_ps6 as s17  # noqa: E402  (rule S17: PS6's row and its guard (1), replace_row with PS6's row)
import s18_spin_ps7 as s18  # noqa: E402  (rule S18: PS7's row and its guard (1), replace_row with PS7's row)
import s19_spin_pt10 as s19  # noqa: E402  (rule S19: PT10's rows and its guard (1), replace_rows with PT10's rows)
import s20_spin_pq1 as s20  # noqa: E402  (rule S20: PQ1's row and its guard (1), replace_row with PQ1's row)
import s21_spin_pq2 as s21  # noqa: E402  (rule S21: PQ2's row and its guard (1), replace_row with PQ2's row)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
NEW = "S22 (rule EP1's E4)"
CURRENT = "W3's rule D1P (as S5 to S21)"  # the E4 of 2^3P rules S5 to S21 used
SPIN_KEY = s21.NEW  # "S21 (rule PQ2's 3Fo (Q_D) row)", the key of the S_spin rule S21 used
SP7_KEY = s21.SP7_KEY  # "rule SP7 (as S14)", the S_HR of 2^3P as rules S15 to S21 stored it
QP2_KEY = s21.QP2_KEY  # "rule QP2 (as S10 to S14)", the Q57 of 2^3P as rules S15 to S21 stored it
W3_FILE = ROOT / "helium" / "w3" / "el1_d1_23P.json"
DRY = (-1.96700, 3.0e-6)  # made up, far from any real value (u below W3's, so the use clause holds in the dry run)
EP1_CHECKS = ("(1) energies are H3's and H5's, N is H5's",
              "(2) each n = 10 row reproduces H5's Q24 and quadrature norm",
              "(3) each quadrature norm is H5's exact norm 2 pi^2 s",
              "(4) orbit-orbit order change at Omega = 10",
              "(5) orbit-orbit step from 12 to 14",
              "(6) the basis steps of E4 fall",
              "(7) |<T> + E| at Omega = 10, 12, 14",
              "(8) every number finite, u > 0")
STORED = s21.STORED + ("s21",)
RA_KEY = "RA (EP1's reading, reported as its use clause asks; not a guard)"


def ra_of(value, u, w3_value, w3_u):
    """EP1's reading RA formed again: 'consistent' if |EP1 - W3| <= u(EP1) + u(W3), else 'inconsistent'."""
    return "consistent" if abs(value - w3_value) <= u + w3_u else "inconsistent"


def ra_record(value, u, w3_value, w3_u, stored_ra):
    return {"RA": ra_of(value, u, w3_value, w3_u), "RA_stored": stored_ra, "EP1_minus_W3": value - w3_value,
            "u_EP1_plus_u_W3": u + w3_u, "u_EP1_below_u_W3": u < w3_u}


def w3_e4():
    """(value, u) of W3's rule D1P E4 of 2^3P, and whether rule D1P passed its guards."""
    d = json.loads(W3_FILE.read_text())["rule"]
    return (float(d["inputs"]["E4"]["value"]), float(d["inputs"]["E4"]["u"])), d["guards_pass"] is True


def ep1_input(dry_run=False):
    """((value, u), RA record) of E4 of 2^3P by rule EP1, and guard (1)'s parts; None if guard (1) fails."""
    w3, w3_ok = w3_e4()
    if dry_run:
        return (DRY, ra_record(DRY[0], DRY[1], w3[0], w3[1], None)), {"(1) EP1 value (made up: dry run)": True}
    g = {}
    d = json.loads((HERE / "ep1_value.json").read_text())
    c = d.get("checks", {})
    g["(1) EP1's file: rule EP1, state 2^3P, its eight checks (1) to (8) all pass"] = (
        d.get("rule") == "EP1" and d.get("state") == ST and isinstance(c, dict) and sorted(c) == sorted(EP1_CHECKS)
        and all(isinstance(c[k], dict) and c[k].get("pass") is True for k in EP1_CHECKS)
        and d.get("all_checks_pass") is True)
    v, u = d.get("value"), d.get("u")
    good = isinstance(v, float) and isinstance(u, float) and math.isfinite(v) and math.isfinite(u) and u > 0
    g["(1) EP1's value and u: finite, u > 0"] = bool(good)
    rec = d.get("w3_D1P_E4", {}) if isinstance(d.get("w3_D1P_E4"), dict) else {}
    chain = w3_ok and rec.get("value") == w3[0] and rec.get("u") == w3[1]
    g["(1) EP1's record of W3's D1P E4 is el1_d1_23P.json's, exactly, and D1P passed its guards"] = bool(chain)
    r = d.get("RA", {}) if isinstance(d.get("RA"), dict) else {}
    ra = ra_record(v, u, w3[0], w3[1], r.get("reading")) if good and chain else None
    g["(1) EP1's RA is formed and equals RA formed again; minus_w3 is EP1 - W3 and sum_u u(EP1) + u(W3)"] = (
        ra is not None and r.get("reading") in ("consistent", "inconsistent") and ra["RA"] == r.get("reading")
        and r.get("minus_w3") == v - w3[0] and r.get("sum_u") == u + w3[1])
    g["(1) EP1's use clause is met: u(EP1) < u(W3), formed again, and EP1's u_below_w3 is True"] = (
        ra is not None and ra["u_EP1_below_u_W3"] is True and d.get("u_below_w3") is True)
    ok = all(g.values())
    return (((float(v), float(u)), ra) if ok else None), g


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in STORED}


def from_record(parts):
    return [(p["row"], p["rule"], p["factor"], p["value"], p["u"]) for p in parts]


def spin_parts_s21():
    """S21's parts of S_spin of 2^3P rebuilt from the committed rule files, with the guard parts of (2) for the rule
    files the rebuild reads."""
    g = {}
    pt1, gp = s11.pt1_input()
    g["(2) PT1's file passes rule S11's guard (1)"] = all(gp.values())
    ps7_row, g7 = s18.ps7_input()
    ps7 = json.loads((HERE / "ps7_value.json").read_text())
    ps7_stored = (float(ps7["value"]), float(ps7["u"]))
    g["(2) PS7's file passes rule S18's guard (1), and its row is the stored one"] = (
        ps7_row is not None and all(g7.values()) and ps7_row == ps7_stored)
    pt10_rows, g10 = s19.pt10_input()
    pt10 = json.loads((HERE / "pt10_value.json").read_text())
    pt10_stored = {k: (float(pt10["rows"][k]["value"]), float(pt10["rows"][k]["u"])) for k in s19.ROWS.values()}
    g["(2) PT10's file passes rule S19's guard (1), and its rows are the stored ones"] = (
        pt10_rows is not None and all(g10.values()) and pt10_rows == pt10_stored)
    pq1_got, g20 = s20.pq1_input()
    pq1 = json.loads((HERE / "pq1_value.json").read_text())
    pq1_stored = (float(pq1["result"]["value"]), float(pq1["result"]["u"]))
    g["(2) PQ1's file passes rule S20's guard (1), and its row is the stored one"] = (
        pq1_got is not None and all(g20.values()) and pq1_got[0] == pq1_stored)
    ps6_got, g17 = s17.ps6_input()
    ps6 = json.loads((HERE / "ps6_value.json").read_text())
    ps6_row = (float(ps6["value"]), float(ps6["u"]))
    g["(2) PS6's file passes rule S17's guard (1), and its row is the stored one"] = (
        ps6_got is not None and all(g17.values()) and ps6_got == ps6_row)
    pq2_got, g21 = s21.pq2_input()
    pq2 = json.loads((HERE / "pq2_value.json").read_text())
    pq2_stored = (float(pq2["result"]["value"]), float(pq2["result"]["u"]))
    g["(2) PQ2's file passes rule S21's guard (1), and its row is the stored one"] = (
        pq2_got is not None and all(g21.values()) and pq2_got[0] == pq2_stored)
    ps1 = json.loads((HERE / "ps1_value.json").read_text())
    ps2 = json.loads((HERE / "ps2_value.json").read_text())
    ps3 = json.loads((HERE / "ps3_value.json").read_text())
    ps5 = json.loads((HERE / "ps5_value.json").read_text())
    ps3_row = (float(ps3["value"]), float(ps3["u"]))
    ps5_row = (float(ps5["value"]), float(ps5["u"]))
    parts11 = s11.spin_parts(pt1, ps1, ps2)
    parts18 = s18.replace_row(s17.replace_row(s16.replace_row(s15.replace_row(parts11, ps3_row), ps5_row), ps6_row),
                              ps7_stored)
    parts20 = s20.replace_row(s19.replace_rows(parts18, pt10_stored), pq1_stored)
    return s21.replace_row(parts20, pq2_stored), g


def main(argv):
    dry = "--dry-run" in argv
    guards = {}
    got, g1 = ep1_input(dry)
    guards.update(g1)
    head = ["W5 task step 5, part 18 (rule S22, s22_e4_ep1.py): rule S21 for 2^3P with E4 from rule EP1 in place of",
            "W3's rule D1P input",
            "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        head.append("DRY RUN: a made-up EP1 value; a test of the machinery; no value of rule S22.")
    if got is None:
        text = "\n".join(head + ["Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()),
                                 "All guards pass: False", "No value (guard (1) failed; nothing evaluated)."])
        print(text)
        return 1
    e4_new, ra = got
    w3, _ = w3_e4()
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    e4sym = s5.SYM["E4"]
    sv = stored()
    guards["(2) S5 to S21 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    s21v = sv["s21"]["values"][ST]
    guards["(2) S21's file is rule S21's and holds 2^3P values"] = sv["s21"]["rule"] == "S21" and isinstance(s21v, dict)
    qp2 = stored_q57("qp2", "QP2")
    guards["(2) QP2's checks pass and its value and u are S21's stored Q57"] = (
        s21v["Q57"][QP2_KEY] == {"value": qp2[0], "u": qp2[1]})
    parts21, gs = spin_parts_s21()
    guards.update(gs)
    sp7 = json.loads((HERE / "sp7_value.json").read_text())
    shr21 = s21v["S_HR"][SP7_KEY]
    guards["(2) the S_HR of 2^3P S21 used is SP7's stored value and u, which S14 stored as not widened"] = (
        shr21 == {"value": sp7["value"], "u": sp7["u"]}
        and sv["s14"]["values"][ST]["S_HR"]["use rule"]["widened"] is False)
    shr_used = (float(shr21["value"]), float(shr21["u"]))
    spin21 = s11.spin_sum(parts21)
    st21 = s21v["S_spin"][SPIN_KEY]
    guards["(3) S21's stored parts and S_spin of 2^3P are reproduced from the committed rule files"] = (
        from_record(st21["parts"]) == parts21 and spin21[0] == st21["value"] and spin21[1] == st21["u"])
    d1 = {t: sp.diff(e, e4sym) for t, e in terms.items()}
    guards["(6) E4 enters only E_SE and E_VP, each linearly, and not B"] = (
        all(e4sym in terms[t].free_symbols for t in ("E_SE", "E_VP"))
        and all(e4sym not in terms[t].free_symbols for t in ("E_rad2", "E_rad3"))
        and all(sp.simplify(sp.diff(d1[t], e4sym)) == 0 for t in TERMS)
        and sp.simplify(sp.diff(total, e4sym, 2)) == 0 and e4sym not in B.free_symbols)
    guards["(7) h2 enters only through E_SE"] = all(s6.H2 not in e.free_symbols for e in terms.values())
    vals, g = s5.helium_inputs(ST)
    spin, sg = s6.spin_input(ST)
    vals["S_spin"] = spin
    guards.update({f"{ST}: {k}": v for k, v in list(g.items()) + list(sg.items())})
    guards["(4) the E4 of 2^3P rule S5's helium_inputs gives is W3's D1P E4 as EP1 recorded it"] = (
        vals["E4"] == w3 and (dry or json.loads((HERE / "ep1_value.json").read_text())["w3_D1P_E4"]
                              == {"value": w3[0], "u": w3[1]}))
    q10 = vals["Q10"]
    b = -mp.mpf(q10[0]) / mp.pi
    guards[f"(7) {ST}: B is rule S6's stored B"] = rel_close(b, sv["s6"]["values"][ST]["B"])
    p0 = dict(vals)
    p0["Q57"] = qp2
    p0["S_spin"] = spin21
    p0["S_HR"] = shr_used
    per0, a0, _, _, budget0 = evaluate_state(terms, total, p0, const)
    guards["(4) rule S21's stored 2^3P values are reproduced with W3's E4, SP7's S_HR, S21's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, s21v))
    new = dict(p0)
    new["E4"] = e4_new
    guards["(5) only E4 changes from the inputs of (4)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["E4"]
    per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
    de = mp.mpf(e4_new[0]) - mp.mpf(w3[0])
    lin, deriv = True, {}
    for name, expr in list(terms.items()) + [("total", total)]:
        v_new = per[name]["value"] if name != "total" else aT
        v_old = per0[name]["value"] if name != "total" else a0
        _, _, _, bud = s5.evaluate(expr, p0, const)
        dd = mp.mpf(bud["E4"]["dE_dx"]) if "E4" in bud else mp.mpf(0)
        deriv[name] = float(dd)
        lin = lin and rel_close(v_new, v_old + dd * de)
    same = all(per[t]["value"] == per0[t]["value"] and per[t]["u_num"] == per0[t]["u_num"] for t in ("E_rad2", "E_rad3"))
    guards["(6) each change is the derivative times the change of E4; E_rad2 and E_rad3 exactly (4)'s"] = lin and same
    u_sum = sum(p["u_num"] for p in per.values())
    guards["(8) joint u_num <= sum of the four u_num"] = u_joint <= u_sum * (1 + 1e-12)
    ok = all(bool(v) for v in guards.values())
    mhz = const["unit_MHz"]
    rec = {
        "E4": {NEW: {"value": e4_new[0], "u": e4_new[1]},
               CURRENT: {"value": w3[0], "u": w3[1]},
               RA_KEY: ra,
               "change": e4_new[0] - w3[0], "change_u": e4_new[1] - w3[1],
               "dE_dE4": deriv,
               "E4_part_of_u_num_A_T": {"used": budget["E4"]["contribution"],
                                        "replaced": budget0["E4"]["contribution"]}},
        "S_spin": {SPIN_KEY: {"value": spin21[0], "u": spin21[1], "parts": s15.as_parts(parts21)}},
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
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": s21v["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": "S21",
    }
    lines = list(head)
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        x = rec["E4"]
        lines.append(f"{ST} E4: {x[NEW]['value']:.12f} (u {x[NEW]['u']:.3e}; rule EP1), replacing "
                     f"{x[CURRENT]['value']:.12f} (u {x[CURRENT]['u']:.3e}; W3's rule D1P); change {x['change']:+.6e} "
                     f"(u {x['change_u']:+.3e})")
        lines.append(f"  RA (EP1's reading, reported as its use clause asks; not a guard): {ra['RA']} (as stored: "
                     f"{ra['RA_stored']}); EP1 - W3 = {ra['EP1_minus_W3']:+.3e} against u(EP1) + u(W3) = "
                     f"{ra['u_EP1_plus_u_W3']:.3e}; u(EP1) < u(W3) (EP1's use clause, guard 1): "
                     f"{ra['u_EP1_below_u_W3']}")
        lines.append("  dE/dE4: " + ", ".join(f"{k} {v:.12f}" for k, v in x["dE_dE4"].items()))
        lines.append(f"  E4's part of the joint u_num of A_T: {x['E4_part_of_u_num_A_T']['used']:.3e} (was "
                     f"{x['E4_part_of_u_num_A_T']['replaced']:.3e})")
        s = rec["S_spin"][SPIN_KEY]
        lines.append(f"{ST} S_spin (rule S21's, unchanged): {s['value']:.12f} (u {s['u']:.3e}); S_HR (rule SP7's): "
                     f"{shr_used[0]:.9f} (u {shr_used[1]:.3e}); Q57 (rule QP2's): {qp2[0]} (u {qp2[1]:.3e})")
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S21); change {t['change']}")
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
        out = {"rule": "S22",
               "label": "estimates; rule S21 for 2^3P with E4 from rule EP1 in place of W3's rule D1P input; "
                        "h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s22_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s22_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
