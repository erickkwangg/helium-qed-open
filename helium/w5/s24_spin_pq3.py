#!/usr/bin/env python3
"""W5 task step 5, part 20: rule S23 re-applied for 2^3P with one input changed, the 3F^o (Q_D) spin row of S_spin
from rule PQ3 in place of rule PQ2's. Rule S24 (below) was pushed in this file before any value of S24 existed.
Rule PQ3's value (W5 run 91) did exist.

    python helium/w5/s24_spin_pq3.py              # applies rule S24 once: writes s24_values.json and s24_values_output.txt
    python helium/w5/s24_spin_pq3.py --dry-run    # the same code with a made-up PQ3 row (machinery only; no file)

Rule S24
--------
- What changes: for 2^3P only, the input S_spin (value and u), in one of its seven parts. Rule S23 took S_spin of
  2^3P as seven parts (s23_values.json, key "S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"), among them the 3F^o
  (Q_D) part from rule PQ2 (pq2_value.json: PT1's transformed sum with stage D12's u = T3(u_D), value row
  (Omega, Omega_F, order) = (10, 6, 8)), counted twice, as rules S21 to S23 all did. S24 takes that part, value and
  u, from rule PQ3 (pq3_value.json, W5 run 91: the same row code, split into parts by fo_split_p.py, value row
  (10, 8, 8)) in place of PQ2's, still counted twice. This is the use PQ3's docstring allows (pq3_fo_tail_p.py,
  pushed in c2abeee before any of its parts existed): "if PQ3 gives a value, a later rule, pushed before its values,
  may put PQ3's value and u in place of PQ2's 3F^o (Q_D) row in the 2^3P assembly (S_spin, still counted twice) if
  PQ3's u is below PQ2's (3.93e-6) or the test reads 'fails' (then PQ2's u is in question and PQ3's rests on larger
  rows), whatever RA reads; it must report RA and the test's verdict. Otherwise PQ2's row stays in use." PQ3 gave a
  value (all ten of its checks pass), and its file records its u as below PQ2's and its use as allowed. S24 tests
  that condition again from the stored numbers (guard 1) and adds no other (no widening). RA and the test's verdict
  are reported, each read from PQ3's file and formed again from the stored numbers, and they decide nothing beyond
  PQ3's own condition (a verdict 'fails' would allow the use even with a larger u; S24 adds nothing to that). The
  other six parts stay as S23 used them (PT10's 3P^o (Q_B) and 1P^o (Q_C) rows, PD1's 3D^o (Q_B) and 1D^o (Q_C)
  rows, PQ1's 3P^o (Q_D) row, PS2's 3D^o (Q_D) row), and u is still combined linearly, u(S_spin) = the sum of the
  four Q_B and Q_C rows' u + 2 x the sum of the three Q_D rows' u.
- Nothing else changes. 2^3P: E4 is rule EP1's, S_HR rule SP7's and Q57 rule QP2's, as rules S22 and S23 used them
  (S23's stored entries "S22 (rule EP1's E4)", "rule SP7 (as S14)" and "rule QP2 (as S10 to S14)"). Every other
  input, every expression, the form of u and the guards' arithmetic are those of rules S5, S6 and S7, used by
  importing their code unchanged (s5_vp_rad.helium_inputs, s5_vp_rad.evaluate, s6_se.spin_input,
  s7_total.expressions), with rule S8's and rule S10's helpers, rule S11's spin_sum, rule S15's as_parts, rule S21's
  pq2_input, rule S22's ep1_input and spin_parts_s21, and rule S23's pd1_input and replace_rows (S23's parts rebuilt
  from the committed rule files by the functions of rules S11 and S15 to S23), as rule S23 did. 2^3S is not
  touched: its values stay rule S13's, and S24 writes none for it. He+(1s) has no input that changes; S24 copies its
  exact values from s7_values.json, as S13 to S23 did.
- Values for 2^3P (units alpha^7 m): E_SE = A + B h2 (rule S6's expression; S_spin enters with coefficient 1) and
  the total E_rad = A_T + B h2 (rule S7's). E_VP, E_rad2 and E_rad3 (rule S5's) do not contain S_spin, so they come
  out as rule S23's (and S22's), exactly. h2 (E_2's coefficient) stays a symbol; no value of it is used here, ours
  or the paper's (NOTES 21g).
- u (estimates; PREREGISTRATION.md section 2, combined linearly), as rules S5 to S23: u_num of each term from the
  exact partial derivatives times the inputs' u; the total's joint u_num; u(B) = u(Q10)/pi; u_B50 listed apart.
- Guards (any failure: no value is written; a failure of guard (1) stops the rule before any evaluation):
  (1) pq3_value.json is rule PQ3's: its row is "3Fo (Q_D)"; its ten checks (0) to (9) are exactly those and all
      pass; its value and u are finite, u > 0, and equal to its candidate value and u; its record of PQ2's row
      ("pq2_value", "pq2_u") is pq2_value.json's value and u exactly, and PQ2's file passes rule S21's guard (1);
      its RA is formed ('consistent' or 'inconsistent') and equals RA formed again from those four numbers
      (|PQ3 - PQ2| <= u(PQ3) + u(PQ2): 'consistent'), and its "minus_pq2" is PQ3 - PQ2 exactly; its test's verdict
      is formed ('holds' or 'fails') and equals the verdict formed again from its stored steps, its stored limit
      of the power law through Omega_F = 6, 7, 8 and PQ2's value and u (PQ3's T1: D7 and D8 have D6's sign and
      |D8| < |D7| < |D6|; T2: that limit exists and |limit - PQ2| <= u(PQ2); 'holds' if both, else 'fails'), with
      T1 and T2 as stored; and PQ3's use clause is met: u(PQ3) < u(PQ2) or the verdict is 'fails', formed again
      from those numbers, PQ3's own record of it ("use_allowed") is True and its "u_below_pq2" is u(PQ3) < u(PQ2).
      (The first parts test that the file is what PQ3 wrote; the last is PQ3's condition for this use. No
      condition is set on what RA reads.)
  (2) s5_values.json to s23_values.json passed all their guards; S23's file is rule S23's and holds 2^3P values;
      qp2_value.json is rule QP2's with all its checks passing (read by rule S10's helper) and is S23's stored Q57;
      ep1_value.json passes rule S22's guard (1), and its value and u are S23's stored E4; the rule files that
      S23's S_spin was built from pass the guards S23 applied to them (S22's spin_parts_s21: PT1's, PS7's, PT10's,
      PQ1's, PS6's and PQ2's; S23's pd1_input: PD1's, whose two rows are the stored ones); the S_HR of 2^3P that
      S23 stored as used ("rule SP7 (as S14)") is sp7_value.json's value and u, exactly, and S14 stored it as not
      widened; PS2's file passes rule S6's checks (s6_se.spin_input's guards);
  (3) the split: S22's spin_parts_s21 on the committed rule files, then S23's replace_rows with PD1's stored rows,
      give S23's stored parts and S_spin of 2^3P (value and u) exactly; among those parts exactly one is "3Fo
      (Q_D)", rule PQ2, factor 2, with PQ2's stored value and u; S24's parts equal S23's but in that one, which is
      PQ3's value and u with factor 2, rule PQ3, in the same order;
  (4) with S23's inputs (EP1's E4, SP7's S_HR, S23's S_spin and QP2's Q57) the code reproduces rule S23's stored
      2^3P values (E_VP, E_rad2, E_rad3, A, A_T) to 1e-12 relative;
  (5) the inputs differ from those of (4) in S_spin only;
  (6) S_spin enters E_SE and the total with coefficient exactly 1 and no other term (in SymPy), so every term and
      the total are linear in it; each value changes from the one reproduced in (4) by its derivative times
      (S24's S_spin - S23's S_spin), to 1e-12 relative; and E_VP, E_rad2 and E_rad3, value and u_num, are exactly
      those reproduced in (4);
  (7) h2 enters only through E_SE, and B is rule S6's stored B to 1e-12 relative;
  (8) the joint u_num of the total is not larger than the sum of the four terms' u_num.
- Reported, as PQ3's use clause asks (no part of a value, u or guard beyond guard 1): RA, with PQ3 - PQ2 against
  u(PQ3) + u(PQ2), and the test's verdict with T1, T2 and the limit through Omega_F = 6, 7, 8. Also reported:
  u(PQ3) < u(PQ2) (part of guard 1).
- Output: s24_values.json and s24_values_output.txt: the parts of S_spin (each row, its rule, factor, value and u)
  for S24 and for S23, S_spin as used and as replaced and the change; RA and the verdict; E4, S_HR and Q57 as used
  (S23's); the 2^3P values with u, the values they replace (rule S23's) and the changes, the kHz values (rule S5's
  constants), the largest parts of u; 2^3S marked unchanged; He+ as stored.
- Use: from S24's push on, S24's values of E_SE and the total of 2^3P replace rule S23's wherever W5 compares them;
  2^3P's E_VP stays rule S22's (neither S23 nor S24 changes it; guard 6). The per-term table (table_w5.py) needs a
  change for that; it is not made in this file. The same change lets the table's section 2 list PQ3's 3F^o (Q_D)
  row of 2^3P in place of PQ2's, with PQ2's row kept on record, and compare it, as PQ2's, with the printed value
  (the table's entry for this row has no M3 comparison, as for every Q_D row); no script has compared PQ3's value
  with Table 3 before, so the table is the first to. The rows of S5 to S23 stay on record. The comparison of E_SE
  and the totals with PYP21 Table 5 still waits for the owner's decision on E_2. If S24 gives no value, the table
  keeps rule S23's.
What I knew when I wrote this rule: rule PQ3's value and u (3F^o (Q_D) -0.000493215007, u 2.36e-6), its RA
('consistent': PQ3 - PQ2 = -1.28e-6 against u(PQ3) + u(PQ2) = 6.29e-6), its test's verdict ('holds': T1 and T2; the
limit through Omega_F = 6, 7, 8 lies 3.62e-6 below PQ2's value, 0.92 of PQ2's u), its record that its u is below
PQ2's and its use allowed; PQ2's row (-0.000491933696, u 3.93e-6); rule S23's values (S_spin of 2^3P -0.080188785,
u 1.062e-4; E_SE -359.259952 + B h2, u 5.01e-4; E_VP -34.383876, S22's; the total -462.527168 + B h2, joint u
4.993e-4, 0.0680 kHz); and NOTES 100d's arithmetic of S24's effect (S_spin of 2^3P and the 2^3P total move by
2 x (PQ3 - PQ2) = -2.56e-6 alpha^7 m, -0.00035 kHz; S_spin's u falls by 2 x (u(PQ2) - u(PQ3)) = 3.1e-6, from
1.062e-4 to about 1.031e-4; the total's joint u falls to about 4.962e-4, about 0.0676 kHz, as S_spin enters with
coefficient 1). So S24's change of each value is known in advance as arithmetic on committed numbers; the rule fixes
which input changes and nothing else. Before this push, in this run, I read the lines of the per-term table's
output (table_w5_output.txt) that a search for verdict words other than 'agree' found (the E_VP and E_rad2 rows,
S_HR and the Q_B and Q_C rows, and the list of rows whose verdict is not 'agree'); the 3F^o (Q_D) row's lines were
not among them. From that list I know that PQ2's 3F^o (Q_D) row, in use, is not among the rows that disagree with
the printed value; I did not read its line, the printed 3F^o (Q_D) row of Table 3 or any earlier comparison with it
(compare_ps2_output.txt), so I made no comparison of PQ3's row with Table 3.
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
import s21_spin_pq2 as s21  # noqa: E402  (rule S21: PQ2's row and its guard (1))
import s22_e4_ep1 as s22  # noqa: E402  (rule S22: EP1's E4 and its guard (1), S21's parts rebuilt from the rule files)
import s23_spin_pd1 as s23  # noqa: E402  (rule S23: PD1's rows and its guard (1), replace_rows with PD1's rows)
from s8_q57p import evaluate_state, rel_close  # noqa: E402  (rule S8's helpers, unchanged)
from s10_q57p2 import reproduces, stored_q57  # noqa: E402  (rule S10's helpers, unchanged)

mp.mp.dps = 40
ST = "2^3P"
TERMS = s7.TERMS
ROW = "3Fo (Q_D)"  # the part of S_spin that S24 replaces (S11's label)
NEW = "S24 (rule PQ3's 3Fo (Q_D) row)"
CURRENT = s23.NEW  # "S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)", the key of the S_spin rule S23 used
E4_KEY = s23.E4_KEY  # "S22 (rule EP1's E4)", the E4 of 2^3P as rules S22 and S23 stored it
SP7_KEY = s23.SP7_KEY  # "rule SP7 (as S14)", the S_HR of 2^3P as rules S15 to S23 stored it
QP2_KEY = s23.QP2_KEY  # "rule QP2 (as S10 to S14)", the Q57 of 2^3P as rules S15 to S23 stored it
DRY = (-0.00061, 2.0e-6)  # made up, far from any real value (u below PQ2's, so the use clause holds in the dry run)
PQ3_CHECKS = ("(0) known files, parts", "(1) norm", "(2) check A", "(3) check B", "(4) check C", "(5) check D",
              "(6) check E", "(7) negative, rho < 1", "(8) helps, noise small", "(9) below the plain bound")
STORED = s23.STORED + ("s23",)
RA_KEY = "RA (PQ3's reading, reported as its use clause asks; not a guard)"
TEST_KEY = "the test of PQ2's tail (PQ3's verdict, reported as its use clause asks)"


def ra_of(value, u, pq2_value, pq2_u):
    """PQ3's reading RA formed again: 'consistent' if |PQ3 - PQ2| <= u(PQ3) + u(PQ2), else 'inconsistent'."""
    return "consistent" if abs(value - pq2_value) <= u + pq2_u else "inconsistent"


def ra_record(value, u, pq2_value, pq2_u, stored_ra):
    return {"RA": ra_of(value, u, pq2_value, pq2_u), "RA_stored": stored_ra, "PQ3_minus_PQ2": value - pq2_value,
            "u_PQ3_plus_u_PQ2": u + pq2_u, "u_PQ3_below_u_PQ2": u < pq2_u}


def verdict_of(steps, limit, pq2_value, pq2_u):
    """PQ3's test formed again from its stored steps D6, D7, D8 and the limit of its law through Omega_F = 6, 7, 8:
    (T1, T2, verdict). T1: D7 and D8 have D6's sign and |D8| < |D7| < |D6|; T2: the limit exists and lies within
    u(PQ2) of PQ2's value; 'holds' if both, else 'fails' (PQ3's 'not formed' is excluded by its checks, guard 1)."""
    d6, d7, d8 = steps
    t1 = bool(d7 * d6 > 0 and d8 * d6 > 0 and abs(d8) < abs(d7) < abs(d6))
    t2 = bool(limit is not None and abs(limit - pq2_value) <= pq2_u)
    return t1, t2, ("holds" if t1 and t2 else "fails")


def use_of(u, pq2_u, verdict):
    """PQ3's use clause formed again: u(PQ3) < u(PQ2), or the test reads 'fails'."""
    return bool(u < pq2_u or verdict == "fails")


def pq2_row():
    """(value, u) of PQ2's 3F^o (Q_D) row as pq2_value.json stores it."""
    d = json.loads((HERE / "pq2_value.json").read_text())
    return float(d["result"]["value"]), float(d["result"]["u"])


def pq3_input(dry_run=False):
    """((value, u), RA record, test record) of the 3F^o (Q_D) row of 2^3P by rule PQ3, and guard (1)'s parts; None
    if guard (1) fails."""
    pv, pu = pq2_row()
    if dry_run:
        t = {"verdict": None, "T1": None, "T2": None, "limit_678": None, "use": use_of(DRY[1], pu, None)}
        return (DRY, ra_record(DRY[0], DRY[1], pv, pu, None), t), {"(1) PQ3 row (made up: dry run)": True}
    g = {}
    d = json.loads((HERE / "pq3_value.json").read_text())
    c = d.get("checks", {})
    g["(1) PQ3's file: rule PQ3, row 3Fo (Q_D), its ten checks (0) to (9) all pass"] = (
        d.get("rule") == "PQ3" and d.get("row") == ROW and isinstance(c, dict) and sorted(c) == sorted(PQ3_CHECKS)
        and all(isinstance(c[k], list) and len(c[k]) == 2 and c[k][0] is True for k in PQ3_CHECKS))
    r = d.get("result", {}) if isinstance(d.get("result"), dict) else {}
    v, u = r.get("value"), r.get("u")
    good = (isinstance(v, float) and isinstance(u, float) and math.isfinite(v) and math.isfinite(u) and u > 0
            and r.get("candidate_value") == v and r.get("candidate_u") == u)
    g["(1) PQ3's value and u: finite, u > 0, its candidate value and u"] = bool(good)
    pq2_got, g21 = s21.pq2_input()
    chain = (pq2_got is not None and all(g21.values()) and pq2_got[0] == (pv, pu)
             and r.get("pq2_value") == pv and r.get("pq2_u") == pu)
    g["(1) PQ3's record of PQ2's 3Fo (Q_D) row is pq2_value.json's, exactly, and PQ2's file passes rule S21's "
      "guard (1)"] = bool(chain)
    ra = ra_record(v, u, pv, pu, r.get("RA")) if good and chain else None
    g["(1) PQ3's RA is formed and equals RA formed again from the stored values; minus_pq2 is PQ3 - PQ2"] = (
        ra is not None and r.get("RA") in ("consistent", "inconsistent") and ra["RA"] == r.get("RA")
        and r.get("minus_pq2") == v - pv)
    st = r.get("steps", {}) if isinstance(r.get("steps"), dict) else {}
    law = r.get("law_678", {}) if isinstance(r.get("law_678"), dict) else {}
    steps = tuple(st.get(k) for k in ("6", "7", "8"))
    lim = law.get("limit")
    t = None
    if all(isinstance(x, float) and math.isfinite(x) for x in steps) and (lim is None or isinstance(lim, float)):
        t1, t2, verdict = verdict_of(steps, lim, pv, pu)
        t = {"verdict": r.get("test"), "verdict_formed_again": verdict, "T1": t1, "T2": t2, "limit_678": lim,
             "limit_minus_PQ2": None if lim is None else lim - pv, "u_PQ2": pu}
    g["(1) PQ3's test is formed ('holds' or 'fails') and equals the verdict formed again from its stored steps and "
      "limit, with T1 and T2 as stored"] = (
        t is not None and r.get("test") in ("holds", "fails") and t["verdict_formed_again"] == r.get("test")
        and r.get("T1") is t["T1"] and r.get("T2") is t["T2"])
    use = ra is not None and t is not None and use_of(u, pu, r.get("test"))
    if t is not None:
        t["use"] = use
    g["(1) PQ3's use clause is met: u(PQ3) < u(PQ2) or the test 'fails', formed again; its use_allowed is True and "
      "its u_below_pq2 is u(PQ3) < u(PQ2)"] = (
        bool(use) and r.get("use_allowed") is True and r.get("u_below_pq2") is (u < pu))
    ok = all(g.values())
    return (((float(v), float(u)), ra, t) if ok else None), g


def replace_row(parts, row):
    """S23's parts of S_spin with the 3F^o (Q_D) part replaced by row = (value, u) from rule PQ3, still counted
    twice."""
    return [(r, "PQ3", 2, row[0], row[1]) if r == ROW else (r, ru, f, x, y) for r, ru, f, x, y in parts]


def spin_parts_s23():
    """S23's parts of S_spin of 2^3P rebuilt from the committed rule files (S22's spin_parts_s21, then S23's
    replace_rows with PD1's rows), with the guard parts of (2) for the rule files the rebuild reads."""
    parts22, g = s22.spin_parts_s21()
    got, g23 = s23.pd1_input()
    pd1 = json.loads((HERE / "pd1_value.json").read_text())
    pd1_stored = {lb: (float(pd1["result"][lb]["value"]), float(pd1["result"][lb]["u"])) for lb in ("3Do", "1Do")}
    g["(2) PD1's file passes rule S23's guard (1), and its rows are the stored ones"] = (
        got is not None and all(g23.values()) and got[0] == pd1_stored)
    return s23.replace_rows(parts22, pd1_stored), g


def stored():
    return {k: json.loads((HERE / f"{k}_values.json").read_text()) for k in STORED}


def from_record(parts):
    return [(p["row"], p["rule"], p["factor"], p["value"], p["u"]) for p in parts]


def main(argv):
    dry = "--dry-run" in argv
    guards = {}
    got, g1 = pq3_input(dry)
    guards.update(g1)
    head = ["W5 task step 5, part 20 (rule S24, s24_spin_pq3.py): rule S23 for 2^3P with the 3F^o (Q_D) spin row from",
            "rule PQ3 (counted twice, as PQ2's)",
            "Units alpha^7 m. Estimates; E_SE = A + B h2 and E_rad = A_T + B h2 with h2 a symbol (no value used, NOTES 21g)."]
    if dry:
        head.append("DRY RUN: a made-up PQ3 row; a test of the machinery; no value of rule S24.")
    if got is None:
        text = "\n".join(head + ["Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()),
                                 "All guards pass: False", "No value (guard (1) failed; nothing evaluated)."])
        print(text)
        return 1
    row, ra, test = got
    pq2 = pq2_row()
    const = s5.constants()
    terms, B, _ = s7.expressions()
    total = sp.expand(sum(terms.values()))
    sym = s5.q_symbol("S_spin")
    sv = stored()
    guards["(2) S5 to S23 passed all their guards"] = all(sv[k]["all_guards_pass"] is True for k in sv)
    s23v = sv["s23"]["values"][ST]
    guards["(2) S23's file is rule S23's and holds 2^3P values"] = sv["s23"]["rule"] == "S23" and isinstance(s23v, dict)
    qp2 = stored_q57("qp2", "QP2")
    guards["(2) QP2's checks pass and its value and u are S23's stored Q57"] = (
        s23v["Q57"][QP2_KEY] == {"value": qp2[0], "u": qp2[1]})
    e4_rec = s23v["E4"][E4_KEY]
    e4_used = (float(e4_rec["value"]), float(e4_rec["u"]))
    e4_got, ge = s22.ep1_input()
    guards["(2) EP1's file passes rule S22's guard (1), and its value and u are S23's stored E4"] = (
        e4_got is not None and all(ge.values()) and e4_got[0] == e4_used)
    parts23, gs = spin_parts_s23()
    guards.update(gs)
    sp7 = json.loads((HERE / "sp7_value.json").read_text())
    shr23 = s23v["S_HR"][SP7_KEY]
    guards["(2) the S_HR of 2^3P S23 used is SP7's stored value and u, which S14 stored as not widened"] = (
        shr23 == {"value": sp7["value"], "u": sp7["u"]}
        and sv["s14"]["values"][ST]["S_HR"]["use rule"]["widened"] is False)
    shr_used = (float(shr23["value"]), float(shr23["u"]))
    spin23 = s11.spin_sum(parts23)
    st23 = s23v["S_spin"][CURRENT]
    hit = [p for p in parts23 if p[0] == ROW]
    parts24 = replace_row(parts23, row)
    guards["(3) S23's stored parts and S_spin are reproduced; one 3Fo (Q_D) part, PQ2's x2; only it changes"] = (
        from_record(st23["parts"]) == parts23 and spin23[0] == st23["value"] and spin23[1] == st23["u"]
        and hit == [(ROW, "PQ2", 2, pq2[0], pq2[1])]
        and [p for p in parts24 if p[0] != ROW] == [p for p in parts23 if p[0] != ROW]
        and [p for p in parts24 if p[0] == ROW] == [(ROW, "PQ3", 2, row[0], row[1])]
        and [p[0] for p in parts24] == [p[0] for p in parts23])
    spin24 = s11.spin_sum(parts24)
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
    p0["S_spin"] = spin23
    p0["S_HR"] = shr_used
    per0, a0, _, _, _ = evaluate_state(terms, total, p0, const)
    guards["(4) rule S23's stored 2^3P values are reproduced with EP1's E4, SP7's S_HR, S23's S_spin and QP2's Q57"] = (
        reproduces(per0, a0, s23v))
    new = dict(p0)
    new["S_spin"] = spin24
    guards["(5) only S_spin changes from the inputs of (4)"] = sorted(k for k in p0 if new[k] != p0[k]) == ["S_spin"]
    per, aT, u_joint, ub_T, budget = evaluate_state(terms, total, new, const)
    ds = mp.mpf(spin24[0]) - mp.mpf(spin23[0])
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
        "S_spin": {NEW: {"value": spin24[0], "u": spin24[1], "parts": s15.as_parts(parts24)},
                   CURRENT: {"value": spin23[0], "u": spin23[1], "parts": s15.as_parts(parts23)},
                   "rule PQ3 as stored (the 3Fo (Q_D) row, counted twice)": {"value": row[0], "u": row[1]},
                   "replaced 3Fo (Q_D) row (rule PQ2)": {"value": pq2[0], "u": pq2[1]},
                   RA_KEY: ra, TEST_KEY: test,
                   "change": spin24[0] - spin23[0], "change_u": spin24[1] - spin23[1],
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
                  "replaces_A_T": mp.nstr(a0, 15), "replaces_u_num_joint": s23v["total"]["u_num_A_T_joint"],
                  "A_T_kHz": mp.nstr(aT * mhz * 1000, 10), "u_num_A_T_kHz": f"{u_joint * float(mhz) * 1000:.3e}",
                  "change_kHz": mp.nstr((aT - a0) * mhz * 1000, 6)},
        "largest_u_parts_of_A_T": {k: v["contribution"] for k, v in
                                   sorted(budget.items(), key=lambda kv: -kv[1]["contribution"])[:5]},
        "replaces_rule": "S23",
    }
    lines = list(head)
    lines.append("Guards: " + "; ".join(f"{k}: {'pass' if v else 'FAIL'}" for k, v in guards.items()))
    lines.append(f"All guards pass: {ok}")
    if ok:
        s = rec["S_spin"]
        lines.append(f"{ST} S_spin, the parts (row, rule, factor, value, u): rule S24 | rule S23")
        for a, c in zip(s[NEW]["parts"], s[CURRENT]["parts"]):
            lines.append(f"  {a['row']:<11} {a['rule']} x{a['factor']}: {a['value']:.12f} (u {a['u']:.2e}) | "
                         f"{c['rule']} x{c['factor']}: {c['value']:.12f} (u {c['u']:.2e})")
        lines.append(f"{ST} S_spin: {s[NEW]['value']:.12f} (u {s[NEW]['u']:.3e}), replacing "
                     f"{s[CURRENT]['value']:.12f} (u {s[CURRENT]['u']:.3e}); change {s['change']:+.6e} "
                     f"(u {s['change_u']:+.3e})")
        lines.append(f"  RA (PQ3's reading, reported as its use clause asks; not a guard): {ra['RA']} (as stored: "
                     f"{ra['RA_stored']}); PQ3 - PQ2 = {ra['PQ3_minus_PQ2']:+.3e} against u(PQ3) + u(PQ2) = "
                     f"{ra['u_PQ3_plus_u_PQ2']:.3e}; u(PQ3) < u(PQ2): {ra['u_PQ3_below_u_PQ2']}")
        if dry:
            lines.append("  The test of PQ2's tail: none (dry run); PQ3's use clause (guard 1), formed again: "
                         f"{test['use']}")
        else:
            lm = test["limit_minus_PQ2"]
            lines.append(f"  The test of PQ2's tail (PQ3's verdict, reported as its use clause asks): {test['verdict']} "
                         f"(formed again: {test['verdict_formed_again']}; T1 {test['T1']}, T2 {test['T2']}: the limit "
                         f"through Omega_F = 6, 7, 8 minus PQ2 = {'none' if lm is None else format(lm, '+.3e')} "
                         f"against u(PQ2) = {test['u_PQ2']:.3e}); PQ3's use clause (guard 1), formed again: "
                         f"{test['use']}")
        lines.append("  dE/dS_spin: " + ", ".join(f"{k} {v:.12f}" for k, v in s["dE_dS_spin"].items()))
        lines.append(f"{ST} E4 (rule EP1's, as S22 and S23): {e4_used[0]:.12f} (u {e4_used[1]:.3e}); S_HR (rule SP7's): "
                     f"{shr_used[0]:.9f} (u {shr_used[1]:.3e}); Q57 (rule QP2's): {qp2[0]} (u {qp2[1]:.3e})")
        for k in TERMS:
            t = rec["terms"][k]
            lines.append(f"{ST} {k}: {t['value']} (u {t['u_num']}); was {t['replaces']} (u {t['replaces_u_num']}; "
                         f"rule S23); change {t['change']}")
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
        out = {"rule": "S24",
               "label": "estimates; rule S23 for 2^3P with the 3Fo (Q_D) spin row from rule PQ3 (counted twice); "
                        "h2 a symbol",
               "guards": {k: bool(v) for k, v in guards.items()}, "all_guards_pass": ok,
               "values": {ST: rec, "2^3S": "unchanged: rule S13 (s13_values.json)",
                          "He+(1S)": sv["s7"]["values"]["He+(1S)"]}}
        (HERE / "s24_values.json").write_text(json.dumps(out, indent=1) + "\n")
        (HERE / "s24_values_output.txt").write_text(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
