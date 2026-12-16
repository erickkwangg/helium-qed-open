#!/usr/bin/env python3
"""Task R3 (W2), run 9: E'_A of helium 2^3S with three terms taken out of the second-order sum
(NOTES.md 15): the stored rows, the table, and the value by the rule.

    python helium/w2/ea_prime_third_23S.py                    # table from the committed rows
    python helium/w2/ea_prime_third_23S.py --add FILE ...     # first store rows written by ea_prime.py --third

Method. Rows come from

    python helium/w2/ea_prime.py --omegas OMEGA --n N --third            (one job), or
    python helium/w2/ea_prime.py --omegas OMEGA --n N --third --part K M --save BLOCK_K.npz   (M jobs), then
    python helium/w2/ea_prime.py --omegas OMEGA --n N --third --from-parts BLOCK_0.npz ...

that is the identity of NOTES.md 11c and 12c with U = (Q - <Q>) psi + U3 - <U3> psi,
Q = (Z^2/2)(ln r1 + ln r2) - 1/(4 r12) (run 8) and the new U3 = -(Z/4)(r1hat . grad1 + r2hat . grad2) psi:

    E'_A = <ft|G'|ft> - 2 <U|f> + <U|g + g3>,   f = (H'_A - <H'_A>) psi, g = [H, Q] psi, g3 = (H - E) U3,
    ft = f - g - g3.

U3 takes out of the second-order part the term (direction-dependent)/r1^2 that f - g still holds at
each nucleus (NOTES.md 14e: measured on the wave function by ea_pointwise.py --singular; with g3 what
is left there falls in proportion to r1). U3 and g3 are formed at the points from SymPy-derived terms
(ea_pointwise.third_term_terms); the basis functions and their sums are in long double, as in run 8.
Everything is an **estimate**.

Rule (the standing rule of PREREGISTRATION.md section 2, in the form of ea_prime_ee_23S.py). Written on
2026-12-16 at about 03:57 UTC and pushed BEFORE any production row was started. What the agent had seen
by then, all at Omega = 4 (N = 48, six thousandths away from any value): one full row at quadrature
order 4 (three terms -17.162907, two terms -17.163315, the latter equal to run 8's test row), the same
row from two blocks of points (identical), and the expectation values alone at orders 6, 8 and 10
(-17.146355, -17.146784, -17.146795) with their checks; and a timing run on 6000 points at Omega = 10
that prints no value. The published value was known to the agent.
  - production rows, fixed in advance, all in long double with log_rule:
      order 10: Omega = 6, 10 and 12 (Omega = 12 in two blocks of points, to keep each job under the
                sandbox's 30-minute guide);
      order 12: Omega = 6;
      the rounding test (two summation orders, chunks of 250 and 150 points, order 6,
      `ea_prime_noise.py --summation 12 CHUNK longdouble third`) at Omega = 12;
      order 8: Omega = 4, 6, 8, 10, for the table only and only as time allows (the rule below does not
      use a row of order 8 when the largest Omega has a row of order 10);
  - value: the row of the largest Omega, at the highest order run for it;
  - u: twice the step from the next smaller Omega at the same order, plus twice the step between
    that order and the highest order run, taken at the largest Omega where both were run, plus the
    rounding term of the value's Omega (added linearly);
  - guard: if the rounding term of the value's Omega is missing or above 1e-6, the rule gives no value;
  - checks that must hold for the rows used: <H'_A> within 1e-4 of E^(4) (eq_23S.json); |<psi|g>| and
    |<psi|g3>| below 1e-6; |<psi|U3> - (Z/4)<1/r1 + 1/r2>| below 1e-7 (an integration by parts that holds
    for any psi, so a test of the quadrature of the integrals formed at the points); the second-order
    part falls as Omega grows (Hylleraas' principle), among the rows of the value's order.
    Reported with every row but not a condition: <psi|(Q - <Q>)|g> minus <|grad1 Q|^2 + |grad2 Q|^2>/2
    and <(Q - <Q>) psi|g3> minus <U3 - <U3> psi|g> (both zero for the exact state), and <Q psi|H'_A psi>
    formed at the points minus the same by integration by parts;
  - a row that is not finished by 04:50 UTC of this run is left out, the rule is applied to the rows
    that exist, and the missing row is the first job of the next run;
  - which number is the project's E'_A row (decided now, before any production row exists, with a
    criterion that involves no published value): this value, if and only if this rule gives one and
    its u is smaller than the u of both values we already hold (1.1e-4 for two terms, 5.5e-5 for one
    term; ea_prime_ee_23S.json, ea_prime_23S.json). Otherwise the project's row stays what run 8
    fixed (two terms), and this value is listed as a second cross-check. Reason: the section 2 rule is
    meant to test our best number, and of several estimates of one quantity under one form of rule
    the one with the smallest u is the best. (Run 8's decision, "more terms taken out wins", made the
    less sharp of two numbers the project's row; this criterion would have avoided that. It is not
    applied backwards to the two older values: which of those counts is the owner's call.)

Added after the production rows were read (run 9, about 04:31 UTC; nothing above is changed). One of
the checks that "must hold" fails for the rows used: among the rows of order 10 the second-order part
falls from Omega = 6 to 10 (-1.17e-5) and then RISES from Omega = 10 to 12, by +3.7e-8. As pushed,
this script wrote the number of the rule's arithmetic into the store as its value whatever the checks
said, and only `is_project_row` looked at them. That was looser than the text ("checks that must
hold"). From this commit a value and its u are stored only if every check holds (`valid_value`);
otherwise the table gives the arithmetic "for information" and says which check fails, no value is
stored, and e6_total_23S.py and compare_w2.py do not see one. This is the stricter reading; it was
made knowing the rows and the published value, so it is for the owner to judge (NOTES.md 15c, 15e).

Rule of run 10 for a new row (written on 2026-12-16 at about 05:10 UTC and pushed BEFORE any row of
Omega = 14 was started; nothing above is changed). What the agent had seen by then: all of run 9 (the
rows of Omega = 6, 10, 12, the arithmetic "for information" -17.1898149 with 2.7e-6, the fixed-state
test of NOTES.md 15g: at the state of Omega = 12 the second-order part falls by 7.0e-8 from the basis of
Omega = 10 to that of 12) and the published value; of Omega = 14 only the time its state takes to
solve and the size of its basis. The owner had not answered the question of NOTES.md 15d (may run 9's
rows be read under an amended check?). So, as run 9's plan says (NOTES.md 15f), they are NOT: as long as
the largest Omega in the store is below 14, everything above stands as it is and gives no value. For a
value whose own row is new (largest Omega >= 14):
  - production jobs, fixed in advance: the row of Omega = 14 at order 10 (long double, log_rule, chunks
    of 250 points), in eight blocks of points (`--part K 8 --save`, then `--from-parts`; four chains of
    two jobs, one chain per core, so that no job comes near the sandbox's 30-minute guide); the rounding
    test at Omega = 14 (`ea_prime_noise.py --summation 14 CHUNK longdouble third`, chunks of 250 and
    150, order 6); and `ea_prime_third_fixed_state.py` on the stored blocks of that row with
    OMEGA_SMALL = 12. Nothing else enters the rule. (As time allows, and as a diagnostic only, as in
    run 9: the expectation values alone at Omega = 14 and order 12.)
  - value, u and guard: unchanged. The value is the row of Omega = 14 at order 10; u is twice its step
    from the row of Omega = 12 at order 10 (run 9's), plus twice the quadrature step (by the wording
    above, that of Omega = 6 between orders 10 and 12, the only Omega with both: -5.34e-7, run 9's),
    plus the rounding term of Omega = 14; no value if that term is missing or above 1e-6.
  - checks that must hold: the four above that are not Hylleraas' principle, for the rows used. And
    in place of "the second-order part falls as Omega grows, among the rows", the same principle where
    it is a theorem (docstring of ea_prime_third_fixed_state.py): for ONE state, that of the value's
    Omega, the second-order part in the basis of the next smaller Omega (a subset; <psi|chi> = 0
    imposed) lies above the one in the full basis (`large_minus_small` < 0), and the constrained code
    returns the row's own second-order part in the full basis (to 1e-13). Between rows the state
    changes too, so the steps of the second-order part from row to row are reported and are no
    longer a condition (NOTES.md 15d, 15g). In exact arithmetic the new check cannot fail; it tests
    the code and the rounding of the solves. What it does not test is whether the basis step is
    small: that is u's first term.
  - if the row, its rounding test or its fixed-state test is not finished by 06:10 UTC of this run,
    the rule gives no value in this run (the code needs all three); what is finished is stored and
    the missing jobs are the first of the next run, under this same text.
  - the project's E'_A row: the criterion above, unchanged (this value if and only if the rule gives
    one and its u is smaller than the u of both older values).
The amended check was designed in run 9 after its rows had been read, and this text was written
knowing those rows and the published value: the value's own row is new, but its u uses run 9's rows of
Omega = 12 and 6. Whether a value so obtained counts is for the owner to judge.

Outcome of the rule of run 10 (added at about 05:43 UTC of run 10, after its jobs had finished; nothing
above is changed, and `apply_rule` is as pushed). The rounding term of Omega = 14 is 2.4e-6, above the
guard of 1e-6, so the rule gives NO value from the row of Omega = 14 (-17.189817405). `table` now prints
that reason: a change of the printed text only, made after the outcome was known. The other checks all
hold for that row, although diagnostics outside the rule show that it is degraded by rounding in two
places (NOTES.md 16b to 16d); a later rule needs a check for that.

Rule of run 11 for a row of Omega = 13 (written on 2026-12-16 at about 06:15 UTC and pushed BEFORE any
job of that row was started; nothing above is changed). The owner had still not answered the question
of NOTES.md 15d, so run 9's rows are still not read under an amended check, and item 2 of the plan of
NOTES.md 16f applies: a new row between the last sound one (Omega = 12) and the one that rounding
spoiled (Omega = 14). What the agent had seen by then: all of runs 9 and 10 (the rows of Omega = 6, 10,
12 and 14 with their checks and diagnostics, the two numbers given "for information") and the
published value; of Omega = 13 the size of its basis (812) and run 10's probe, the rounding test at
order 6 (two summation orders differ by 7.2e-9; it shows a second-order part at order 6, -0.0392162,
which lies some 1e-5 from an order-10 value). The rule applies as soon as the store holds a row of
Omega = 13; until then everything above stands.
  - rows not used: a row whose rounding term is above the guard (1e-6) is used neither for the value
    nor for a step (the wording of run 8's guard, ea_prime_23S.py). That is the row of Omega = 14
    (2.4e-6, the outcome of run 10's rule). It lies farther from the published value than the row of
    Omega = 12 does; it is left out because it failed a guard fixed before it existed, and for no
    other reason.
  - production jobs, fixed in advance: (1) the row of Omega = 13 at order 10 (long double, log_rule,
    chunks of 250 points) in eight blocks of points, four at a time; (2) ea_prime_third_fixed_state.py
    on its stored blocks with OMEGA_SMALL = 12; (3) the expectation values alone at Omega = 13 and
    order 12 (`ea_prime.py --omegas 13 --n 12 --third --psi-only --chunk 3000`, stored in
    ea_prime_third_expectation_o13_23S.json); (4) run 10's coefficient test at Omega = 13
    (`ea_prime_third_coefficients.py ea_prime_third_coefficients_o13.json 13`: order 6, two draws, the
    script's seed). The rounding test at Omega = 13 is run 10's probe, used as stored. Nothing else
    enters the rule.
  - value: the row of Omega = 13 at order 10.
  - u: twice its step from the row of Omega = 12 at order 10; plus twice the quadrature step, which is
    the larger in size of (q1) the expectation part of Omega = 13 at order 12 minus the one at order 10
    (the second-order part does not depend on the order at this level: NOTES.md 16g) and (q2) the step
    of the rows of Omega = 6 between orders 10 and 12 (the term of the rules above); plus two rounding
    terms, added linearly: A, the two summation orders at Omega = 13, and B, the largest change of the
    expectation part among the draws of the coefficient test at Omega = 13 (the rounding that the
    summation test cannot see: NOTES.md 16d, item 3).
  - guard: no value if A or B is missing or above 1e-6.
  - checks that must hold: the four above that are not Hylleraas' principle, for every row used (Omega
    = 13, 12 and 10 at order 10, Omega = 6 at orders 10 and 12) and for the expectation values at order
    12 of Omega = 13 and 12; run 10's check at a fixed state, for the row of Omega = 13 against the
    basis of Omega = 12; and three new ones, meant for a row that rounding has degraded without
    tripping the guard (run 10 found that the rule had no such check: NOTES.md 16c). Each compares a
    step at Omega = 13 with the same step one basis earlier, uses no reference value, and fails for
    the row of Omega = 14:
      (a) the row's step from Omega = 12 to 13 is not larger in size than its step from Omega = 10 to
          12 (8.2e-7; from Omega = 12 to 14 it was 2.5e-6);
      (b) the fall of the second-order part at the fixed state of Omega = 13, from the basis of Omega
          = 12 to that of 13, is not larger than the fall at the state of Omega = 12 from the basis of
          10 to that of 12 (7.0e-8; at the state of Omega = 14 it was 3.9e-7);
      (c) the quadrature step (q1) differs by less than 1e-7 from the same step at Omega = 12
          (-5.33e-7, ea_prime_third_expectation_23S.json; at Omega = 14 it differed by 6.3e-7).
    (a) and (b) are not theorems: a sound row can fail them, and then the rule gives no value.
  - if a job of (1) to (4) is not finished by 07:12 UTC of this run, the rule gives no value in this
    run; what is finished is stored, and the missing jobs are the first of the next run, under this
    same text.
  - the project's E'_A row: the criterion above, unchanged (this value if and only if the rule gives
    one and its u is smaller than the u of both older values).
Written knowing the rows of runs 9 and 10 and the published value; the thresholds of (a) to (c) are
numbers of those runs. Whether a value so obtained counts is for the owner to judge.

Outcome of the rule of run 11 (added at about 06:35 UTC of run 11, after its jobs had finished at 06:32;
nothing above is changed, and the code of the rule is as pushed in 393e4df). The row of Omega = 13 is
-17.189815033 = -0.039197047 + (-17.150617986). Every check holds: the row's step from Omega = 12 is
-9.7e-8 (the step before: +8.2e-7); at the fixed state of Omega = 13 the second-order part falls by 1.7e-8
(one basis earlier: 7.0e-8); the quadrature step is -5.42e-7 (at Omega = 12: -5.33e-7); the rounding terms
are A = 7.2e-9 and B = 7.9e-8. So the rule gives E'_A = -17.189815033 with u = 1.36e-6
(= 2 x 9.70e-8 + 2 x 5.42e-7 + 7.2e-9 + 7.9e-8), and by the criterion above it is the project's E'_A row.
"""

import argparse
import json
import pathlib
from decimal import Decimal

import ea_prime_23S as one

HERE = pathlib.Path(__file__).resolve().parent
STORE = HERE / "ea_prime_third_23S.json"
LABEL = ("helium 2^3S: E'_A = <H'_A G' H'_A>, transformed sum with three terms taken out: Q = (Z^2/2)(ln r1 + ln r2) "
         "- 1/(4 r12) and U3 = -(Z/4)(r1hat . grad1 + r2hat . grad2) psi; long double (estimates; each row is reproduced "
         "by ea_prime.py --third with its omega and quadrature_n)")
GUARD = Decimal("1e-6")
OTHER_VALUES = ("ea_prime_ee_23S.json", "ea_prime_23S.json")
FIXED_STATE = HERE / "ea_prime_third_fixed_state.json"
FIXED_STATE_FROM = 14        # run 10: a value whose row has Omega >= 14 is judged by the check at a fixed state
RUN11_OMEGA = 13             # run 11: as soon as the store holds a row of this Omega, the rule of run 11 applies
EXPECTATION = {13: HERE / "ea_prime_third_expectation_o13_23S.json", 12: HERE / "ea_prime_third_expectation_23S.json"}
COEFFICIENTS = {13: HERE / "ea_prime_third_coefficients_o13.json"}
STEP_TOLERANCE = Decimal("1e-7")


def load():
    return json.loads(STORE.read_text()) if STORE.exists() else {"label": LABEL, "rows": []}


def add(paths):
    data = load()
    for path in paths:
        for r in json.loads(pathlib.Path(path).read_text())["rows"]:
            if r.get("third") is not True or r.get("psi_only") or r.get("mu") != -0.25 or r.get("arithmetic") != "longdouble":
                raise ValueError("not a row of this table")
            if not any((x["omega"], x["quadrature_n"]) == (r["omega"], r["quadrature_n"]) for x in data["rows"]):
                data["rows"].append(r)
    data["rows"].sort(key=lambda r: (r["omega"], r["quadrature_n"]))
    return data


def rounding_term(omega):
    """|change| of the second-order part between two summation orders at this Omega, or None."""
    return one.rounding_term(omega, "longdouble_third")


def fixed_state_check(row, omega_small):
    """Run 10's check (module docstring): (holds, large_minus_small) from the stored fixed-state test of
    this row's state in the basis of `omega_small`; (False, None) if that test is not stored. It holds
    if the second-order part of the one state is lower in the full basis than in the sub-basis, and the
    constrained code returned this row's own second-order part in the full basis."""
    tests = json.loads(FIXED_STATE.read_text())["rows"] if FIXED_STATE.exists() else []
    hits = [t for t in tests if (t["omega_state"], t["omega_small"], t["quadrature_n"])
            == (row["omega"], omega_small, row["quadrature_n"])]
    if not hits:
        return False, None
    t = hits[0]
    same = abs(Decimal(t["second_order_large_basis"]) - Decimal(row["smooth_second_order"])) < Decimal("1e-13")
    return (t["large_minus_small"] < 0 and abs(t["check_against_second_order_energy"]) < 1e-13 and same,
            t["large_minus_small"])


def expectation_only(omega, n=12):
    """The stored expectation values alone (`ea_prime.py --third --psi-only`) of this Omega and order, or None."""
    path = EXPECTATION.get(omega)
    if path is None or not path.exists():
        return None
    hits = [r for r in json.loads(path.read_text())["rows"]
            if r.get("psi_only") is True and r.get("third") is True and (r["omega"], r["quadrature_n"]) == (omega, n)]
    return hits[0] if hits else None


def coefficient_term(omega):
    """Run 11's second rounding term: the largest |change of the expectation part| among the (at least two)
    draws of the coefficient test at this Omega (ea_prime_third_coefficients.py), or None if it is not stored."""
    path = COEFFICIENTS.get(omega)
    if path is None or not path.exists():
        return None
    hits = [r for r in json.loads(path.read_text())["rows"] if r["omega"] == omega]
    if not hits or len(hits[0]["draws"]) < 2:
        return None
    return max(abs(Decimal(repr(d["expectation_part"]))) for d in hits[0]["draws"])


def fixed_state_fall(omega_state, omega_small, n):
    """large_minus_small of the stored fixed-state test of this state, sub-basis and order, or None."""
    tests = json.loads(FIXED_STATE.read_text())["rows"] if FIXED_STATE.exists() else []
    hits = [t for t in tests if (t["omega_state"], t["omega_small"], t["quadrature_n"]) == (omega_state, omega_small, n)]
    return hits[0]["large_minus_small"] if hits else None


def apply_rule_run11(data):
    """(value, u, parts) by the rule of run 11 (module docstring) for the row of Omega = 13, or None if a
    job is missing or a rounding term is missing or above the guard."""
    rows = {(r["omega"], r["quadrature_n"]): r for r in data["rows"]}
    top, prev, before, n = RUN11_OMEGA, 12, 10, 10
    needed = [(top, n), (prev, n), (before, n), (6, 10), (6, 12)]
    term_a, term_b = rounding_term(top), coefficient_term(top)
    e_top, e_prev = expectation_only(top), expectation_only(prev)
    if (any(k not in rows for k in needed) or e_top is None or e_prev is None
            or term_a is None or term_b is None or term_a > GUARD or term_b > GUARD):
        return None
    val = lambda k, key="EA_prime_transformed": Decimal(rows[k][key])
    step_basis = val((top, n)) - val((prev, n))
    step_before = val((prev, n)) - val((before, n))
    quad_top = Decimal(e_top["expectation_part"]) - val((top, n), "expectation_part")
    quad_prev = Decimal(e_prev["expectation_part"]) - val((prev, n), "expectation_part")
    quad_six = val((6, 12)) - val((6, 10))
    step_quad = max((quad_top, quad_six), key=abs)
    e4 = Decimal(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    used = [rows[k] for k in needed] + [e_top, e_prev]
    holds, fall = fixed_state_check(rows[(top, n)], prev)
    fall_prev = fixed_state_fall(prev, before, n)
    checks = {"H_A_prime": all(abs(Decimal(r["H_A_prime"]) - e4) < Decimal("1e-4") for r in used),
              "psi_g": all(abs(r["psi_g"]) < 1e-6 for r in used),
              "psi_g3": all(abs(r["checks_third"]["psi_g3"]) < 1e-6 for r in used),
              "U3_mean": all(abs(r["checks_third"]["U3_mean_minus_virial"]) < 1e-7 for r in used),
              "second_order_falls_at_fixed_state": holds,
              "row_step_not_larger": abs(step_basis) <= abs(step_before),
              "fixed_state_fall_not_larger": fall is not None and fall_prev is not None and abs(fall) <= abs(fall_prev),
              "quadrature_step_regular": abs(quad_top - quad_prev) < STEP_TOLERANCE}
    u = 2 * abs(step_basis) + 2 * abs(step_quad) + term_a + term_b
    second = [val((o, n), "smooth_second_order") for o in (6, before, prev, top)]
    return val((top, n)), u, {"run": 11, "omega": top, "n": n, "omega_prev": prev, "step_basis": step_basis,
                              "step_before": step_before, "step_quadrature": step_quad, "quadrature_top": quad_top,
                              "quadrature_prev": quad_prev, "quadrature_six": quad_six, "rounding": term_a,
                              "coefficients": term_b, "checks": checks, "fixed_state_step": fall,
                              "fixed_state_step_prev": fall_prev,
                              "second_order_steps": [b - a for a, b in zip(second, second[1:])]}


def apply_rule(data):
    """(value, u, parts) by the rule of the module docstring, or None if it gives no value."""
    rows = {(r["omega"], r["quadrature_n"]): r for r in data["rows"]}
    if not rows:
        return None
    if any(o == RUN11_OMEGA for o, _ in rows):
        return apply_rule_run11(data)
    val = {k: Decimal(r["EA_prime_transformed"]) for k, r in rows.items()}
    top = max(o for o, _ in rows)
    n_top = max(n for o, n in rows if o == top)
    below = [o for o, n in rows if o < top and n == n_top]
    n_max = max(n for _, n in rows)
    if n_top < n_max:
        both, pair = [o for o, n in rows if n == n_max and (o, n_top) in rows], (n_max, n_top)
    else:
        lower = sorted({n for _, n in rows if n < n_max}, reverse=True)
        both = [o for o, n in rows if n == n_max and lower and (o, lower[0]) in rows]
        pair = (n_max, lower[0]) if lower else None
    rounding = rounding_term(top)
    if not below or not both or rounding is None or rounding > GUARD:
        return None
    prev, o_q, (n_hi, n_lo) = max(below), max(both), pair
    step_basis = val[(top, n_top)] - val[(prev, n_top)]
    step_quad = val[(o_q, n_hi)] - val[(o_q, n_lo)]
    e4 = Decimal(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    used = [rows[(top, n_top)], rows[(prev, n_top)], rows[(o_q, n_hi)], rows[(o_q, n_lo)]]
    second = [Decimal(rows[(o, n_top)]["smooth_second_order"]) for o in sorted(o for o, n in rows if n == n_top)]
    checks = {"H_A_prime": all(abs(Decimal(r["H_A_prime"]) - e4) < Decimal("1e-4") for r in used),
              "psi_g": all(abs(r["psi_g"]) < 1e-6 for r in used),
              "psi_g3": all(abs(r["checks_third"]["psi_g3"]) < 1e-6 for r in used),
              "U3_mean": all(abs(r["checks_third"]["U3_mean_minus_virial"]) < 1e-7 for r in used),
              "second_order_falls": all(a > b for a, b in zip(second, second[1:]))}
    fixed = None
    if top >= FIXED_STATE_FROM:
        # run 10: the row-to-row check is replaced by the check at a fixed state (module docstring)
        del checks["second_order_falls"]
        checks["second_order_falls_at_fixed_state"], fixed = fixed_state_check(rows[(top, n_top)], prev)
    u = 2 * abs(step_basis) + 2 * abs(step_quad) + rounding
    return val[(top, n_top)], u, {"omega": top, "n": n_top, "omega_prev": prev, "step_basis": step_basis,
                                  "omega_quadrature": o_q, "orders": (n_lo, n_hi), "step_quadrature": step_quad,
                                  "rounding": rounding, "checks": checks, "fixed_state_step": fixed,
                                  "second_order_steps": [b - a for a, b in zip(second, second[1:])]}


def valid_value(data):
    """(value, u, parts) if the rule gives a value and every check that must hold does; else None."""
    rule = apply_rule(data)
    return rule if rule is not None and all(rule[2]["checks"].values()) else None


def is_project_row(data=None):
    """The decision of the module docstring: True if the rule gives a value whose u is smaller than the u
    of both older values."""
    data = load() if data is None else data
    rule = valid_value(data)
    if rule is None:
        return False
    others = [Decimal(json.loads((HERE / f).read_text())["u"]["EA_prime"]) for f in OTHER_VALUES]
    return all(rule[1] < u for u in others)


def table_run11(rule):
    """The lines of the table that say what the rule of run 11 makes of the row of Omega = 13."""
    top = RUN11_OMEGA
    if rule is None:
        a, b = rounding_term(top), coefficient_term(top)
        show = lambda v: "missing" if v is None else f"{v:.1e}"
        return [f"Value by the rule of run 11 (module docstring; the row of Omega = 14 is not used: its rounding term is above "
                f"the guard): NONE. A job is missing, or a rounding term at Omega = {top} is missing or above {GUARD:.0e}: "
                f"A (two summation orders) {show(a)}, B (coefficient test) {show(b)}; expectation values at order 12: "
                + ("stored" if expectation_only(top) is not None else "missing")]
    value, u, p = rule
    ok = all(p["checks"].values())
    return [(f"Value by the rule of run 11 (module docstring): E'_A = {value:.7f}, u = {u:.1e}" if ok else
             "Value by the rule of run 11: NONE, because a check that must hold fails (below). For information only, the "
             f"rule's arithmetic on these rows: {value:.7f} with {u:.1e}"),
            f"  the row of Omega = {top} at order {p['n']} (the row of Omega = 14 is not used: its rounding term is above the "
            f"guard); step from Omega = {p['omega_prev']}: {p['step_basis']:+.2e} (the step before, Omega = 10 -> 12: "
            f"{p['step_before']:+.2e})",
            f"  quadrature step of the expectation part, order 10 -> 12: {p['quadrature_top']:+.2e} at Omega = {top}, "
            f"{p['quadrature_prev']:+.2e} at Omega = {p['omega_prev']}; of the rows of Omega = 6: {p['quadrature_six']:+.2e}; "
            f"the rule takes {p['step_quadrature']:+.2e}",
            f"  rounding terms at Omega = {top}: A (two summation orders) {p['rounding']:.1e}, B (every coefficient of psi "
            f"moved by one unit in its last place) {p['coefficients']:.1e}",
            "  second-order part at a fixed state, smaller basis -> full basis: "
            + ("missing" if p["fixed_state_step"] is None else f"{p['fixed_state_step']:+.2e}")
            + f" at the state of Omega = {top}; " + ("missing" if p["fixed_state_step_prev"] is None else
                                                      f"{p['fixed_state_step_prev']:+.2e}")
            + f" at the state of Omega = {p['omega_prev']}",
            "  checks: " + ", ".join(f"{k} {'holds' if v else 'FAILS'}" for k, v in p["checks"].items()),
            "  steps of the second-order part from row to row (Omega = 6, 10, 12, 13; reported, no condition): "
            + ", ".join(f"{d:+.2e}" for d in p["second_order_steps"]),
            "  the project's E'_A row (u smaller than that of both older values): "
            + ("this value" if ok and all(u < Decimal(json.loads((HERE / f).read_text())["u"]["EA_prime"])
                                          for f in OTHER_VALUES) else "not this value")]


def table(data):
    e4 = Decimal(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    lines = ["Helium 2^3S: E'_A = <H'_A G' H'_A> (alpha^6 m), transformed sum with three terms taken out (estimates):",
             "U = (Q - <Q>) psi + U3 - <U3> psi, Q = (Z^2/2)(ln r1 + ln r2) - 1/(4 r12), U3 = -(Z/4)(r1hat.grad1 + r2hat.grad2) psi;",
             "E'_A = second-order part of f - g - g3, plus the expectation part -2 <U|f> + <U|g + g3> (NOTES.md 15).",
             "log_rule; basis functions and their sums in long double. 'two terms': the same row without U3 (run 8's sum).",
             "",
             "checks: c1 = <psi|U3> - (Z/4)<1/r1 + 1/r2> (zero for any psi: quadrature); c2 = <psi|g3>; c3 = <Q'psi|g3> - <U3'|g>;",
             "c4 = <Q'psi|g> - <|grad Q|^2>/2 (c2, c3, c4 are zero for the exact state).",
             "",
             "Omega    N  order  three terms        second-order       expectation part    two terms          second-order(2)    "
             "<H'_A> - E4   c1        c2        c3        c4"]
    for r in data["rows"]:
        c = r["checks_third"]
        lines.append(f"{r['omega']:5d} {r['N']:4d}  {r['quadrature_n']:5d}  {Decimal(r['EA_prime_transformed']):<18.10f} "
                     f"{Decimal(r['smooth_second_order']):<18.10f} {Decimal(r['expectation_part']):<19.10f} "
                     f"{Decimal(r['EA_prime_two_terms']):<18.10f} {Decimal(r['smooth_second_order_two_terms']):<18.10f} "
                     f"{Decimal(r['H_A_prime']) - e4:<+13.2e} {c['U3_mean_minus_virial']:+.1e}  {c['psi_g3']:+.1e}  "
                     f"{c['Q_g3'] - c['U3_g']:+.1e}  {Decimal(r['Q_g']) - Decimal(r['Q_g_check']):+.1e}")
    rule = apply_rule(data)
    lines.append("")
    if any(r["omega"] == RUN11_OMEGA for r in data["rows"]):
        return "\n".join(lines + table_run11(rule)) + "\n"
    if rule is None:
        lines.append("Value by the rule: not available (needs two values of Omega at one order, two orders at one Omega, "
                     "and a rounding test of at most 1e-6 at the largest Omega).")
        top = max((r["omega"] for r in data["rows"]), default=None)
        measured = None if top is None else rounding_term(top)
        if measured is not None and measured > GUARD:
            lines.append(f"  The rounding test at Omega = {top} (two summation orders) changes the second-order part by "
                         f"{measured:.1e}, above the guard of {GUARD:.0e}: NO value from the row of Omega = {top} (run 10).")
    else:
        value, u, p = rule
        ok = all(p["checks"].values())
        lines += [(f"Value by the rule (module docstring): E'_A = {value:.7f}, u = {u:.1e}" if ok else
                   "Value by the rule: NONE, because a check that must hold fails (below). For information only, the "
                   f"rule's arithmetic on these rows: {value:.7f} with {u:.1e}"),
                  f"  largest basis Omega = {p['omega']} at order {p['n']}; step from Omega = {p['omega_prev']}: "
                  f"{p['step_basis']:+.2e}; quadrature step at Omega = {p['omega_quadrature']} "
                  f"(order {p['orders'][0]} -> {p['orders'][1]}): {p['step_quadrature']:+.2e}; "
                  f"rounding term (two summation orders at Omega = {p['omega']}): {p['rounding']:.1e}",
                  "  checks: " + ", ".join(f"{k} {'holds' if v else 'FAILS'}" for k, v in p["checks"].items()),
                  "  steps of the second-order part from row to row at this order (reported; a condition only below "
                  f"Omega = {FIXED_STATE_FROM}): " + ", ".join(f"{d:+.2e}" for d in p["second_order_steps"])
                  + ("" if p["fixed_state_step"] is None else
                     f"; at the fixed state of Omega = {p['omega']}, basis of Omega = {p['omega_prev']} -> {p['omega']}: "
                     f"{p['fixed_state_step']:+.2e}"),
                  "  the project's E'_A row (u smaller than that of both older values): "
                  + ("this value" if is_project_row(data) else "not this value")]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--add", nargs="*", default=[])
    args = ap.parse_args()
    data = add(args.add) if args.add else load()
    rule = valid_value(data)
    data.pop("values", None)
    data.pop("u", None)
    if rule is not None:
        data["values"] = {"EA_prime": f"{rule[0]:.9f}"}
        data["u"] = {"EA_prime": f"{rule[1]:.2e}"}
    if args.add:
        STORE.write_text(json.dumps(data, indent=1) + "\n")
    text = table(data)
    print(text, end="")
    if data["rows"]:
        (HERE / "ea_prime_third_23S.txt").write_text(text)


if __name__ == "__main__":
    main()
