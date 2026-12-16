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


def apply_rule(data):
    """(value, u, parts) by the rule of the module docstring, or None if it gives no value."""
    rows = {(r["omega"], r["quadrature_n"]): r for r in data["rows"]}
    if not rows:
        return None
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
    u = 2 * abs(step_basis) + 2 * abs(step_quad) + rounding
    return val[(top, n_top)], u, {"omega": top, "n": n_top, "omega_prev": prev, "step_basis": step_basis,
                                  "omega_quadrature": o_q, "orders": (n_lo, n_hi), "step_quadrature": step_quad,
                                  "rounding": rounding, "checks": checks}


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
    if rule is None:
        lines.append("Value by the rule: not available (needs two values of Omega at one order, two orders at one Omega, "
                     "and a rounding test of at most 1e-6 at the largest Omega).")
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
