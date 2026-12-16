#!/usr/bin/env python3
"""Task R3 (W2), run 8: E'_A of helium 2^3S with two terms taken out of the second-order sum
(NOTES.md 14c): the stored rows, the table, and the value by the rule.

    python helium/w2/ea_prime_ee_23S.py                    # table from the committed rows
    python helium/w2/ea_prime_ee_23S.py --add FILE ...     # first store rows written by ea_prime.py

Method. Rows come from

    python helium/w2/ea_prime.py --omegas OMEGA --n N --regularized --rule log --arithmetic longdouble --ee

that is the transformed sum of NOTES.md 11c with Q = (Z^2/2)(ln r1 + ln r2) - 1/(4 r12). The new
term -1/(4 r12) takes out of the second-order part the direction-dependent constant that the
perturbed function tends to where the electrons meet: there H'_A psi -> -(1/2) psi/r^3 (measured
on the wave function by ea_pointwise.py --coalescence: the ratio is -0.495 at Omega = 6, and -1/2
for a function with the exact cusp), which is the kind of term that made the plain sums of E_B and
E_D converge slowly. Everything is an **estimate**.

Rule (the standing rule of PREREGISTRATION.md section 2, in the form of ea_prime_23S.py). Written
on 2026-12-16 at about 03:12 UTC and pushed BEFORE any production row was started. What the agent
had seen by then: the coalescence table just named, and one test row at Omega = 4 with quadrature
order 4, which is too coarse for a value (-17.163315 with the new term, -17.163076 without; the
row of order 8 without the term is -17.183756). The published value was known to the agent.
  - production rows, fixed in advance: Omega = 4, 6, 8, 10 at order 8 and Omega = 6 at order 10,
    all in long double; the rounding test (two summation orders, chunks of 250 and 150 points,
    order 6, `ea_prime_noise.py --summation OMEGA CHUNK longdouble ee`) at Omega = 10;
  - value: the row of the largest Omega, at the highest order run for it;
  - u: twice the step from the next smaller Omega at the same order, plus twice the step between
    that order and the highest order run, taken at the largest Omega where both were run, plus the
    rounding term of the value's Omega (added linearly);
  - guard: if the rounding term of the value's Omega is missing or above 1e-6, the rule gives no value;
  - checks that must hold for the rows used: <H'_A> within 1e-4 of E^(4) (eq_23S.json);
    |<psi|g>| below 1e-6; the second-order part falls as Omega grows (Hylleraas' principle).
    Reported with every row but not a condition: <psi|(Q - <Q>)|g> minus <|grad1 Q|^2 + |grad2 Q|^2>/2,
    which is zero for the exact state;
  - which number is the project's E'_A row: this one, as soon as this rule gives a value
    (e6_total_23S.py and compare_w2.py then read it). Decided before any row existed, for a reason
    that does not involve a published value: the sum with one term is known to converge slowly
    (its second-order part steps by -7.2e-5, then -3.2e-5), and the coalescence table shows why.
    The value of ea_prime_23S.py (one term) stays in its own table as a cross-check.
"""

import argparse
import json
import pathlib
from decimal import Decimal

import ea_prime_23S as one

HERE = pathlib.Path(__file__).resolve().parent
STORE = HERE / "ea_prime_ee_23S.json"
LABEL = ("helium 2^3S: E'_A = <H'_A G' H'_A>, transformed sum with Q = (Z^2/2)(ln r1 + ln r2) - 1/(4 r12), long double "
         "(estimates; each row is reproduced by ea_prime.py --regularized --rule log --arithmetic longdouble --ee "
         "with its omega and quadrature_n)")
GUARD = Decimal("1e-6")


def load():
    return json.loads(STORE.read_text()) if STORE.exists() else {"label": LABEL, "rows": []}


def add(paths):
    data = load()
    for path in paths:
        for r in json.loads(pathlib.Path(path).read_text())["rows"]:
            if r.get("mu") != -0.25 or r.get("arithmetic") != "longdouble" or r["rule"] != "log":
                raise ValueError("not a row of this table")
            if not any((x["omega"], x["quadrature_n"]) == (r["omega"], r["quadrature_n"]) for x in data["rows"]):
                data["rows"].append(r)
    data["rows"].sort(key=lambda r: (r["omega"], r["quadrature_n"]))
    return data


def rounding_term(omega):
    """|change| of the second-order part between two summation orders at this Omega, or None."""
    return one.rounding_term(omega, "longdouble_ee")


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
              "second_order_falls": all(a > b for a, b in zip(second, second[1:]))}
    u = 2 * abs(step_basis) + 2 * abs(step_quad) + rounding
    return val[(top, n_top)], u, {"omega": top, "n": n_top, "omega_prev": prev, "step_basis": step_basis,
                                  "omega_quadrature": o_q, "orders": (n_lo, n_hi), "step_quadrature": step_quad,
                                  "rounding": rounding, "checks": checks}


def table(data):
    e4 = Decimal(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    lines = ["Helium 2^3S: E'_A = <H'_A G' H'_A> (alpha^6 m), transformed sum with two terms taken out (estimates):",
             "Q = (Z^2/2)(ln r1 + ln r2) - 1/(4 r12); second-order part of f - g, minus 2 <psi|(Q - <Q>)|f>, plus",
             "<psi|(Q - <Q>)|g> (NOTES.md 11c and 14c). log_rule; basis functions and their sums in long double.",
             "",
             "check: <psi|(Q - <Q>)|g> minus <|grad1 Q|^2 + |grad2 Q|^2>/2 (zero for the exact state).",
             "",
             "Omega    N  order  transformed        second-order       <(Q-<Q>)f>         <(Q-<Q>)g>         "
             "<H'_A> - E4   <psi|g>    check"]
    for r in data["rows"]:
        lines.append(f"{r['omega']:5d} {r['N']:4d}  {r['quadrature_n']:5d}  {Decimal(r['EA_prime_transformed']):<18.10f} "
                     f"{Decimal(r['smooth_second_order']):<18.10f} {Decimal(r['Q_f']):<18.10f} {Decimal(r['Q_g']):<18.10f} "
                     f"{Decimal(r['H_A_prime']) - e4:<+13.2e} {r['psi_g']:+.1e}   "
                     f"{Decimal(r['Q_g']) - Decimal(r['Q_g_check']):+.2e}")
    rule = apply_rule(data)
    lines.append("")
    if rule is None:
        lines.append("Value by the rule: not available (needs two values of Omega at one order, two orders at one Omega, "
                     "and a rounding test of at most 1e-6 at the largest Omega).")
    else:
        value, u, p = rule
        lines += [f"Value by the rule (module docstring): E'_A = {value:.7f}, u = {u:.1e}",
                  f"  largest basis Omega = {p['omega']} at order {p['n']}; step from Omega = {p['omega_prev']}: "
                  f"{p['step_basis']:+.2e}; quadrature step at Omega = {p['omega_quadrature']} "
                  f"(order {p['orders'][0]} -> {p['orders'][1]}): {p['step_quadrature']:+.2e}; "
                  f"rounding term (two summation orders at Omega = {p['omega']}): {p['rounding']:.1e}",
                  "  checks: " + ", ".join(f"{k} {'holds' if v else 'FAILS'}" for k, v in p["checks"].items())]
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--add", nargs="*", default=[])
    args = ap.parse_args()
    data = add(args.add) if args.add else load()
    rule = apply_rule(data)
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
        (HERE / "ea_prime_ee_23S.txt").write_text(text)


if __name__ == "__main__":
    main()
