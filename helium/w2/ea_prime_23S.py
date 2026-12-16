#!/usr/bin/env python3
"""Task R3 (W2), run 5: the stored rows of E'_A for helium 2^3S, the table, and the value by the rule.

    python helium/w2/ea_prime_23S.py                    # table from the committed rows
    python helium/w2/ea_prime_23S.py --add FILE ...     # first store rows written by ea_prime.py

Rows come from `ea_prime.py --omegas OMEGA --n N` (plain sum) and from the same command with
`--regularized` (plain and transformed sum from one quadrature); each is reproduced by that command.
Everything is an **estimate**.

Rule for the value (the standing rule of PREREGISTRATION.md section 2, written here before the
rows with Omega >= 6 of the transformed sum existed; the restriction to the rows of ea_prime.log_rule
was added when the first quadrature rule turned out not to converge for the logarithmic integrals,
NOTES.md 11d, before any row of the new rule existed):
  - only rows computed with `--rule log` count;
  - value: the transformed sum (NOTES.md 11c) at the largest Omega, at the highest quadrature
    order run for that Omega;
  - u: twice the change from the next smaller Omega at the same quadrature order, plus twice the
    change between that quadrature order and the highest order run, taken at the largest Omega
    where both were run (added linearly). If the value already has the highest order, the last
    two orders are compared instead;
  - checks that must hold for the rows used: <H'_A> within 1e-4 of E^(4) (eq_23S.json);
    |<psi|g>| below 1e-6; the plain sum above the transformed one and falling with Omega.
The plain sum is never used for the value: it converges too slowly (NOTES.md 11b).

Amended in run 6 (2026-12-16, 01:37 UTC, commit 786a64c), AFTER the comparison of the Omega = 12 row had been run
(for the owner to judge; NOTES.md 12a). The amendment only enlarges u and leaves the value alone:
  - u also holds the rounding term: the measured change of the second-order part of the value's
    basis when the same right-hand side is summed in another order (ea_prime_noise.json, key
    `summation_order`; zero when no measurement exists for that Omega, as for the rows of run 5).
Reason: at Omega = 12 that change is 1.2e-3, larger than the u the rule gave without it (8.3e-4).

Amended in run 8 (2026-12-16, pushed about 03:00 UTC), BEFORE any long-double row that the rule can
use existed (the only long-double numbers seen were two checks of the new code against the old:
Omega = 4 at order 4, where the second-order parts agree to 1.2e-13, and 6000 points at Omega = 12,
where the vectors agree to 4e-14). It repairs the rounding problem of run 6 (NOTES.md 12a, 14a):
  - a row computed with `--arithmetic longdouble` (the basis functions and their sums over the
    quadrature points in long double; ea_prime.vectors_regularized_ld) replaces the double-precision
    row of the same Omega, order and quadrature rule. It is the same number, computed with less
    rounding. Where no long-double row exists the double-precision row stays;
  - the rounding term of a long-double row is measured in the same arithmetic: the change of the
    second-order part between two summation orders (chunks of 250 and of 150 points, order 6;
    ea_prime_noise.json, key `summation_order_longdouble`);
  - a guard, fixed in advance: a long-double row is used only if that rounding term exists for its
    Omega and is at most 1e-6 (a tenth of the reference's own u). A long-double row that fails is
    listed and ignored: the rule then gives what it gave without it. The guard looks at the
    rounding test only, never at a published value;
  - the production rows, fixed in advance: Omega = 10 and 12 at orders 8 and 10; Omega = 14 at
    order 8 if the run's time allows; rounding tests at Omega = 12 (and 14 if its row is run).
"""

import argparse
import json
import pathlib
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
STORE = HERE / "ea_prime_23S.json"
LABEL = ("helium 2^3S: E'_A = <H'_A G' H'_A> in the S basis itself, plain and transformed "
         "(estimates; each row is reproduced by ea_prime.py with its omega and quadrature_n)")


def load():
    return json.loads(STORE.read_text()) if STORE.exists() else {"label": LABEL, "plain_rows": [], "rows": []}


def add(paths):
    data = load()
    for path in paths:
        for r in json.loads(pathlib.Path(path).read_text())["rows"]:
            kind = "rows" if "EA_prime_transformed" in r else "plain_rows"
            r.setdefault("rule", "symmetric")             # rows written before the option existed
            if not any(_key(x) == _key(r) for x in data[kind]):
                data[kind].append(r)
    for kind in ("rows", "plain_rows"):
        data[kind].sort(key=lambda r: (r["rule"] == "log", r["omega"], r["quadrature_n"], r.get("arithmetic", "double")))
    return data


def _key(r):
    return r["omega"], r["quadrature_n"], r.get("rule", "symmetric"), r.get("arithmetic", "double")


GUARD = Decimal("1e-6")      # the largest rounding term a long-double row may have (run 8)


def rounding_term(omega, arithmetic="double"):
    """|change| of the second-order part between two summation orders at this Omega, in the given
    arithmetic; 0 for a double-precision row without a measurement, None for a long-double one."""
    path = HERE / "ea_prime_noise.json"
    key = "summation_order" if arithmetic == "double" else "summation_order_" + arithmetic
    rows = json.loads(path.read_text()).get(key, {}).get("rows", []) if path.exists() else []
    hits = [abs(Decimal(repr(r["change"]))) for r in rows if r["omega"] == omega]
    if not hits:
        return Decimal(0) if arithmetic == "double" else None
    return max(hits)


def usable_rows(data):
    """{(Omega, order): (value, arithmetic)} of the log_rule rows the rule may use: a long-double
    row replaces the double-precision row of the same Omega and order if its Omega passes the guard."""
    rows = {}
    for r in data["rows"]:
        if r["rule"] != "log":
            continue
        arithmetic = r.get("arithmetic", "double")
        if arithmetic != "double":
            term = rounding_term(r["omega"], arithmetic)
            if term is None or term > GUARD:
                continue
        key = (r["omega"], r["quadrature_n"])
        if key not in rows or arithmetic != "double":
            rows[key] = (Decimal(r["EA_prime_transformed"]), arithmetic)
    return rows


def apply_rule(data):
    """(value, u, parts) by the rule of the module docstring, or None if the rows do not allow it."""
    used = usable_rows(data)
    rows = {k: v[0] for k, v in used.items()}
    if not rows:
        return None
    top = max(o for o, _ in rows)
    n_top = max(n for o, n in rows if o == top)
    below = [o for o, n in rows if o < top and n == n_top]
    n_max = max(n for _, n in rows)
    if n_top < n_max:                                     # the order of the value against the highest order
        both = [o for o, n in rows if n == n_max and (o, n_top) in rows]
        pair = (n_max, n_top)
    else:                                                 # the value has the highest order: the last two orders
        lower = sorted({n for _, n in rows if n < n_max}, reverse=True)
        both = [o for o, n in rows if n == n_max and lower and (o, lower[0]) in rows]
        pair = (n_max, lower[0]) if lower else None
    if not below or not both:
        return None
    prev = max(below)
    o_q = max(both)
    n_hi, n_lo = pair
    step_basis = rows[(top, n_top)] - rows[(prev, n_top)]
    step_quad = rows[(o_q, n_hi)] - rows[(o_q, n_lo)]
    arithmetic = used[(top, n_top)][1]
    rounding = rounding_term(top, arithmetic)
    u = 2 * abs(step_basis) + 2 * abs(step_quad) + rounding
    return rows[(top, n_top)], u, {"omega": top, "n": n_top, "omega_prev": prev, "step_basis": step_basis, "rounding": rounding,
                                   "omega_quadrature": o_q, "orders": (n_lo, n_hi), "step_quadrature": step_quad,
                                   "arithmetic": arithmetic,
                                   "arithmetics": {f"{o},{n}": used[(o, n)][1] for o, n in ((top, n_top), (prev, n_top), (o_q, n_hi), (o_q, n_lo))}}


def q11_h5():
    """{Omega: <1/r1^2>} from H5's stored operator values (PYP21's Q11; the same wave functions,
    H5's own quadrature). For the exact state <psi|(Q - <Q>)|g> = (1/2)<|grad1 Q|^2 + |grad2 Q|^2>
    = (Z^4/4) Q11 = 4 Q11 for Z = 2 (Q = (Z^2/2)(ln r1 + ln r2); both electrons give Q11)."""
    runs = json.loads((HERE.parents[0] / "checks" / "h5" / "results_h5_23S.json").read_text())["runs"]
    return {r["omega"]: Decimal(repr(r["values"]["Q11"])) for r in runs}


def table(data):
    e4 = Decimal(json.loads((HERE / "eq_23S.json").read_text())["values"]["E4"])
    q11 = q11_h5()
    lines = ["Helium 2^3S: E'_A = <H'_A G' H'_A> (alpha^6 m), second-order sum in the S basis itself (estimates).",
             "plain: the sum as defined. transformed: second-order part without the logarithm at the nuclei,",
             "minus 2 <psi|(Q - <Q>)|f>, plus <psi|(Q - <Q>)|g>, Q = (Z^2/2)(ln r1 + ln r2) (NOTES.md 11c).",
             "",
             "'rule': the quadrature rule, H5's symmetric_rule or ea_prime.log_rule (more panels at the nuclei).",
             "",
             "Last column: <(Q-<Q>)g> minus (Z^4/4) Q11 = 4 <1/r1^2>, with H5's stored Q11 for the same Omega (zero",
             "for the exact state; a check of the logarithmic quadrature that uses no logarithm).",
             "",
             "'arith': double, or long (the basis functions and their sums over the points in long double, run 8).",
             "",
             "rule      arith  Omega    N  order  plain            transformed      second-order     <(Q-<Q>)f>       <(Q-<Q>)g>"
             "       <H'_A> - E4   <psi|g>   <(Q-<Q>)g> - 4 Q11"]
    for r in data["rows"]:
        lines.append(f"{r['rule']:9s} {r.get('arithmetic', 'double')[:6]:6s} {r['omega']:5d} {r['N']:4d}  {r['quadrature_n']:5d}  {Decimal(r['EA_prime_plain']):<16.9f} "
                     f"{Decimal(r['EA_prime_transformed']):<16.9f} {Decimal(r['smooth_second_order']):<16.9f} "
                     f"{Decimal(r['Q_f']):<16.9f} {Decimal(r['Q_g']):<16.9f} {Decimal(r['H_A_prime']) - e4:<+13.2e} "
                     f"{r['psi_g']:+.1e}  "
                     + (f"{Decimal(r['Q_g']) - 4 * q11[r['omega']]:+.2e}" if r["omega"] in q11 else "-"))
    lines += ["", "plain sum only (earlier runs of the same script without --regularized):",
              "Omega    N  order  plain            <H'_A> - E4"]
    for r in data["plain_rows"]:
        lines.append(f"{r['omega']:5d} {r['N']:4d}  {r['quadrature_n']:5d}  {Decimal(r['EA_prime']):<16.9f} "
                     f"{Decimal(r['H_A_prime']) - e4:<+13.2e}")
    rule = apply_rule(data)
    lines.append("")
    if rule is None:
        lines.append("Value by the rule: not available (needs two values of Omega at one order and two orders at one Omega).")
    else:
        value, u, p = rule
        lines += [f"Value by the rule (module docstring): E'_A = {value:.6f}, u = {u:.1e}",
                  f"  largest basis Omega = {p['omega']} at order {p['n']}; step from Omega = {p['omega_prev']}: "
                  f"{p['step_basis']:+.2e}; quadrature step at Omega = {p['omega_quadrature']} "
                  f"(order {p['orders'][0]} -> {p['orders'][1]}): {p['step_quadrature']:+.2e}; "
                  f"rounding term (two summation orders at Omega = {p['omega']}, {p['arithmetic']} arithmetic): {p['rounding']:.1e}",
                  "  arithmetic of the rows used (Omega,order): " + ", ".join(f"{k} {v}" for k, v in p["arithmetics"].items())]
        failed = sorted({r["omega"] for r in data["rows"] if r.get("arithmetic", "double") != "double" and r["rule"] == "log"
                         and (rounding_term(r["omega"], r["arithmetic"]) is None or rounding_term(r["omega"], r["arithmetic"]) > GUARD)})
        if failed:
            lines.append(f"  long-double rows listed and ignored (no rounding test, or its change above {GUARD:.0e}): Omega = "
                         + ", ".join(str(o) for o in failed))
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
    (HERE / "ea_prime_23S.txt").write_text(text)


if __name__ == "__main__":
    main()
