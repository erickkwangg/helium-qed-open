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
        data[kind].sort(key=lambda r: (r["rule"] == "log", r["omega"], r["quadrature_n"]))
    return data


def _key(r):
    return r["omega"], r["quadrature_n"], r.get("rule", "symmetric")


def rounding_term(omega):
    """|change| of the second-order part between two summation orders at this Omega, or 0."""
    path = HERE / "ea_prime_noise.json"
    if not path.exists():
        return Decimal(0)
    rows = json.loads(path.read_text()).get("summation_order", {}).get("rows", [])
    hits = [abs(Decimal(repr(r["change"]))) for r in rows if r["omega"] == omega]
    return max(hits) if hits else Decimal(0)


def apply_rule(data):
    """(value, u, parts) by the rule of the module docstring, or None if the rows do not allow it."""
    rows = {(r["omega"], r["quadrature_n"]): Decimal(r["EA_prime_transformed"]) for r in data["rows"]
            if r["rule"] == "log"}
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
    rounding = rounding_term(top)
    u = 2 * abs(step_basis) + 2 * abs(step_quad) + rounding
    return rows[(top, n_top)], u, {"omega": top, "n": n_top, "omega_prev": prev, "step_basis": step_basis, "rounding": rounding,
                                   "omega_quadrature": o_q, "orders": (n_lo, n_hi), "step_quadrature": step_quad}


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
             "rule      Omega    N  order  plain            transformed      second-order     <(Q-<Q>)f>       <(Q-<Q>)g>"
             "       <H'_A> - E4   <psi|g>   <(Q-<Q>)g> - 4 Q11"]
    for r in data["rows"]:
        lines.append(f"{r['rule']:9s} {r['omega']:5d} {r['N']:4d}  {r['quadrature_n']:5d}  {Decimal(r['EA_prime_plain']):<16.9f} "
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
                  f"rounding term (two summation orders at Omega = {p['omega']}): {p['rounding']:.1e}"]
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
