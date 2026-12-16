#!/usr/bin/env python3
"""Task R3 (W2), run 7: the stored rows of E_D for helium 2^3S, the table, and the value by the rule.

    python helium/w2/ed_23S.py                    # table from the committed rows
    python helium/w2/ed_23S.py --add FILE ...     # first store rows written by ed_second_order.py

Each row is reproduced by `ed_second_order.py --omega-s OMEGA_S --omega-d OMEGA_D --n ORDER --rule RULE`.
Everything is an **estimate**.

Rule for the value (the standing rule of PREREGISTRATION.md section 2, in the form used for E_B
and E_C in spin_second_order_23S.py). Written at 02:05 UTC on 2026-12-16, when only two test rows
existed and had been seen (Omega_S = 6, order 6, Omega_D = 2 and 4: plain -0.003444, -0.003668;
transformed -0.003820, -0.003846), and before any row with Omega_S >= 8:
  - the production rows are fixed here: Omega_S = 8, 10, 12, each with Omega_D = 4, 6, 8, at
    quadrature order 8, and order 10 for the largest basis (Omega_S = 12, Omega_D = 8). Omega_D = 10
    (1270 functions) is left to a later run; when it is run, the rule below moves the value to it;
  - only rows of the transformed sum computed with `--rule log` count; the plain sum is never used
    for a value;
  - value: the transformed sum at the largest Omega_S, at the largest Omega_D run for it, at the
    highest quadrature order run for that basis;
  - u, added linearly: twice the change from the next smaller Omega_D (same Omega_S), plus twice
    the change from the next smaller Omega_S (same Omega_D), each taken at the highest order at
    which both rows exist; plus twice the change between the two highest quadrature orders run
    for the largest basis; plus the two rounding terms of NOTES.md 12a for the value's basis
    (ed_noise.json, written by ed_noise.py): the largest change, in three draws, of the
    second-order part when every component of its right-hand side is multiplied by
    1 + 1e-12 x (standard normal), and the change of the second-order part when the right-hand
    side is summed in another order. Without those diagnostics for the value's basis the rule
    gives no value;
  - checks that must hold for the rows used: the plain sum lies above the transformed one; and
    at fixed Omega_S and order both the plain sum and the second-order part of the transformed
    sum fall as Omega_D grows (each is a second-order energy of a fixed function in nested bases).
"""

import argparse
import json
import pathlib
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
STORE = HERE / "ed_23S.json"
NOISE = HERE / "ed_noise.json"
NOISE_EPS = "1e-12"
LABEL = ("helium 2^3S: E_D (alpha^6 m), second-order sum over 3D^e states, plain and transformed "
         "(estimates; each row is reproduced by ed_second_order.py with its omega_S, omega_D, quadrature_n, rule)")


def load():
    return json.loads(STORE.read_text()) if STORE.exists() else {"label": LABEL, "rows": []}


def _key(r):
    return r["omega_S"], r["omega_D"], r["quadrature_n"], r["rule"]


def add(paths):
    data = load()
    for path in paths:
        for r in json.loads(pathlib.Path(path).read_text())["rows"]:
            if not any(_key(x) == _key(r) for x in data["rows"]):
                data["rows"].append(r)
    data["rows"].sort(key=lambda r: (r["rule"] == "log", r["omega_S"], r["quadrature_n"], r["omega_D"]))
    return data


def rounding_terms(omega_s, omega_d):
    """(largest |change| under relative noise NOISE_EPS, |change| under another summation order), or None."""
    if not NOISE.exists():
        return None
    hits = [r for r in json.loads(NOISE.read_text())["rows"] if (r["omega_S"], r["omega_D"]) == (omega_s, omega_d)]
    if not hits:
        return None
    noise = max(Decimal(repr(abs(c))) for r in hits for c in r["changes"][NOISE_EPS])
    order = max(Decimal(repr(abs(r["summation_order"]["change"]))) for r in hits)
    return noise, order


def apply_rule(rows):
    """(value, u, parts) by the rule of the module docstring, or None if the rows do not allow it."""
    val = {(r["omega_S"], r["omega_D"], r["quadrature_n"]): Decimal(r["transformed"]) for r in rows if r["rule"] == "log"}
    if not val:
        return None
    s_top = max(k[0] for k in val)
    d_top = max(k[1] for k in val if k[0] == s_top)
    orders = sorted(k[2] for k in val if k[:2] == (s_top, d_top))
    n_top = orders[-1]

    def step(other):
        """Change from the basis `other` to the largest one, at the highest order both have."""
        common = [n for n in orders if (*other, n) in val]
        if not common:
            return None
        n = max(common)
        return val[(s_top, d_top, n)] - val[(*other, n)], n

    d_below = [k[1] for k in val if k[0] == s_top and k[1] < d_top]
    s_below = [k[0] for k in val if k[0] < s_top and k[1] == d_top]
    if not d_below or not s_below or len(orders) < 2:
        return None
    step_d, step_s = step((s_top, max(d_below))), step((max(s_below), d_top))
    if step_d is None or step_s is None:
        return None
    step_q = val[(s_top, d_top, n_top)] - val[(s_top, d_top, orders[-2])]
    rounding = rounding_terms(s_top, d_top)
    if rounding is None:
        return None
    u = 2 * abs(step_d[0]) + 2 * abs(step_s[0]) + 2 * abs(step_q) + rounding[0] + rounding[1]
    return val[(s_top, d_top, n_top)], u, {
        "noise": rounding[0], "summation": rounding[1],
        "omega_S": s_top, "omega_D": d_top, "n": n_top, "omega_D_prev": max(d_below), "step_D": step_d[0],
        "order_D": step_d[1], "omega_S_prev": max(s_below), "step_S": step_s[0], "order_S": step_s[1],
        "orders": (orders[-2], n_top), "step_quadrature": step_q}


def checks(rows):
    """Problems with the rule's checks among the log-rule rows (an empty list if all hold)."""
    problems = []
    groups = {}
    for r in rows:
        if r["rule"] != "log":
            continue
        if not Decimal(r["plain"]) > Decimal(r["transformed"]):
            problems.append(f"plain sum not above the transformed one at {_key(r)}")
        groups.setdefault((r["omega_S"], r["quadrature_n"]), []).append(r)
    for key, group in groups.items():
        group.sort(key=lambda r: r["omega_D"])
        for lo, hi in zip(group[:-1], group[1:]):
            for column in ("plain", "smooth_second_order"):
                if not Decimal(hi[column]) < Decimal(lo[column]):
                    problems.append(f"{column} does not fall from Omega_D = {lo['omega_D']} to {hi['omega_D']} at {key}")
    return problems


def table(data):
    lines = ["Helium 2^3S: E_D = (1/3) <Q_D^ij G Q_D^ij> (alpha^6 m), a second-order sum over 3D^e states (estimates).",
             "plain: the sum as defined. transformed: second-order part of the regularized function, minus 2 <f|U>,",
             "plus <g|U> (ed_second_order.py). 'rule': the quadrature rule, H5's symmetric_rule or ea_prime.log_rule.", "",
             "rule      Omega_S Omega_D  N_D  order  plain            transformed      second-order     "
             "<f|U>            <g|U>"]
    rows = data["rows"]
    for r in rows:
        lines.append(f"{r['rule']:9s} {r['omega_S']:7d} {r['omega_D']:7d} {r['N_D']:4d}  {r['quadrature_n']:5d}  "
                     f"{Decimal(r['plain']):<16.9f} {Decimal(r['transformed']):<16.9f} "
                     f"{Decimal(r['smooth_second_order']):<16.9f} {Decimal(r['X_f']):<16.9f} {Decimal(r['X_g']):<16.9f}")
    rule = apply_rule(rows)
    if rule is None:
        lines.append("Value by the rule: not available (needs two Omega_D, two Omega_S, two orders and the rounding diagnostics).")
    else:
        value, u, p = rule
        lines += [f"Value by the rule (module docstring): E_D = {value:.9f}, u = {u:.1e}",
                  f"  largest basis Omega_S = {p['omega_S']}, Omega_D = {p['omega_D']} at order {p['n']}; "
                  f"step from Omega_D = {p['omega_D_prev']}: {p['step_D']:+.2e} (order {p['order_D']}); "
                  f"step from Omega_S = {p['omega_S_prev']}: {p['step_S']:+.2e} (order {p['order_S']}); "
                  f"quadrature step (order {p['orders'][0]} -> {p['orders'][1]}): {p['step_quadrature']:+.2e}; "
                  f"noise term (relative {NOISE_EPS} on the right-hand side): {p['noise']:.1e}; "
                  f"summation-order term: {p['summation']:.1e}"]
    problems = checks(rows)
    lines.append("Checks of the rule: " + ("all hold" if not problems else "; ".join(problems)))
    lines.append("")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--add", nargs="*", default=[])
    args = ap.parse_args()
    data = add(args.add) if args.add else load()
    data.pop("values", None)
    data.pop("u", None)
    rule = apply_rule(data["rows"])
    if rule is not None:
        data["values"] = {"E_D": f"{rule[0]:.12f}"}
        data["u"] = {"E_D": f"{rule[1]:.2e}"}
    if args.add:
        STORE.write_text(json.dumps(data, indent=1) + "\n")
    text = table(data)
    print(text, end="")
    (HERE / "ed_23S.txt").write_text(text)


if __name__ == "__main__":
    main()
