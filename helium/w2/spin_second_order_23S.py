#!/usr/bin/env python3
"""Task R3 (W2), run 6: the stored rows of E_B and E_C for helium 2^3S, the table, and the values by the rule.

    python helium/w2/spin_second_order_23S.py                    # table from the committed rows
    python helium/w2/spin_second_order_23S.py --add FILE ...     # first store rows written by spin_second_order.py

Each row is reproduced by `spin_second_order.py --omega-s OMEGA_S --omega-p OMEGA_P --n ORDER --rule RULE`.
Everything is an **estimate**.

Rule for the two values (the standing rule of PREREGISTRATION.md section 2). It was written when
only test rows existed (Omega_S = 6, order 6, Omega_P = 2, 4, 6: NOTES.md 12d) and before any row
with Omega_S >= 8:
  - only rows of the transformed sum computed with `--rule log` count; the plain sum is never used
    for a value (it converges too slowly, NOTES.md 12b);
  - value: the transformed sum at the largest Omega_S, at the largest Omega_P run for it, at the
    highest quadrature order run for that basis;
  - u, added linearly: twice the change from the next smaller Omega_P (same Omega_S), plus twice
    the change from the next smaller Omega_S (same Omega_P), each taken at the highest order at
    which both rows exist; plus twice the change between the two highest quadrature orders run
    for the largest basis;
  - checks that must hold for the rows used: the plain sum lies above the transformed one; and
    at fixed Omega_S and order both the plain sum and the second-order part of the transformed
    sum fall as Omega_P grows (each is a second-order energy of a fixed function in nested bases).
Amended once, at 01:18 UTC on 2026-12-16, before any row with Omega_S >= 8 had finished or been
seen (the three production runs were still running), and for a reason that has nothing to do
with these two terms' values: a diagnostic of E'_A showed that a second-order sum in a large
Hylleraas basis amplifies rounding noise of its right-hand side enormously (NOTES.md 12a). So:
  - u also holds the noise term: the largest change, in three draws, of the second-order part of
    the value's basis when every component of its right-hand side is multiplied by
    1 + 1e-12 x (standard normal) (spin_second_order_noise.json, written by the diagnostic script
    quoted in NOTES.md 12d). Without that diagnostic for the value's basis the rule gives no value.
The amendment can only enlarge u.
"""

import argparse
import json
import pathlib
from decimal import Decimal

HERE = pathlib.Path(__file__).resolve().parent
STORE = HERE / "spin_second_order_23S.json"
NOISE = HERE / "spin_second_order_noise.json"
NOISE_EPS = "1e-12"
LABEL = ("helium 2^3S: E_B and E_C (alpha^6 m), second-order sums over 3P^e and 1P^e states, plain and transformed "
         "(estimates; each row is reproduced by spin_second_order.py with its omega_S, omega_P, quadrature_n, rule)")
NAMES = ("B", "C")


def load():
    return json.loads(STORE.read_text()) if STORE.exists() else {"label": LABEL, "rows": {n: [] for n in NAMES}}


def _key(r):
    return r["omega_S"], r["omega_P"], r["quadrature_n"], r["rule"]


def add(paths):
    data = load()
    for path in paths:
        for group in json.loads(pathlib.Path(path).read_text())["rows"]:
            for name, r in group.items():
                if not any(_key(x) == _key(r) for x in data["rows"][name]):
                    data["rows"][name].append(r)
    for name in NAMES:
        data["rows"][name].sort(key=lambda r: (r["rule"] == "log", r["omega_S"], r["quadrature_n"], r["omega_P"]))
    return data


def noise_term(name, omega_s, omega_p):
    """Largest |change| of the second-order part under relative noise NOISE_EPS, or None."""
    if not NOISE.exists():
        return None
    hits = [r for r in json.loads(NOISE.read_text())["rows"]
            if (r["name"], r["omega_S"], r["omega_P"]) == (name, omega_s, omega_p)]
    if not hits:
        return None
    return max(Decimal(repr(abs(c))) for r in hits for c in r["changes"][NOISE_EPS])


def apply_rule(rows, name):
    """(value, u, parts) by the rule of the module docstring, or None if the rows do not allow it."""
    val = {(r["omega_S"], r["omega_P"], r["quadrature_n"]): Decimal(r["transformed"]) for r in rows if r["rule"] == "log"}
    if not val:
        return None
    s_top = max(k[0] for k in val)
    p_top = max(k[1] for k in val if k[0] == s_top)
    orders = sorted(k[2] for k in val if k[:2] == (s_top, p_top))
    n_top = orders[-1]

    def step(other):
        """Change from the basis `other` to the largest one, at the highest order both have."""
        common = [n for n in orders if (*other, n) in val]
        if not common:
            return None
        n = max(common)
        return val[(s_top, p_top, n)] - val[(*other, n)], n

    p_below = [k[1] for k in val if k[0] == s_top and k[1] < p_top]
    s_below = [k[0] for k in val if k[0] < s_top and k[1] == p_top]
    if not p_below or not s_below or len(orders) < 2:
        return None
    step_p, step_s = step((s_top, max(p_below))), step((max(s_below), p_top))
    if step_p is None or step_s is None:
        return None
    step_q = val[(s_top, p_top, n_top)] - val[(s_top, p_top, orders[-2])]
    noise = noise_term(name, s_top, p_top)
    if noise is None:
        return None
    u = 2 * abs(step_p[0]) + 2 * abs(step_s[0]) + 2 * abs(step_q) + noise
    return val[(s_top, p_top, n_top)], u, {
        "noise": noise,
        "omega_S": s_top, "omega_P": p_top, "n": n_top, "omega_P_prev": max(p_below), "step_P": step_p[0],
        "order_P": step_p[1], "omega_S_prev": max(s_below), "step_S": step_s[0], "order_S": step_s[1],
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
        group.sort(key=lambda r: r["omega_P"])
        for lo, hi in zip(group[:-1], group[1:]):
            for column in ("plain", "smooth_second_order"):
                if not Decimal(hi[column]) < Decimal(lo[column]):
                    problems.append(f"{column} does not fall from Omega_P = {lo['omega_P']} to {hi['omega_P']} at {key}")
    return problems


def table(data):
    lines = ["Helium 2^3S: E_B = (2/3) <Q_B G Q_B> and E_C = (1/3) <Q_C G Q_C> (alpha^6 m), second-order sums over",
             "3P^e and 1P^e states (estimates). plain: the sum as defined. transformed: second-order part of the",
             "regularized function, minus 2 <f|U>, plus <g|U> (spin_second_order.py; NOTES.md 12c).",
             "'rule': the quadrature rule, H5's symmetric_rule or ea_prime.log_rule (more panels at the nuclei).", ""]
    for name in NAMES:
        rows = data["rows"][name]
        lines += [f"E_{name}", "rule      Omega_S Omega_P  N_P  order  plain            transformed      second-order     "
                  "<f|U>            <g|U>"]
        for r in rows:
            lines.append(f"{r['rule']:9s} {r['omega_S']:7d} {r['omega_P']:7d} {r['N_P']:4d}  {r['quadrature_n']:5d}  "
                         f"{Decimal(r['plain']):<16.9f} {Decimal(r['transformed']):<16.9f} "
                         f"{Decimal(r['smooth_second_order']):<16.9f} {Decimal(r['X_f']):<16.9f} {Decimal(r['X_g']):<16.9f}")
        rule = apply_rule(rows, name)
        if rule is None:
            lines.append("Value by the rule: not available (needs two Omega_P, two Omega_S, two orders and the noise diagnostic).")
        else:
            value, u, p = rule
            lines += [f"Value by the rule (module docstring): E_{name} = {value:.9f}, u = {u:.1e}",
                      f"  largest basis Omega_S = {p['omega_S']}, Omega_P = {p['omega_P']} at order {p['n']}; "
                      f"step from Omega_P = {p['omega_P_prev']}: {p['step_P']:+.2e} (order {p['order_P']}); "
                      f"step from Omega_S = {p['omega_S_prev']}: {p['step_S']:+.2e} (order {p['order_S']}); "
                      f"quadrature step (order {p['orders'][0]} -> {p['orders'][1]}): {p['step_quadrature']:+.2e}; "
                      f"noise term (relative {NOISE_EPS} on the right-hand side): {p['noise']:.1e}"]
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
    values, us = {}, {}
    for name in NAMES:
        rule = apply_rule(data["rows"][name], name)
        if rule is not None:
            values[f"E_{name}"] = f"{rule[0]:.12f}"
            us[f"E_{name}"] = f"{rule[1]:.2e}"
    if values:
        data["values"], data["u"] = values, us
    if args.add:
        STORE.write_text(json.dumps(data, indent=1) + "\n")
    text = table(data)
    print(text, end="")
    (HERE / "spin_second_order_23S.txt").write_text(text)


if __name__ == "__main__":
    main()
