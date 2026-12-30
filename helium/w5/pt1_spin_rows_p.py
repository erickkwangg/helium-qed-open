#!/usr/bin/env python3
"""Task W5, run 44: the 3P^o (Q_B) and 1P^o (Q_C) spin rows of PYP21 Table 3 for helium 2^3P by a transformed
sum, rule PT1 (estimates).

    python helium/w5/pt1_spin_rows_p.py rows --omega 8 --n 8 --out helium/w5/pt1_rows/pt1_O8_n8.json
    python helium/w5/pt1_spin_rows_p.py value          # rule PT1 on helium/w5/pt1_rows/*.json

What is computed: pt_transformed_p.py (its docstring has the identity, the weak form, the choice of u and the
built-in checks A to F). The rows are those of rule PS1 (ps1_spin_rows_p.py), row X = (f/pi) T_X with f = 2/3
for Q_B and 1/3 for Q_C, the same normalization and the same unit operators; only the way the second-order sum
is taken differs. PS1's plain sums of these two rows had u 1.9e-3 (3P^o) and 6.0e-4 (1P^o), from slow tails.

Two variants are computed in every row. 'nuclear': u only for the nuclear unit operator (SO1's choice for Q_C).
'full': also Q_B's electron-electron u (pt_transformed_p: w/(2 r) in place of 1/r^3). For Q_C the two are the
same. Both are exact rewritings of the same sum, so both estimate the same row. Two scratch trials at small bases
(Omega = 4 and 5, order 8; never production rows, recorded in NOTES 53) showed: the 1P^o row moved by 1.1e-6
between them; for 3P^o the nuclear-nuclear entry moved by 4e-5 (the plain sum's by 2.8e-3), but the
electron-electron entry moved by -2.9e-3 in 'full' and by -1.8e-3 (as the plain sum) in 'nuclear', and the
3P^o rows moved by -2.95e-4 ('nuclear'), -4.85e-4 ('full') and -6.1e-4 (plain). Which variant converges
better at the production bases is not known, so the rule decides by u, fixed now.

RULE PT1 (written and pushed before any production row; PREREGISTRATION.md section 2):
  - Production rows, fixed now: pt_transformed_p.row with quadrature ea_prime.log_rule, double precision,
    chunk 1500, noise size 1e-13 (seed 20261231), check D's y from seed 20261230, check B on, at
        (Omega, order) in {(6, 8), (8, 8), (10, 8), (6, 10)}.
    Nothing else counts. The plain rows are printed and checked against PS1's; they are never used.
  - Value of each row (3P^o, 1P^o): the transformed row at (10, 8) of the variant with the smaller u below
    (for 1P^o the variants are the same: 'nuclear' is used); the other variant is recorded with its u.
  - u of each row and variant, added linearly:
      the basis term, the largest of: twice |D10| (D10 = V(10, 8) - V(8, 8)); the geometric tail
        |D10| rho/(1 - rho), rho = |D10/D8|, D8 = V(8, 8) - V(6, 8); and, when D8 and D10 have the same sign,
        the power tail |c| 10^-p of V = V_inf + c Omega^-p through the rows at Omega = 6, 8, 10 (PS1's
        formula; if no p > 0 fits, that is if rho >= ln(10/8)/ln(8/6), the variant has no value);
      the quadrature term: twice |V(6, 10) - V(6, 8)|;
      the noise term: |row from the perturbed vectors - row| at (10, 8);
      half the |asymmetry| at (10, 8).
  - Checks; if (1) to (6) fail, the rule gives no value for either row; if (7) or (8) fails for a variant,
    that variant has no value; if (9) fails, the row has no value:
    (1) the quadrature gives the state's norm, |norm_ratio - 1| <= 1e-6, in every production row;
    (2) check A: the source's vector part by the two routes, max |difference| <= 1e-12 x its scale, every row;
    (3) check B: the source vectors by the two projections, max |difference| <= 1e-10 x their scale, every row;
    (4) check C: s_g by the Laplacian and the kinetic routes, max |difference| <= 1e-3 x the scale of s_g in
        the rows of order 8 and <= 1e-4 x in the row of order 10 (the kinetic route's quadrature error, 4e-5
        relative at Omega = 5 and order 8 in the trial, falls fast with the order);
    (5) check D: with u = sum y_m B_m, s_g equals 3 (H - E S) y to 1e-4 relative and the transformed sum equals
        the plain sum to 1e-3 relative (of the forms' scale) in every row;
    (6) check E: the plain rows equal PS1's committed rows at the same Omega and order to 1e-9, every row;
    (7) for each variant, in every production row: the transformed forms satisfy Cauchy-Schwarz,
        (Q' x Q)^2 <= (Q x Q)(Q' x Q'), and Q x Q, Q' x Q' < 0; and rho < 1 (the steps shrink);
    (8) for each variant: |D10| is smaller than the plain row's |D10| (the transformation helps), and the
        noise term and half the asymmetry are each at most 1 % of |value|;
    (9) for 3P^o, if both variants have a value: they agree within the sum of their u (they estimate the same
        sum).
A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.

Not blind. Known when this rule was written: the printed rows (3P^o -0.008025, 1P^o -0.028515), M3's reading
(each about half its labelled sum; NOTES 15d), PS1's values and u, and the two scratch trials (Omega = 4 and 5,
order 8): 3P^o 'nuclear' -0.014548031, -0.014843123, 'full' -0.015032601, -0.015517431, plain -0.012570175,
-0.013175835; 1P^o (both variants) -0.057031071, -0.057029924, plain -0.056017555, -0.056188046. The comparison
with PS1 and with the printed rows is a separate script, written and run after this rule's values are pushed.
"""

import argparse
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pt_transformed_p as pt  # noqa: E402

ROWS_DIR = HERE / "pt1_rows"
VALUE_FILE = HERE / "pt1_value.json"
OUTPUT_FILE = HERE / "pt1_value_output.txt"
PRODUCTION = ((6, 8), (8, 8), (10, 8), (6, 10))
VALUE_ROW = (10, 8)
CHUNK = 1500
NOISE_EPS = 1e-13
LABELS = ("3Po", "1Po")


def row_file(key):
    return ROWS_DIR / f"pt1_O{key[0]}_n{key[1]}.json"


def run_row(omega, n, out):
    key = (omega, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PT1")
    data = pt.row(omega, n=n, chunk=CHUNK, noise_eps=NOISE_EPS, check_b=True)
    data["rule"] = "PT1"
    pathlib.Path(out).write_text(json.dumps(data, indent=1, default=float) + "\n")


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = pathlib.Path(directory) / row_file(key).name
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PT1 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["quadrature_n"]) != key or d["chunk"] != CHUNK or d["noise_eps"] != NOISE_EPS \
                or not d["check_b"] or d["rule"] != "PT1":
            raise SystemExit(f"{f.name} is not the production row {key}")
        rows[key] = d
    return rows


def global_checks(rows):
    """Checks (1) to (6): name -> (passed, detail)."""
    out = {}
    worst = max(abs(d["norm_ratio"] - 1) for d in rows.values())
    out["(1) norm"] = (worst <= 1e-6, f"max |norm_ratio - 1| = {worst:.1e}")
    worst = max(d["checkA_dev"] / d["checkA_scale"] for d in rows.values())
    out["(2) check A"] = (worst <= 1e-12, f"max relative difference {worst:.1e}")
    vals = [d["forms"][v][lab]["checkB_dev"] / d["forms"][v][lab]["checkB_scale"]
            for d in rows.values() for v in d["forms"] for lab in LABELS]
    out["(3) check B"] = (max(vals) <= 1e-10, f"max relative difference {max(vals):.1e}")
    ok, worst8, worst10 = True, 0.0, 0.0
    for (om, n), d in rows.items():
        for v in d["forms"]:
            for lab in LABELS:
                x = d["forms"][v][lab]["checkC_rel"]
                if n == 8:
                    worst8 = max(worst8, x)
                    ok &= x <= 1e-3
                else:
                    worst10 = max(worst10, x)
                    ok &= x <= 1e-4
    out["(4) check C"] = (ok, f"max relative difference {worst8:.1e} (order 8), {worst10:.1e} (order 10)")
    sg = max(d["forms"][v][lab]["checkD_sg_dev"] for d in rows.values() for v in d["forms"] for lab in LABELS)
    tt = max(d["forms"][v][lab]["checkD_T_rel"] for d in rows.values() for v in d["forms"] for lab in LABELS)
    out["(5) check D"] = (sg <= 1e-4 and tt <= 1e-3, f"s_g {sg:.1e}, transformed = plain {tt:.1e} (relative)")
    devs = [abs(x) for d in rows.values() for x in (d["ps1_plain_dev"] or {}).values()]
    have = all(d["ps1_plain_dev"] for d in rows.values())
    out["(6) check E"] = (have and max(devs) <= 1e-9,
                          f"PS1's rows found for all rows: {have}; max |plain - PS1| = {max(devs) if devs else None}")
    return out


P_LIMIT = math.log(10 / 8) / math.log(8 / 6)


def basis_term(v6, v8, v10):
    """The basis term of the rule, rho, D8, D10, the power tail and p; the term is None if no power law fits."""
    d8, d10 = v8 - v6, v10 - v8
    rho = abs(d10 / d8) if d8 else math.inf
    geo = abs(d10) * rho / (1 - rho) if rho < 1 else math.inf
    power, p = None, None
    if d8 * d10 > 0:
        if rho >= P_LIMIT:
            return None, rho, d8, d10, None, None
        lo, hi = 1e-9, 60.0

        def ratio(q):
            return (10**-q - 8**-q) / (8**-q - 6**-q)

        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if ratio(mid) > rho:
                lo = mid
            else:
                hi = mid
        p = 0.5 * (lo + hi)
        power = abs(d10 / (10**-p - 8**-p)) * 10**-p
    return max(2 * abs(d10), geo, power or 0.0), rho, d8, d10, power, p


def variant_value(rows, variant, lab):
    r = {k: rows[k]["rows"][variant][lab] for k in PRODUCTION}
    v = {k: r[k]["row"] for k in PRODUCTION}
    vp = {k: r[k]["row_plain"] for k in PRODUCTION}
    basis, rho, d8, d10, power, p = basis_term(v[(6, 8)], v[(8, 8)], v[(10, 8)])
    d10p = vp[(10, 8)] - vp[(8, 8)]
    quad = 2 * abs(v[(6, 10)] - v[(6, 8)])
    noise = abs(r[VALUE_ROW]["row_noise"] - r[VALUE_ROW]["row"])
    asym = 0.5 * abs(r[VALUE_ROW]["asymmetry"])
    value = v[VALUE_ROW]
    cs = all(r[k]["QpQ"] ** 2 <= r[k]["QQ"] * r[k]["QpQp"] and r[k]["QQ"] < 0 and r[k]["QpQp"] < 0 for k in PRODUCTION)
    c7 = bool(cs and rho < 1)
    c8 = bool(abs(d10) < abs(d10p) and noise <= 0.01 * abs(value) and asym <= 0.01 * abs(value))
    ok = c7 and c8 and basis is not None
    u = (basis + quad + noise + asym) if basis is not None else None
    return {"value": value if ok else None, "u": u if ok else None, "candidate_value": value, "candidate_u": u,
            "u_parts": {"basis": basis, "quadrature": quad, "noise": noise, "half_asymmetry": asym},
            "power_tail": power, "p": p, "rho": rho, "D8": d8, "D10": d10, "D10_plain": d10p,
            "check7": c7, "check8": c8,
            "rows": {f"{k[0]},{k[1]}": v[k] for k in PRODUCTION},
            "rows_plain": {f"{k[0]},{k[1]}": vp[k] for k in PRODUCTION}}


def apply_rule(rows):
    checks = global_checks(rows)
    ok_all = all(p for p, _ in checks.values())
    values = {}
    for lab in LABELS:
        var = {name: variant_value(rows, name, lab) for name in ("nuclear", "full")}
        if lab == "1Po":
            chosen, c9 = "nuclear", True
        else:
            have = [n for n in var if var[n]["value"] is not None]
            chosen = min(have, key=lambda n: var[n]["u"]) if have else None
            c9 = True
            if len(have) == 2:
                c9 = abs(var["nuclear"]["value"] - var["full"]["value"]) <= var["nuclear"]["u"] + var["full"]["u"]
        ok = ok_all and chosen is not None and var[chosen]["value"] is not None and c9
        values[lab] = {"value": var[chosen]["value"] if ok else None, "u": var[chosen]["u"] if ok else None,
                       "variant": chosen, "check9": bool(c9), "variants": var}
    lines = ["Rule PT1: the 3P^o (Q_B) and 1P^o (Q_C) spin rows of 2^3P by a transformed sum (estimates)", "",
             "Checks:"]
    for name, (p, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if p else 'FAIL'} ({detail})")
    lines.append("")
    for lab in LABELS:
        x = values[lab]
        for name, y in x["variants"].items():
            if lab == "1Po" and name == "full":
                continue
            lines.append(f"{lab}, variant '{name}': rows (Omega, order) -> transformed | plain")
            for k in PRODUCTION:
                kk = f"{k[0]},{k[1]}"
                lines.append(f"    ({kk}): {y['rows'][kk]:.12f} | {y['rows_plain'][kk]:.12f}")
            pt_ = "none" if y["power_tail"] is None else f"{y['power_tail']:.2e} (p = {y['p']:.2f})"
            lines.append(f"  D8 = {y['D8']:.3e}, D10 = {y['D10']:.3e} (plain {y['D10_plain']:.3e}), rho = {y['rho']:.3f},"
                         f" power tail {pt_}; checks (7) {'pass' if y['check7'] else 'FAIL'},"
                         f" (8) {'pass' if y['check8'] else 'FAIL'}")
            parts = ", ".join(f"{k} {'none' if v is None else f'{v:.2e}'}" for k, v in y["u_parts"].items())
            cu = "none" if y["candidate_u"] is None else f"{y['candidate_u']:.2e}"
            lines.append(f"  candidate {y['candidate_value']:.12f}, u {cu} ({parts})")
        verdict = "no value" if x["value"] is None else f"value {x['value']:.12f}, u {x['u']:.2e}"
        lines.append(f"  => {lab}: variant '{x['variant']}', check (9) {'pass' if x['check9'] else 'FAIL'}: {verdict}")
        lines.append("")
    return {"rule": "PT1", "checks": {k: [bool(p), d] for k, (p, d) in checks.items()}, "rows": values}, \
        "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rows")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--n", type=int, required=True)
    r.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args()
    if args.cmd == "rows":
        run_row(args.omega, args.n, args.out)
    else:
        data, text = apply_rule(load_rows())
        VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
        OUTPUT_FILE.write_text(text)
        print(text, end="")


if __name__ == "__main__":
    main()
