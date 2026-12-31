#!/usr/bin/env python3
"""Task W5, run 79: the 3P^o (Q_D) spin row of PYP21 Table 3 for helium 2^3P by PT1's transformed sum with stage
D12's u_D, rule PQ1 (estimates).

    python helium/w5/pq1_qd_row_p.py rows --omega 8 --n 8 --out helium/w5/pq1_rows/pq1_O8_n8.json
    python helium/w5/pq1_qd_row_p.py value          # rule PQ1 on helium/w5/pq1_rows/*.json

What is computed: pq_transformed_qd_p.py (its docstring has the identity, the normalization and the built-in
checks A to F). The row is rule PS2's 3P^o (Q_D) row (ps2_qd_rows_p.py): row = (1/(3 pi)) T_P, T_P the Q_D x Q_D
sum restricted to the 3P^o family, normalized as sum_i <Psi^i|Psi^i> = 1, entering E_SE^sec twice (Q'_D = 2 Q_D);
the same state, family, quadrature and conventions. Only the way the second-order sum is taken differs: PS2's
is a plain sum (u 3.74e-5 from a power-law tail, p = 0.84), this is PT1's transformed sum with u = T1(u_D).

RULE PQ1 (written and pushed before any production row; PREREGISTRATION.md section 2; PT1's form):
  - Production rows, fixed now: pq_transformed_qd_p.row with quadrature ea_prime.log_rule, double precision,
    chunk 1500, noise size 1e-13 (seed 20261231), check D's y PT1's (seed 20261230), check B on, at
        (Omega, order) in {(6, 8), (8, 8), (10, 8), (6, 10)},
    each in a process of its own, one thread each. Nothing else counts. The plain rows are printed and checked
    against PS2's (check E); they are never used as the value.
  - Value: the transformed row at (10, 8).
  - u, added linearly:
      the basis term, the largest of: twice |D10| (D10 = V(10, 8) - V(8, 8)); the geometric tail
        |D10| rho/(1 - rho), rho = |D10/D8|, D8 = V(8, 8) - V(6, 8); and, when D8 and D10 have the same sign,
        the power tail |c| 10^-p of V = V_inf + c Omega^-p through the rows at Omega = 6, 8, 10 (PT1's and PS1's
        formula; if no p > 0 fits, that is if rho >= ln(10/8)/ln(8/6), the rule gives no value);
      the quadrature term: twice |V(6, 10) - V(6, 8)|;
      the noise term: |row from the perturbed vector - row| at (10, 8).
    (One source, so the form is symmetric: there is no asymmetry term.)
  - Checks; if any of (1) to (9) fails, the rule gives no value:
    (1) the quadrature gives the state's norm, |norm_ratio - 1| <= 1e-6, in every production row;
    (2) check A: the splits X = rebuild(parts) and u_D = rebuild(parts) hold to 1e-12 (relative), every row;
    (3) check B: the source vectors by the two projections, max |difference| <= 1e-10 x their scale, every row;
    (4) check C: s_g by the Laplacian and the kinetic routes, max |difference| <= 1e-3 x the scale of s_g in
        the rows of order 8 and <= 1e-4 x in the row of order 10 (PT1's limits);
    (5) check D: with u = sum y_m B_m, s_g equals 3 (H - E S) y to 1e-4 relative and the transformed sum equals
        the plain sum to 1e-3 relative (of |T_y| + |its correction|) in every row (PT1's limits);
    (6) check E: the plain rows equal PS2's committed 3P^o (Q_D) rows at the same Omega and order to 1e-9,
        every row (this tests the normalization 20/27, 20/9);
    (7) T < 0 and T_plain < 0 in every production row (G' is negative definite on the family with 2^3P
        removed); and rho < 1 (the steps shrink);
    (8) |D10| is smaller than the plain row's |D10| (the transformation helps), and the noise term is at most
        1 % of |value|;
    (9) value - u <= V_plain(10, 8): the plain sum in a basis is an upper bound on the exact sum (the variational
        property of the reduced resolvent, up to the state's error), so PQ1's interval must reach below it.
    A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.
  - Reading RA, not a check: PQ1's value against PS2's (ps2_value.json): 'consistent' if they differ by at most
    the sum of their u, else 'inconsistent'. Both estimate the same sum; PS2's u is a power-law extrapolation.
  - Use: if PQ1 gives a value, a later rule, pushed before its values, may put PQ1's value and u in place of PS2's
    3P^o (Q_D) row in the 2^3P assembly (S_spin, still counted twice, as PS2's), whatever RA reads; it must
    report RA.
  - Forecast (from the two scratch trials below, not a check): checks (1) to (9) pass; the transformed rows fall
    with Omega and lie below the plain rows; rho below 0.7757; u below PS2's 3.74e-5; RA 'consistent'; the
    (10, 8) row in under 30 minutes with the others beside it.

Not blind. Known when this rule was written: PS2's rows, value and u (3P^o (Q_D): -0.002378000419 (6, 8),
-0.002390285318 (8, 8), -0.002397970948 (10, 8), -0.002378000427 (6, 10); value -0.002397970948, u 3.74e-5),
PT1's to PT10's method and results, stage D12 and its tool. Two scratch trials of pq_transformed_qd_p.py, never
production rows: (Omega, order) = (3, 4): transformed -0.002356171621, plain -0.002334211502 (equal to
ps_sources.qd_row's 3P^o row at the same basis and order to 9e-19), check C 6.5e-4, check D 1.9e-3 (s_g) and
1.6e-2 (T); (5, 6): transformed -0.002405745245, plain -0.002368657456, check C 7.7e-6, check D 7.4e-5 (s_g) and
2.0e-3 (T); 11 s and 73 s. Not opened in this run: the printed Q_D rows and compare_ps2_output.txt. The
comparison with the printed row is left to the per-term table, after a later rule puts this row in use.
"""

import argparse
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pq_transformed_qd_p as pq  # noqa: E402

ROWS_DIR = HERE / "pq1_rows"
VALUE_FILE = HERE / "pq1_value.json"
OUTPUT_FILE = HERE / "pq1_value_output.txt"
PS2_VALUE_FILE = HERE / "ps2_value.json"
PRODUCTION = ((6, 8), (8, 8), (10, 8), (6, 10))
VALUE_ROW = (10, 8)
CHUNK = 1500
NOISE_EPS = 1e-13
P_LIMIT = math.log(10 / 8) / math.log(8 / 6)


def row_file(key):
    return ROWS_DIR / f"pq1_O{key[0]}_n{key[1]}.json"


def run_row(omega, n, out):
    key = (omega, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PQ1")
    data = pq.row(omega, n=n, chunk=CHUNK, noise_eps=NOISE_EPS, check_b=True)
    data["rule"] = "PQ1"
    pathlib.Path(out).write_text(json.dumps(data, indent=1, default=float) + "\n")


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = pathlib.Path(directory) / row_file(key).name
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PQ1 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["quadrature_n"]) != key or d["chunk"] != CHUNK or d["noise_eps"] != NOISE_EPS \
                or not d["check_b"] or not d["y_default"] or d["rule"] != "PQ1":
            raise SystemExit(f"{f.name} is not the production row {key}")
        rows[key] = d
    return rows


def global_checks(rows):
    """Checks (1) to (6): name -> (passed, detail)."""
    out = {}
    worst = max(abs(d["norm_ratio"] - 1) for d in rows.values())
    out["(1) norm"] = (worst <= 1e-6, f"max |norm_ratio - 1| = {worst:.1e}")
    wx = max(d["checkA_split_X"] for d in rows.values())
    wu = max(d["checkA_split_u"] for d in rows.values())
    out["(2) check A"] = (wx <= 1e-12 and wu <= 1e-12, f"split of X {wx:.1e}, of u_D {wu:.1e} (relative)")
    vals = [d["form"]["checkB_dev"] / d["form"]["checkB_scale"] for d in rows.values()]
    out["(3) check B"] = (max(vals) <= 1e-10, f"max relative difference {max(vals):.1e}")
    ok, worst8, worst10 = True, 0.0, 0.0
    for (om, n), d in rows.items():
        x = d["form"]["checkC_rel"]
        if n == 8:
            worst8 = max(worst8, x)
            ok &= x <= 1e-3
        else:
            worst10 = max(worst10, x)
            ok &= x <= 1e-4
    out["(4) check C"] = (bool(ok), f"max relative difference {worst8:.1e} (order 8), {worst10:.1e} (order 10)")
    sg = max(d["form"]["checkD_sg_dev"] for d in rows.values())
    tt = max(d["form"]["checkD_T_rel"] for d in rows.values())
    out["(5) check D"] = (sg <= 1e-4 and tt <= 1e-3, f"s_g {sg:.1e}, transformed = plain {tt:.1e} (relative)")
    have = all(d["ps2_plain_dev"] is not None for d in rows.values())
    devs = [abs(d["ps2_plain_dev"]) for d in rows.values() if d["ps2_plain_dev"] is not None]
    out["(6) check E"] = (have and max(devs) <= 1e-9,
                          f"PS2's rows found for all rows: {have}; max |plain - PS2| = {max(devs) if devs else None}")
    return out


def basis_term(v6, v8, v10):
    """PT1's basis term, rho, D8, D10, the power tail and p; the term is None if no power law fits."""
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


def apply_rule(rows, ps2_value=None):
    if ps2_value is None:
        ps2_value = json.loads(PS2_VALUE_FILE.read_text())["rows"]["3Po"]
    checks = global_checks(rows)
    ok_all = all(p for p, _ in checks.values())
    v = {k: rows[k]["row"]["row"] for k in PRODUCTION}
    vp = {k: rows[k]["row"]["row_plain"] for k in PRODUCTION}
    basis, rho, d8, d10, power, p = basis_term(v[(6, 8)], v[(8, 8)], v[(10, 8)])
    d10p = vp[(10, 8)] - vp[(8, 8)]
    quad = 2 * abs(v[(6, 10)] - v[(6, 8)])
    noise = abs(rows[VALUE_ROW]["row"]["row_noise"] - v[VALUE_ROW])
    value = v[VALUE_ROW]
    u = (basis + quad + noise) if basis is not None else None
    neg = all(rows[k]["form"]["T"] < 0 and rows[k]["form"]["T_plain"] < 0 for k in PRODUCTION)
    c7 = bool(neg and rho < 1)
    c8 = bool(abs(d10) < abs(d10p) and noise <= 0.01 * abs(value))
    c9 = bool(u is not None and value - u <= vp[VALUE_ROW])
    checks["(7) negative, rho < 1"] = (c7, f"T, T_plain < 0 in every row: {neg}; rho = {rho:.3f}")
    checks["(8) helps, noise small"] = (c8, f"|D10| {abs(d10):.2e} against plain {abs(d10p):.2e}; noise "
                                            f"{noise:.1e} against 1 % of |value| {0.01 * abs(value):.1e}")
    checks["(9) below the plain bound"] = (c9, "value - u = " + ("none" if u is None else f"{value - u:.12f}")
                                           + f" against V_plain(10, 8) = {vp[VALUE_ROW]:.12f}")
    ok = ok_all and c7 and c8 and c9 and basis is not None
    d_ps2 = value - ps2_value["value"]
    ra = None
    if ok:
        ra = "consistent" if abs(d_ps2) <= u + ps2_value["u"] else "inconsistent"
    result = {"value": value if ok else None, "u": u if ok else None, "candidate_value": value, "candidate_u": u,
              "u_parts": {"basis": basis, "quadrature": quad, "noise": noise},
              "power_tail": power, "p": p, "rho": rho, "D8": d8, "D10": d10, "D10_plain": d10p,
              "rows": {f"{k[0]},{k[1]}": v[k] for k in PRODUCTION},
              "rows_plain": {f"{k[0]},{k[1]}": vp[k] for k in PRODUCTION},
              "corrections": {f"{k[0]},{k[1]}": rows[k]["form"]["correction"] for k in PRODUCTION},
              "ps2_value": ps2_value["value"], "ps2_u": ps2_value["u"], "minus_ps2": d_ps2, "RA": ra}
    lines = ["Rule PQ1: the 3P^o (Q_D) spin row of 2^3P by PT1's transformed sum with u = T1(u_D) (estimates)", "",
             "Checks:"]
    for name, (passed, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if passed else 'FAIL'} ({detail})")
    lines += ["", "3Po (Q_D): rows (Omega, order) -> transformed | plain | correction"]
    for k in PRODUCTION:
        kk = f"{k[0]},{k[1]}"
        lines.append(f"    ({kk}): {v[k]:.12f} | {vp[k]:.12f} | {rows[k]['form']['correction']:.6e}")
    pt_ = "none" if power is None else f"{power:.2e} (p = {p:.2f})"
    lines.append(f"  D8 = {d8:.3e}, D10 = {d10:.3e} (plain {d10p:.3e}), rho = {rho:.3f}, power tail {pt_}")
    parts = ", ".join(f"{k} {'none' if x is None else f'{x:.2e}'}" for k, x in result["u_parts"].items())
    cu = "none" if u is None else f"{u:.2e}"
    lines.append(f"  candidate {value:.12f}, u {cu} ({parts})")
    verdict = "no value" if result["value"] is None else f"value {value:.12f}, u {u:.2e}"
    lines.append(f"  => 3Po (Q_D): {verdict}")
    lines.append(f"  RA: PQ1 - PS2 = {d_ps2:+.3e} (PS2 {ps2_value['value']:.12f}, u {ps2_value['u']:.2e}): "
                 + (ra if ra else "not formed (no value)"))
    return {"rule": "PQ1", "checks": {k: [bool(x), d] for k, (x, d) in checks.items()}, "row": "3Po (Q_D)",
            "result": result}, "\n".join(lines) + "\n"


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
