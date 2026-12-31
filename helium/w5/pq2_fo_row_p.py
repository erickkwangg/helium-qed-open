#!/usr/bin/env python3
"""Task W5, run 82: the 3F^o (Q_D) spin row of PYP21 Table 3 for helium 2^3P by PT1's transformed sum with stage
D12's u_D, rule PQ2 (estimates).

    python helium/w5/pq2_fo_row_p.py rows --omega 10 --omega-f 6 --n 8 --out helium/w5/pq2_rows/pq2_O10_F6_n8.json
    python helium/w5/pq2_fo_row_p.py value          # rule PQ2 on helium/w5/pq2_rows/*.json

What is computed: fo_transformed_qd_p.py (run 81; its docstring has the identity, the normalization and the
built-in checks A to F). The row is rules PS3 to PS6's 3F^o (Q_D) row (ps3_fo_rows_p.py ... ps6_fo_omega11_p.py):
row = (1/(3 pi)) T_3Fo, T_3Fo the Q_D x Q_D sum restricted to the 3F^o family, normalized as
sum_i <Psi^i|Psi^i> = 1, entering E_SE^sec twice (Q'_D = 2 Q_D); the same state, family, basis, quadrature and
conventions. Only the way the second-order sum is taken differs: PS3 to PS6's is a plain sum (PS6's value, the
row in use since rule S17: -0.000456968967, u 5.20e-5 from a power-law tail, p = 0.66), this is PT1's
transformed sum with u = T3(u_D), as rule PQ1 (run 79) did for the 3P^o (Q_D) row.

RULE PQ2 (written and pushed before any production row; PREREGISTRATION.md section 2; PQ1's form):
  - Production rows, fixed now: fo_transformed_qd_p.row with quadrature ea_prime.log_rule, double precision,
    prec 512, chunk 1500, noise size 1e-13 (seed 20261232, PS3's for 3F^o), check D's y PT1's (pt_transformed_p.
    Y_SEED), check B on, at (Omega of the state, Omega_F, quadrature order) in
        the 3F^o sequence at the value's state: (10, 4, 8), (10, 5, 8), (10, 6, 8);
        a state step:        (8, 6, 8)  against (10, 6, 8) (PS3's pair);
        a quadrature order:  (6, 2, 10) against (6, 2, 8) (PS2's pair; PS3's (10, 6, 10) would take about 33
                             minutes, over the sandbox's limit, NOTES 90i),
    each in a process of its own, one thread each. Nothing else counts; run 81's scratch trials (fo_trials/) are
    not production rows. The plain rows are printed and checked against the committed PS2 and PS3 rows (check E);
    they are never used as the value.
  - Value: the transformed row V(10, 6, 8).
  - u, added linearly:
      the basis term, the largest of: twice |D6| (D6 = V(10, 6, 8) - V(10, 5, 8)); the geometric tail
        |D6| rho/(1 - rho), rho = |D6/D5|, D5 = V(10, 5, 8) - V(10, 4, 8); and, when D5 and D6 have the same
        sign, the power tail |c| 6^-p of V = V_inf + c Omega_F^-p through the rows at Omega_F = 4, 5, 6 (PQ1's
        formula in Omega_F; if no p > 0 fits, that is if rho >= ln(6/5)/ln(5/4) = 0.8171, the rule gives no
        value);
      the state term: 4 |V(10, 6, 8) - V(8, 6, 8)| (PS3's, PS1's 1/Omega judgment for a step of two at 10);
      the quadrature term: twice |V(6, 2, 10) - V(6, 2, 8)|;
      the noise term: |row from the perturbed vector - row| at (10, 6, 8).
    (One source, so the form is symmetric: there is no asymmetry term.)
  - Checks; if any of (1) to (9) fails, the rule gives no value:
    (1) the quadrature gives the state's norm, |norm_ratio - 1| <= 1e-6, in every production row;
    (2) check A: the splits X = rebuild(parts) and u_D = rebuild(parts) hold to 1e-12 (relative), every row;
    (3) check B: the source vectors by the two projections, max |difference| <= 1e-10 x their scale, every row;
    (4) check C: s_g by the Laplacian and the kinetic routes, max |difference| <= 1e-3 x the scale of s_g in
        the rows of order 8 and <= 1e-4 x in the row of order 10 (PT1's and PQ1's limits);
    (5) check D: with u = sum y_m B_m, s_g equals (H - E S) y (factor 1 for 3F^o) to 1e-4 relative and the
        transformed sum equals the plain sum to 1e-3 relative (of |T_y| + |its correction|) in every row (PT1's
        and PQ1's limits);
    (6) check E: the plain rows equal the committed plain 3F^o (Q_D) rows of PS2 or PS3 at the same
        (Omega, Omega_F, order) to 1e-12, every row (all six have one; this tests the normalization);
    (7) T < 0 and T_plain < 0 in every production row (G' is negative definite on 3F^o, which does not contain
        2^3P); and rho < 1 (the steps shrink);
    (8) |D6| is smaller than the plain rows' |D6| (the transformation helps), and the noise term is at most
        1 % of |value|;
    (9) value - u <= -0.000456968967, PS6's committed plain row at (10, 11, 8) (ps6_rows/ps6_O10_F11_n8.json;
        the code takes it to all its digits): the plain sum in a basis is an
        upper bound on the exact sum (the variational property of the reduced resolvent, up to the state's
        error), so PQ2's interval must reach below the lowest committed plain row at the value's state.
    A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.
  - Reading RA, not a check: PQ2's value against PS6's (ps6_value.json): 'consistent' if they differ by at most
    the sum of their u, else 'inconsistent'. Both estimate the same sum; PS6's u is a power-law extrapolation.
  - Use: if PQ2 gives a value and its u is below PS6's (5.20e-5), a later rule, pushed before its values, may put
    PQ2's value and u in place of PS6's 3F^o (Q_D) row in the 2^3P assembly (S_spin, still counted twice, as
    PS6's), whatever RA reads; it must report RA. If PQ2's u is not below PS6's, PS6's row stays in use.
  - Forecast (from run 81's four scratch trials and timing probe, not a check): checks (1) to (9) pass, check D's
    transformed = plain at (10, 6, 8) between 1e-5 and 1e-3 (it grew from 1.1e-5 to 3.8e-5 between the two
    larger trials, so this is the check most at risk); the transformed rows fall with Omega_F and lie below the
    plain rows; V(10, 6, 8) between -0.000510 and -0.000485; rho below 0.80 (the plain rows' rho at Omega_F 4,
    5, 6 is 0.768); the basis term the largest part of u; u between 5e-6 and 6e-5, more likely than not below
    PS6's 5.20e-5; the state and quadrature terms each below 1e-6; RA 'consistent'; the (10, 6, 8) row in under
    30 minutes with the others beside it (the probe: about 23).

Not blind. Known when this rule was written: PS2's to PS6's plain 3F^o rows, values and u (among them the plain
rows at the production sizes: -0.000372092282 (6, 2, 8), -0.000372092282 (6, 2, 10), -0.000411191181
(10, 4, 8), -0.000422965223 (10, 5, 8), -0.000432008134 (10, 6, 8), -0.000432008876 (8, 6, 8); PS6's value
-0.000456968967, u 5.20e-5), rule PQ1 and its results (P-295, P-296), and run 81's tool, its four scratch
trials (transformed rows -0.000477496 (3, 2, 4), -0.000477521 (3, 2, 6), -0.000476957 (6, 2, 8), -0.000484860
(8, 3, 8); checks in NOTES 90d) and its timing probe (NOTES 90i). So the transformed row at (6, 2, 8) is known in
advance from the trial at the same sizes (-0.000476957392; the code is unchanged since df8dc16, so the
production row should repeat it). Not opened in this run: the printed 3F^o (Q_D) row of Table 3 and every
earlier comparison with it. The comparison with the printed row is left to the per-term table, after a later
rule puts this row in use.
"""

import argparse
import json
import math
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fo_transformed_qd_p as fo  # noqa: E402

ROWS_DIR = HERE / "pq2_rows"
VALUE_FILE = HERE / "pq2_value.json"
OUTPUT_FILE = HERE / "pq2_value_output.txt"
PS6_VALUE_FILE = HERE / "ps6_value.json"
SEQUENCE = ((10, 4, 8), (10, 5, 8), (10, 6, 8))
STATE_PAIR = ((8, 6, 8), (10, 6, 8))
ORDER_PAIR = ((6, 2, 10), (6, 2, 8))
PRODUCTION = SEQUENCE + ((8, 6, 8), (6, 2, 10), (6, 2, 8))
VALUE_ROW = (10, 6, 8)
CHUNK = 1500
PREC = 512
NOISE_EPS = 1e-13
CHECK_E_LIMIT = 1e-12
PLAIN_BOUND = -0.0004569689669022583    # PS6's committed plain row at (10, 11, 8), ps6_rows/ps6_O10_F11_n8.json
P_LIMIT = math.log(6 / 5) / math.log(5 / 4)


def row_file(key):
    return ROWS_DIR / f"pq2_O{key[0]}_F{key[1]}_n{key[2]}.json"


def run_row(omega, omega_f, n, out):
    key = (omega, omega_f, n)
    if key not in PRODUCTION:
        raise SystemExit(f"{key} is not a production row of rule PQ2")
    data = fo.row(omega, omega_f, n=n, chunk=CHUNK, prec=PREC, noise_eps=NOISE_EPS, check_b=True)
    data["quadrature_rule"] = data.pop("rule")           # 'log': ea_prime.log_rule
    data["rule"] = "PQ2"
    pathlib.Path(out).write_text(json.dumps(data, indent=1, default=float) + "\n")


def load_rows(directory=ROWS_DIR):
    rows = {}
    for key in PRODUCTION:
        f = pathlib.Path(directory) / row_file(key).name
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule PQ2 gives no value")
        d = json.loads(f.read_text())
        if (d["omega"], d["omega_f"], d["quadrature_n"]) != key or d["chunk"] != CHUNK \
                or d["noise_eps"] != NOISE_EPS or not d["check_b"] or not d["y_default"] or d["rule"] != "PQ2" \
                or d["row_label"] != "3Fo (Q_D)" or d.get("quadrature_rule") != "log":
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
    for key, d in rows.items():
        x = d["form"]["checkC_rel"]
        if key[2] == 8:
            worst8 = max(worst8, x)
            ok &= x <= 1e-3
        else:
            worst10 = max(worst10, x)
            ok &= x <= 1e-4
    out["(4) check C"] = (bool(ok), f"max relative difference {worst8:.1e} (order 8), {worst10:.1e} (order 10)")
    sg = max(d["form"]["checkD_sg_dev"] for d in rows.values())
    tt = max(d["form"]["checkD_T_rel"] for d in rows.values())
    out["(5) check D"] = (sg <= 1e-4 and tt <= 1e-3, f"s_g {sg:.1e}, transformed = plain {tt:.1e} (relative)")
    have = all(d["reference_plain_dev"] is not None for d in rows.values())
    devs = [abs(d["reference_plain_dev"]) for d in rows.values() if d["reference_plain_dev"] is not None]
    worst_e = max(devs) if devs else None
    out["(6) check E"] = (bool(have and worst_e <= CHECK_E_LIMIT),
                          f"committed plain rows found for all rows: {have}; max |plain - committed| = "
                          + ("none" if worst_e is None else f"{worst_e:.1e}"))
    return out


def basis_term(v4, v5, v6):
    """PQ1's basis term in Omega_F: the term, rho, D5, D6, the power tail and p; the term is None if no power law
    fits."""
    d5, d6 = v5 - v4, v6 - v5
    rho = abs(d6 / d5) if d5 else math.inf
    geo = abs(d6) * rho / (1 - rho) if rho < 1 else math.inf
    power, p = None, None
    if d5 * d6 > 0:
        if rho >= P_LIMIT:
            return None, rho, d5, d6, None, None
        lo, hi = 1e-9, 60.0

        def ratio(q):
            return (6**-q - 5**-q) / (5**-q - 4**-q)

        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if ratio(mid) > rho:
                lo = mid
            else:
                hi = mid
        p = 0.5 * (lo + hi)
        power = abs(d6 / (6**-p - 5**-p)) * 6**-p
    return max(2 * abs(d6), geo, power or 0.0), rho, d5, d6, power, p


def apply_rule(rows, ps6_value=None):
    if ps6_value is None:
        d = json.loads(PS6_VALUE_FILE.read_text())
        ps6_value = {"value": d["value"], "u": d["u"]}
    checks = global_checks(rows)
    ok_all = all(p for p, _ in checks.values())
    v = {k: rows[k]["row"]["row"] for k in PRODUCTION}
    vp = {k: rows[k]["row"]["row_plain"] for k in PRODUCTION}
    basis, rho, d5, d6, power, p = basis_term(*(v[k] for k in SEQUENCE))
    d6p = vp[SEQUENCE[2]] - vp[SEQUENCE[1]]
    state = 4 * abs(v[STATE_PAIR[1]] - v[STATE_PAIR[0]])
    quad = 2 * abs(v[ORDER_PAIR[0]] - v[ORDER_PAIR[1]])
    noise = abs(rows[VALUE_ROW]["row"]["row_noise"] - v[VALUE_ROW])
    value = v[VALUE_ROW]
    u = (basis + state + quad + noise) if basis is not None else None
    neg = all(rows[k]["form"]["T"] < 0 and rows[k]["form"]["T_plain"] < 0 for k in PRODUCTION)
    c7 = bool(neg and rho < 1)
    c8 = bool(abs(d6) < abs(d6p) and noise <= 0.01 * abs(value))
    c9 = bool(u is not None and value - u <= PLAIN_BOUND)
    checks["(7) negative, rho < 1"] = (c7, f"T, T_plain < 0 in every row: {neg}; rho = {rho:.3f}")
    checks["(8) helps, noise small"] = (c8, f"|D6| {abs(d6):.2e} against plain {abs(d6p):.2e}; noise "
                                            f"{noise:.1e} against 1 % of |value| {0.01 * abs(value):.1e}")
    checks["(9) below the plain bound"] = (c9, "value - u = " + ("none" if u is None else f"{value - u:.12f}")
                                           + f" against PS6's plain (10, 11, 8) row {PLAIN_BOUND:.12f}")
    ok = ok_all and c7 and c8 and c9 and basis is not None
    d_ps6 = value - ps6_value["value"]
    ra = None
    if ok:
        ra = "consistent" if abs(d_ps6) <= u + ps6_value["u"] else "inconsistent"
    use = bool(ok and u < ps6_value["u"])
    result = {"value": value if ok else None, "u": u if ok else None, "candidate_value": value, "candidate_u": u,
              "u_parts": {"basis": basis, "state": state, "quadrature": quad, "noise": noise},
              "power_tail": power, "p": p, "rho": rho, "D5": d5, "D6": d6, "D6_plain": d6p,
              "rows": {",".join(map(str, k)): v[k] for k in PRODUCTION},
              "rows_plain": {",".join(map(str, k)): vp[k] for k in PRODUCTION},
              "corrections": {",".join(map(str, k)): rows[k]["form"]["correction"] for k in PRODUCTION},
              "ps6_value": ps6_value["value"], "ps6_u": ps6_value["u"], "minus_ps6": d_ps6, "RA": ra,
              "u_below_ps6": use}
    lines = ["Rule PQ2: the 3F^o (Q_D) spin row of 2^3P by PT1's transformed sum with u = T3(u_D) (estimates)", "",
             "Checks:"]
    for name, (passed, detail) in checks.items():
        lines.append(f"  {name}: {'pass' if passed else 'FAIL'} ({detail})")
    lines += ["", "3Fo (Q_D): rows (Omega, Omega_F, order) -> transformed | plain | correction"]
    for k in PRODUCTION:
        kk = ",".join(map(str, k))
        lines.append(f"    ({kk}): {v[k]:.12f} | {vp[k]:.12f} | {rows[k]['form']['correction']:.6e}")
    pt_ = "none" if power is None else f"{power:.2e} (p = {p:.2f})"
    lines.append(f"  D5 = {d5:.3e}, D6 = {d6:.3e} (plain {d6p:.3e}), rho = {rho:.3f}, power tail {pt_}")
    parts = ", ".join(f"{k} {'none' if x is None else f'{x:.2e}'}" for k, x in result["u_parts"].items())
    cu = "none" if u is None else f"{u:.2e}"
    lines.append(f"  candidate {value:.12f}, u {cu} ({parts})")
    verdict = "no value" if result["value"] is None else f"value {value:.12f}, u {u:.2e}"
    lines.append(f"  => 3Fo (Q_D): {verdict}")
    lines.append(f"  RA: PQ2 - PS6 = {d_ps6:+.3e} (PS6 {ps6_value['value']:.12f}, u {ps6_value['u']:.2e}): "
                 + (ra if ra else "not formed (no value)"))
    lines.append("  Use clause: u below PS6's u: " + ("yes, a later rule may put PQ2's row in use" if use
                                                       else "no, PS6's row stays in use"))
    return {"rule": "PQ2", "checks": {k: [bool(x), d] for k, (x, d) in checks.items()}, "row": "3Fo (Q_D)",
            "result": result}, "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rows")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--omega-f", type=int, required=True)
    r.add_argument("--n", type=int, required=True)
    r.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args()
    if args.cmd == "rows":
        run_row(args.omega, args.omega_f, args.n, args.out)
    else:
        data, text = apply_rule(load_rows())
        VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
        OUTPUT_FILE.write_text(text)
        print(text, end="")


if __name__ == "__main__":
    main()
