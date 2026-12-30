#!/usr/bin/env python3
"""Task W5, run 25: Q57 = <1/r1^4> (regularized) of helium 2^3P on larger bases, by rule QP1 (estimates).

    python helium/w5/qp1_q57_p.py rows --omega 16 --n 10 --out helium/w5/qp1_rows/omega16_n10.json
    python helium/w5/qp1_q57_p.py value      # rule QP1 on helium/w5/qp1_rows/*.json

Why. Rules S6 and S7 (E_SE and the total of the four radiative terms) take Q57 of 2^3P from H5
(helium/checks/h5/assemble_h5.json: 24.525 819 932, u 3.08e-4, the row at Omega = 12 of
helium/checks/h5/q57_log.py). In S7's u for 2^3P that is the largest part (4.1e-3 alpha^7 m of 1.06e-2,
NOTES 27 and 33f item 4). H5's route stopped at Omega = 12 although the 2^3P state has been solved up to
Omega = 18. Its rows at Omega = 8, 10, 12 fall by factors of about 0.23 and 0.27 per step, so rows at
Omega = 14 and 16 should shrink the basis part of u severalfold.

The route is H5's, unchanged: q57_log.run_one (integration by parts, ea_prime.log_rule; its docstring
gives the identities, checked in tests/test_h5_q57_log.py), on the state from states.solve_state
(prec 512 bits, H3's and H5's solver and exponent sets). This file adds only the rows at larger Omega,
a reproduction check and the rule. It writes into helium/w5/ only; H5's files are not touched.

RULE QP1 (written and pushed before any of its rows existed; PREREGISTRATION.md section 2, in the form of
H5's rule for Q57, extended to Omega = 16):
  - Production rows, fixed now (Omega, quadrature order n), double precision: (12, 10), (14, 10),
    (16, 10), (16, 8). Nothing else counts. H5's rows (q57_log_23P.json) and run 1's subtraction-route
    rows at Omega = 14, 16, 18 (results_h5_23P.json) enter neither the value nor u; H5's Omega = 12 row
    is used only in check (2).
  - Value: Q57 (the basis' own f'(0), column "Q57") of the row (16, 10).
  - u, added linearly: assemble_h3.basis_uncertainty of [Q57(12, 10), Q57(14, 10), Q57(16, 10)]
    (the geometric tail of the last step, never less than the last step; 3 x the last step if the steps
    do not fall by a factor 0.8) plus |Q57(16, 10) - Q57(16, 8)|. This is H5's form of u at the largest
    three bases of this rule.
  - Checks; if one fails, the rule gives no value:
    (1) the state of every row is the one H3 and H5 solved: its energy equals the stored energy of
        helium/checks/h5/results_h5_23P.json at the same Omega to 1e-20, and N is the stored N;
    (2) the row (12, 10) reproduces H5's committed Omega = 12 row of q57_log_23P.json: Q57 to 1e-7
        (the same code on the same state; 1e-7 is under a thousandth of H5's u), and L2 to 1e-7;
    (3) the quadrature reproduces the state's exact norm in every row: |norm_quadrature / norm_exact - 1|
        <= 1e-7 (H5's rows: 3e-11 at n = 10, 9e-9 at n = 8);
    (4) f(0) is the exact Q1 of H3 (results_23P.json, Q1 at the same Omega) to 1e-12 relative;
    (5) the basis steps fall: |Q57(16, 10) - Q57(14, 10)| < |Q57(14, 10) - Q57(12, 10)|, the check that
        needs no reference value (H5 rejected run 1's subtraction route by it).
  - Printed and never used for the value or u: Q57 with Kato's cusp f'(0) = -2Z f(0) (column
    Q57_kato_cusp), Q56 (not an input of rules S5 to S7), and the steps.
  - Output: qp1_value.json and qp1_value_output.txt. The comparison with H5's value and with PYP21
    Table 4 (exploratory: H5 compared Q57 with Table 4 before W5 started) is a separate script, written
    after the value is pushed, as is a new rule that re-applies S5 to S7 with it.
What I knew when I wrote this rule: H5's rows at Omega = 6 to 12 and its value (24.525 819 9, u 3.1e-4),
PYP21 Table 4's 24.525 751, run 1's subtraction-route rows (rejected by check 5's kind of test), and the
step ratios above. So I expect the value to lie near 24.5257, between 1e-4 below H5's value and the
printed one. The rule cannot be blind to that; it fixes the rows, the value, the form of u and the
checks in advance.
"""

import argparse
import datetime
import json
import math
import pathlib
import sys
import time

import mpmath as mp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
H5 = ROOT / "helium" / "checks" / "h5"
H3 = ROOT / "helium" / "checks" / "h3"
for p in (H5, H3, ROOT / "helium" / "wavefunctions", ROOT / "helium" / "w2"):
    sys.path.insert(0, str(p))

STATE = "2^3P"
ROWS = HERE / "qp1_rows"
PRODUCTION = ((12, 10), (14, 10), (16, 10), (16, 8))
VALUE_ROW = (16, 10)
ORDER_ROW = (16, 8)
SERIES = ((12, 10), (14, 10), (16, 10))
TOL_ENERGY = 1e-20
TOL_REPRO = 1e-7
TOL_NORM = 1e-7
TOL_Q1 = 1e-12


def row_name(omega, n):
    return f"omega{omega}_n{n}.json"


def compute_row(omega, n):
    """Solve 2^3P at omega (H3's solver) and evaluate H5's Q56/Q57 route at quadrature order n."""
    import flint
    from states import solve_state
    import q57_log

    t0 = time.time()
    st = solve_state(STATE, omega, prec=512)
    t_solve = time.time() - t0
    row = q57_log.run_one(st, n)
    row["E"] = st.energy.str(40, radius=False)
    row["seconds_solve"] = round(t_solve, 1)
    row["generated"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    row["python_flint"] = flint.__version__
    row["state"] = STATE
    return row


def load_rows(rows_dir=ROWS):
    rows = {}
    for omega, n in PRODUCTION:
        p = rows_dir / row_name(omega, n)
        if p.exists():
            rows[(omega, n)] = json.loads(p.read_text())
    return rows


def apply_rule(rows, h5_rows, h5_energies, h3_q1):
    """Rule QP1 on the production rows. Returns the result dict (value None if a check fails)."""
    from assemble_h3 import basis_uncertainty

    mp.mp.dps = 40
    checks = []

    def check(name, ok, detail):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    missing = [list(k) for k in PRODUCTION if k not in rows]
    check("all production rows present", not missing, {"missing": missing})
    if missing:
        return {"rule": "QP1", "value": None, "u": None, "checks": checks, "all_checks_pass": False}
    for (omega, n), r in sorted(rows.items()):
        ok_n = r["omega"] == omega and r["quadrature_n"] == n and r["N"] == h5_energies[omega]["N"]
        dE = abs(mp.mpf(r["E"]) - mp.mpf(h5_energies[omega]["E"]))
        check(f"(1) state at Omega = {omega}, n = {n} is H3's and H5's", ok_n and dE <= TOL_ENERGY,
              {"N": r["N"], "abs_dE": float(dE)})
        rel = abs(r["checks"]["norm_quadrature"] / r["checks"]["norm_exact"] - 1)
        check(f"(3) quadrature norm at Omega = {omega}, n = {n}", rel <= TOL_NORM, {"rel": rel})
        relq1 = abs(r["checks"]["f0_exact"] / h3_q1[omega] - 1)
        check(f"(4) f(0) = H3's exact Q1 at Omega = {omega}, n = {n}", relq1 <= TOL_Q1, {"rel": relq1})
    r12 = rows[(12, 10)]
    h12 = h5_rows[12]
    dq = abs(r12["values"]["Q57"] - h12["values"]["Q57"])
    dl = abs(r12["checks"]["L2"] - h12["checks"]["L2"])
    check("(2) row (12, 10) reproduces H5's Omega = 12 row", dq <= TOL_REPRO and dl <= TOL_REPRO
          and h12["quadrature_n"] == 10, {"abs_dQ57": dq, "abs_dL2": dl})
    series = [rows[k]["values"]["Q57"] for k in SERIES]
    d1, d2 = series[1] - series[0], series[2] - series[1]
    check("(5) basis steps fall", abs(d2) < abs(d1), {"step_12_14": d1, "step_14_16": d2})
    ok = all(c["pass"] for c in checks)
    value = rows[VALUE_ROW]["values"]["Q57"]
    u_basis = basis_uncertainty(series)
    u_order = abs(value - rows[ORDER_ROW]["values"]["Q57"])
    out = {
        "rule": "QP1", "state": STATE, "operator": "Q57",
        "value": value if ok else None, "u": (u_basis + u_order) if ok else None,
        "u_parts": {"basis": u_basis, "quadrature_order": u_order},
        "series_Q57": {str(k[0]): rows[k]["values"]["Q57"] for k in SERIES},
        "steps": {"12_to_14": d1, "14_to_16": d2, "ratio": abs(d2 / d1) if d1 else None},
        "not_used": {
            "Q57_kato_cusp": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q57_kato_cusp"] for k in PRODUCTION},
            "Q56": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q56"] for k in PRODUCTION},
        },
        "rows": {f"{k[0]}_{k[1]}": {"N": rows[k]["N"], "Q57": rows[k]["values"]["Q57"],
                                    "seconds_solve": rows[k].get("seconds_solve"),
                                    "seconds_quadrature": rows[k].get("seconds")} for k in PRODUCTION},
        "checks": checks, "all_checks_pass": ok,
    }
    return out


def reference_inputs():
    h5q = json.loads((H5 / "q57_log_23P.json").read_text())
    h5_rows = {r["omega"]: r for r in h5q["runs"]}
    res = json.loads((H5 / "results_h5_23P.json").read_text())
    h5_energies = {r["omega"]: {"E": r["E"], "N": r["N"]} for r in res["runs"]}
    h3 = json.loads((H3 / "results_23P.json").read_text())
    h3_q1 = {}
    for r in h3["runs"]:
        q1 = r["exact"]["Q1"]
        h3_q1[r["omega"]] = float(q1 if not isinstance(q1, dict) else q1["mid"])
    return h5_rows, h5_energies, h3_q1


def write_value(out, outdir=HERE):
    (outdir / "qp1_value.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = [f"Rule QP1: Q57 of helium {STATE} at Omega = 16 (H5's route, rows (12,10), (14,10), (16,10), (16,8))",
             f"all checks pass: {out['all_checks_pass']}"]
    for c in out["checks"]:
        lines.append(f"  {'PASS' if c['pass'] else 'FAIL'}  {c['check']}: {c['detail']}")
    lines.append("Q57 series (n = 10): " + ", ".join(f"Omega {k}: {v:.10f}" for k, v in out["series_Q57"].items()))
    lines.append(f"steps: 12->14 {out['steps']['12_to_14']:.3e}, 14->16 {out['steps']['14_to_16']:.3e}, "
                 f"ratio {out['steps']['ratio']:.3f}")
    lines.append(f"u parts: basis {out['u_parts']['basis']:.3e}, quadrature order {out['u_parts']['quadrature_order']:.3e}")
    if out["value"] is not None:
        lines.append(f"VALUE: Q57(2^3P) = {out['value']:.10f}, u = {out['u']:.3e} (estimate)")
    else:
        lines.append("NO VALUE: a check failed")
    lines.append("Not used (printed only): Q57 with Kato's cusp " +
                 ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q57_kato_cusp"].items()))
    lines.append("Not used (printed only): Q56 " +
                 ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q56"].items()))
    (outdir / "qp1_value_output.txt").write_text("\n".join(lines) + "\n")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("rows")
    a.add_argument("--omega", type=int, required=True)
    a.add_argument("--n", type=int, required=True)
    a.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "rows":
        row = compute_row(args.omega, args.n)
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row, indent=1) + "\n")
        print(args.omega, args.n, row["N"], row["values"], row["seconds_solve"], row["seconds"], flush=True)
        return 0
    out = apply_rule(load_rows(), *reference_inputs())
    for line in write_value(out):
        print(line)
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
