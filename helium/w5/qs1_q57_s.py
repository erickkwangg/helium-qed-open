#!/usr/bin/env python3
"""Task W5, run 29: Q57 = <1/r1^4> (regularized) of helium 2^3S at quadrature order 12, by rule QS1 (estimates).

    python helium/w5/qs1_q57_s.py rows --omega 12 --n 12 10 8 --outdir helium/w5/qs1_rows
    python helium/w5/qs1_q57_s.py value      # rule QS1 on helium/w5/qs1_rows/*.json

Why. Rules S5 to S8 take Q57 of 2^3S from H5 (helium/checks/h5/assemble_h5.json: 25.511 834 46, u 4.2e-5,
the row Omega = 12, order 10 of helium/checks/h5/q57_log.py). In the u of 2^3S's total of the four radiative
terms (s7_values.json, 1.59e-3 alpha^7 m) Q57 is the second part, 5.7e-4 (S_HR is 1.0e-3; NOTES 34h item 3).
Its u is almost all quadrature order: |order 10 - order 8| = 4.0e-5 at Omega = 12, while the last basis step
(Omega 10 to 12, order 10) is 1.8e-6. Larger bases would not help; a higher quadrature order might. For 2^3P,
rule QP1 found the same order step (4.3e-5) at Omega = 12 and at 16, so the order error does not come from the
basis.

The route is H5's, unchanged: q57_log.run_one (integration by parts, ea_prime.log_rule; its docstring gives the
identities, checked in tests/test_h5_q57_log.py), on the state from states.solve_state (prec 512 bits, H3's and
H5's solver and exponent sets). ea_prime.log_rule(n) is a composite Gauss-Legendre rule with n points per panel
and fixed panel breaks, so the order n is the only thing that changes between the order rows. This file adds the
rows at order 12, a reproduction check of H5's two Omega = 12 rows and the rule. One solve per Omega serves all
orders at that Omega (run 25's lesson on this runner's memory, NOTES 34f). It writes into helium/w5/ only; H5's
files are not touched.

RULE QS1 (written and pushed before any of its rows existed; PREREGISTRATION.md section 2, in the form of H5's
and QP1's rules for Q57, with the quadrature order raised to 12):
  - Production rows, fixed now (Omega, quadrature order n), double precision: (8, 12), (10, 12), (12, 12),
    (12, 10), (12, 8). Nothing else counts. H5's committed rows (q57_log_23S.json) enter neither the value nor
    u; its rows (12, 10) and (12, 8) are used only in check (2).
  - Value: Q57 (the basis' own f'(0), column "Q57") of the row (12, 12).
  - u, added linearly, two parts, each assemble_h3.basis_uncertainty of a three-term series (the geometric
    tail of the last step, never less than the last step; 3 x the last step if the steps do not fall by a
    factor 0.8):
      basis part: the series [Q57(8, 12), Q57(10, 12), Q57(12, 12)];
      quadrature-order part: the series [Q57(12, 8), Q57(12, 10), Q57(12, 12)].
    H5's and QP1's order part was the last order step alone, |order 10 - order 8|. With three orders the same
    function as for the basis can be used; it is never smaller than the last step, and it is three times the
    last step if the order steps do not fall clearly.
  - Checks; if one fails, the rule gives no value:
    (1) the state of every row is the one H3 and H5 solved: its energy equals the stored energy of
        helium/checks/h5/results_h5_23S.json at the same Omega to 1e-20, and N is the stored N;
    (2) the row (12, 10) reproduces H5's committed Omega = 12 row of q57_log_23S.json, and the row (12, 8)
        reproduces H5's committed quadrature_check row (Omega = 12, n = 8): Q57 to 1e-7 (the same code on the
        same state; 1e-7 is under 1/400 of H5's u) and L2 to 1e-7, each;
    (3) the quadrature reproduces the state's exact norm in every row: |norm_quadrature / norm_exact - 1|
        <= 1e-7 (H5's 2^3S rows: 6e-12 at n = 10, 4e-9 at n = 8);
    (4) f(0) is the exact Q1 of H3 (helium/checks/h3/results_23S.json, Q1 at the same Omega) to 1e-12
        relative;
    (5) the basis steps fall: |Q57(12, 12) - Q57(10, 12)| < |Q57(10, 12) - Q57(8, 12)|;
    (6) the order steps fall: |Q57(12, 12) - Q57(12, 10)| < |Q57(12, 10) - Q57(12, 8)|. If they do not,
        order 12 does not improve on order 10, and the rule gives no value (rules S5 to S8 then keep H5's).
  - Printed and never used for the value or u: Q57 with Kato's cusp f'(0) = -2Z f(0) (column Q57_kato_cusp),
    Q56 (not an input of rules S5 to S8), and the steps.
  - Output: qs1_value.json and qs1_value_output.txt. The comparison with H5's value and with PYP21 Table 4
    (exploratory: H5 compared Q57 with Table 4 before W5 started) is a separate script, written after the value
    is pushed, as is a new rule that re-applies S5 to S8 with it.
What I knew when I wrote this rule: H5's rows for 2^3S at Omega = 6 to 12 (order 10: 25.509 342 8, 25.512 045 9,
25.511 832 6, 25.511 834 5) and its (12, 8) row (25.511 794 2), so its value and u; QP1's rows and value for
2^3P, with order steps of 4.3e-5 at Omega = 12 and 16; that H5 had compared Q57 of 2^3S with PYP21 Table 4 (I
did not look at that value or that comparison in this run before writing the rule). I expect the order-12 value
to lie within a few times 1e-5 of H5's, probably above it, since order 8 lies 4.0e-5 below order 10. The rule
cannot be blind to that; it fixes the rows, the value, the form of u and the checks in advance.
"""

import argparse
import datetime
import json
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

STATE = "2^3S"
ROWS = HERE / "qs1_rows"
PRODUCTION = ((8, 12), (10, 12), (12, 12), (12, 10), (12, 8))
VALUE_ROW = (12, 12)
SERIES = ((8, 12), (10, 12), (12, 12))
ORDER_SERIES = ((12, 8), (12, 10), (12, 12))
H5_REPRO = {(12, 10): "runs", (12, 8): "quadrature_check"}
TOL_ENERGY = 1e-20
TOL_REPRO = 1e-7
TOL_NORM = 1e-7
TOL_Q1 = 1e-12


def row_name(omega, n):
    return f"omega{omega}_n{n}.json"


def compute_rows(omega, orders):
    """Solve 2^3S at omega once (H3's solver) and evaluate H5's Q56/Q57 route at each quadrature order."""
    import flint
    from states import solve_state
    import q57_log

    t0 = time.time()
    st = solve_state(STATE, omega, prec=512)
    t_solve = time.time() - t0
    out = []
    for n in orders:
        row = q57_log.run_one(st, n)
        row["E"] = st.energy.str(40, radius=False)
        row["seconds_solve"] = round(t_solve, 1)
        row["solve_shared_by_orders"] = list(orders)
        row["generated"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        row["python_flint"] = flint.__version__
        row["state"] = STATE
        out.append(row)
    return out


def load_rows(rows_dir=ROWS):
    rows = {}
    for omega, n in PRODUCTION:
        p = rows_dir / row_name(omega, n)
        if p.exists():
            rows[(omega, n)] = json.loads(p.read_text())
    return rows


def apply_rule(rows, h5_rows, h5_energies, h3_q1):
    """Rule QS1 on the production rows. Returns the result dict (value None if a check fails)."""
    from assemble_h3 import basis_uncertainty

    mp.mp.dps = 40
    checks = []

    def check(name, ok, detail):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    missing = [list(k) for k in PRODUCTION if k not in rows]
    check("all production rows present", not missing, {"missing": missing})
    if missing:
        return {"rule": "QS1", "value": None, "u": None, "checks": checks, "all_checks_pass": False}
    for (omega, n), r in sorted(rows.items()):
        ok_n = (r["omega"] == omega and r["quadrature_n"] == n and r["N"] == h5_energies[omega]["N"]
                and r.get("state") == STATE)
        dE = abs(mp.mpf(r["E"]) - mp.mpf(h5_energies[omega]["E"]))
        check(f"(1) state at Omega = {omega}, n = {n} is H3's and H5's", ok_n and dE <= TOL_ENERGY,
              {"N": r["N"], "abs_dE": float(dE)})
        rel = abs(r["checks"]["norm_quadrature"] / r["checks"]["norm_exact"] - 1)
        check(f"(3) quadrature norm at Omega = {omega}, n = {n}", rel <= TOL_NORM, {"rel": rel})
        relq1 = abs(r["checks"]["f0_exact"] / h3_q1[omega] - 1)
        check(f"(4) f(0) = H3's exact Q1 at Omega = {omega}, n = {n}", relq1 <= TOL_Q1, {"rel": relq1})
    for key, h in h5_rows.items():
        r = rows[key]
        dq = abs(r["values"]["Q57"] - h["values"]["Q57"])
        dl = abs(r["checks"]["L2"] - h["checks"]["L2"])
        same = h["omega"] == key[0] and h["quadrature_n"] == key[1]
        check(f"(2) row {key} reproduces H5's committed row ({H5_REPRO[key]})",
              same and dq <= TOL_REPRO and dl <= TOL_REPRO, {"abs_dQ57": dq, "abs_dL2": dl})
    series = [rows[k]["values"]["Q57"] for k in SERIES]
    d1, d2 = series[1] - series[0], series[2] - series[1]
    check("(5) basis steps fall", abs(d2) < abs(d1), {"step_8_10": d1, "step_10_12": d2})
    oseries = [rows[k]["values"]["Q57"] for k in ORDER_SERIES]
    o1, o2 = oseries[1] - oseries[0], oseries[2] - oseries[1]
    check("(6) order steps fall", abs(o2) < abs(o1), {"step_n8_n10": o1, "step_n10_n12": o2})
    ok = all(c["pass"] for c in checks)
    value = rows[VALUE_ROW]["values"]["Q57"]
    u_basis = basis_uncertainty(series)
    u_order = basis_uncertainty(oseries)
    out = {
        "rule": "QS1", "state": STATE, "operator": "Q57",
        "value": value if ok else None, "u": (u_basis + u_order) if ok else None,
        "u_parts": {"basis": u_basis, "quadrature_order": u_order},
        "series_Q57": {str(k[0]): rows[k]["values"]["Q57"] for k in SERIES},
        "order_series_Q57": {str(k[1]): rows[k]["values"]["Q57"] for k in ORDER_SERIES},
        "steps": {"8_to_10": d1, "10_to_12": d2, "ratio": abs(d2 / d1) if d1 else None},
        "order_steps": {"n8_to_n10": o1, "n10_to_n12": o2, "ratio": abs(o2 / o1) if o1 else None},
        "not_used": {
            "Q57_kato_cusp": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q57_kato_cusp"] for k in PRODUCTION},
            "Q56": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q56"] for k in PRODUCTION},
        },
        "rows": {f"{k[0]}_{k[1]}": {"N": rows[k]["N"], "Q57": rows[k]["values"]["Q57"],
                                    "points": rows[k]["checks"]["points"],
                                    "seconds_solve": rows[k].get("seconds_solve"),
                                    "seconds_quadrature": rows[k].get("seconds")} for k in PRODUCTION},
        "checks": checks, "all_checks_pass": ok,
    }
    return out


def reference_inputs():
    h5q = json.loads((H5 / "q57_log_23S.json").read_text())
    by_omega = {r["omega"]: r for r in h5q["runs"]}
    h5_rows = {(12, 10): by_omega[12], (12, 8): h5q["quadrature_check"]}
    res = json.loads((H5 / "results_h5_23S.json").read_text())
    h5_energies = {r["omega"]: {"E": r["E"], "N": r["N"]} for r in res["runs"]}
    h3 = json.loads((H3 / "results_23S.json").read_text())
    h3_q1 = {}
    for r in h3["runs"]:
        q1 = r["exact"]["Q1"]
        h3_q1[r["omega"]] = float(q1 if not isinstance(q1, dict) else q1["mid"])
    return h5_rows, h5_energies, h3_q1


def write_value(out, outdir=HERE):
    (outdir / "qs1_value.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = [f"Rule QS1: Q57 of helium {STATE} at quadrature order 12 (H5's route, rows "
             + ", ".join(f"({o},{n})" for o, n in PRODUCTION) + ")",
             f"all checks pass: {out['all_checks_pass']}"]
    for c in out["checks"]:
        lines.append(f"  {'PASS' if c['pass'] else 'FAIL'}  {c['check']}: {c['detail']}")
    if "series_Q57" in out:
        lines.append("Q57 basis series (n = 12): " + ", ".join(f"Omega {k}: {v:.10f}" for k, v in out["series_Q57"].items()))
        lines.append(f"basis steps: 8->10 {out['steps']['8_to_10']:.3e}, 10->12 {out['steps']['10_to_12']:.3e}, "
                     f"ratio {out['steps']['ratio']:.3f}")
        lines.append("Q57 order series (Omega = 12): " + ", ".join(f"n {k}: {v:.10f}" for k, v in out["order_series_Q57"].items()))
        lines.append(f"order steps: n 8->10 {out['order_steps']['n8_to_n10']:.3e}, n 10->12 {out['order_steps']['n10_to_n12']:.3e}, "
                     f"ratio {out['order_steps']['ratio']:.3f}")
        lines.append(f"u parts: basis {out['u_parts']['basis']:.3e}, quadrature order {out['u_parts']['quadrature_order']:.3e}")
    if out["value"] is not None:
        lines.append(f"VALUE: Q57(2^3S) = {out['value']:.10f}, u = {out['u']:.3e} (estimate)")
    else:
        lines.append("NO VALUE: a check failed")
    if "not_used" in out:
        lines.append("Not used (printed only): Q57 with Kato's cusp " +
                     ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q57_kato_cusp"].items()))
        lines.append("Not used (printed only): Q56 " +
                     ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q56"].items()))
    (outdir / "qs1_value_output.txt").write_text("\n".join(lines) + "\n")
    return lines


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("rows")
    a.add_argument("--omega", type=int, required=True)
    a.add_argument("--n", type=int, nargs="+", required=True)
    a.add_argument("--outdir", required=True)
    sub.add_parser("value")
    args = ap.parse_args(argv)
    if args.cmd == "rows":
        outdir = pathlib.Path(args.outdir)
        outdir.mkdir(parents=True, exist_ok=True)
        for row in compute_rows(args.omega, args.n):
            (outdir / row_name(row["omega"], row["quadrature_n"])).write_text(json.dumps(row, indent=1) + "\n")
            print(row["omega"], row["quadrature_n"], row["N"], row["values"], row["seconds_solve"], row["seconds"],
                  flush=True)
        return 0
    out = apply_rule(load_rows(), *reference_inputs())
    for line in write_value(out):
        print(line)
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
