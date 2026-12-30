#!/usr/bin/env python3
"""Task W5, run 30: Q57 = <1/r1^4> (regularized) of helium 2^3P at quadrature order 12, by rule QP2 (estimates).

    python helium/w5/qp2_q57_p.py rows --omega 12 --n 12 10 --outdir helium/w5/qp2_rows
    python helium/w5/qp2_q57_p.py rows --omega 14 --n 12 --outdir helium/w5/qp2_rows
    python helium/w5/qp2_q57_p.py rows --omega 16 --n 12 --outdir helium/w5/qp2_rows
    python helium/w5/qp2_q57_p.py value      # rule QP2 on helium/w5/qp2_rows/*.json and QP1's two rows

Why. Rule S8 takes Q57 of 2^3P from rule QP1 (qp1_value.json: 24.525 748 68, u 5.71e-5, the row Omega = 16,
quadrature order 10). In the u of 2^3P's total of the four radiative terms (s8_values.json, 7.2e-3 alpha^7 m)
Q57's part is 7.7e-4 (NOTES 38h item 3). QP1's u has two parts: the basis tail, 1.43e-5 (the last step,
Omega 14 to 16), and the quadrature order, 4.28e-5 (|order 10 - order 8| at Omega = 16). For 2^3S, rule QS1 found
that raising the order from 10 to 12 moves Q57 by the same 2.05e-6 at Omega = 8, 10 and 12, a twentieth of the
step from 8 to 10 (qs1_value.json). If 2^3P behaves alike, order 12 cuts the order part about twentyfold.

The route is H5's, unchanged: q57_log.run_one (integration by parts, ea_prime.log_rule; its docstring gives the
identities, checked in tests/test_h5_q57_log.py), on the state from states.solve_state (prec 512 bits, H3's and
H5's solver and exponent sets). ea_prime.log_rule(n) is a composite Gauss-Legendre rule with n points per panel
and fixed panel breaks, so the order n is the only thing that changes between the order rows. One solve per Omega
serves every order at that Omega. Each row is written as soon as its quadrature is done. This file writes into
helium/w5/ only; H5's and QP1's files are not touched.

RULE QP2 (written and pushed before any of its rows existed; PREREGISTRATION.md section 2, in the form of
rule QS1, for 2^3P at the bases of rule QP1):
  - Production rows, fixed now (Omega, quadrature order n), double precision: (12, 12), (14, 12), (16, 12),
    computed by this file; and (16, 10), (16, 8), rule QP1's committed rows (helium/w5/qp1_rows/omega16_n10.json
    and omega16_n8.json: the same code on the same state, so not recomputed; a fresh Omega = 16 solve takes
    about 23 minutes here). Nothing else counts.
  - Reproduction row, fixed now, used only in check (2): (12, 10), computed by this file from the same solve as
    (12, 12). H5's rows (q57_log_23P.json) enter neither the value nor u.
  - Value: Q57 (the basis' own f'(0), column "Q57") of the row (16, 12).
  - u, added linearly, two parts, each assemble_h3.basis_uncertainty of a three-term series (the geometric
    tail of the last step, never less than the last step; 3 x the last step if the steps do not fall by a
    factor 0.8), as rule QS1:
      basis part: the series [Q57(12, 12), Q57(14, 12), Q57(16, 12)];
      quadrature-order part: the series [Q57(16, 8), Q57(16, 10), Q57(16, 12)].
  - Checks; if one fails, the rule gives no value:
    (1) the state of every production row and of the reproduction row is the one H3, H5 and QP1 solved: its
        energy equals the stored energy of helium/checks/h5/results_h5_23P.json at the same Omega to 1e-20,
        and N is the stored N;
    (2) the row (12, 10) reproduces rule QP1's committed row (12, 10) (qp1_rows/omega12_n10.json, which QP1's
        own check (2) tied to H5's committed Omega = 12 row): Q57 to 1e-7 and L2 to 1e-7 (the same code on the
        same state; 1e-7 is under a hundredth of QP1's u);
    (3) the quadrature reproduces the state's exact norm in every row: |norm_quadrature / norm_exact - 1|
        <= 1e-7 (QP1's rows: 2e-11 to 1.2e-9 at n = 10, 7.8e-9 at n = 8);
    (4) f(0) is the exact Q1 of H3 (helium/checks/h3/results_23P.json, Q1 at the same Omega) to 1e-12
        relative;
    (5) the basis steps fall: |Q57(16, 12) - Q57(14, 12)| < |Q57(14, 12) - Q57(12, 12)|;
    (6) the order steps fall: |Q57(16, 12) - Q57(16, 10)| < |Q57(16, 10) - Q57(16, 8)|. If they do not,
        order 12 does not improve on order 10, and the rule gives no value (rule S8 then keeps QP1's).
  - Printed and never used for the value or u: Q57 with Kato's cusp f'(0) = -2Z f(0) (column Q57_kato_cusp),
    Q56 (not an input of rules S5 to S9), and the steps.
  - Output: qp2_value.json and qp2_value_output.txt. The comparison with QP1's value and with PYP21 Table 4
    (exploratory: H5 compared Q57 with Table 4 before W5 started) is a separate script, written after the value
    is pushed, as is a new rule that re-applies S8 with it.
What I knew when I wrote this rule: QP1's rows and value for 2^3P (order 10 at Omega = 12, 14, 16: 24.525 819 93,
24.525 762 99, 24.525 748 68; (16, 8): 24.525 705 90), QS1's rows and value for 2^3S (its order step from 10 to 12
is +2.05e-6 at every Omega), and that H5 had compared Q57 of 2^3P with PYP21 Table 4 (24.525 751; QP1's
comparison, run 25, agreed). I expect the order-12 value to lie a few times 1e-6 above QP1's, since order 8 lies
4.3e-5 below order 10, and the basis part (1.43e-5, the last step) to stay about as it is, so u near 1.6e-5. The
rule cannot be blind to that; it fixes the rows, the value, the form of u and the checks in advance.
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

STATE = "2^3P"
ROWS = HERE / "qp2_rows"
QP1_ROWS = HERE / "qp1_rows"
NEW_PRODUCTION = ((12, 12), (14, 12), (16, 12))
QP1_PRODUCTION = ((16, 10), (16, 8))
PRODUCTION = NEW_PRODUCTION + QP1_PRODUCTION
REPRO = (12, 10)
VALUE_ROW = (16, 12)
SERIES = ((12, 12), (14, 12), (16, 12))
ORDER_SERIES = ((16, 8), (16, 10), (16, 12))
TOL_ENERGY = 1e-20
TOL_REPRO = 1e-7
TOL_NORM = 1e-7
TOL_Q1 = 1e-12


def row_name(omega, n):
    return f"omega{omega}_n{n}.json"


def compute_rows(omega, orders, outdir):
    """Solve 2^3P at omega once (H3's solver) and evaluate H5's Q56/Q57 route at each quadrature order.

    Each row is written to outdir as soon as its quadrature is done."""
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
        row["rule"] = "QP2"
        (outdir / row_name(omega, n)).write_text(json.dumps(row, indent=1) + "\n")
        print(row["omega"], row["quadrature_n"], row["N"], row["values"], row["seconds_solve"], row["seconds"],
              flush=True)
        out.append(row)
    return out


def load_rows(rows_dir=ROWS, qp1_dir=QP1_ROWS):
    """The production rows (this rule's and QP1's two) and the reproduction row, as stored."""
    rows = {}
    for omega, n in NEW_PRODUCTION + (REPRO,):
        p = rows_dir / row_name(omega, n)
        if p.exists():
            rows[(omega, n)] = json.loads(p.read_text())
    for omega, n in QP1_PRODUCTION:
        p = qp1_dir / row_name(omega, n)
        if p.exists():
            rows[(omega, n)] = json.loads(p.read_text())
    return rows


def apply_rule(rows, qp1_repro, h5_energies, h3_q1):
    """Rule QP2 on the production rows. Returns the result dict (value None if a check fails)."""
    from assemble_h3 import basis_uncertainty

    mp.mp.dps = 40
    checks = []

    def check(name, ok, detail):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    missing = [list(k) for k in PRODUCTION + (REPRO,) if k not in rows]
    check("all production rows and the reproduction row present", not missing, {"missing": missing})
    if missing:
        return {"rule": "QP2", "value": None, "u": None, "checks": checks, "all_checks_pass": False}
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
    r, h = rows[REPRO], qp1_repro
    dq = abs(r["values"]["Q57"] - h["values"]["Q57"])
    dl = abs(r["checks"]["L2"] - h["checks"]["L2"])
    same = h["omega"] == REPRO[0] and h["quadrature_n"] == REPRO[1]
    check(f"(2) row {REPRO} reproduces QP1's committed row {REPRO}",
          same and dq <= TOL_REPRO and dl <= TOL_REPRO, {"abs_dQ57": dq, "abs_dL2": dl})
    series = [rows[k]["values"]["Q57"] for k in SERIES]
    d1, d2 = series[1] - series[0], series[2] - series[1]
    check("(5) basis steps fall", abs(d2) < abs(d1), {"step_12_14": d1, "step_14_16": d2})
    oseries = [rows[k]["values"]["Q57"] for k in ORDER_SERIES]
    o1, o2 = oseries[1] - oseries[0], oseries[2] - oseries[1]
    check("(6) order steps fall", abs(o2) < abs(o1), {"step_n8_n10": o1, "step_n10_n12": o2})
    ok = all(c["pass"] for c in checks)
    value = rows[VALUE_ROW]["values"]["Q57"]
    u_basis = basis_uncertainty(series)
    u_order = basis_uncertainty(oseries)
    out = {
        "rule": "QP2", "state": STATE, "operator": "Q57",
        "value": value if ok else None, "u": (u_basis + u_order) if ok else None,
        "u_parts": {"basis": u_basis, "quadrature_order": u_order},
        "series_Q57": {str(k[0]): rows[k]["values"]["Q57"] for k in SERIES},
        "order_series_Q57": {str(k[1]): rows[k]["values"]["Q57"] for k in ORDER_SERIES},
        "steps": {"12_to_14": d1, "14_to_16": d2, "ratio": abs(d2 / d1) if d1 else None},
        "order_steps": {"n8_to_n10": o1, "n10_to_n12": o2, "ratio": abs(o2 / o1) if o1 else None},
        "reproduction_row_12_10": {"Q57": rows[REPRO]["values"]["Q57"], "QP1_Q57": h["values"]["Q57"]},
        "not_used": {
            "Q57_kato_cusp": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q57_kato_cusp"] for k in PRODUCTION},
            "Q56": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q56"] for k in PRODUCTION},
        },
        "rows": {f"{k[0]}_{k[1]}": {"N": rows[k]["N"], "Q57": rows[k]["values"]["Q57"],
                                    "points": rows[k]["checks"]["points"],
                                    "source": "QP2 (this rule)" if k in NEW_PRODUCTION else "QP1 (qp1_rows)",
                                    "seconds_solve": rows[k].get("seconds_solve"),
                                    "seconds_quadrature": rows[k].get("seconds")} for k in PRODUCTION},
        "checks": checks, "all_checks_pass": ok,
    }
    return out


def reference_inputs():
    qp1_repro = json.loads((QP1_ROWS / row_name(*REPRO)).read_text())
    res = json.loads((H5 / "results_h5_23P.json").read_text())
    h5_energies = {r["omega"]: {"E": r["E"], "N": r["N"]} for r in res["runs"]}
    h3 = json.loads((H3 / "results_23P.json").read_text())
    h3_q1 = {}
    for r in h3["runs"]:
        q1 = r["exact"]["Q1"]
        h3_q1[r["omega"]] = float(q1 if not isinstance(q1, dict) else q1["mid"])
    return qp1_repro, h5_energies, h3_q1


def write_value(out, outdir=HERE):
    (outdir / "qp2_value.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = [f"Rule QP2: Q57 of helium {STATE} at quadrature order 12 (H5's route; rows "
             + ", ".join(f"({o},{n})" for o, n in NEW_PRODUCTION) + " of this rule, "
             + ", ".join(f"({o},{n})" for o, n in QP1_PRODUCTION) + f" of rule QP1; reproduction row {REPRO})",
             f"all checks pass: {out['all_checks_pass']}"]
    for c in out["checks"]:
        lines.append(f"  {'PASS' if c['pass'] else 'FAIL'}  {c['check']}: {c['detail']}")
    if "series_Q57" in out:
        lines.append("Q57 basis series (n = 12): " + ", ".join(f"Omega {k}: {v:.10f}" for k, v in out["series_Q57"].items()))
        lines.append(f"basis steps: 12->14 {out['steps']['12_to_14']:.3e}, 14->16 {out['steps']['14_to_16']:.3e}, "
                     f"ratio {out['steps']['ratio']:.3f}")
        lines.append("Q57 order series (Omega = 16): " + ", ".join(f"n {k}: {v:.10f}" for k, v in out["order_series_Q57"].items()))
        lines.append(f"order steps: n 8->10 {out['order_steps']['n8_to_n10']:.3e}, n 10->12 {out['order_steps']['n10_to_n12']:.3e}, "
                     f"ratio {out['order_steps']['ratio']:.3f}")
        lines.append(f"u parts: basis {out['u_parts']['basis']:.3e}, quadrature order {out['u_parts']['quadrature_order']:.3e}")
    if out["value"] is not None:
        lines.append(f"VALUE: Q57(2^3P) = {out['value']:.10f}, u = {out['u']:.3e} (estimate)")
    else:
        lines.append("NO VALUE: a check failed")
    if "not_used" in out:
        lines.append("Not used (printed only): Q57 with Kato's cusp " +
                     ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q57_kato_cusp"].items()))
        lines.append("Not used (printed only): Q56 " +
                     ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q56"].items()))
    (outdir / "qp2_value_output.txt").write_text("\n".join(lines) + "\n")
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
        compute_rows(args.omega, args.n, outdir)
        return 0
    out = apply_rule(load_rows(), *reference_inputs())
    for line in write_value(out):
        print(line)
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
