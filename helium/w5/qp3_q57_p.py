#!/usr/bin/env python3
"""Task W5, run 86: Q57 = <1/r1^4> (regularized) of helium 2^3P at Omega = 18, by rule QP3 (estimates).
Its rows need the DGX Spark (sub-task W5a, `needs-spark`); the value is formed later, in a W5 run.

    OMP_NUM_THREADS=1 python helium/w5/qp3_q57_p.py rows --omega 12 --n 12 --outdir helium/w5/qp3_rows
    python helium/w5/qp3_q57_p.py repro        # checks (1) to (4) on the reproduction row alone
    OMP_NUM_THREADS=1 python helium/w5/qp3_q57_p.py rows --omega 18 --n 12 10 8 --outdir helium/w5/qp3_rows
    python helium/w5/qp3_q57_p.py value        # rule QP3 on helium/w5/qp3_rows/ and QP2's two rows (a W5 run)
    python helium/w5/qp3_q57_p.py dry-run      # rule QP3 on made-up rows; writes nothing

Why. Rule S22 (in use) takes Q57 of 2^3P from rule QP2 (qp2_value.json: 24.525 750 938, u 1.646e-5, the row
Omega = 16 at quadrature order 12). Q57 is now the largest part of the u of the 2^3P total of the four
radiative terms: 2.22e-4 of 5.53e-4 alpha^7 m (s22_values_output.txt; the total's derivative in Q57 is 13.46).
QP2's u is its basis part, 1.420e-5 (the last step, Omega 14 to 16; with step ratio 0.249 the geometric tail is
a third of the step, so the rule's floor, the step itself, sets it), and its order part, 2.26e-6. One more
basis step, Omega = 18 (N = 2660), is the only way to cut the basis part. Its solve does not fit the cloud
runner: QP2's Omega = 16 solve took 1,033 s and peaked at 9.2 GB (NOTES 39b, 39f); from H5's runs at Omega = 16
and 18 (solve and operators: 674 s and 1,603 s in results_h5_23P.json, ratio 2.38) and N^2 memory
((2660/1938)^2 = 1.88), the Omega = 18 solve needs about 40 minutes and 17 GB on one core of this runner's kind,
against a 30-minute limit and 15 GB. Hence the DGX Spark. This file writes into helium/w5/ only.

The route is QP2's and H5's, unchanged: q57_log.run_one (integration by parts, ea_prime.log_rule), on the state
from states.solve_state (prec 512 bits, H3's and H5's solver and exponent sets). One solve per Omega serves every
order at that Omega. Each row is written as soon as its quadrature is done, with the machine, the versions, the
times and the process's peak memory.

A new term: rounding noise. The quadrature evaluates the state in double precision (hessian.Evaluator2 with
float coefficients). How well it reproduces the state's exact norm is a measured, reference-free number,
eps = |norm_quadrature / norm_exact - 1|. In QP2's order-12 rows eps grows with the basis: 2.5e-12 (Omega = 12),
4.0e-11 (14), 1.0e-9 (16); at Omega = 16 it is 1.2e-9 at order 10 too, so it is not the quadrature order. At
Omega = 16 the order step 10 -> 12 (2.262e-6) differs from those at Omega = 12 and 14 (2.141e-6, 2.140e-6) by
1.2e-7, about |L2| eps = 124.33 x 1.03e-9 = 1.28e-7; at Omega = 14, |L2| eps = 4.9e-9 bounds the 7e-10 there.
So this rule adds |L2| eps of its value row to u as a noise term, and asks it to be below the last basis step.
QP2 had no such term (at its value row it is 1.28e-7, under 1 % of its u).

RULE QP3 (written and pushed before any of its rows existed; PREREGISTRATION.md section 2, in the form of rules
QS1 and QP2, for 2^3P one basis step further):
  - Production rows, fixed now (Omega, quadrature order n), double precision: (18, 12), (18, 10), (18, 8),
    computed by this file from one Omega = 18 solve; and (14, 12), (16, 12), rule QP2's committed rows
    (helium/w5/qp2_rows/omega14_n12.json and omega16_n12.json: the same code on the same states, so not
    recomputed). Nothing else counts.
  - Reproduction row, fixed now, used only in check (2): (12, 12), computed by this file on the machine of the
    Omega = 18 rows (about 7 minutes). H5's rows and QP1's enter neither the value nor u.
  - Value: Q57 (the basis' own f'(0), column "Q57") of the row (18, 12).
  - u, added linearly, three parts:
      basis part: assemble_h3.basis_uncertainty of [Q57(14, 12), Q57(16, 12), Q57(18, 12)] (the geometric tail
        of the last step, never less than the last step; 3 x the last step if the steps do not fall by a
        factor 0.8), as QP2;
      quadrature-order part: the same function of [Q57(18, 8), Q57(18, 10), Q57(18, 12)], as QP2 at its Omega;
      noise part: |L2| x eps of the row (18, 12) (above).
  - Checks; if one fails, the rule gives no value (and rule S22 keeps QP2's):
    (1) every row this file computed is the state H3 and H5 solved: rule QP3, state 2^3P, its Omega and n; its
        energy equals the stored energy of helium/checks/h5/results_h5_23P.json at the same Omega to 1e-20, and
        N is the stored N (2660 at Omega = 18, 910 at 12);
    (2) the row (12, 12) reproduces QP2's committed row (12, 12) (qp2_rows/omega12_n12.json): Q57 to 1e-7 and L2
        to 1e-7 (the same code on the same state on another machine; 1e-7 is under a hundredth of QP2's u);
    (3) the quadrature reproduces the state's exact norm in every row this file computed: eps <= 1e-7 (QP2's
        rows: 2.5e-12 to 1.0e-9);
    (4) f(0) is the exact Q1 of H3 (helium/checks/h3/results_23P.json, Q1 at the same Omega) to 1e-12 relative,
        in every row this file computed;
    (5) the basis steps fall: |Q57(18, 12) - Q57(16, 12)| < |Q57(16, 12) - Q57(14, 12)|;
    (6) the order steps fall: |Q57(18, 12) - Q57(18, 10)| < |Q57(18, 10) - Q57(18, 8)|;
    (7) the noise part is below the last basis step: |L2| eps (18, 12) < |Q57(18, 12) - Q57(16, 12)|. If not,
        the step from Omega = 16 to 18 is not resolved above the rounding, and the rule gives no value;
    (8) QP2's two rows are the ones QP2's value was formed from: QP2's checks pass, and its stored series holds
        exactly their Q57 at Omega = 14 and 16.
  - No reading against QP2 is formed: QP3 - QP2 is the last basis step, which u's basis part covers by
    construction.
  - Use clause: a later rule, pushed before its values, may put QP3's value and u in place of QP2's in the 2^3P
    assembly only if QP3's u is below QP2's (1.646e-5). Otherwise QP2's stays.
  - Printed and never used for the value or u: Q57 with Kato's cusp (column Q57_kato_cusp), Q56, the steps,
    eps of every row, the times and the peak memory.
  - Output: qp3_value.json and qp3_value_output.txt. A comparison with PYP21 Table 4 (exploratory: H5 compared
    Q57 with Table 4 before W5 started) is a separate script, written after the value is pushed.
What I knew when I wrote this rule: QP1's and QP2's rows and values for 2^3P (at order 12: 24.525 822 073
(Omega = 12), 24.525 765 133 (14), 24.525 750 938 (16); order steps at Omega = 16: +4.28e-5, +2.26e-6), QS1's
for 2^3S, H5's and H3's stored Omega = 18 energy, N and Q1 of 2^3P, and that QP2 agreed with PYP21 Table 4
(24.525 751; NOTES 39c). No Q57 row of 2^3P at Omega = 18 by this route exists, and none was computed for
this rule. The rule cannot be blind to the earlier rows; it fixes the rows, the value, the form of u and the
checks in advance.
Forecast (from the committed rows, before any row of this rule): if the step ratio 0.249 holds, the step from
16 to 18 is about -3.5e-6 and Q57(18, 12) about 24.525 747 4; the order steps at Omega = 18 near +4.3e-5 and
+2.2e-6. eps grew 16- and 26-fold per basis step, so at (18, 12) about 2.5e-8 (1e-8 to 1e-7), and the noise
part about 3e-6 (1.2e-6 to 1.2e-5): as large as the step. So check (7) may well fail (I give it about even
odds), and checks (5) and (6) could too. If all pass, u is about 3.5e-6 + 2.2e-6 + 3e-6, near 9e-6, about half
QP2's; through a later rule the 2^3P total would move by about -5e-5 alpha^7 m (-0.006 kHz) and Q57's part of
its u fall from 2.2e-4 to about 1.2e-4 alpha^7 m. Either way this cannot matter for the 0.477 MHz anomaly.
"""

import argparse
import datetime
import json
import math
import os
import pathlib
import platform
import resource
import sys
import tempfile
import time

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
H5 = ROOT / "helium" / "checks" / "h5"
H3 = ROOT / "helium" / "checks" / "h3"
for p in (H5, H3, ROOT / "helium" / "wavefunctions", ROOT / "helium" / "w2"):
    sys.path.insert(0, str(p))

STATE = "2^3P"
RULE = "QP3"
ROWS = HERE / "qp3_rows"
QP2_ROWS = HERE / "qp2_rows"
QP2_VALUE = HERE / "qp2_value.json"
NEW_PRODUCTION = ((18, 12), (18, 10), (18, 8))
QP2_PRODUCTION = ((14, 12), (16, 12))
PRODUCTION = NEW_PRODUCTION + QP2_PRODUCTION
REPRO = (12, 12)
COMPUTED = NEW_PRODUCTION + (REPRO,)
VALUE_ROW = (18, 12)
SERIES = ((14, 12), (16, 12), (18, 12))
ORDER_SERIES = ((18, 8), (18, 10), (18, 12))
TOL_ENERGY = 1e-20
TOL_REPRO = 1e-7
TOL_NORM = 1e-7
TOL_Q1 = 1e-12
ALLOWED = {18: (12, 10, 8), 12: (12,)}


def row_name(omega, n):
    return f"omega{omega}_n{n}.json"


def cpu_model():
    try:
        for line in pathlib.Path("/proc/cpuinfo").read_text().splitlines():
            if line.lower().startswith(("model name", "cpu model", "hardware")):
                return line.split(":", 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or "unknown"


def peak_memory_gb():
    """The process's peak resident memory so far (Linux: ru_maxrss in KiB)."""
    return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024**2, 2)


def check_row_request(omega, orders, outdir):
    """Into the rule's own folder only the rule's rows go, each once; elsewhere (a scratch folder) anything."""
    if pathlib.Path(outdir).resolve() != ROWS.resolve():
        return
    if omega not in ALLOWED or any(n not in ALLOWED[omega] for n in orders):
        raise SystemExit(f"rule {RULE}: ({omega}, {list(orders)}) is not a row of the rule; its rows are "
                         f"{sorted((o, n) for o, ns in ALLOWED.items() for n in ns)}")
    existing = [row_name(omega, n) for n in orders if (ROWS / row_name(omega, n)).exists()]
    if existing:
        raise SystemExit(f"rule {RULE}: {existing} already exist; rows are written once, as produced")


def compute_rows(omega, orders, outdir):
    """Solve 2^3P at omega once (H3's solver) and evaluate H5's Q56/Q57 route at each quadrature order.

    Each row is written to outdir as soon as its quadrature is done."""
    import flint
    import numpy as np
    from states import solve_state
    import q57_log

    outdir = pathlib.Path(outdir)
    check_row_request(omega, orders, outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    st = solve_state(STATE, omega, prec=512)
    t_solve = time.time() - t0
    mem_solve = peak_memory_gb()
    out = []
    for n in orders:
        row = q57_log.run_one(st, n)
        row["E"] = st.energy.str(40, radius=False)
        row["seconds_solve"] = round(t_solve, 1)
        row["solve_shared_by_orders"] = list(orders)
        row["peak_memory_gb_after_solve"] = mem_solve
        row["peak_memory_gb"] = peak_memory_gb()
        row["generated"] = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        row["machine"] = {"machine": platform.machine(), "cpu": cpu_model(), "python": platform.python_version(),
                          "numpy": np.__version__, "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS")}
        row["python_flint"] = flint.__version__
        row["state"] = STATE
        row["rule"] = RULE
        (outdir / row_name(omega, n)).write_text(json.dumps(row, indent=1) + "\n")
        print(row["omega"], row["quadrature_n"], row["N"], row["seconds_solve"], row["seconds"],
              row["peak_memory_gb"], flush=True)
        out.append(row)
    return out


def load_rows(rows_dir=ROWS, qp2_dir=QP2_ROWS):
    """The production rows (this rule's and QP2's two) and the reproduction row, as stored."""
    rows = {}
    for omega, n in COMPUTED:
        p = pathlib.Path(rows_dir) / row_name(omega, n)
        if p.exists():
            rows[(omega, n)] = json.loads(p.read_text())
    for omega, n in QP2_PRODUCTION:
        p = pathlib.Path(qp2_dir) / row_name(omega, n)
        if p.exists():
            rows[(omega, n)] = json.loads(p.read_text())
    return rows


def reference_inputs(qp2_dir=QP2_ROWS, qp2_value=QP2_VALUE):
    """QP2's committed (12, 12) row and value file, H5's stored energies and N, H3's exact Q1, per Omega."""
    qp2_repro = json.loads((pathlib.Path(qp2_dir) / row_name(*REPRO)).read_text())
    qp2 = json.loads(pathlib.Path(qp2_value).read_text())
    res = json.loads((H5 / "results_h5_23P.json").read_text())
    h5_energies = {r["omega"]: {"E": r["E"], "N": r["N"]} for r in res["runs"]}
    h3 = json.loads((H3 / "results_23P.json").read_text())
    h3_q1 = {}
    for r in h3["runs"]:
        q1 = r["exact"]["Q1"]
        h3_q1[r["omega"]] = float(q1 if not isinstance(q1, dict) else q1["mid"])
    return qp2_repro, qp2, h5_energies, h3_q1


def eps_norm(row):
    return abs(row["checks"]["norm_quadrature"] / row["checks"]["norm_exact"] - 1)


def computed_row_checks(key, r, h5_energies, h3_q1, check):
    """Checks (1), (3) and (4) on one row this file computed."""
    import mpmath as mp

    omega, n = key
    stored = h5_energies.get(omega)
    ok_id = (stored is not None and r.get("omega") == omega and r.get("quadrature_n") == n
             and r.get("N") == stored["N"] and r.get("state") == STATE and r.get("rule") == RULE)
    with mp.workdps(40):   # the energies are 40-digit strings; the check is at 1e-20
        dE = abs(mp.mpf(r["E"]) - mp.mpf(stored["E"])) if stored is not None else mp.inf
    check(f"(1) state at Omega = {omega}, n = {n} is H3's and H5's (rule {RULE}, N, E)", ok_id and dE <= TOL_ENERGY,
          {"N": r.get("N"), "abs_dE": float(dE), "rule": r.get("rule")})
    rel = eps_norm(r)
    check(f"(3) quadrature norm at Omega = {omega}, n = {n}", rel <= TOL_NORM, {"eps": rel})
    q1 = h3_q1.get(omega)
    relq1 = abs(r["checks"]["f0_exact"] / q1 - 1) if q1 else math.inf
    check(f"(4) f(0) = H3's exact Q1 at Omega = {omega}, n = {n}", relq1 <= TOL_Q1, {"rel": relq1})


def repro_check(r, qp2_repro, check):
    """Check (2): the row (12, 12) reproduces QP2's committed row (12, 12)."""
    dq = abs(r["values"]["Q57"] - qp2_repro["values"]["Q57"])
    dl = abs(r["checks"]["L2"] - qp2_repro["checks"]["L2"])
    same = qp2_repro["omega"] == REPRO[0] and qp2_repro["quadrature_n"] == REPRO[1]
    check(f"(2) row {REPRO} reproduces QP2's committed row {REPRO}",
          same and dq <= TOL_REPRO and dl <= TOL_REPRO, {"abs_dQ57": dq, "abs_dL2": dl})


def apply_repro(rows, qp2_repro, h5_energies, h3_q1):
    """Checks (1) to (4) on the reproduction row alone (for the machine that makes the rows)."""
    checks = []

    def check(name, ok, detail):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    if REPRO not in rows:
        check(f"reproduction row {REPRO} present", False, {"missing": list(REPRO)})
        return checks
    computed_row_checks(REPRO, rows[REPRO], h5_energies, h3_q1, check)
    repro_check(rows[REPRO], qp2_repro, check)
    return checks


def apply_rule(rows, qp2_repro, qp2, h5_energies, h3_q1):
    """Rule QP3 on the production rows. Returns the result dict (value None if a check fails)."""
    from assemble_h3 import basis_uncertainty

    checks = []

    def check(name, ok, detail):
        checks.append({"check": name, "pass": bool(ok), "detail": detail})

    missing = [list(k) for k in PRODUCTION + (REPRO,) if k not in rows]
    check("all production rows and the reproduction row present", not missing, {"missing": missing})
    if missing:
        return {"rule": RULE, "state": STATE, "value": None, "u": None, "checks": checks, "all_checks_pass": False}
    for key in COMPUTED:
        computed_row_checks(key, rows[key], h5_energies, h3_q1, check)
    repro_check(rows[REPRO], qp2_repro, check)
    series = [rows[k]["values"]["Q57"] for k in SERIES]
    d1, d2 = series[1] - series[0], series[2] - series[1]
    check("(5) basis steps fall", abs(d2) < abs(d1), {"step_14_16": d1, "step_16_18": d2})
    oseries = [rows[k]["values"]["Q57"] for k in ORDER_SERIES]
    o1, o2 = oseries[1] - oseries[0], oseries[2] - oseries[1]
    check("(6) order steps fall", abs(o2) < abs(o1), {"step_n8_n10": o1, "step_n10_n12": o2})
    vr = rows[VALUE_ROW]
    u_noise = abs(vr["checks"]["L2"]) * eps_norm(vr)
    check("(7) noise part below the last basis step", u_noise < abs(d2), {"noise": u_noise, "step_16_18": d2})
    qp2_series = qp2.get("series_Q57", {})
    ok8 = (qp2.get("rule") == "QP2" and qp2.get("all_checks_pass") is True and qp2.get("state") == STATE
           and all(qp2_series.get(str(o)) == rows[(o, n)]["values"]["Q57"] for o, n in QP2_PRODUCTION))
    check("(8) QP2's rows (14, 12) and (16, 12) are those of QP2's value; QP2's checks pass", ok8,
          {str(o): [qp2_series.get(str(o)), rows[(o, n)]["values"]["Q57"]] for o, n in QP2_PRODUCTION})
    ok = all(c["pass"] for c in checks)
    value = vr["values"]["Q57"]
    u_basis = basis_uncertainty(series)
    u_order = basis_uncertainty(oseries)
    u = u_basis + u_order + u_noise
    out = {
        "rule": RULE, "state": STATE, "operator": "Q57",
        "value": value if ok else None, "u": u if ok else None,
        "u_parts": {"basis": u_basis, "quadrature_order": u_order, "noise": u_noise},
        "series_Q57": {str(k[0]): rows[k]["values"]["Q57"] for k in SERIES},
        "order_series_Q57": {str(k[1]): rows[k]["values"]["Q57"] for k in ORDER_SERIES},
        "steps": {"14_to_16": d1, "16_to_18": d2, "ratio": abs(d2 / d1) if d1 else None},
        "order_steps": {"n8_to_n10": o1, "n10_to_n12": o2, "ratio": abs(o2 / o1) if o1 else None},
        "eps_norm": {f"{k[0]}_{k[1]}": eps_norm(rows[k]) for k in PRODUCTION + (REPRO,)},
        "reproduction_row_12_12": {"Q57": rows[REPRO]["values"]["Q57"], "QP2_Q57": qp2_repro["values"]["Q57"]},
        "QP2": {"value": qp2["value"], "u": qp2["u"]},
        "use_clause": None if not ok else {"u_below_QP2": u < qp2["u"]},
        "not_used": {
            "Q57_kato_cusp": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q57_kato_cusp"] for k in PRODUCTION},
            "Q56": {f"{k[0]}_{k[1]}": rows[k]["values"]["Q56"] for k in PRODUCTION},
        },
        "rows": {f"{k[0]}_{k[1]}": {"N": rows[k]["N"], "Q57": rows[k]["values"]["Q57"],
                                    "points": rows[k]["checks"]["points"],
                                    "source": f"{RULE} (this rule)" if k in COMPUTED else "QP2 (qp2_rows)",
                                    "seconds_solve": rows[k].get("seconds_solve"),
                                    "seconds_quadrature": rows[k].get("seconds"),
                                    "peak_memory_gb": rows[k].get("peak_memory_gb"),
                                    "machine": rows[k].get("machine")} for k in PRODUCTION + (REPRO,)},
        "checks": checks, "all_checks_pass": ok,
    }
    return out


def format_checks(checks):
    return [f"  {'PASS' if c['pass'] else 'FAIL'}  {c['check']}: {c['detail']}" for c in checks]


def report_lines(out, label=f"Rule {RULE}"):
    lines = [f"{label}: Q57 of helium {STATE} at Omega = 18 (H5's route; rows "
             + ", ".join(f"({o},{n})" for o, n in NEW_PRODUCTION) + " of this rule, "
             + ", ".join(f"({o},{n})" for o, n in QP2_PRODUCTION) + f" of rule QP2; reproduction row {REPRO})",
             f"all checks pass: {out['all_checks_pass']}"]
    lines += format_checks(out["checks"])
    if "series_Q57" in out:
        lines.append("Q57 basis series (n = 12): " + ", ".join(f"Omega {k}: {v:.10f}" for k, v in out["series_Q57"].items()))
        lines.append(f"basis steps: 14->16 {out['steps']['14_to_16']:.3e}, 16->18 {out['steps']['16_to_18']:.3e}, "
                     f"ratio {out['steps']['ratio']:.3f}")
        lines.append("Q57 order series (Omega = 18): " + ", ".join(f"n {k}: {v:.10f}" for k, v in out["order_series_Q57"].items()))
        lines.append(f"order steps: n 8->10 {out['order_steps']['n8_to_n10']:.3e}, n 10->12 {out['order_steps']['n10_to_n12']:.3e}, "
                     f"ratio {out['order_steps']['ratio']:.3f}")
        lines.append("eps = |norm_quadrature/norm_exact - 1|: " + ", ".join(f"{k}: {v:.2e}" for k, v in out["eps_norm"].items()))
        lines.append(f"u parts: basis {out['u_parts']['basis']:.3e}, quadrature order {out['u_parts']['quadrature_order']:.3e}, "
                     f"noise {out['u_parts']['noise']:.3e}")
    if out["value"] is not None:
        lines.append(f"VALUE: Q57(2^3P) = {out['value']:.10f}, u = {out['u']:.3e} (estimate)")
        lines.append(f"QP3 - QP2 = {out['value'] - out['QP2']['value']:.3e} (the last basis step)")
        lines.append(f"use clause: u(QP3) < u(QP2) = {out['QP2']['u']:.3e}: {out['use_clause']['u_below_QP2']}")
    else:
        lines.append("NO VALUE: a check failed (rule S22 keeps QP2's Q57)")
    if "not_used" in out:
        lines.append("Not used (printed only): Q57 with Kato's cusp " +
                     ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q57_kato_cusp"].items()))
        lines.append("Not used (printed only): Q56 " +
                     ", ".join(f"{k}: {v:.10f}" for k, v in out["not_used"]["Q56"].items()))
    if "rows" in out:
        for k, r in out["rows"].items():
            lines.append(f"row {k}: source {r['source']}, N {r['N']}, solve {r['seconds_solve']} s, quadrature "
                         f"{r['seconds_quadrature']} s, peak memory {r['peak_memory_gb']} GB, machine {r['machine']}")
    return lines


def write_value(out, outdir=HERE):
    outdir = pathlib.Path(outdir)
    (outdir / "qp3_value.json").write_text(json.dumps(out, indent=1) + "\n")
    lines = report_lines(out)
    (outdir / "qp3_value_output.txt").write_text("\n".join(lines) + "\n")
    return lines


def made_up_rows(rows_dir, qp2_dir=QP2_ROWS):
    """Rows for the dry run, written to rows_dir: QP2's (16, n) and (12, 12) rows relabelled, with made-up
    Q57 and L2 at Omega = 18 and H5's stored Omega = 18 energy and N. Not rows of any rule."""
    res = json.loads((H5 / "results_h5_23P.json").read_text())
    e18 = {r["omega"]: r for r in res["runs"]}[18]
    h3 = json.loads((H3 / "results_23P.json").read_text())
    q1_18 = float({r["omega"]: r for r in h3["runs"]}[18]["exact"]["Q1"])
    src = {12: "omega16_n12.json", 10: "omega16_n10.json", 8: "omega16_n8.json"}
    made_up_q57 = {12: 24.5257474, 10: 24.5257452, 8: 24.5257022}
    for n, name in src.items():
        d = QP2_ROWS if n == 12 else HERE / "qp1_rows"
        r = json.loads((d / name).read_text())
        shift = made_up_q57[n] - r["values"]["Q57"]
        r["values"]["Q57"] = made_up_q57[n]
        r["checks"]["L2"] -= shift
        r.update({"omega": 18, "N": e18["N"], "E": e18["E"], "state": STATE, "rule": RULE, "made_up": True})
        r["checks"]["f0_exact"] = q1_18
        r["checks"]["norm_quadrature"] = r["checks"]["norm_exact"] * (1 + 1e-9)
        (pathlib.Path(rows_dir) / row_name(18, n)).write_text(json.dumps(r))
    r = json.loads((pathlib.Path(qp2_dir) / row_name(*REPRO)).read_text())
    r.update({"rule": RULE, "made_up": True})
    (pathlib.Path(rows_dir) / row_name(*REPRO)).write_text(json.dumps(r))


def dry_run():
    """Rule QP3 on made-up rows in a temporary folder; writes nothing in the repository."""
    with tempfile.TemporaryDirectory() as tmp:
        made_up_rows(tmp)
        out = apply_rule(load_rows(tmp), *reference_inputs())
        lines = report_lines(out, label=f"DRY RUN of rule {RULE} on made-up rows (not a value)")
    for line in lines:
        print(line)
    return 0 if out["all_checks_pass"] else 1


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("rows")
    a.add_argument("--omega", type=int, required=True)
    a.add_argument("--n", type=int, nargs="+", required=True)
    a.add_argument("--outdir", required=True)
    sub.add_parser("repro")
    v = sub.add_parser("value")
    v.add_argument("--outdir", default=str(HERE))
    sub.add_parser("dry-run")
    args = ap.parse_args(argv)
    if args.cmd == "rows":
        compute_rows(args.omega, args.n, args.outdir)
        return 0
    if args.cmd == "dry-run":
        return dry_run()
    qp2_repro, qp2, h5_energies, h3_q1 = reference_inputs()
    if args.cmd == "repro":
        checks = apply_repro(load_rows(ROWS, QP2_ROWS), qp2_repro, h5_energies, h3_q1)
        for line in format_checks(checks):
            print(line)
        ok = bool(checks) and all(c["pass"] for c in checks)
        print(f"reproduction row {REPRO}: all checks pass: {ok}")
        return 0 if ok else 1
    out = apply_rule(load_rows(ROWS, QP2_ROWS), qp2_repro, qp2, h5_energies, h3_q1)
    if not out["checks"][0]["pass"]:
        for line in format_checks(out["checks"]):
            print(line)
        print("rows missing: nothing written")
        return 1
    for line in write_value(out, args.outdir):
        print(line)
    return 0 if out["all_checks_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
