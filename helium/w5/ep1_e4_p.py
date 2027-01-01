#!/usr/bin/env python3
"""Task W5, run 84: E4 = <H'^(4)> of helium 2^3P, the spin-independent Breit-Pauli energy, from this project's own
expectation values by R3's regularized formula, rule EP1 (estimates).

    python helium/w5/ep1_e4_p.py rows --omega 10 --n 10 12 --out helium/w5/ep1_rows/ep1_O10.json
    python helium/w5/ep1_e4_p.py rows --omega 12 --n 10 --out helium/w5/ep1_rows/ep1_O12.json
    python helium/w5/ep1_e4_p.py rows --omega 14 --n 10 --out helium/w5/ep1_rows/ep1_O14.json
    python helium/w5/ep1_e4_p.py value              # rule EP1 on helium/w5/ep1_rows/*.json
    python helium/w5/ep1_e4_p.py value --dry-run    # made-up operators and rows; writes nothing

Why. Rules S5 to S21 take E4 of 2^3P from W3's rule D1P (helium/w3/el1_d1_23P.json, rule.inputs.E4:
-1.96735613348, u 1.60e-5): <H_A> on rule S2P's value row at Omega = 10, with u twice its step from Omega = 8.
That u is now the largest part of the 2^3P total's u (3.02e-4 of 0.835e-3 alpha^7 m, rule S21), 260 times the u
of R3's E4 of 2^3S (6.2e-8), which R3 formed from H5's expectation values on bases up to Omega = 18
(helium/w2/eq_23S.py). H5 stored the same expectation values for 2^3P up to Omega = 18; only the orbit-orbit
term is missing. This rule forms it and E4 of 2^3P the way R3 formed E4 of 2^3S.

What is computed.
  E4 = -(p1^4 + p2^4)/8 + (Z pi/2)[delta(r1) + delta(r2)] - (1/2) p1^i (delta^ij/r + r^i r^j/r^3) p2^j
  by w2_formulas.e4_triplet_s (R3, imported unchanged): <p1^4 + p2^4> = 4 <(E - V)^2> - 2 Q27 (from
  (p1^2 + p2^2) psi = 2 (E - V) psi), <(E - V)^2> = <V^2> - 3 E^2 (from <V> = 2E), <V^2> = 2 Z^2 (Q11 + Q12)
  - 4 Z Q13 + Q8, and (Z pi/2) <delta(r1) + delta(r2)> = (Z/4) Q1. The formula is the one for 2^3P as well:
  - the delta(r) terms of H^(4) (and the spin-spin contact term) vanish on a triplet, whose spatial function is
    odd under r1 <-> r2 (H5 sets Q2 = Q5 = Q6 = 0 for both triplets);
  - the spin-orbit, spin-other-orbit and spin-spin tensor terms are not part of the spin-independent E4 that
    rules S5 and S6 use (s5_vp_rad.py: "E4 (= <H'^(4)>, the spin-independent Breit-Pauli energy)"; their trace
    over the 2^3P_J levels with weights 2J + 1 is zero), and W3's <H_A> is the same spin-independent operator
    (for 2^3S W3's <H_A> agreed with R3's E4 to 3e-9, el1_p_s2.py);
  - the two identities hold for any eigenstate; on the basis state the first is what makes the form regularized,
    and the second holds to |<T> + E| (H3's exact <T>), which the rule adds to u.
  Inputs at each Omega: H3's exact E and Q1 (helium/checks/h3/results_23P.json); H5's Q8, Q11, Q12, Q13 and Q27
  (helium/checks/h5/results_h5_23P.json, quadrature order 10); and O_oo = <p1^i (delta^ij/r + r^i r^j/r^3) p2^j>
  by R3's orbit_orbit.orbit_orbit (helium/w2/orbit_orbit.py, imported unchanged: rmax 90, chunk 4000, the
  symmetric rule of helium/wavefunctions/quadrature.py, double precision) on the 2^3P state of H3's solver
  (states.solve_state, 512 bits), the state H3 and H5 used. orbit_orbit sums over the three Cartesian components
  of a P state (hessian.cartesian_derivatives) and divides by the summed norm: the per-component value, which is
  Table 3's normalization <P^i|P^i> = 1 for a scalar operator, as H5's bulk operators use it.

RULE EP1 (written and pushed before any production row; PREREGISTRATION.md section 2; R3's form):
  - Production rows, fixed now: (Omega, n) = (10, 10), (10, 12), (12, 10), (14, 10); one solve per Omega, each
    Omega in a process of its own, one file per Omega (ep1_rows/ep1_O<Omega>.json). Nothing else counts.
  - Rows of E4: E4(Omega) = e4_triplet_s(Q(Omega), E(Omega), O_oo(Omega, 10), charge=2), Omega = 10, 12, 14.
  - Value: E4(14).
  - u, added linearly:
      basis term: 2 |E4(14) - E4(12)| (section 2);
      order term: |dE4/dO_oo| |O_oo(10, 12) - O_oo(10, 10)| (R3's; the slope, -1/2, from SymPy);
      tail term: max over Omega' in (16, 18) of |E4*(Omega') - E4(14)|, with E4*(Omega') = e4_triplet_s(Q(Omega'),
        E(Omega'), O_oo(14, 10)): H5's stored operators at its two larger bases with the orbit-orbit value of the
        value's basis (no solve at 16 or 18 here: at 16 the solve alone took about 17 minutes and 9.2 GB, NOTES
        39b; at 18 it would exceed the 30-minute limit and this runner's 15 GB). It is not in R3's rule; it is
        added because those rows exist and show how far the operator part still moves beyond the value's basis;
      virial term: |E(14)| |<T>(14) + E(14)|.
  - Checks; if any fails, the rule gives no value:
    (1) each row's energy equals H3's stored exact E at its Omega to 1e-20, H5's E is H3's, and its N is H5's;
    (2) each row at n = 10 reproduces H5's quadrature on the same state and rule: its Q24 check (the same kernel
        times 1/r1) equals H5's Q24 to 1e-10 and its norm_quadrature H5's to 1e-10 relative;
    (3) each row's norm_quadrature equals H5's exact norm 2 pi^2 s to 1e-8 relative;
    (4) |O_oo(10, 12) - O_oo(10, 10)| <= 1e-8;
    (5) |O_oo(14, 10) - O_oo(12, 10)| <= 1e-7 (the orbit-orbit term is not what sets the basis term);
    (6) the basis steps of E4 fall: |E4(14) - E4(12)| < |E4(12) - E4(10)|;
    (7) |<T> + E| <= 1e-9 at Omega = 10, 12, 14;
    (8) every number finite, u > 0.
    A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.
  - Reading RA, not a check: EP1's value against W3's D1P E4: 'consistent' if they differ by at most the sum of
    their u, else 'inconsistent'. Both estimate the same number.
  - Reading RB, not a check: EP1's value against PYP16 (arXiv:1610.04060v1) Table II's printed E^(4) of 2^3P,
    -1.967358377 (C0's transcription, helium/checks/c0/c0_reassemble.py EXTERNAL; u(ref) half a unit of its last
    digit, 5e-10), under section 2's rule: agree, in between or more than 3U apart. It decides nothing here.
  - Use: if EP1 gives a value and its u is below W3's (1.60e-5), a later rule, pushed before its values, may put
    EP1's value and u in place of W3's D1P E4 of 2^3P in the 2^3P assembly (rules S5 to S21), whatever RA and RB
    read; it must report RA. If not, W3's stays in use. E4 of 2^3S (R3's) is not touched. W3's own rules are not
    touched either.
  - Forecast (not a check): checks (1) to (8) pass; the basis step from 12 to 14 between 1e-7 and 1e-6 (H5's
    exact Q1 alone, (Z/4) Q1, moves E4 by -3.8e-7 there; Q1 is the slowest of the inputs, a direct delta
    function); the basis term the largest part of u; u between 3e-7 and 3e-6, well below W3's 1.60e-5; O_oo
    near 1e-2 to 1e-1 in size, with Omega and order steps below 1e-9; RA consistent; RB agree or in between,
    |value - printed| below 2e-6; each row in under 15 minutes (the Omega = 14 solve took 524 s in run 30).

Not blind. Known when this rule was written: W3's E4 of 2^3P and its u; PYP16's printed E^(4) of 2^3P (C0's
EXTERNAL, and helium/w2/recoil_e6_v_formula_check.py); R3's E4 of 2^3S, its rows and u (eq_23S.json); H5's
stored 2^3P operators at every Omega, of which I read Q8, Q24 and Q27 (Q27 moves by +2.9e-9 from 12 to 14, +8.4e-9
from 14 to 16 and -6.6e-7 from 16 to 18; at 18, R3's E4 of 2^3S also jumped, by 37 times its step at 16, while
the two codes' Q24 drifted apart by 1.3e-11, so double-precision rounding grows at 18, a reading not shown for
2^3P) and H5's exact Q1 (15.819309858 at 12, 15.819309101 at 14, 15.819308935 at 16, 15.819308908 at 18). A
timing probe at Omega = 8 that kept no value (solve 20 s; 0.035 s per chunk of 4000 points). No orbit-orbit
value of 2^3P and no combination of H5's operators into E4 had been formed before the push.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import w2_formulas as fm  # noqa: E402  (R3's e4_triplet_s, unchanged)

ROWS_DIR = HERE / "ep1_rows"
VALUE_FILE = HERE / "ep1_value.json"
OUTPUT_FILE = HERE / "ep1_value_output.txt"
H3_FILE = ROOT / "helium" / "checks" / "h3" / "results_23P.json"
H5_FILE = ROOT / "helium" / "checks" / "h5" / "results_h5_23P.json"
W3_FILE = ROOT / "helium" / "w3" / "el1_d1_23P.json"
STATE = "2^3P"
Z = 2
DIGITS_EXACT = 25
PRODUCTION = {10: (10, 12), 12: (10,), 14: (10,)}
ROW_OMEGAS = (10, 12, 14)
TAIL_OMEGAS = (16, 18)
VALUE_OMEGA = 14
N_MAIN, N_HIGH = 10, 12
RMAX, CHUNK, PREC = 90.0, 4000, 512
LIMITS = {"energy": 1e-20, "q24": 1e-10, "norm_h5_rel": 1e-10, "norm_exact_rel": 1e-8, "order": 1e-8,
          "oo_step": 1e-7, "virial": 1e-9}
W3_U = 1.6023188587066528e-05          # the u of W3's D1P E4 of 2^3P, as the use clause states it (checked on load)
PYP16_U = 5e-10


def row_file(omega, directory=ROWS_DIR):
    return pathlib.Path(directory) / f"ep1_O{omega}.json"


# ---------------------------------------------------------------------------------------------- rows

def run_row(omega, ns, out):
    """Solve 2^3P at Omega and take R3's orbit-orbit quadrature at each order n (one production file)."""
    if omega not in PRODUCTION or tuple(ns) != PRODUCTION[omega]:
        raise SystemExit(f"(Omega, n) = ({omega}, {ns}) is not a production row of rule EP1")
    import orbit_orbit as oo_mod  # noqa: E402  (R3's helium/w2/orbit_orbit.py, unchanged)
    from states import solve_state  # noqa: E402
    t = time.time()
    st = solve_state(STATE, omega, prec=PREC)
    data = {"rule": "EP1", "state": STATE, "omega": omega, "N": len(st.basis), "prec": PREC, "rmax": RMAX,
            "chunk": CHUNK, "E": st.energy.str(DIGITS_EXACT, radius=False), "seconds_solve": round(time.time() - t, 1),
            "quadrature": {}}
    for n in ns:
        t = time.time()
        res = oo_mod.orbit_orbit(st, n=n, rmax=RMAX, chunk=CHUNK)
        res["seconds"] = round(time.time() - t, 1)
        data["quadrature"][str(n)] = res
        print(omega, n, f"{res['seconds']} s", flush=True)
    pathlib.Path(out).write_text(json.dumps(data, indent=1) + "\n")


def load_rows(directory=ROWS_DIR):
    rows = {}
    for omega, ns in PRODUCTION.items():
        f = row_file(omega, directory)
        if not f.exists():
            raise SystemExit(f"missing production row {f.name}: rule EP1 gives no value")
        d = json.loads(f.read_text())
        if d.get("rule") != "EP1" or d.get("state") != STATE or d.get("omega") != omega \
                or sorted(d.get("quadrature", {}), key=int) != [str(n) for n in ns] or d.get("prec") != PREC \
                or d.get("rmax") != RMAX or d.get("chunk") != CHUNK:
            raise SystemExit(f"{f.name} is not the production row {omega}, {ns}")
        rows[omega] = d
    return rows


# ---------------------------------------------------------------------------------------------- inputs

def load_operators():
    """Omega -> H3's and H5's stored numbers for 2^3P (Omega = 10 to 18)."""
    h3 = {r["omega"]: r for r in json.loads(H3_FILE.read_text())["runs"]}
    h5 = {r["omega"]: r for r in json.loads(H5_FILE.read_text())["runs"]}
    ops = {}
    for om in ROW_OMEGAS + TAIL_OMEGAS:
        a, b = h3[om], h5[om]
        ops[om] = {"E": a["exact"]["E"], "E_h5": b["E"], "T": a["exact"]["T"], "N_h3": a["N"], "N_h5": b["N"],
                   "Q1": a["exact"]["Q1"], "Q8": b["values"]["Q8"], "Q11": b["values"]["Q11"],
                   "Q12": b["values"]["Q12"], "Q13": b["values"]["Q13"], "Q27": b["values"]["Q27"],
                   "Q24": b["values"]["Q24"], "norm_quadrature": b["values"]["norm_quadrature"],
                   "norm_exact": b["checks"]["norm_exact"], "quadrature_n": b["quadrature_n"]}
    return ops


def load_w3():
    d = json.loads(W3_FILE.read_text())["rule"]
    e4 = d["inputs"]["E4"]
    if float(e4["u"]) != W3_U or d["guards_pass"] is not True:
        raise SystemExit("W3's D1P E4 of 2^3P is not the one this rule names")
    return float(e4["value"]), float(e4["u"])


def load_pyp16():
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))
    import c0_reassemble as c0  # noqa: E402  (C0's transcription of PYP16 Table II)
    return c0.EXTERNAL["E4"][STATE][0]


def q_values(op):
    """The operator dict e4_triplet_s takes (R3's precision conventions: exact reductions at 25 digits, double
    precision quadratures by repr)."""
    Q = {"Q1": sp.Float(op["Q1"], DIGITS_EXACT)}
    for k in ("Q8", "Q11", "Q12", "Q13", "Q27"):
        Q[k] = sp.Float(repr(op[k]), 17)
    return Q, sp.Float(op["E"], DIGITS_EXACT)


def e4_of(op, oo):
    Q, E = q_values(op)
    return fm.e4_triplet_s(Q, E, oo, charge=Z)


def slope_oo(op):
    Q, E = q_values(op)
    x = sp.Symbol("oo")
    return sp.diff(fm.e4_triplet_s(Q, E, x, charge=Z), x)


# ---------------------------------------------------------------------------------------------- the rule

def apply_rule(rows, ops, w3, pyp16, label="rule EP1"):
    """Rule EP1 on the production rows and the stored operators. Returns (data, text)."""
    checks = {}
    # (1) energies and N
    ok, detail = True, []
    for om in ROW_OMEGAS:
        r, op = rows[om], ops[om]
        d_e = abs(sp.Float(r["E"], DIGITS_EXACT) - sp.Float(op["E"], DIGITS_EXACT))
        d_h5 = abs(sp.Float(op["E_h5"], DIGITS_EXACT) - sp.Float(op["E"], DIGITS_EXACT))
        good = d_e <= LIMITS["energy"] and d_h5 <= LIMITS["energy"] and r["N"] == op["N_h5"] == op["N_h3"]
        ok &= bool(good)
        detail.append(f"Omega {om}: |E - H3| {float(d_e):.1e}, N {r['N']}")
    checks["(1) energies are H3's and H5's, N is H5's"] = (ok, "; ".join(detail))
    # (2) H5's quadrature reproduced; (3) norm against the exact norm
    ok2, ok3, d2, d3 = True, True, [], []
    for om in ROW_OMEGAS:
        q, op = rows[om]["quadrature"][str(N_MAIN)], ops[om]
        dq = abs(q["Q24_check"] - op["Q24"])
        dn = abs(q["norm_quadrature"] / op["norm_quadrature"] - 1)
        ok2 &= op["quadrature_n"] == N_MAIN and dq <= LIMITS["q24"] and dn <= LIMITS["norm_h5_rel"]
        d2.append(f"Omega {om}: Q24 {dq:.1e}, norm {dn:.1e}")
        for n, qq in rows[om]["quadrature"].items():
            de = abs(qq["norm_quadrature"] / op["norm_exact"] - 1)
            ok3 &= de <= LIMITS["norm_exact_rel"]
            d3.append(f"({om}, {n}) {de:.1e}")
    checks["(2) each n = 10 row reproduces H5's Q24 and quadrature norm"] = (bool(ok2), "; ".join(d2))
    checks["(3) each quadrature norm is H5's exact norm 2 pi^2 s"] = (bool(ok3), "; ".join(d3))
    oo = {(om, int(n)): sp.Float(repr(q["orbit_orbit"]), 17) for om in ROW_OMEGAS
          for n, q in rows[om]["quadrature"].items()}
    d_order = abs(oo[(10, N_HIGH)] - oo[(10, N_MAIN)])
    checks["(4) orbit-orbit order change at Omega = 10"] = (bool(d_order <= LIMITS["order"]), f"{float(d_order):.2e}")
    d_oo = abs(oo[(14, N_MAIN)] - oo[(12, N_MAIN)])
    checks["(5) orbit-orbit step from 12 to 14"] = (bool(d_oo <= LIMITS["oo_step"]), f"{float(d_oo):.2e}")
    e4 = {om: e4_of(ops[om], oo[(om, N_MAIN)]) for om in ROW_OMEGAS}
    step1, step2 = e4[12] - e4[10], e4[14] - e4[12]
    checks["(6) the basis steps of E4 fall"] = (bool(abs(step2) < abs(step1)),
                                                f"{float(step1):+.3e}, {float(step2):+.3e}")
    vir = {om: abs(sp.Float(ops[om]["T"], DIGITS_EXACT) + sp.Float(ops[om]["E"], DIGITS_EXACT)) for om in ROW_OMEGAS}
    checks["(7) |<T> + E| at Omega = 10, 12, 14"] = (all(v <= LIMITS["virial"] for v in vir.values()),
                                                     ", ".join(f"{float(v):.1e}" for v in vir.values()))
    # u
    tail = {om: e4_of(ops[om], oo[(VALUE_OMEGA, N_MAIN)]) for om in TAIL_OMEGAS}
    terms = {"basis": 2 * abs(step2),
             "order": abs(slope_oo(ops[VALUE_OMEGA])) * d_order,
             "tail": max(abs(tail[om] - e4[VALUE_OMEGA]) for om in TAIL_OMEGAS),
             "virial": abs(sp.Float(ops[VALUE_OMEGA]["E"], DIGITS_EXACT)) * vir[VALUE_OMEGA]}
    value = e4[VALUE_OMEGA]
    u = sum(terms.values(), sp.Integer(0))
    finite = all(math.isfinite(float(x)) for x in list(e4.values()) + list(terms.values()) + list(tail.values()))
    checks["(8) every number finite, u > 0"] = (bool(finite and u > 0), f"u = {float(u):.3e}")
    passed = all(v[0] for v in checks.values())
    w3_value, w3_u = w3
    data = {"rule": "EP1", "label": label + ": E4 = <H'^(4)> of 2^3P by R3's e4_triplet_s from H3's and H5's "
            "operators and R3's orbit-orbit quadrature; estimates", "state": STATE,
            "checks": {k: {"pass": v[0], "detail": v[1]} for k, v in checks.items()}, "all_checks_pass": passed,
            "rows": [{"omega": om, "N": rows[om]["N"], "E": rows[om]["E"],
                      "orbit_orbit": {n: str(oo[(om, int(n))]) for n in rows[om]["quadrature"]},
                      "E4": str(sp.N(e4[om], 17)),
                      "seconds": {"solve": rows[om]["seconds_solve"],
                                  **{n: q["seconds"] for n, q in rows[om]["quadrature"].items()}}}
                     for om in ROW_OMEGAS],
            "steps": [float(step1), float(step2)],
            "tail_rows": {str(om): str(sp.N(tail[om], 17)) for om in TAIL_OMEGAS},
            "u_terms": {k: float(v) for k, v in terms.items()},
            "slope_dE4_dOoo": str(slope_oo(ops[VALUE_OMEGA])),
            "w3_D1P_E4": {"value": w3_value, "u": w3_u}}
    if passed:
        data["value"], data["u"] = float(value), float(u)
        diff = float(value) - w3_value
        data["RA"] = {"minus_w3": diff, "sum_u": float(u) + w3_u,
                      "reading": "consistent" if abs(diff) <= float(u) + w3_u else "inconsistent"}
        data["u_below_w3"] = bool(float(u) < w3_u)
        if pyp16 is not None:
            d, U = float(value - sp.Float(pyp16, 20)), float(u) + PYP16_U
            verdict = "agree" if abs(d) <= U else ("more than 3U apart" if abs(d) > 3 * U else "in between")
            data["RB"] = {"printed": pyp16, "source": "PYP16 (arXiv:1610.04060v1) Table II, row E^(4), column 2^3P; "
                          "C0's transcription", "u_ref": PYP16_U, "d": d, "U": U, "d_over_U": abs(d) / U,
                          "reading": verdict}
    else:
        data["value"], data["u"] = None, None
    return data, render(data)


def render(data):
    lines = [f"{data['label']}", ""]
    for r in data["rows"]:
        oo = ", ".join(f"n {n}: {v}" for n, v in r["orbit_orbit"].items())
        lines.append(f"Omega {r['omega']} (N {r['N']}): E4 = {r['E4']}; orbit-orbit {oo}; seconds {r['seconds']}")
    lines.append(f"E4 steps: 10 -> 12 {data['steps'][0]:+.3e}, 12 -> 14 {data['steps'][1]:+.3e}")
    lines.append("tail rows (H5's operators at 16 and 18, orbit-orbit of Omega 14): "
                 + ", ".join(f"{k}: {v}" for k, v in data["tail_rows"].items()))
    lines.append("")
    for k, v in data["checks"].items():
        lines.append(f"{k}: {'pass' if v['pass'] else 'FAIL'} ({v['detail']})")
    lines.append("")
    if data["all_checks_pass"]:
        lines.append(f"E4(2^3P) = {data['value']:.15f}, u {data['u']:.3e}")
        lines.append("u terms: " + ", ".join(f"{k} {v:.3e}" for k, v in data["u_terms"].items()))
        w3 = data["w3_D1P_E4"]
        lines.append(f"W3's D1P E4 (in use): {w3['value']:.15f}, u {w3['u']:.3e}; u below W3's: {data['u_below_w3']}")
        ra = data["RA"]
        lines.append(f"RA (reading): EP1 - W3 = {ra['minus_w3']:+.3e} against {ra['sum_u']:.3e}: {ra['reading']}")
        if "RB" in data:
            rb = data["RB"]
            lines.append(f"RB (reading): EP1 - printed {rb['printed']} = {rb['d']:+.3e}, U = {rb['U']:.3e}, "
                         f"{rb['d_over_U']:.2f} U: {rb['reading']}")
    else:
        lines.append("A check failed: rule EP1 gives no value.")
    return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------------------------- dry run

def dry_inputs():
    """Made-up operators and rows with the production layout (no number of 2^3P enters)."""
    ops, rows = {}, {}
    for i, om in enumerate(ROW_OMEGAS + TAIL_OMEGAS):
        e = f"-2.{100000 + i:06d}000000000000000000"
        ops[om] = {"E": e, "E_h5": e, "T": str(-float(e)), "N_h3": 100 + om, "N_h5": 100 + om,
                   "Q1": f"{15.0 + 0.1 * 2.0 ** -i:.20f}", "Q8": 0.1 + 1e-4 * 2.0 ** -i, "Q11": 4.0, "Q12": 0.5,
                   "Q13": 0.3, "Q27": 1.2 + 1e-5 * 2.0 ** -i, "Q24": -0.1, "norm_quadrature": 1.0, "norm_exact": 1.0,
                   "quadrature_n": N_MAIN}
    for om, ns in PRODUCTION.items():
        rows[om] = {"rule": "EP1", "state": STATE, "omega": om, "N": 100 + om, "E": ops[om]["E"], "prec": PREC,
                    "rmax": RMAX, "chunk": CHUNK, "seconds_solve": 0.0,
                    "quadrature": {str(n): {"orbit_orbit": 0.01 + 1e-10 * (n - 10) + 1e-9 / om, "Q24_check": -0.1,
                                            "norm_quadrature": 1.0, "npoints": 0, "seconds": 0.0} for n in ns}}
    return rows, ops, (-2.0, W3_U), None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rows")
    r.add_argument("--omega", type=int, required=True)
    r.add_argument("--n", type=int, nargs="+", required=True)
    r.add_argument("--out", required=True)
    v = sub.add_parser("value")
    v.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if args.cmd == "rows":
        run_row(args.omega, args.n, args.out)
        return
    if args.dry_run:
        rows, ops, w3, pyp16 = dry_inputs()
        data, text = apply_rule(rows, ops, w3, pyp16, label="DRY RUN (made-up inputs), rule EP1")
        print(text, end="")
        return
    data, text = apply_rule(load_rows(), load_operators(), load_w3(), load_pyp16())
    VALUE_FILE.write_text(json.dumps(data, indent=1) + "\n")
    OUTPUT_FILE.write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
