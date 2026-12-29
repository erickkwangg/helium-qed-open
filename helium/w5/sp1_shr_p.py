#!/usr/bin/env python3
"""Task W5, run 4: S_HR of helium 2^3P, the first row of PYP21 Table 3, by rule SP1 (estimates).

    python helium/w5/sp1_shr_p.py rows --omega 8 --n 8 [--chunk 1500] --out helium/w5/sp1_rows/FILE.json
    python helium/w5/sp1_shr_p.py value          # rule SP1 on helium/w5/sp1_rows/*.json

What is computed. PYP21 (arXiv:2103.01037v2, hea7lamb_v2.tex) Table 3 (tab:sec:2P1), first row, is

    S_HR(2^3P) = sum'_n (1/(E_0 - E_n)) <3P^i|H_R'|n 3P^i> <n 3P^k|H_R|3P^k>,

with the caption's normalization <P^i|P^i> = 1 (summed over i). H_R and H_R' are scalars, so each
sum over i or k gives the reduced matrix element, and the row is the second-order form of one
normalized Cartesian component: <H_R' psi|G'|H_R psi>, G' = (E_0 - H_0)^-1 with 2^3P excluded. The
intermediate states n 3P^o have the state's own symmetry, so G' is built in the 2^3P basis itself
(helium/wavefunctions/pstate.py: Phi_m = r1_m phi(r1, r2, r12) - r2_m phi(r2, r1, r12)). The row enters
E_SE^sec and E_VP^sec with the same coefficients as Table 2's (PYP21 lines 333, 403; not derived here,
stage D3). Operators, the reading of the bra side and the method are SH1's (sh1_shr.py docstring):

    S_HR = T(R', R) = <f' + 8g|G'|f - g> + 8 <u|f> - <f'|u> - 8 <g|u>,   Q = (Z^2/2)(ln r1 + ln r2),

R3's transformed sum made bilinear. The code is SH1's: sh1_shr.vectors_shr (R3's double-precision
quadrature, ea_prime.log_rule; it sums the three Cartesian components and divides by 3, so every
vector and integral is per component, matching the solver's matrices for one component) and
sh1_shr.gram (R3's arb solve with the rank-one term for the reference). Only the state, its basis and
its exact matrices (pstate.build_components_p) are new here.

What is different for 2^3P (a reading; it is why this needs its own rule). Q removes the 1/r_a^2
term of the s-wave part of psi at a nucleus (the 1s electron there, cusp -Z), as for 2^3S. It does
not remove the term of a p-wave part: for psi ~ r_a^m F near r_a = 0, (r_a . grad_a/r_a^3) psi ~
r_a^m F/r_a^3, which is also of order 1/r_a^2. In 2^3S such parts come only from correlation; in
2^3P one is the 2p electron's own. Its second-order sum converges (the Fourier tail is 1/k, as for
the s-wave term), but the basis may describe it more slowly. So the transformed sum may converge more
slowly than for 2^3S, and u below comes from the basis steps, as section 2 asks. Trial rows, not
production rows and never used, run before this rule was written (to time them and test the code):
Omega = 4 (N = 70), orders 6 and 8: the transformed S_HR was 190.8136 and 190.8169, the plain 166.51;
at order 6 the quadrature norm and <psi|g> were off by 2.2e-6 and 1.2e-5, at order 8 by 9e-9 and
3e-8, so the production rows use order 8 and above. Order 8 took 95 s at N = 70 on this runner.

RULE SP1 (written and pushed before any production row; PREREGISTRATION.md section 2 in the form
of SH1, with the checks that need R3's 2^3S rows replaced by checks on the 2^3P state):
  - Production rows, fixed now: quadrature ea_prime.log_rule, double precision, (Omega, order,
    chunk) in {(6, 8, 1500), (6, 10, 1500), (8, 8, 1500), (10, 8, 1500), (10, 8, 1000)}. Nothing
    else counts. Only the transformed sum counts; the plain sum is printed and never used.
  - Value: the transformed S_HR at Omega = 10 (N = 572), order 8, chunk 1500.
  - u, added linearly: twice |step from Omega = 8 to 10| (order 8, chunk 1500); twice |step from
    order 8 to order 10| at Omega = 6; the rounding term |change of the value from chunk 1500 to
    chunk 1000| at Omega = 10; the noise term (the largest |change| of S_HR in three draws, when each
    component of both right-hand sides b - gv and b' + 8 gv of the value's row is multiplied by
    1 + 1e-13 x (standard normal), seed 20261229); and half the |asymmetry| of the value's row.
    The noise size 1e-13 is about 900 double-precision ulps, the same multiple of the arithmetic's
    ulp as SH2's 1e-16 in long double (SH1's 1e-12 was not sized to anything; NOTES 12d).
  - Checks; if one fails, the rule gives no value:
    (1) the quadrature reproduces the state's exact norm: |<psi|psi>_quadrature / s - 1| <= 1e-6 in
        every production row (this replaces SH1's check against R3's 2^3S rows, which do not exist
        for 2^3P; SH1's check 1 already tested the shared code on 2^3S);
    (2) <H_R'> = x^T b'/s equals 2 Z Q_1 (H3's exact Q_1 of 2^3P at the same Omega,
        helium/checks/h3/results_23P.json) to 1e-6 relative in every production row, and <H_R> at
        Omega = 8 and 10 (order 8, chunk 1500) differ by at most 1e-5;
    (3) |<psi|g>| <= 1e-6 at the value's row and <= 1e-5 in every other production row (the identity
        behind the transformation holds for the exact state; <psi|g> = 0 there);
    (4) Cauchy-Schwarz: P(R',R)^2 <= P(R,R) P(R',R') for the plain forms of every production row
        (G' is negative definite on the functions orthogonal to psi: 2^3P is the lowest 3P^o state),
        and the same for the transformed forms of the value's row;
    (5) the plain diagonal sums <f|G'|f> and <f'|G'|f'> fall with Omega at order 8;
    (6) the noise term and the half asymmetry are each below 1 % of |value|;
    (7) the transformed S_HR converges: |step from Omega = 8 to 10| < |step from Omega = 6 to 8|
        (order 8, chunk 1500).
  - Also printed (not part of the comparison): S_HR's terms in E_SE^sec and E_VP^sec with the
    paper's coefficients, alpha^-1 = 137.035999084 (as SH1), in alpha^7 m, with u scaled.
A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.

Not blind: the printed S_HR of 2^3P (190.798218(3), helium/targets/reference_values.yaml) was known
when this rule was written, and so were SH1's and SH2's results for 2^3S. The comparison is a separate
script (compare_sp1.py), written and run after this rule's value is pushed. Everything here is an
**estimate** (double-precision quadrature; convergence with the basis).
"""

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
import sh1_shr as sh  # noqa: E402
import second_order as so  # noqa: E402
from pstate import build_components_p  # noqa: E402
from solver import lowest_eigenvalue  # noqa: E402
from states import STATE_SETUPS, TripletState, build_basis  # noqa: E402

ROWS_DIR = HERE / "sp1_rows"
VALUE_FILE = HERE / "sp1_value.json"
H3_RESULTS = ROOT / "helium" / "checks" / "h3" / "results_23P.json"

# Production rows of rule SP1: (Omega, quadrature order, chunk)
PRODUCTION = [(6, 8, 1500), (6, 10, 1500), (8, 8, 1500), (10, 8, 1500), (10, 8, 1000)]
VALUE_ROW = (10, 8, 1500)
NOISE_EPS = 1e-13
NOISE_DRAWS = 3
NOISE_SEED = 20261229
ALPHA_INV = 137.035999084
QPRIME_OVER_Q = sh.QPRIME_OVER_Q      # -8, as for 2^3S (the 1s electron's cusp; see the docstring)


def solve_p(omega, prec=512):
    """2^3P at basis size omega, as states.solve_state does, but keeping H (one matrix build)."""
    setup = STATE_SETUPS["2^3P"]
    basis = build_basis("P", setup["sets"], omega)
    S, T, V, W = build_components_p(basis)
    H = T - 2 * V + W
    energy, x = lowest_eigenvalue(H, S, setup["shift"], prec=prec)
    st = TripletState("2^3P", "P", basis, x, S=S, energy=energy, prec=prec)
    st.omega, st.sets = omega, setup["sets"]
    return st, S, H


def shr_row_p(omega, n=8, chunk=1500, rule="log", prec=512, noise_eps=NOISE_EPS, log=print):
    """One row: S_HR = T(R', R) for 2^3P by SH1's transformed bilinear sum, in the 2^3P basis.

    The same formulas as sh1_shr.shr_row (its docstring), with the P-state basis and matrices:
    sh1_shr.vectors_shr sums over the three Cartesian components and divides by 3, so every
    quantity is per component, which is the normalization <P^i|P^i> = 1 (summed over i) of Table 3
    for a scalar operator."""
    t0 = time.time()
    st, S, H = solve_p(omega, prec=prec)
    t_m = time.time()
    b, bp, gv, sums = sh.vectors_shr(st, st.energy.mid(), n=n, chunk=chunk, rule=rule)
    t1 = time.time()
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    A = b - gv
    Bq = bp - QPRIME_OVER_Q * gv
    cols = [A, Bq, b, bp]
    rng = np.random.default_rng(NOISE_SEED)
    for _ in range(NOISE_DRAWS):
        cols.append(A * (1 + noise_eps * rng.standard_normal(A.size)))
        cols.append(Bq * (1 + noise_eps * rng.standard_normal(Bq.size)))
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols, prec=prec)
    hr, hrp = means[2], means[3]
    qbar = sums["q"] / s
    psi_g = float(x @ gv) / s
    qf = sums["qf"] / s - qbar * hr
    qfp = sums["qfp"] / s - qbar * hrp
    qg = sums["qg"] / s - qbar * psi_g
    c = QPRIME_OVER_Q
    scal_pr = -c * qf - qfp + c * qg
    smooth_pr, smooth_rp = G[1][0], G[0][1]
    t_rr = G[0][0] - 2 * qf + qg
    t_pp = G[1][1] - 2 * c * qfp + c * c * qg
    t_pr = 0.5 * (smooth_pr + smooth_rp) + scal_pr
    noise = []
    for d in range(NOISE_DRAWS):
        i, j = 4 + 2 * d, 5 + 2 * d
        noise.append(abs(0.5 * (G[j][i] + G[i][j]) + scal_pr - t_pr))
    row = {
        "state": "2^3P", "omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False),
        "quadrature_n": n, "rule": rule, "chunk": chunk, "noise_eps": noise_eps,
        "S_HR_transformed": f"{t_pr:.12f}", "S_HR_plain": f"{0.5 * (G[3][2] + G[2][3]):.12f}",
        "RR_transformed": f"{t_rr:.12f}", "RR_plain": f"{G[2][2]:.12f}",
        "T_primeprime_transformed": f"{t_pp:.12f}", "plain_primeprime": f"{G[3][3]:.12f}",
        "smooth_RR": f"{G[0][0]:.12f}", "smooth_PR": f"{smooth_pr:.12f}", "smooth_RP": f"{smooth_rp:.12f}",
        "smooth_PP": f"{G[1][1]:.12f}", "plain_PR": f"{G[3][2]:.12f}", "plain_RP": f"{G[2][3]:.12f}",
        "Q_f": f"{qf:.12f}", "Q_fprime": f"{qfp:.12f}", "Q_g": f"{qg:.12f}", "Q_mean": f"{qbar:.12f}",
        "H_R": f"{hr:.12f}", "H_R_prime": f"{hrp:.12f}", "H_R_prime_direct": f"{sums['fp'] / s:.12f}",
        "norm_ratio": sums["norm"] / s, "psi_g": psi_g, "psi_g_direct": sums["g"] / s, "ortho_check": ortho,
        "asymmetry": smooth_pr - smooth_rp, "noise_changes": noise,
        "seconds_matrices": round(t_m - t0), "seconds_quadrature": round(t1 - t_m), "seconds": round(time.time() - t0),
    }
    log(f"  2^3P Omega = {omega}, order {n}, chunk {chunk}: N = {len(st.basis)}, S_HR transformed {t_pr:.9f}, "
        f"plain {row['S_HR_plain']}; RR transformed {t_rr:.9f}; noise {max(noise):.1e}  ({row['seconds']} s)")
    return row


# ---------------------------------------------------------------- rule SP1

def load_rows(directory=ROWS_DIR):
    rows = {}
    for path in sorted(pathlib.Path(directory).glob("*.json")):
        for r in json.loads(path.read_text())["rows"]:
            rows[(r["omega"], r["quadrature_n"], r["chunk"])] = r
    return rows


def h3_q1():
    return {r["omega"]: float(r["exact"]["Q1"]) for r in json.loads(H3_RESULTS.read_text())["runs"]}


def apply_rule(rows):
    """Rule SP1 on the rows {(Omega, order, chunk): row}. Returns (result dict, list of lines)."""
    lines, checks = [], {}
    missing = [k for k in PRODUCTION if k not in rows]
    if missing:
        return {"value": None, "reason": f"missing production rows {missing}"}, [f"missing rows: {missing}"]
    if any(abs(rows[k]["noise_eps"] - NOISE_EPS) > 0 for k in PRODUCTION):
        return {"value": None, "reason": "a production row has another noise size"}, ["noise size differs"]
    keys = ("S_HR_transformed", "S_HR_plain", "RR_transformed", "RR_plain", "T_primeprime_transformed",
            "plain_primeprime", "H_R", "H_R_prime")
    f = {k: {q: float(rows[k][q]) for q in keys} for k in PRODUCTION}
    Z = so.Z
    # (1) quadrature norm
    d1 = [(k, rows[k]["norm_ratio"] - 1) for k in PRODUCTION]
    checks["1_quadrature_norm"] = all(abs(v) <= 1e-6 for _, v in d1)
    lines.append("check 1, <psi|psi>_quadrature/s - 1: " + ", ".join(f"{k}: {v:+.1e}" for k, v in d1))
    # (2) <H_R'> = 2 Z Q1; <H_R> stable
    q1 = h3_q1()
    d2 = [(k, f[k]["H_R_prime"] / (2 * Z * q1[k[0]]) - 1) for k in PRODUCTION]
    hr_step = f[(10, 8, 1500)]["H_R"] - f[(8, 8, 1500)]["H_R"]
    checks["2_expectation_values"] = all(abs(a) <= 1e-6 for _, a in d2) and abs(hr_step) <= 1e-5
    lines.append("check 2, <H_R'>/(2 Z Q1) - 1 (H3's exact Q1 of 2^3P, same Omega): "
                 + ", ".join(f"{k}: {a:+.2e}" for k, a in d2))
    lines.append(f"  <H_R> at Omega 8 and 10: {f[(8, 8, 1500)]['H_R']:.10f}, {f[(10, 8, 1500)]['H_R']:.10f} "
                 f"(step {hr_step:+.1e}; must be at most 1e-5)")
    # (3) <psi|g>
    pg = [(k, rows[k]["psi_g"]) for k in PRODUCTION]
    checks["3_psi_g"] = all(abs(v) <= (1e-6 if k == VALUE_ROW else 1e-5) for k, v in pg)
    lines.append("check 3, <psi|g>: " + ", ".join(f"{k}: {v:+.1e}" for k, v in pg))
    # (4) Cauchy-Schwarz
    cs = [(k, "plain", f[k]["S_HR_plain"] ** 2 / (f[k]["RR_plain"] * f[k]["plain_primeprime"])) for k in PRODUCTION]
    kv = VALUE_ROW
    cs.append((kv, "transformed", f[kv]["S_HR_transformed"] ** 2
               / (f[kv]["RR_transformed"] * f[kv]["T_primeprime_transformed"])))
    checks["4_cauchy_schwarz"] = all(0 < v <= 1 for *_, v in cs)
    lines.append("check 4, Cauchy-Schwarz ratio T(R',R)^2 / (T(R,R) T(R',R')) (must be in (0, 1]):")
    for k, kind, v in cs:
        lines.append(f"  {k} {kind}: {v:.9f}")
    # (5) plain diagonal sums fall with Omega
    ladder = [(6, 8, 1500), (8, 8, 1500), (10, 8, 1500)]
    fall = all(f[ladder[i + 1]][q] < f[ladder[i]][q] for i in range(2) for q in ("RR_plain", "plain_primeprime"))
    checks["5_plain_falls"] = fall
    lines.append("check 5, plain <f|G'|f> and <f'|G'|f'> at order 8, Omega 6, 8, 10: "
                 + "; ".join(f"{f[k]['RR_plain']:.6f}, {f[k]['plain_primeprime']:.6f}" for k in ladder))
    # value and u
    value = f[VALUE_ROW]["S_HR_transformed"]
    step_omega = value - f[(8, 8, 1500)]["S_HR_transformed"]
    step_omega_prev = f[(8, 8, 1500)]["S_HR_transformed"] - f[(6, 8, 1500)]["S_HR_transformed"]
    step_order = f[(6, 10, 1500)]["S_HR_transformed"] - f[(6, 8, 1500)]["S_HR_transformed"]
    rounding = f[(10, 8, 1000)]["S_HR_transformed"] - value
    noise = max(rows[VALUE_ROW]["noise_changes"])
    half_asym = abs(rows[VALUE_ROW]["asymmetry"]) / 2
    checks["6_noise_asymmetry"] = noise < 0.01 * abs(value) and half_asym < 0.01 * abs(value)
    lines.append(f"check 6, noise term {noise:.2e}, half asymmetry {half_asym:.2e} (each must be below 1 % of |value|)")
    checks["7_converges"] = abs(step_omega) < abs(step_omega_prev)
    lines.append(f"check 7, steps of the transformed S_HR: Omega 6 to 8 {step_omega_prev:+.3e}, 8 to 10 {step_omega:+.3e}")
    u = 2 * abs(step_omega) + 2 * abs(step_order) + abs(rounding) + noise + half_asym
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))
    ln = math.log(ALPHA_INV**2 / 2)
    c_se = (5 / 9 + (2 / 3) * ln) / math.pi
    c_vp = -2 / (15 * math.pi)
    result = {
        "rule": "SP1", "state": "2^3P", "value_row": list(VALUE_ROW), "checks": checks, "all_checks_pass": ok,
        "S_HR": f"{value:.9f}" if ok else None, "u": f"{u:.2e}" if ok else None,
        "u_parts": {"omega_step_x2": f"{2 * abs(step_omega):.2e}", "order_step_x2": f"{2 * abs(step_order):.2e}",
                    "rounding": f"{abs(rounding):.2e}", "noise": f"{noise:.2e}", "half_asymmetry": f"{half_asym:.2e}"},
        "steps": {"omega_6_to_8": step_omega_prev, "omega_8_to_10": step_omega,
                  "order_8_to_10_at_omega_6": step_order, "chunk_1500_to_1000_at_omega_10": rounding},
        "plain_at_value_row": f[VALUE_ROW]["S_HR_plain"],
        "printed_coefficients_terms_alpha7m": None if not ok else {
            "E_SE_sec_term": f"{c_se * value:.7f}", "E_SE_sec_term_u": f"{c_se * u:.1e}",
            "E_VP_sec_term": f"{c_vp * value:.7f}", "E_VP_sec_term_u": f"{abs(c_vp) * u:.1e}",
            "note": "coefficients (1/pi)(5/9 + (2/3) ln(alpha^-2/2)) and -2/(15 pi) are PYP21's (lines 333, 403), "
                    f"not derived here (stage D3); alpha^-1 = {ALPHA_INV}"},
        "label": "estimates (double-precision quadrature, convergence with the basis); rule SP1 applied once",
    }
    lines.append("")
    lines.append("rows (Omega, order, chunk): S_HR transformed, plain; RR transformed (E'_A-type diagonal of 2^3P)")
    for k in PRODUCTION:
        lines.append(f"  {k}: {f[k]['S_HR_transformed']:.9f}, {f[k]['S_HR_plain']:.9f}; {f[k]['RR_transformed']:.9f}")
    lines.append("")
    if ok:
        lines.append(f"S_HR(2^3P) = {value:.9f}, u = {u:.2e} (rule SP1; estimate)")
        lines.append("  u parts: " + ", ".join(f"{k} {v}" for k, v in result["u_parts"].items()))
        t = result["printed_coefficients_terms_alpha7m"]
        lines.append(f"  with the paper's coefficients: E_SE^sec term {t['E_SE_sec_term']} (u {t['E_SE_sec_term_u']}), "
                     f"E_VP^sec term {t['E_VP_sec_term']} (u {t['E_VP_sec_term_u']}) alpha^7 m")
    else:
        lines.append("rule SP1 gives no value: a check failed")
    return result, lines


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pr = sub.add_parser("rows")
    pr.add_argument("--omega", type=int, required=True)
    pr.add_argument("--n", type=int, default=8)
    pr.add_argument("--chunk", type=int, default=1500)
    pr.add_argument("--noise", type=float, default=NOISE_EPS)
    pr.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args()
    if args.cmd == "rows":
        row = shr_row_p(args.omega, n=args.n, chunk=args.chunk, noise_eps=args.noise)
        pathlib.Path(args.out).write_text(json.dumps({
            "label": "helium 2^3P: S_HR = <H_R' psi|G'|H_R psi> (PYP21 Table 3, first row), transformed and plain; "
                     "estimates, rule SP1's rows (helium/w5/sp1_shr_p.py)", "rows": [row]}, indent=1) + "\n")
        return
    rows = load_rows()
    result, lines = apply_rule(rows)
    VALUE_FILE.write_text(json.dumps(result, indent=1) + "\n")
    print("W5 run 4: S_HR of 2^3P by rule SP1 (helium/w5/sp1_shr_p.py); estimates; no comparison with the paper here")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
