#!/usr/bin/env python3
"""Task W5, run 5: S_HR of helium 2^3P, the first row of PYP21 Table 3, by rule SP2 (estimates).

    python helium/w5/sp2_shr_p.py rows --omega 10 --n 8 [--chunk 1500] --out helium/w5/sp2_rows/FILE.json
    python helium/w5/sp2_shr_p.py value [--rule SP3]   # rule SP2 (or SP3) on helium/w5/sp2_rows/*.json

Why a second rule. Rule SP1 (sp1_shr_p.py) gave 190.807 326 with u 0.0044, but its transformed sum
still fell by 0.0030 and 0.0020 per basis step (NOTES 13c), so its u, twice the last step, probably
does not cover the rest of the convergence. A reading (NOTES 13c, not shown): SP1's Q removes the
1/r_a^2 terms that the s-wave part of psi gives in H_R psi at a nucleus, not those of the 2p
electron's p-wave part. The trial of run 4 (pwave_trial.py; exploratory, NOTES 13e) adds a second
piece U_p = mu sum_a d_{r_a} psi (mu = -Z/4) on the H_R side, which removes the p-wave terms too:

    S_HR = <f' + 8 g_Q|G'|f - g_Q - g_p> + 8 <u_Q|f> - <f'|u> - 8 <g_Q|u>,   u = u_Q + u_p,
    g_p = mu sum_a [H, d_{r_a}] psi   (its formula: pwave_trial.py docstring, checked in SymPy),

exact for the exact state. The code is the trial's, unchanged: pwave_trial.vectors_pwave (SH1's
quadrature lines plus the p-wave piece) and sh1_shr.gram (R3's arb solve, the reference removed by
the rank-one term), in the 2^3P basis (sp1_shr_p.solve_p). The same rows also give SP1's form.

What the trial showed (rows at Omega = 4, 5, 6, order 8; seen, so none of them enters this rule):
the U_p form swings from row to row (190.7708, 190.8038, 190.7955) and the swings follow <psi|g_p>
(-6.4e-4, +2.1e-4, -6.2e-5), which is zero for the exact state. The cause (NOTES 13e): g_p as
computed equals (H - E) U_p only when (H - E) psi = 0; the gap is mu sum_a d_{r_a}(H - E) psi. So the
U_p form has an error that follows the state's residual, measured by <psi|g_p>. In the trial the
change of the value per change of <psi|g_p> was 39 (Omega 4 to 5) and 31 (5 to 6). These sizes of the
sensitivity, and the fall of |<psi|g_p>| by about 3 per Omega step, are the only things this rule
takes from the trial; no printed number enters them.

RULE SP2 (written and pushed before any of its rows existed; PREREGISTRATION.md section 2, in the
form of SP1, with a term for the residual):
  - Production rows, fixed now (Omega, quadrature order, chunk), ea_prime.log_rule, double precision:
    (8, 8, 1500), (8, 10, 1500), (10, 8, 1500), (10, 8, 1000). Nothing else counts; no row of SP1 or
    of the trial enters the value or u. Only the U_p form counts; SP1's form (for check 4) and the
    plain sum are printed and never used for the value.
  - Value: the U_p form of S_HR at Omega = 10 (N = 572), order 8, chunk 1500.
  - u, added linearly:
      twice |step from Omega = 8 to 10| (order 8, chunk 1500);
      twice |step from order 8 to order 10| at Omega = 8 (SP1 took its order step at Omega = 6; here
        the U_p row at Omega = 6, order 8 is a seen trial row, so the step is taken at Omega = 8);
      the rounding term |change of the value from chunk 1500 to chunk 1000| at Omega = 10;
      the noise term: the largest |change| of the value in three draws, when each component of both
        right-hand sides (b - g_Q - g_p and b' + 8 g_Q) of the value's row is multiplied by
        1 + 1e-13 x (standard normal), seed 20261229 (SP1's size and seed);
      half the |asymmetry| of the value's row (the two orders of the bilinear smooth part);
      the residual term 2 K |<psi|g_p>| at the value's row, with
        K = max(40, |step of the value from Omega = 8 to 10| / |step of <psi|g_p> from 8 to 10|),
        40 being the trial's largest sensitivity (39) rounded up, and the second entry the same
        sensitivity measured on this rule's own two largest bases.
  - Checks; if one fails, the rule gives no value:
    (1) the quadrature reproduces the state's exact norm, |<psi|psi>_quadrature / s - 1| <= 1e-6, in
        every production row;
    (2) <H_R'> = x^T b'/s equals 2 Z Q_1 (H3's exact Q_1 of 2^3P at the same Omega,
        helium/checks/h3/results_23P.json) to 1e-6 relative in every production row, and <H_R> at
        Omega = 8 and 10 (order 8, chunk 1500) differ by at most 1e-5;
    (3) |<psi|g_Q>| <= 1e-6 at the value's row and <= 1e-5 in every other production row (SP1's check 3);
    (4) SP1's form of the rows (8, 8, 1500) and (10, 8, 1500) equals SP1's committed rows
        (helium/w5/sp1_rows/) to 1e-9: the same code on the same basis;
    (5) |<psi|g_p>| <= 1e-4 at the value's row;
    (6) Cauchy-Schwarz for the plain forms, P(R',R)^2 <= P(R,R) P(R',R'), in every production row
        (2^3P is the lowest 3P^o state, so G' is negative definite on functions orthogonal to psi);
    (7) the plain diagonal sums <f|G'|f> and <f'|G'|f'> fall from Omega = 8 to 10 at order 8;
    (8) the noise term and the half asymmetry are each below 1 % of |value|.
  - Also printed (not part of the comparison): the terms in E_SE^sec and E_VP^sec with the paper's
    coefficients, alpha^-1 = 137.035999084 (as SH1 and SP1), in alpha^7 m, with u scaled.
A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.
SP1 stands as applied; SP2 does not change it.

RULE SP3 (written and pushed in run 5 after the first of SP2's four rows, (8, 8, 1500), had finished
and been read, and before the other three had finished; SP2 is not changed and is applied as written).
Why: in that row SP1's form is 190.809309669196 against SP1's committed 190.809309665888, a difference
of 3.3e-9, so SP2's check 4 (at most 1e-9) fails and SP2 will give no value. The two rows use the same
code and the same vectors to the printed digits (<H_R> and <H_R'> agree to all 12 decimals); the
difference is rounding (SP1's rows ran with numpy's default threads, these with one thread per job),
amplified by the nearly dependent directions of the basis: the same row's noise term, which perturbs the
right-hand sides by 1e-13 (about 900 ulps), moves the value by 2.9e-6. The tolerance 1e-9 was not sized
to that amplification (the mistake SH1 made with its noise size, NOTES 12d). What SP3 knew of the rows:
the (8, 8, 1500) row in full (U_p form 190.797346138, SP1's form as above, <psi|g_p> = -1.15e-5, noise
term 2.9e-6); nothing of (8, 10, 1500), (10, 8, 1500) or (10, 8, 1000).
  - SP3 is SP2 with one change: check 4 asks |SP1's form here - SP1's committed row| <= the same row's
    noise term (its largest noise change), in each of the rows (8, 8, 1500) and (10, 8, 1500). Rows,
    value, u, every other check and the printed terms are SP2's, word for word.

Not blind: the printed S_HR of 2^3P (190.798218(3)) was known when this rule was written, and so were
SP1's value and comparison and the trial's rows. What protects the result is that all four of this
rule's rows are new. The comparison is a separate script (compare_sp2.py), run only after this rule's
value is pushed. Everything here is an **estimate** (double-precision quadrature; convergence with
the basis; the state's residual).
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
import pwave_trial as pt  # noqa: E402
import second_order as so  # noqa: E402
import sh1_shr as sh  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402

ROWS_DIR = HERE / "sp2_rows"
VALUE_FILE = HERE / "sp2_value.json"
VALUE_FILES = {"SP2": VALUE_FILE, "SP3": HERE / "sp3_value.json"}

PRODUCTION = [(8, 8, 1500), (8, 10, 1500), (10, 8, 1500), (10, 8, 1000)]
VALUE_ROW = (10, 8, 1500)
BASIS_STEP = ((8, 8, 1500), (10, 8, 1500))
ORDER_STEP = ((8, 8, 1500), (8, 10, 1500))
ROUNDING_STEP = ((10, 8, 1500), (10, 8, 1000))
SP1_CHECK_ROWS = [(8, 8, 1500), (10, 8, 1500)]
NOISE_EPS = sp1.NOISE_EPS          # 1e-13
NOISE_DRAWS = sp1.NOISE_DRAWS      # 3
NOISE_SEED = sp1.NOISE_SEED        # 20261229
K_TRIAL = 40.0
ALPHA_INV = 137.035999084
C = sp1.QPRIME_OVER_Q              # -8


def sp2_row(omega, n=8, chunk=1500, prec=512, noise_eps=NOISE_EPS, log=print):
    """One row: the U_p form of S_HR (and SP1's form, the plain sum, <psi|g_p>) for 2^3P."""
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    t_m = time.time()
    b, bp, gv, gp, sums = pt.vectors_pwave(st, st.energy.mid(), n=n, chunk=chunk)
    t1 = time.time()
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    A = b - gv                      # SP1's ket side
    Bq = bp - C * gv                # bra side (both forms)
    Ap = b - gv - gp                # the U_p form's ket side
    cols = [A, Bq, b, bp, Ap]
    rng = np.random.default_rng(NOISE_SEED)
    for _ in range(NOISE_DRAWS):
        cols.append(Ap * (1 + noise_eps * rng.standard_normal(Ap.size)))
        cols.append(Bq * (1 + noise_eps * rng.standard_normal(Bq.size)))
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols, prec=prec)
    hr, hrp = means[2], means[3]
    qbar = sums["q"] / s
    psi_g = float(x @ gv) / s
    qf = sums["qf"] / s - qbar * hr
    qfp = sums["qfp"] / s - qbar * hrp
    qg = sums["qg"] / s - qbar * psi_g
    scal_sp1 = -C * qf - qfp + C * qg
    t_sp1 = 0.5 * (G[1][0] + G[0][1]) + scal_sp1
    upbar = sums["up"] / s
    p_fp = sums["fp_up"] / s - hrp * upbar          # <f'|u_p>
    p_g = sums["g_up"] / s - psi_g * upbar          # <g_Q|u_p>
    scal_p = scal_sp1 - p_fp + C * p_g
    t_p = 0.5 * (G[1][4] + G[4][1]) + scal_p
    noise = []
    for d in range(NOISE_DRAWS):
        i, j = 5 + 2 * d, 6 + 2 * d
        noise.append(abs(0.5 * (G[j][i] + G[i][j]) + scal_p - t_p))
    row = {
        "state": "2^3P", "omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False),
        "quadrature_n": n, "rule": "log", "chunk": chunk, "noise_eps": noise_eps,
        "S_HR_pwave": f"{t_p:.12f}", "S_HR_SP1_form": f"{t_sp1:.12f}",
        "S_HR_plain": f"{0.5 * (G[3][2] + G[2][3]):.12f}",
        "RR_plain": f"{G[2][2]:.12f}", "plain_primeprime": f"{G[3][3]:.12f}",
        "smooth_PRp": f"{G[1][4]:.12f}", "smooth_RpP": f"{G[4][1]:.12f}",
        "scalar_pwave": f"{scal_p:.12f}", "scalar_SP1": f"{scal_sp1:.12f}",
        "U_p_mean": upbar, "p_fp": p_fp, "p_g": p_g,
        "H_R": f"{hr:.12f}", "H_R_prime": f"{hrp:.12f}", "H_R_prime_direct": f"{sums['fp'] / s:.12f}",
        "norm_ratio": sums["norm"] / s, "psi_g": psi_g, "psi_gp": float(x @ gp) / s, "ortho_check": ortho,
        "asymmetry": G[1][4] - G[4][1], "noise_changes": noise,
        "seconds_matrices": round(t_m - t0), "seconds_quadrature": round(t1 - t_m), "seconds": round(time.time() - t0),
    }
    log(f"  2^3P Omega = {omega}, order {n}, chunk {chunk}: N = {len(st.basis)}, S_HR U_p form {t_p:.9f}, "
        f"SP1 form {t_sp1:.9f}, plain {row['S_HR_plain']}; <psi|g_p> {row['psi_gp']:+.2e}; noise {max(noise):.1e} "
        f"({row['seconds']} s)")
    return row


# ---------------------------------------------------------------- rule SP2

def load_rows(directory=ROWS_DIR):
    rows = {}
    for path in sorted(pathlib.Path(directory).glob("*.json")):
        for r in json.loads(path.read_text())["rows"]:
            rows[(r["omega"], r["quadrature_n"], r["chunk"])] = r
    return rows


def apply_rule(rows, sp1_rows=None, rule="SP2"):
    """Rule SP2 (or SP3, which differs only in check 4) on the rows {(Omega, order, chunk): row}.
    Returns (result dict, list of lines)."""
    if rule not in ("SP2", "SP3"):
        raise ValueError(f"unknown rule {rule}")
    lines, checks = [], {}
    missing = [k for k in PRODUCTION if k not in rows]
    if missing:
        return {"value": None, "reason": f"missing production rows {missing}"}, [f"missing rows: {missing}"]
    if any(rows[k]["noise_eps"] != NOISE_EPS for k in PRODUCTION):
        return {"value": None, "reason": "a production row has another noise size"}, ["noise size differs"]
    sp1_rows = sp1.load_rows() if sp1_rows is None else sp1_rows
    keys = ("S_HR_pwave", "S_HR_SP1_form", "S_HR_plain", "RR_plain", "plain_primeprime", "H_R", "H_R_prime")
    f = {k: {q: float(rows[k][q]) for q in keys} for k in PRODUCTION}
    Z = so.Z
    # (1) quadrature norm
    d1 = [(k, rows[k]["norm_ratio"] - 1) for k in PRODUCTION]
    checks["1_quadrature_norm"] = all(abs(v) <= 1e-6 for _, v in d1)
    lines.append("check 1, <psi|psi>_quadrature/s - 1: " + ", ".join(f"{k}: {v:+.1e}" for k, v in d1))
    # (2) <H_R'> = 2 Z Q1; <H_R> stable
    q1 = sp1.h3_q1()
    d2 = [(k, f[k]["H_R_prime"] / (2 * Z * q1[k[0]]) - 1) for k in PRODUCTION]
    hr_step = f[(10, 8, 1500)]["H_R"] - f[(8, 8, 1500)]["H_R"]
    checks["2_expectation_values"] = all(abs(a) <= 1e-6 for _, a in d2) and abs(hr_step) <= 1e-5
    lines.append("check 2, <H_R'>/(2 Z Q1) - 1 (H3's exact Q1 of 2^3P, same Omega): "
                 + ", ".join(f"{k}: {a:+.2e}" for k, a in d2))
    lines.append(f"  <H_R> at Omega 8 and 10: {f[(8, 8, 1500)]['H_R']:.10f}, {f[(10, 8, 1500)]['H_R']:.10f} "
                 f"(step {hr_step:+.1e}; must be at most 1e-5)")
    # (3) <psi|g_Q>
    pg = [(k, rows[k]["psi_g"]) for k in PRODUCTION]
    checks["3_psi_gQ"] = all(abs(v) <= (1e-6 if k == VALUE_ROW else 1e-5) for k, v in pg)
    lines.append("check 3, <psi|g_Q>: " + ", ".join(f"{k}: {v:+.1e}" for k, v in pg))
    # (4) SP1's form equals SP1's committed rows
    d4 = []
    for k in SP1_CHECK_ROWS:
        ref = sp1_rows.get(k)
        d4.append((k, None if ref is None else f[k]["S_HR_SP1_form"] - float(ref["S_HR_transformed"])))
    tol4 = {k: (1e-9 if rule == "SP2" else max(rows[k]["noise_changes"])) for k in SP1_CHECK_ROWS}
    checks["4_sp1_form_reproduced"] = all(v is not None and abs(v) <= tol4[k] for k, v in d4)
    lines.append("check 4, SP1's form here minus SP1's committed row: "
                 + ", ".join(f"{k}: {'missing' if v is None else f'{v:+.1e}'} (at most {tol4[k]:.1e})" for k, v in d4))
    # (5) <psi|g_p> at the value's row
    pgp = [(k, rows[k]["psi_gp"]) for k in PRODUCTION]
    checks["5_psi_gp"] = abs(rows[VALUE_ROW]["psi_gp"]) <= 1e-4
    lines.append("check 5, <psi|g_p> (zero for the exact state; at most 1e-4 at the value's row): "
                 + ", ".join(f"{k}: {v:+.2e}" for k, v in pgp))
    # (6) Cauchy-Schwarz, plain forms
    cs = [(k, f[k]["S_HR_plain"] ** 2 / (f[k]["RR_plain"] * f[k]["plain_primeprime"])) for k in PRODUCTION]
    checks["6_cauchy_schwarz"] = all(0 < v <= 1 for _, v in cs)
    lines.append("check 6, Cauchy-Schwarz ratio of the plain forms (must be in (0, 1]): "
                 + ", ".join(f"{k}: {v:.9f}" for k, v in cs))
    # (7) plain diagonal sums fall from Omega 8 to 10
    lo, hi = BASIS_STEP
    checks["7_plain_falls"] = all(f[hi][q] < f[lo][q] for q in ("RR_plain", "plain_primeprime"))
    lines.append("check 7, plain <f|G'|f> and <f'|G'|f'> at order 8, Omega 8 and 10: "
                 + "; ".join(f"{f[k]['RR_plain']:.6f}, {f[k]['plain_primeprime']:.6f}" for k in BASIS_STEP))
    # value and u
    value = f[VALUE_ROW]["S_HR_pwave"]
    step_omega = value - f[lo]["S_HR_pwave"]
    step_order = f[ORDER_STEP[1]]["S_HR_pwave"] - f[ORDER_STEP[0]]["S_HR_pwave"]
    rounding = f[ROUNDING_STEP[1]]["S_HR_pwave"] - f[ROUNDING_STEP[0]]["S_HR_pwave"]
    noise = max(rows[VALUE_ROW]["noise_changes"])
    half_asym = abs(rows[VALUE_ROW]["asymmetry"]) / 2
    checks["8_noise_asymmetry"] = noise < 0.01 * abs(value) and half_asym < 0.01 * abs(value)
    lines.append(f"check 8, noise term {noise:.2e}, half asymmetry {half_asym:.2e} (each must be below 1 % of |value|)")
    gp_step = rows[hi]["psi_gp"] - rows[lo]["psi_gp"]
    k_own = abs(step_omega) / abs(gp_step) if gp_step != 0 else math.inf
    K = max(K_TRIAL, k_own)
    residual = 2 * K * abs(rows[VALUE_ROW]["psi_gp"])
    lines.append(f"residual term: K = max({K_TRIAL:g}, {k_own:.3g}) = {K:.3g}; 2 K |<psi|g_p>| = {residual:.2e}")
    u = 2 * abs(step_omega) + 2 * abs(step_order) + abs(rounding) + noise + half_asym + residual
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))
    ln = math.log(ALPHA_INV**2 / 2)
    c_se = (5 / 9 + (2 / 3) * ln) / math.pi
    c_vp = -2 / (15 * math.pi)
    result = {
        "rule": rule, "state": "2^3P", "value_row": list(VALUE_ROW), "checks": checks, "all_checks_pass": ok,
        "S_HR": f"{value:.9f}" if ok else None, "u": f"{u:.2e}" if ok else None,
        "u_parts": {"omega_step_x2": f"{2 * abs(step_omega):.2e}", "order_step_x2": f"{2 * abs(step_order):.2e}",
                    "rounding": f"{abs(rounding):.2e}", "noise": f"{noise:.2e}", "half_asymmetry": f"{half_asym:.2e}",
                    "residual": f"{residual:.2e}"},
        "K": K, "K_own": k_own,
        "steps": {"omega_8_to_10": step_omega, "order_8_to_10_at_omega_8": step_order,
                  "chunk_1500_to_1000_at_omega_10": rounding, "psi_gp_omega_8_to_10": gp_step},
        "plain_at_value_row": f[VALUE_ROW]["S_HR_plain"],
        "SP1_form_at_value_row": f[VALUE_ROW]["S_HR_SP1_form"],
        "printed_coefficients_terms_alpha7m": None if not ok else {
            "E_SE_sec_term": f"{c_se * value:.7f}", "E_SE_sec_term_u": f"{c_se * u:.1e}",
            "E_VP_sec_term": f"{c_vp * value:.7f}", "E_VP_sec_term_u": f"{abs(c_vp) * u:.1e}",
            "note": "coefficients (1/pi)(5/9 + (2/3) ln(alpha^-2/2)) and -2/(15 pi) are PYP21's (lines 333, 403), "
                    f"not derived here (stage D3); alpha^-1 = {ALPHA_INV}"},
        "label": "estimates (double-precision quadrature, convergence with the basis, the state's residual); "
                 f"rule {rule} applied once",
    }
    lines.append("")
    lines.append("rows (Omega, order, chunk): S_HR U_p form, SP1's form, plain; <psi|g_p>")
    for k in PRODUCTION:
        lines.append(f"  {k}: {f[k]['S_HR_pwave']:.9f}, {f[k]['S_HR_SP1_form']:.9f}, {f[k]['S_HR_plain']:.6f}; "
                     f"{rows[k]['psi_gp']:+.2e}")
    lines.append("")
    if ok:
        lines.append(f"S_HR(2^3P) = {value:.9f}, u = {u:.2e} (rule {rule}; estimate)")
        lines.append("  u parts: " + ", ".join(f"{k} {v}" for k, v in result["u_parts"].items()))
        t = result["printed_coefficients_terms_alpha7m"]
        lines.append(f"  with the paper's coefficients: E_SE^sec term {t['E_SE_sec_term']} (u {t['E_SE_sec_term_u']}), "
                     f"E_VP^sec term {t['E_VP_sec_term']} (u {t['E_VP_sec_term_u']}) alpha^7 m")
    else:
        lines.append(f"rule {rule} gives no value: a check failed")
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
    pv = sub.add_parser("value")
    pv.add_argument("--rule", default="SP2", choices=["SP2", "SP3"])
    args = ap.parse_args()
    if args.cmd == "rows":
        row = sp2_row(args.omega, n=args.n, chunk=args.chunk, noise_eps=args.noise)
        pathlib.Path(args.out).write_text(json.dumps({
            "label": "helium 2^3P: S_HR = <H_R' psi|G'|H_R psi> (PYP21 Table 3, first row), U_p form, SP1's form and "
                     "plain; estimates, rule SP2's rows (helium/w5/sp2_shr_p.py)", "rows": [row]}, indent=1) + "\n")
        return
    rows = load_rows()
    result, lines = apply_rule(rows, rule=args.rule)
    VALUE_FILES[args.rule].write_text(json.dumps(result, indent=1) + "\n")
    print(f"W5 run 5: S_HR of 2^3P by rule {args.rule} (helium/w5/sp2_shr_p.py); estimates; no comparison with the "
          "paper here")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
