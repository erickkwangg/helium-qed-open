#!/usr/bin/env python3
"""Task W5, run 3: S_HR of helium 2^3S by rule SH2: rule SH1's sum with the basis-function sums in
long double, on larger bases (estimates).

    python helium/w5/sh2_shr_ld.py rows --omega 12 --n 8 --chunk 250 --out helium/w5/sh2_rows/FILE.json
    python helium/w5/sh2_shr_ld.py value          # rule SH2 on helium/w5/sh2_rows/*.json

Why a second rule. Rule SH1 (sh1_shr.py) was applied once and gave S_HR = 203.051193473 with
u = 0.24 (sh1_value.json); every check passed. Its u is set by its noise term, the change of S_HR
when each component of both right-hand sides is multiplied by 1 + 1e-12 x (standard normal). That term
measures how strongly the nearly dependent directions of the basis amplify independent errors of
relative size 1e-12 in the components. SH1's own rounding test (the same quadrature sums grouped in
chunks of 1000 instead of 1500) moved S_HR by 2.4e-7, and its basis steps gave 1.5e-4 and 1.6e-4
(twice the step), so the 1e-12 perturbation is far larger than what the arithmetic did. SH1 stands as
applied; this rule does not change it.

**Not blind.** SH2 was written after SH1's value and its comparison with the paper were seen
(ours - printed = +2.5e-4, compare_sh1_output.txt). What protects it: its value, its basis steps and
its rounding test all come from rows that did not exist when it was pushed; no row of SH1 enters it.

What changes from SH1:
  - the parts of the vectors that depend on the basis function (values, derivatives, exponents and
    the sums over the points) are in long double, as R3 did for E'_A in its run 8
    (ea_prime.vectors_regularized_ld; its per-primitive sums `_ld_orientation` are called here, with
    w H_R' psi as the third column). Everything that depends on the point only stays in double
    precision, as in R3's: an error there is the same for every basis function, so it acts like a
    small change of the functions and is not amplified by the nearly dependent directions;
  - the noise term perturbs the components by 1e-16 instead of 1e-12: about a thousand long-double
    ulps (eps 1.1e-19 on x86-64), an allowance for the rounding of sums of about 10^6 terms;
  - R3's guard for long-double rows (ea_prime_23S.py, run 8): the rounding test must be at most 1e-6.

RULE SH2 (written and pushed before any of its rows existed):
  - Production rows, fixed now (ea_prime.log_rule, long double): (Omega, order, chunk) in
    {(12, 8, 250), (12, 8, 150), (10, 8, 250), (10, 10, 250)}. Nothing else counts. Only the
    transformed sum counts; the plain sum is printed and never used.
  - Value: the transformed S_HR at Omega = 12, order 8, chunk 250.
  - u, added linearly: twice |step from Omega = 10| (order 8, chunk 250); twice |step from order 8 to
    order 10| at Omega = 10 (the largest Omega where both orders are run); the rounding term |change
    from chunk 250 to chunk 150| at Omega = 12; the noise term (largest |change| of S_HR in three draws,
    components of both right-hand sides of the value's row multiplied by 1 + 1e-16 x (standard
    normal), seed 20261229); half the |asymmetry| of the value's row.
  - Checks; if one fails, the rule gives no value:
    (1) T(R, R) of the rows (10, 8, 250) and (12, 8, 250) equals R3's stored long-double rows of E'_A
        (helium/w2/ea_prime_23S.json, rule log, arithmetic longdouble, chunk 250) to 1e-6;
    (2) <H_R'> = 2 Z Q_1 (H3's Q_1 at the same Omega) to 1e-6 relative, and |<H_R> - E^(4)| <= 1e-4;
    (3) |<psi|g>| < 1e-6 in every row;
    (4) Cauchy-Schwarz for the plain forms of every row and the transformed forms of the value's row;
    (5) the plain diagonal sums <f|G'|f> and <f'|G'|f'> fall from Omega = 10 to 12 (order 8);
    (6) the noise term and the half asymmetry each below 1 % of |value|, and the rounding term at most
        1e-6 (R3's guard).
A rule that gives no value is not changed afterwards.
Everything here is an **estimate**.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import sh1_shr as sh1  # noqa: E402
from sh1_shr import ep, qd, so, Evaluator2, cartesian_derivatives, build_components, solve_state  # noqa: E402

LD = np.longdouble
ROWS_DIR = HERE / "sh2_rows"
VALUE_FILE = HERE / "sh2_value.json"
PRODUCTION = [(12, 8, 250), (12, 8, 150), (10, 8, 250), (10, 10, 250)]
VALUE_ROW = (12, 8, 250)
NOISE_EPS = 1e-16
ROUNDING_GUARD = 1e-6


def vectors_shr_ld(state, energy, n=8, chunk=250, rule="log"):
    """R3's ea_prime.vectors_regularized_ld (mu = 0, no third term), with H_R' psi as the third column
    of `_ld_orientation`. Returns b, bp, gv (long double) and the integrals of sh1.vectors_shr."""
    assert state.sym == "S"
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule == "symmetric" else ep.log_rule(n)
    basis = state.basis
    N = len(basis)
    ia = np.array([f.a for f in basis])
    ib = np.array([f.b for f in basis])
    ic = np.array([f.c for f in basis])
    A, B, C = ia.astype(LD), ib.astype(LD), ic.astype(LD)
    exact = lambda q: LD(int(q.p)) / LD(int(q.q))        # noqa: E731
    al = np.array([exact(f.alpha) for f in basis], dtype=LD)
    be = np.array([exact(f.beta) for f in basis], dtype=LD)
    pairs = sorted({(f.alpha, f.beta) for f in basis})
    ie = np.array([pairs.index((f.alpha, f.beta)) for f in basis])
    pal = np.array([exact(p[0]) for p in pairs], dtype=LD)
    pbe = np.array([exact(p[1]) for p in pairs], dtype=LD)
    kpow = np.arange(int(max(ia.max(), ib.max(), ic.max())) + 1)
    b, bp, gv = np.zeros(N, dtype=LD), np.zeros(N, dtype=LD), np.zeros(N, dtype=LD)
    sums = {k: LD(0) for k in ("qf", "qfp", "qg", "q", "norm", "g", "fp")}
    E0, Z = float(energy), so.Z
    lam = Z**2 / 2
    eye = np.eye(3)[None]
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        psi, grad, hess = cartesian_derivatives(ev, state.sym, a1, a2, a)
        psi, gp1, gp2 = psi[:, 0], grad[:, 0, :3], grad[:, 0, 3:]
        lp1 = np.einsum("nii->n", hess[:, 0, :3, :3])
        lp2 = np.einsum("nii->n", hess[:, 0, 3:, 3:])
        v1, v2, vr = qd.frame(a1, a2, a)
        u1, u2, ur = v1 / a1[:, None], v2 / a2[:, None], vr / a[:, None]
        V = -Z / a1 - Z / a2 + 1 / a
        ww = w[sl]
        d1 = np.einsum("ni,ni->n", gp1, u1)
        d2 = np.einsum("ni,ni->n", gp2, u2)
        hpsi = -0.5 * (E0 - V) ** 2 * psi - (Z / 4) * (d1 / a1**2 + d2 / a2**2)
        ppsi = -2 * Z * (d1 / a1**2 + d2 / a2**2)                    # H_R' psi
        K = (eye + ur[:, :, None] * ur[:, None, :]) / (2 * a)[:, None, None]
        t = np.einsum("nij,nj->ni", K, gp2)
        gpsi = -(lam / 2) * (1 / a1**2 + 1 / a2**2) * psi - lam * (d1 / a1 + d2 / a2)
        R1, R2, R12 = a1.astype(LD)[:, None], a2.astype(LD)[:, None], a.astype(LD)[:, None]
        P1, P2, P12 = R1**kpow, R2**kpow, R12**kpow
        inv1, inv2, inv12 = 1 / R1, 1 / R2, 1 / R12
        cos1 = (R1 * R1 + (R12 - R2) * (R12 + R2)) / (2 * R1 * R12)
        cos2 = (R1 * R1 - R2 * R2 - R12 * R12) / (2 * R2 * R12)
        col = lambda v: v.astype(LD)[:, None]             # noqa: E731
        args = (inv1, inv2, inv12, cos1, cos2, col(ww * hpsi), col(ww * np.einsum("ni,ni->n", u1, t)),
                col(ww * np.einsum("ni,ni->n", ur, t)), col(ww * lp2), col(ww * lp1), col(ww * gpsi),
                col(ww * ppsi))
        direct = ep._ld_orientation(P1, P2, P12, np.exp(-R1 * pal - R2 * pbe), ia, ib, ic, ie, A, B, C, al, be, *args)
        swapped = ep._ld_orientation(P1, P2, P12, np.exp(-R1 * pbe - R2 * pal), ib, ia, ic, ie, B, A, C, be, al, *args)
        b += direct[0] - swapped[0]
        gv += direct[1] - swapped[1]
        bp += direct[2] - swapped[2]
        Q = lam * (np.log(a1) + np.log(a2))
        gq1 = lam * u1 / a1[:, None]
        qpsi = Q * psi
        qg1 = Q[:, None] * gp1 + psi[:, None] * gq1
        ql1 = Q * lp1 + 2 * lam * d1 / a1 + lam * psi / a1**2
        ql2 = Q * lp2 + 2 * lam * d2 / a2 + lam * psi / a2**2
        sums["qf"] += LD(np.sum(ww * (qpsi * hpsi + 0.125 * ql1 * lp2 + 0.125 * ql2 * lp1
                                      - np.einsum("ni,ni->n", qg1, t))))
        sums["qfp"] += LD(np.sum(ww * qpsi * ppsi))
        sums["qg"] += LD(np.sum(ww * qpsi * gpsi))
        sums["q"] += LD(np.sum(ww * qpsi * psi))
        sums["norm"] += LD(np.sum(ww * psi * psi))
        sums["g"] += LD(np.sum(ww * psi * gpsi))
        sums["fp"] += LD(np.sum(ww * psi * ppsi))
    scale = 1 / (2 * math.pi**2)
    return b * LD(scale), bp * LD(scale), gv * LD(scale), {k: float(v) * scale for k, v in sums.items()}


def shr_row_ld(omega, n=8, chunk=250, rule="log", prec=512, log=print, noise_eps=NOISE_EPS):
    t0 = time.time()
    st = solve_state("2^3S", omega, prec=prec)
    comp = build_components(st.basis, triplet=True)
    H = comp.T - 2 * comp.V + comp.W
    b, bp, gv, sums = vectors_shr_ld(st, st.energy.mid(), n=n, chunk=chunk, rule=rule)
    t1 = time.time()
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    c = sh1.QPRIME_OVER_Q
    A = b - gv
    Bq = bp - LD(c) * gv
    cols = [A, Bq, b, bp]
    rng = np.random.default_rng(sh1.NOISE_SEED)
    for _ in range(sh1.NOISE_DRAWS):
        cols.append(A * (1 + LD(noise_eps) * rng.standard_normal(A.size).astype(LD)))
        cols.append(Bq * (1 + LD(noise_eps) * rng.standard_normal(Bq.size).astype(LD)))
    G, means, ortho = sh1.gram(comp.S, H, st.x, st.energy, cols, prec=prec)
    hr, hrp = means[2], means[3]
    qbar = sums["q"] / s
    psi_g = float(x @ gv.astype(float)) / s
    qf = sums["qf"] / s - qbar * hr
    qfp = sums["qfp"] / s - qbar * hrp
    qg = sums["qg"] / s - qbar * psi_g
    scal_pr = -c * qf - qfp + c * qg
    smooth_pr, smooth_rp = G[1][0], G[0][1]
    t_rr = G[0][0] - 2 * qf + qg
    t_pp = G[1][1] - 2 * c * qfp + c * c * qg
    t_pr = 0.5 * (smooth_pr + smooth_rp) + scal_pr
    noise = [abs(0.5 * (G[5 + 2 * d][4 + 2 * d] + G[4 + 2 * d][5 + 2 * d]) + scal_pr - t_pr)
             for d in range(sh1.NOISE_DRAWS)]
    row = {
        "omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False), "quadrature_n": n,
        "rule": rule, "chunk": chunk, "arithmetic": "longdouble", "noise_eps": noise_eps,
        "S_HR_transformed": f"{t_pr:.12f}", "S_HR_plain": f"{0.5 * (G[3][2] + G[2][3]):.12f}",
        "EA_prime_transformed": f"{t_rr:.12f}", "EA_prime_plain": f"{G[2][2]:.12f}",
        "T_primeprime_transformed": f"{t_pp:.12f}", "plain_primeprime": f"{G[3][3]:.12f}",
        "smooth_RR": f"{G[0][0]:.12f}", "smooth_PR": f"{smooth_pr:.12f}", "smooth_RP": f"{smooth_rp:.12f}",
        "smooth_PP": f"{G[1][1]:.12f}", "plain_PR": f"{G[3][2]:.12f}", "plain_RP": f"{G[2][3]:.12f}",
        "Q_f": f"{qf:.12f}", "Q_fprime": f"{qfp:.12f}", "Q_g": f"{qg:.12f}", "Q_mean": f"{qbar:.12f}",
        "H_R": f"{hr:.12f}", "H_R_prime": f"{hrp:.12f}", "H_R_prime_direct": f"{sums['fp'] / s:.12f}",
        "norm_ratio": sums["norm"] / s, "psi_g": psi_g, "psi_g_direct": sums["g"] / s, "ortho_check": ortho,
        "asymmetry": smooth_pr - smooth_rp, "noise_changes": noise,
        "seconds_quadrature": round(t1 - t0), "seconds": round(time.time() - t0),
    }
    log(f"  Omega = {omega}, order {n}, chunk {chunk} (long double): N = {len(st.basis)}, S_HR transformed "
        f"{t_pr:.9f}; E'_A transformed {t_rr:.9f}  ({row['seconds']} s)")
    return row


def r3_ld_rows():
    out = {}
    for r in json.loads(sh1.R3_ROWS.read_text())["rows"]:
        if r.get("rule") == "log" and r.get("arithmetic") == "longdouble" and not r.get("mu"):
            out[(r["omega"], r["quadrature_n"], r.get("chunk", 250))] = r
    return out


def apply_rule(rows):
    lines, checks = [], {}
    missing = [k for k in PRODUCTION if k not in rows]
    if missing:
        return {"value": None, "reason": f"missing production rows {missing}"}, [f"missing rows: {missing}"]
    keys = ("S_HR_transformed", "S_HR_plain", "EA_prime_transformed", "EA_prime_plain", "T_primeprime_transformed",
            "plain_primeprime", "H_R", "H_R_prime")
    f = {k: {q: float(rows[k][q]) for q in keys} for k in PRODUCTION}
    Z = so.Z
    r3 = r3_ld_rows()
    d1 = []
    for k in ((10, 8, 250), (12, 8, 250)):
        ref = r3.get(k)
        d1.append((k, None if ref is None else f[k]["EA_prime_transformed"] - float(ref["EA_prime_transformed"])))
    checks["1_R3_ld_rows"] = all(a is not None and abs(a) <= 1e-6 for _, a in d1)
    lines.append("check 1, E'_A transformed from this code minus R3's stored long-double rows: "
                 + ", ".join(f"{k}: {'none' if a is None else f'{a:+.2e}'}" for k, a in d1))
    q1 = sh1.h3_q1()
    e4 = float(json.loads(sh1.R3_E4.read_text())["values"]["E4"])
    d2 = [(k, f[k]["H_R_prime"] / (2 * Z * q1[k[0]]) - 1, f[k]["H_R"] - e4) for k in PRODUCTION]
    checks["2_expectation_values"] = all(abs(a) <= 1e-6 and abs(b) <= 1e-4 for _, a, b in d2)
    lines.append("check 2, <H_R'>/(2 Z Q1) - 1 and <H_R> - E4: " + "; ".join(f"{k}: {a:+.2e}, {b:+.2e}" for k, a, b in d2))
    pg = [(k, rows[k]["psi_g"]) for k in PRODUCTION]
    checks["3_psi_g"] = all(abs(v) < 1e-6 for _, v in pg)
    lines.append("check 3, <psi|g>: " + ", ".join(f"{k}: {v:+.1e}" for k, v in pg))
    cs = [(k, "plain", f[k]["S_HR_plain"] ** 2 / (f[k]["EA_prime_plain"] * f[k]["plain_primeprime"])) for k in PRODUCTION]
    kv = VALUE_ROW
    cs.append((kv, "transformed", f[kv]["S_HR_transformed"] ** 2
               / (f[kv]["EA_prime_transformed"] * f[kv]["T_primeprime_transformed"])))
    checks["4_cauchy_schwarz"] = all(0 < v <= 1 for *_, v in cs)
    lines.append("check 4, Cauchy-Schwarz ratios: " + "; ".join(f"{k} {kind} {v:.9f}" for k, kind, v in cs))
    lo, hi = (10, 8, 250), (12, 8, 250)
    checks["5_plain_falls"] = all(f[hi][q] < f[lo][q] for q in ("EA_prime_plain", "plain_primeprime"))
    lines.append("check 5, plain <f|G'|f>, <f'|G'|f'> at Omega 10 and 12: "
                 + "; ".join(f"{f[k]['EA_prime_plain']:.6f}, {f[k]['plain_primeprime']:.6f}" for k in (lo, hi)))
    value = f[VALUE_ROW]["S_HR_transformed"]
    step_omega = value - f[(10, 8, 250)]["S_HR_transformed"]
    step_order = f[(10, 10, 250)]["S_HR_transformed"] - f[(10, 8, 250)]["S_HR_transformed"]
    rounding = f[(12, 8, 150)]["S_HR_transformed"] - value
    noise = max(rows[VALUE_ROW]["noise_changes"])
    half_asym = abs(rows[VALUE_ROW]["asymmetry"]) / 2
    checks["6_noise_asymmetry_rounding"] = (noise < 0.01 * abs(value) and half_asym < 0.01 * abs(value)
                                            and abs(rounding) <= ROUNDING_GUARD)
    lines.append(f"check 6, noise term {noise:.2e}, half asymmetry {half_asym:.2e} (each below 1 % of |value|), "
                 f"rounding term {abs(rounding):.2e} (at most {ROUNDING_GUARD:.0e})")
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))
    u = 2 * abs(step_omega) + 2 * abs(step_order) + abs(rounding) + noise + half_asym
    ln = math.log(sh1.ALPHA_INV**2 / 2)
    c_se, c_vp = (5 / 9 + (2 / 3) * ln) / math.pi, -2 / (15 * math.pi)
    result = {
        "rule": "SH2", "value_row": list(VALUE_ROW), "checks": checks, "all_checks_pass": ok,
        "S_HR": f"{value:.9f}" if ok else None, "u": f"{u:.2e}" if ok else None,
        "u_parts": {"omega_step_x2": f"{2 * abs(step_omega):.2e}", "order_step_x2": f"{2 * abs(step_order):.2e}",
                    "rounding": f"{abs(rounding):.2e}", "noise": f"{noise:.2e}", "half_asymmetry": f"{half_asym:.2e}"},
        "steps": {"omega_10_to_12": step_omega, "order_8_to_10_at_omega_10": step_order,
                  "chunk_250_to_150_at_omega_12": rounding},
        "plain_at_value_row": f[VALUE_ROW]["S_HR_plain"],
        "printed_coefficients_terms_alpha7m": None if not ok else {
            "E_SE_sec_term": f"{c_se * value:.7f}", "E_SE_sec_term_u": f"{c_se * u:.1e}",
            "E_VP_sec_term": f"{c_vp * value:.7f}", "E_VP_sec_term_u": f"{abs(c_vp) * u:.1e}",
            "note": "coefficients are PYP21's (lines 333, 402-403), not derived here (stage D3)"},
        "label": "estimates (long-double basis sums, convergence with the basis); rule SH2 applied once; not blind",
    }
    lines.append("")
    lines.append("rows (Omega, order, chunk), long double: S_HR transformed, plain; E'_A transformed")
    for k in PRODUCTION:
        lines.append(f"  {k}: {f[k]['S_HR_transformed']:.9f}, {f[k]['S_HR_plain']:.9f}; {f[k]['EA_prime_transformed']:.9f}")
    lines.append("")
    if ok:
        lines.append(f"S_HR(2^3S) = {value:.9f}, u = {u:.2e} (rule SH2; estimate; not blind)")
        lines.append("  u parts: " + ", ".join(f"{k} {v}" for k, v in result["u_parts"].items()))
    else:
        lines.append("rule SH2 gives no value: a check failed")
    return result, lines


def load_rows(directory=ROWS_DIR):
    return sh1.load_rows(directory)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pr = sub.add_parser("rows")
    pr.add_argument("--omega", type=int, required=True)
    pr.add_argument("--n", type=int, default=8)
    pr.add_argument("--chunk", type=int, default=250)
    pr.add_argument("--rule", choices=["log", "symmetric"], default="log")
    pr.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args()
    if args.cmd == "rows":
        row = shr_row_ld(args.omega, n=args.n, chunk=args.chunk, rule=args.rule)
        pathlib.Path(args.out).write_text(json.dumps({
            "label": "helium 2^3S: S_HR = <H_R' psi|G'|H_R psi>, long-double basis sums; estimates, rule SH2's rows "
                     "(helium/w5/sh2_shr_ld.py)", "rows": [row]}, indent=1) + "\n")
        return
    result, lines = apply_rule(load_rows())
    VALUE_FILE.write_text(json.dumps(result, indent=1) + "\n")
    print("W5 run 3: S_HR of 2^3S by rule SH2 (helium/w5/sh2_shr_ld.py); estimates; not blind; no comparison here")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
