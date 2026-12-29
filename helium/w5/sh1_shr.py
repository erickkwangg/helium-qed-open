#!/usr/bin/env python3
"""Task W5, run 3: S_HR of helium 2^3S, the first row of PYP21 Table 2, by rule SH1 (estimates).

    python helium/w5/sh1_shr.py rows --omega 10 --n 8 [--chunk 1500] --out helium/w5/sh1_rows/FILE.json
    python helium/w5/sh1_shr.py value          # rule SH1 on helium/w5/sh1_rows/*.json

What is computed. PYP21 (arXiv:2103.01037v2, hea7lamb_v2.tex) Table 2 (tab:sec:2S1), first row
(lines 490-495), is the second-order sum

    S_HR = sum'_n <3S|H_R'|n 3S><n 3S|H_R|3S>/(E_0 - E_n) = <H_R' psi | G' | H_R psi>,

G' = (E_0 - H_0)^-1 with the reference state excluded. It enters E_SE^sec with
(1/pi)(5/9 + (2/3) ln(alpha^-2/2)) (line 333) and E_VP^sec with -2/(15 pi) (line 403); those two
coefficients are the paper's, not yet derived here (stage D3). Both operators are defined by their
action on the ket:

    H_R psi  = [-(1/2)(E_0 - V)^2 - (Z/4) sum_a r_a.grad_a/r_a^3 + (1/4) lap1 lap2
                + grad1^i (1/(2r))(delta^ij + r^i r^j/r^2) grad2^j] psi           (eq. (13), lines 279-281)
    H_R' psi = -2Z sum_a (r_a . grad_a / r_a^3) psi                               (line 358)

H_R is R3's H'_A (helium/w2/ea_prime.py, whose docstring says so); H_R' is new. On the bra side,
<3S|H_R'|n> is read as (H_R' psi)^dagger |n>: H_R' comes from [P,[V,P]] psi = {H_0 - E_0, Q'} psi
+ H_R' psi (PYP21r trans:2, Q' = 2Z(1/r1 + 1/r2)), applied to the state on its side, and [P,[V,P]]
is Hermitian. So S_HR is the symmetric second-order form of f = (H_R - <H_R>) psi and
f' = (H_R' - <H_R'>) psi. By parts, <psi|r_a.grad_a/r_a^3|psi> = -2 pi psi(r_a = 0)^2 for any smooth
psi, so <H_R'> = 4 pi Z sum_a <delta^3(r_a)> = 2 Z Q_1 (a check below).

Method: R3's transformed sum (ea_prime.py docstring, R3 NOTES 11c), made bilinear as SO1 did for the
spin rows (so1_spin_rows.py). With Q = lam (ln r1 + ln r2), lam = Z^2/2 (R3's), g = (H - E) Q psi and
u = (Q - <Q>) psi, f - g has no 1/r_a^2 term at the nuclei (R3). Near r_a = 0, f' -> -2Z psi_r/r_a^2
= +2 Z^2 psi/r_a^2 (cusp psi_r = -Z psi) and g -> -(lam/2) psi/r_a^2, so Q' = -8 Q (lam' = -4 Z^2)
removes f''s 1/r_a^2 term: g' = -8 g, u' = -8 u (a SymPy check in the tests). For unit operators
c, d, T_cd = <f_c - g_c|G'|f_d - g_d> - <u_c|f_d> - <f_c|u_d> + <g_c|u_d> equals <f_c|G'|f_d> for
the exact state (G' g = -u). Here

    S_HR = T(R', R) = <f' + 8g|G'|f - g> + 8 <u|f> - <f'|u> - 8 <g|u>,

and T(R, R) is R3's transformed E'_A, so the same run gives R3's rows back (check 1). The symmetric
average of <f' + 8g|G'|f - g> and <f - g|G'|f' + 8g> is used; their difference is recorded.
Everything except the solve is R3's double-precision quadrature (ea_prime.vectors_regularized with
mu = 0, copied below with the lines for f' added); the solve is R3's (arb, 512 bits, the rank-one
term for the null direction), with all right-hand sides in one call.

RULE SH1 (written and pushed before any production row; the standing rule of PREREGISTRATION.md
section 2 in the form R3 used for E'_A, helium/w2/ea_prime_23S.py, without its long-double rows):
  - Production rows, fixed now: quadrature ea_prime.log_rule, double precision, (Omega, order,
    chunk) in {(6, 8, 1500), (6, 10, 1500), (8, 8, 1500), (10, 8, 1500), (10, 8, 1000)}. Nothing
    else counts. Only the transformed sum counts; the plain sum is printed and never used.
  - Value: the transformed S_HR at Omega = 10, order 8, chunk 1500.
  - u, added linearly: twice |step from Omega = 8| (order 8, chunk 1500); twice |step from order 8
    to order 10| at Omega = 6; the rounding term |change of the value from chunk 1500 to chunk 1000|
    at Omega = 10 (the same quadrature sums added in another grouping; R3 NOTES 12a found such a
    term at Omega = 12); the noise term (the largest |change| of S_HR in three draws, when each
    component of both right-hand sides b - gv and b' + 8 gv of the value's row is multiplied by
    1 + 1e-12 x (standard normal), seed 20261229); and half the |asymmetry| of the value's row.
  - Checks; if one fails, the rule gives no value:
    (1) T(R, R) and the plain <f|G'|f> of each production row with chunk 1500 equal R3's stored rows
        (helium/w2/ea_prime_23S.json, rule log, double precision) at the same Omega and order to
        1e-6 (the same sums by a copy of the same code; the tolerance allows for rounding on
        another machine, which R3 measured at about 1e-7 at Omega = 10);
    (2) <H_R'> = x^T b'/s equals 2 Z Q_1 (H3's exact Q_1 at the same Omega,
        helium/checks/h3/results_23S.json) to 1e-6 relative, and <H_R> is within 1e-4 of E^(4)
        (helium/w2/eq_23S.json, its value), as R3 required;
    (3) |<psi|g>| < 1e-6 in every production row (R3's check);
    (4) Cauchy-Schwarz: P(R',R)^2 <= P(R,R) P(R',R') for the plain forms of every production row
        (G' is negative definite: 2^3S is the lowest 3S state), and the same for the transformed
        forms of the value's row;
    (5) the plain diagonal sums <f|G'|f> and <f'|G'|f'> fall with Omega at order 8;
    (6) the noise term and the half asymmetry are each below 1 % of |value|.
  - Also printed (not part of the comparison): S_HR's terms in E_SE^sec and E_VP^sec with the
    paper's coefficients, alpha^-1 = 137.035999084 (CODATA 2018; ln(alpha^-2/2) moves by 1e-9 between
    CODATA editions), in alpha^7 m, with u scaled.
A rule that gives no value is not changed afterwards; a new rule would say which rows it knew.

Not blind: the printed S_HR (203.050945, line 495) was known when this rule was written. The
comparison is a separate script (compare_sh1.py), written and run after this rule's value is pushed.
Everything here is an **estimate** (double-precision quadrature; convergence with the basis).
"""

import argparse
import json
import math
import pathlib
import sys
import time

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
import ea_prime as ep  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from rayleigh import build_components  # noqa: E402
from states import solve_state  # noqa: E402

ROWS_DIR = HERE / "sh1_rows"
VALUE_FILE = HERE / "sh1_value.json"
R3_ROWS = ROOT / "helium" / "w2" / "ea_prime_23S.json"
R3_E4 = ROOT / "helium" / "w2" / "eq_23S.json"
H3_RESULTS = ROOT / "helium" / "checks" / "h3" / "results_23S.json"

# Production rows of rule SH1: (Omega, quadrature order, chunk)
PRODUCTION = [(6, 8, 1500), (6, 10, 1500), (8, 8, 1500), (10, 8, 1500), (10, 8, 1000)]
VALUE_ROW = (10, 8, 1500)
NOISE_EPS = 1e-12
NOISE_DRAWS = 3
NOISE_SEED = 20261229
ALPHA_INV = 137.035999084
QPRIME_OVER_Q = -8          # lam' / lam: Q' = -8 Q removes the 1/r_a^2 term of H_R' psi


def vectors_shr(state, energy, n=8, chunk=1500, rule="log"):
    """R3's ea_prime.vectors_regularized (mu = 0), with H_R' psi added.

    Returns b_n = <Phi_n|H_R psi>, bp_n = <Phi_n|H_R' psi>, gv_n = <Phi_n|g> and the integrals
    <Q psi|H_R psi> (qf), <Q psi|H_R' psi> (qfp), <Q psi|g> (qg), <psi|Q|psi> (q), <psi|psi> (norm),
    <psi|g> (g), <psi|H_R' psi> (fp); all divided by 2 pi^2, like the solver's matrices. The lines for
    b, gv, qf, qg, q, norm and g are R3's, in R3's order."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule == "symmetric" else ep.log_rule(n)
    N = len(state.basis)
    b, bp, gv = np.zeros(N), np.zeros(N), np.zeros(N)
    sums = {"qf": 0.0, "qfp": 0.0, "qg": 0.0, "q": 0.0, "norm": 0.0, "g": 0.0, "fp": 0.0}
    E0, Z = float(energy), so.Z
    lam = Z**2 / 2
    eye = np.eye(3)[None]
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        psi, grad, hess = cartesian_derivatives(ev, state.sym, a1, a2, a)
        nc = psi.shape[1]
        gp1, gp2 = grad[:, :, :3], grad[:, :, 3:]
        lp1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
        lp2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
        val, g1, g2, l1, l2 = so.basis_fields(state.basis, state.sym, a1, a2, a)
        v1, v2, vr = qd.frame(a1, a2, a)
        u1, u2, ur = v1 / a1[:, None], v2 / a2[:, None], vr / a[:, None]
        V = -Z / a1 - Z / a2 + 1 / a
        ww = w[sl] / nc
        d1 = np.einsum("nmi,ni->nm", gp1, u1)                 # r1hat . grad1 psi
        d2 = np.einsum("nmi,ni->nm", gp2, u2)
        hpsi = -0.5 * (E0 - V)[:, None] ** 2 * psi - (Z / 4) * (d1 / a1[:, None] ** 2 + d2 / a2[:, None] ** 2)
        ppsi = -2 * Z * (d1 / a1[:, None] ** 2 + d2 / a2[:, None] ** 2)          # H_R' psi
        K = (eye + ur[:, :, None] * ur[:, None, :]) / (2 * a)[:, None, None]
        b += np.einsum("n,nNm,nm->N", ww, val, hpsi)
        b += 0.125 * np.einsum("n,nNm,nm->N", ww, l1, lp2) + 0.125 * np.einsum("n,nNm,nm->N", ww, l2, lp1)
        b -= np.einsum("n,nNmi,nij,nmj->N", ww, g1, K, gp2)
        bp += np.einsum("n,nNm,nm->N", ww, val, ppsi)
        gpsi = -(lam / 2) * (1 / a1**2 + 1 / a2**2)[:, None] * psi - lam * (d1 / a1[:, None] + d2 / a2[:, None])
        gv += np.einsum("n,nNm,nm->N", ww, val, gpsi)
        Q = lam * (np.log(a1) + np.log(a2))
        gq1 = lam * u1 / a1[:, None]                          # grad1 Q
        qpsi = Q[:, None] * psi
        qg1 = Q[:, None, None] * gp1 + psi[:, :, None] * gq1[:, None, :]
        ql1 = Q[:, None] * lp1 + 2 * lam * d1 / a1[:, None] + lam * psi / a1[:, None] ** 2
        ql2 = Q[:, None] * lp2 + 2 * lam * d2 / a2[:, None] + lam * psi / a2[:, None] ** 2
        sums["qf"] += (np.einsum("n,nm,nm->", ww, qpsi, hpsi) + 0.125 * np.einsum("n,nm,nm->", ww, ql1, lp2)
                       + 0.125 * np.einsum("n,nm,nm->", ww, ql2, lp1)
                       - np.einsum("n,nmi,nij,nmj->", ww, qg1, K, gp2))
        sums["qfp"] += np.einsum("n,nm,nm->", ww, qpsi, ppsi)
        sums["qg"] += np.einsum("n,nm,nm->", ww, qpsi, gpsi)
        sums["q"] += np.einsum("n,nm,nm->", ww, qpsi, psi)
        sums["norm"] += np.einsum("n,nm,nm->", ww, psi, psi)
        sums["g"] += np.einsum("n,nm,nm->", ww, psi, gpsi)
        sums["fp"] += np.einsum("n,nm,nm->", ww, psi, ppsi)
    scale = 1 / (2 * math.pi**2)
    return b * scale, bp * scale, gv * scale, {k: v * scale for k, v in sums.items()}


def gram(S, H, x, energy, cols, prec=512):
    """G[i][j] = col_i^T c_j / s with c_j = (E S - H + S x x^T S)^-1 (col_j - (x^T col_j / s) S x),
    R3's second_order_energy for all columns in one solve. Also x^T col_j / s and the largest
    |x^T S c_j / s| (zero: each perturbed function is orthogonal to psi)."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        N, k = len(x), len(cols)
        xa = flint.arb_mat([[v] for v in x])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        B = flint.arb_mat([[ep.to_arb(cols[j][i]) for j in range(k)] for i in range(N)])
        xB = (xa.transpose() * B) * (1 / s)
        C = (Sa * energy - Ha + Sx * Sx.transpose()).solve(B - Sx * xB)
        Gm = (B.transpose() * C) * (1 / s)
        orth = (Sx.transpose() * C) * (1 / s)
        G = [[float(Gm[i, j].mid()) for j in range(k)] for i in range(k)]
        means = [float(xB[0, j].mid()) for j in range(k)]
        ortho = max(abs(float(orth[0, j].mid())) for j in range(k))
        return G, means, ortho
    finally:
        flint.ctx.prec = old


def shr_row(omega, n=8, chunk=1500, rule="log", prec=512, log=print):
    t0 = time.time()
    st = solve_state("2^3S", omega, prec=prec)
    comp = build_components(st.basis, triplet=True)
    H = comp.T - 2 * comp.V + comp.W
    b, bp, gv, sums = vectors_shr(st, st.energy.mid(), n=n, chunk=chunk, rule=rule)
    t1 = time.time()
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    A = b - gv                                  # f - g
    Bq = bp - QPRIME_OVER_Q * gv                # f' - g' = f' + 8 g
    cols = [A, Bq, b, bp]
    rng = np.random.default_rng(NOISE_SEED)
    for _ in range(NOISE_DRAWS):
        cols.append(A * (1 + NOISE_EPS * rng.standard_normal(A.size)))
        cols.append(Bq * (1 + NOISE_EPS * rng.standard_normal(Bq.size)))
    G, means, ortho = gram(comp.S, H, st.x, st.energy, cols, prec=prec)
    hr, hrp = means[2], means[3]
    qbar = sums["q"] / s
    psi_g = float(x @ gv) / s
    qf = sums["qf"] / s - qbar * hr             # <u|f>
    qfp = sums["qfp"] / s - qbar * hrp          # <u|f'>
    qg = sums["qg"] / s - qbar * psi_g          # <u|g>
    c = QPRIME_OVER_Q
    scal_pr = -c * qf - qfp + c * qg            # - <u'|f> - <f'|u> + <g'|u>, u' = c u, g' = c g
    smooth_pr, smooth_rp = G[1][0], G[0][1]
    t_rr = G[0][0] - 2 * qf + qg
    t_pp = G[1][1] - 2 * c * qfp + c * c * qg
    t_pr = 0.5 * (smooth_pr + smooth_rp) + scal_pr
    noise = []
    for d in range(NOISE_DRAWS):
        i, j = 4 + 2 * d, 5 + 2 * d
        noise.append(abs(0.5 * (G[j][i] + G[i][j]) + scal_pr - t_pr))
    row = {
        "omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False), "quadrature_n": n,
        "rule": rule, "chunk": chunk,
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
    log(f"  Omega = {omega}, order {n}, chunk {chunk}: N = {len(st.basis)}, S_HR transformed {t_pr:.9f}, "
        f"plain {row['S_HR_plain']}; E'_A transformed {t_rr:.9f}  ({row['seconds']} s)")
    return row


# ---------------------------------------------------------------- rule SH1

def load_rows(directory=ROWS_DIR):
    rows = {}
    for path in sorted(pathlib.Path(directory).glob("*.json")):
        for r in json.loads(path.read_text())["rows"]:
            rows[(r["omega"], r["quadrature_n"], r["chunk"])] = r
    return rows


def r3_rows():
    out = {}
    for r in json.loads(R3_ROWS.read_text())["rows"]:
        if r.get("rule") == "log" and r.get("arithmetic") in (None, "double") and not r.get("mu"):
            out[(r["omega"], r["quadrature_n"])] = r
    return out


def h3_q1():
    return {r["omega"]: float(r["exact"]["Q1"]) for r in json.loads(H3_RESULTS.read_text())["runs"]}


def apply_rule(rows):
    """Rule SH1 on the rows {(Omega, order, chunk): row}. Returns (result dict, list of lines)."""
    lines, checks = [], {}
    missing = [k for k in PRODUCTION if k not in rows]
    if missing:
        return {"value": None, "reason": f"missing production rows {missing}"}, [f"missing rows: {missing}"]
    f = {k: {q: float(rows[k][q]) for q in ("S_HR_transformed", "S_HR_plain", "EA_prime_transformed",
                                             "EA_prime_plain", "T_primeprime_transformed", "plain_primeprime",
                                             "H_R", "H_R_prime")} for k in PRODUCTION}
    Z = so.Z
    # (1) R3's rows
    r3 = r3_rows()
    d1 = []
    for k in PRODUCTION:
        if k[2] != 1500:
            continue
        ref = r3.get(k[:2])
        if ref is None:
            d1.append((k, None, None))
            continue
        d1.append((k, f[k]["EA_prime_transformed"] - float(ref["EA_prime_transformed"]),
                   f[k]["EA_prime_plain"] - float(ref["EA_prime_plain"])))
    checks["1_R3_rows"] = all(a is not None and abs(a) <= 1e-6 and abs(p) <= 1e-6 for _, a, p in d1)
    lines.append("check 1, E'_A from this code minus R3's stored rows (transformed, plain):")
    for k, a, p in d1:
        lines.append(f"  Omega {k[0]}, order {k[1]}: " + ("no R3 row" if a is None else f"{a:+.2e}, {p:+.2e}"))
    # (2) <H_R'> = 2 Z Q1, <H_R> = E4
    q1 = h3_q1()
    e4 = float(json.loads(R3_E4.read_text())["values"]["E4"])
    d2 = [(k, f[k]["H_R_prime"] / (2 * Z * q1[k[0]]) - 1, f[k]["H_R"] - e4) for k in PRODUCTION]
    checks["2_expectation_values"] = all(abs(a) <= 1e-6 and abs(b) <= 1e-4 for _, a, b in d2)
    lines.append("check 2, <H_R'>/(2 Z Q1) - 1 (H3's Q1, same Omega) and <H_R> - E4 (R3's E4 = %.10f):" % e4)
    for k, a, b in d2:
        lines.append(f"  {k}: {a:+.2e}, {b:+.2e}")
    # (3) <psi|g>
    pg = [(k, rows[k]["psi_g"]) for k in PRODUCTION]
    checks["3_psi_g"] = all(abs(v) < 1e-6 for _, v in pg)
    lines.append("check 3, <psi|g>: " + ", ".join(f"{k}: {v:+.1e}" for k, v in pg))
    # (4) Cauchy-Schwarz
    cs = []
    for k in PRODUCTION:
        cs.append((k, "plain", f[k]["S_HR_plain"] ** 2 / (f[k]["EA_prime_plain"] * f[k]["plain_primeprime"])))
    kv = VALUE_ROW
    cs.append((kv, "transformed", f[kv]["S_HR_transformed"] ** 2
               / (f[kv]["EA_prime_transformed"] * f[kv]["T_primeprime_transformed"])))
    checks["4_cauchy_schwarz"] = all(0 < v <= 1 for *_, v in cs)
    lines.append("check 4, Cauchy-Schwarz ratio T(R',R)^2 / (T(R,R) T(R',R')) (must be in (0, 1]):")
    for k, kind, v in cs:
        lines.append(f"  {k} {kind}: {v:.9f}")
    # (5) plain diagonal sums fall with Omega
    ladder = [(6, 8, 1500), (8, 8, 1500), (10, 8, 1500)]
    fall = all(f[ladder[i + 1]][q] < f[ladder[i]][q] for i in range(2) for q in ("EA_prime_plain", "plain_primeprime"))
    checks["5_plain_falls"] = fall
    lines.append("check 5, plain <f|G'|f> and <f'|G'|f'> at order 8, Omega 6, 8, 10: "
                 + "; ".join(f"{f[k]['EA_prime_plain']:.6f}, {f[k]['plain_primeprime']:.6f}" for k in ladder))
    # value and u
    value = f[VALUE_ROW]["S_HR_transformed"]
    step_omega = value - f[(8, 8, 1500)]["S_HR_transformed"]
    step_order = f[(6, 10, 1500)]["S_HR_transformed"] - f[(6, 8, 1500)]["S_HR_transformed"]
    rounding = f[(10, 8, 1000)]["S_HR_transformed"] - value
    noise = max(rows[VALUE_ROW]["noise_changes"])
    half_asym = abs(rows[VALUE_ROW]["asymmetry"]) / 2
    checks["6_noise_asymmetry"] = noise < 0.01 * abs(value) and half_asym < 0.01 * abs(value)
    u = 2 * abs(step_omega) + 2 * abs(step_order) + abs(rounding) + noise + half_asym
    lines.append(f"check 6, noise term {noise:.2e}, half asymmetry {half_asym:.2e} (each must be below 1 % of |value|)")
    ok = all(checks.values())
    lines.append("checks: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in checks.items()))
    ln = math.log(ALPHA_INV**2 / 2)
    c_se = (5 / 9 + (2 / 3) * ln) / math.pi
    c_vp = -2 / (15 * math.pi)
    result = {
        "rule": "SH1", "value_row": list(VALUE_ROW), "checks": checks, "all_checks_pass": ok,
        "S_HR": f"{value:.9f}" if ok else None, "u": f"{u:.2e}" if ok else None,
        "u_parts": {"omega_step_x2": f"{2 * abs(step_omega):.2e}", "order_step_x2": f"{2 * abs(step_order):.2e}",
                    "rounding": f"{abs(rounding):.2e}", "noise": f"{noise:.2e}", "half_asymmetry": f"{half_asym:.2e}"},
        "steps": {"omega_8_to_10": step_omega, "order_8_to_10_at_omega_6": step_order,
                  "chunk_1500_to_1000_at_omega_10": rounding},
        "plain_at_value_row": f[VALUE_ROW]["S_HR_plain"],
        "printed_coefficients_terms_alpha7m": None if not ok else {
            "E_SE_sec_term": f"{c_se * value:.7f}", "E_SE_sec_term_u": f"{c_se * u:.1e}",
            "E_VP_sec_term": f"{c_vp * value:.7f}", "E_VP_sec_term_u": f"{abs(c_vp) * u:.1e}",
            "note": "coefficients (1/pi)(5/9 + (2/3) ln(alpha^-2/2)) and -2/(15 pi) are PYP21's (lines 333, 403), "
                    f"not derived here (stage D3); alpha^-1 = {ALPHA_INV}"},
        "label": "estimates (double-precision quadrature, convergence with the basis); rule SH1 applied once",
    }
    lines.append("")
    lines.append(f"rows (Omega, order, chunk): S_HR transformed, plain; E'_A transformed")
    for k in PRODUCTION:
        lines.append(f"  {k}: {f[k]['S_HR_transformed']:.9f}, {f[k]['S_HR_plain']:.9f}; {f[k]['EA_prime_transformed']:.9f}")
    lines.append("")
    if ok:
        lines.append(f"S_HR(2^3S) = {value:.9f}, u = {u:.2e} (rule SH1; estimate)")
        lines.append("  u parts: " + ", ".join(f"{k} {v}" for k, v in result["u_parts"].items()))
        t = result["printed_coefficients_terms_alpha7m"]
        lines.append(f"  with the paper's coefficients: E_SE^sec term {t['E_SE_sec_term']} (u {t['E_SE_sec_term_u']}), "
                     f"E_VP^sec term {t['E_VP_sec_term']} (u {t['E_VP_sec_term_u']}) alpha^7 m")
    else:
        lines.append("rule SH1 gives no value: a check failed")
    return result, lines


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    pr = sub.add_parser("rows")
    pr.add_argument("--omega", type=int, required=True)
    pr.add_argument("--n", type=int, default=8)
    pr.add_argument("--chunk", type=int, default=1500)
    pr.add_argument("--rule", choices=["log", "symmetric"], default="log")
    pr.add_argument("--out", required=True)
    sub.add_parser("value")
    args = ap.parse_args()
    if args.cmd == "rows":
        row = shr_row(args.omega, n=args.n, chunk=args.chunk, rule=args.rule)
        pathlib.Path(args.out).write_text(json.dumps({
            "label": "helium 2^3S: S_HR = <H_R' psi|G'|H_R psi> (PYP21 Table 2, first row), transformed and plain; "
                     "estimates, rule SH1's rows (helium/w5/sh1_shr.py)", "rows": [row]}, indent=1) + "\n")
        return
    rows = load_rows()
    result, lines = apply_rule(rows)
    VALUE_FILE.write_text(json.dumps(result, indent=1) + "\n")
    print("W5 run 3: S_HR of 2^3S by rule SH1 (helium/w5/sh1_shr.py); estimates; no comparison with the paper here")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
