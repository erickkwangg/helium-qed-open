#!/usr/bin/env python3
"""Task W5, run 46: a TRIAL (exploratory, not a rule) of S_HR of 2^3P with SP3's p-wave piece in the weak form.

    python helium/w5/pweak_trial.py --omega 4 --n 8 --out FILE.json   # one row, with its checks
    python helium/w5/pweak_trial.py --summarize                       # the committed rows side by side

Why. Rule SP3 (sp2_shr_p.py, run 5) gives S_HR(2^3P) = 190.797 771 735, u 0.0015 (NOTES 14c), about 70 % of the u
of 2^3P's preregistered total (NOTES 54b). SP3's p-wave piece U_p = mu sum_a d_{r_a} psi (pwave_trial.py) forms
g_p = mu sum_a [H, d_{r_a}] psi, the commutator. That equals (H - E) U_p only for the exact state; the gap is
mu sum_a d_{r_a} R, with R = (H - E) psi the basis state's residual (NOTES 13e). SP3 prices it by a residual term
2 K |<psi|g_p>| and by its Omega step. A reading of SP3's committed rows, made before this file was written (not a
result): with the trial's K = 40 (NOTES 13e, from Omega = 4 to 6), value - K <psi|g_p> is 190.797 808 at Omega = 8 and
190.797 870 at Omega = 10, a step of 6.3e-5 against SP3's 4.3e-4. (SP3's own K = 46.9 is defined from those two
rows, so with it the two agree by construction; that is not evidence.)

What this trial changes: run 44's weak form (rule PT1, pt_transformed_p.py) applied to SP3's identity. g is never
formed with a derivative of R:
  g_p:  <Phi_n|g_p> := <(H - E) Phi_n|U_p>, with the basis functions' Laplacians (no third derivative of psi);
  g_Q:  (H - E)(Q psi) = [H, Q] psi + Q R at the points (it needs only psi's Hessian), so
        <Phi_n|g_Q> = SP1's gv_n + <Phi_n|Q R>, <u_Q|g_Q> = SP1's qg + <Q psi|Q R>, <g_Q|u_p> = SP3's g_up + <Q R|U_p>.
With these, g = (H - E) u holds exactly (weakly) for the basis state's own u, so SH1's bilinear identity

    S_HR = <f' - g'|G'|f - g> - <f'|P u> - <P u'|f> + <g'|P u>,   u = u_Q + u_p, u' = Q' psi = -8 u_Q, g' = -8 g_Q,

has no residual term. <g'|psi> = <u'|R> is kept through P (x . gv), as PT1 keeps x . s_g. The H_R' side is still
SP1's: transforming it needs <d_r psi|lap1 lap2 psi>, third derivatives of psi (pwave_trial.py's docstring).

Checks (none uses a printed number):
  C1. <(H - E) Phi_n|U_p> by the Laplacians equals the kinetic form (1/2) <grad Phi_n . grad U_p> + <Phi_n (V - E) U_p>
      (tests grad U_p, from psi's Hessian, and the integration by parts);
  C2. <Phi_n|(H - E)(Q psi)> at the points equals <(H - E) Phi_n|Q psi> by the Laplacians (by parts, the quadrature);
  D.  with U_p replaced by u_y = sum_m y_m Phi_m (y random, fixed seed): <(H - E) Phi_n|u_y> by the same code equals
      (H - E S) y from the exact matrices; and with (H - E S) y itself the ket side transformed with u_y gives the
      plain sum (an identity in the basis that tests the assembly with the projector; with the quadrature's vector the
      same identity is recorded too, but there the resolvent amplifies the quadrature error of a random u_y);
  E.  this file's pass copies pwave_trial.vectors_pwave's lines in their order, so the same run gives SP3's form too;
      it must equal pwave_trial's committed trial row at the same (Omega, order, chunk), where one exists.

Status: a trial, written after SP1's and SP3's values, their comparisons and the reading above were seen. Its rows
are exploratory and may not enter any rule. A rule for this form, pushed first, would have to use rows that nobody
has seen (Omega = 8 and 10 in this form have not been run).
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
import ea_prime as ep  # noqa: E402
import pwave_trial as pw  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import sh1_shr as sh  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

MU_P = pw.MU_P
Y_SEED = 20261230
NOISE_SEED = 20261231
NOISE_EPS = 1e-13
TRIAL_ROWS = HERE / "pwave_trial_rows"        # run 4's committed trial rows of SP3's form (check E)
WEAK_ROWS = HERE / "pweak_trial_rows"         # this trial's rows
WEAK_KEYS = ("qr", "gpw", "gpw_kin", "gq_lap", "gq_pt", "gy")


def grad_up(u1, u2, a1, a2, grad, hess):
    """grad1 U_p and grad2 U_p (n, m, 3) for U_p = MU_P (r1hat . grad1 + r2hat . grad2) psi^m, from psi's gradient
    (n, m, 6) and Hessian (n, m, 6, 6): d_{1j} (r1hat . grad1 psi) = sum_i r1hat_i d_{1i} d_{1j} psi
    + (d_{1j} psi - r1hat_j r1hat . grad1 psi)/r1, and d_{1j} (r2hat . grad2 psi) = sum_i r2hat_i d_{2i} d_{1j} psi."""
    gp1, gp2 = grad[:, :, :3], grad[:, :, 3:]
    d1 = np.einsum("nmi,ni->nm", gp1, u1)
    d2 = np.einsum("nmi,ni->nm", gp2, u2)
    gu1 = MU_P * (np.einsum("ni,nmij->nmj", u1, hess[:, :, :3, :3])
                  + (gp1 - d1[:, :, None] * u1[:, None, :]) / a1[:, None, None]
                  + np.einsum("ni,nmij->nmj", u2, hess[:, :, 3:, :3]))
    gu2 = MU_P * (np.einsum("ni,nmij->nmj", u2, hess[:, :, 3:, 3:])
                  + (gp2 - d2[:, :, None] * u2[:, None, :]) / a2[:, None, None]
                  + np.einsum("ni,nmij->nmj", u1, hess[:, :, :3, 3:]))
    return gu1, gu2


def vectors_weak(state, energy, n=8, chunk=1500, y=None):
    """pwave_trial.vectors_pwave (its lines copied unchanged, in its order) plus the weak-form vectors and sums.
    Returns b, bp, gv, gp, sums (as vectors_pwave) and weak (dict of N-vectors), all divided by 2 pi^2."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    N = len(state.basis)
    b, bp, gv, gp = np.zeros(N), np.zeros(N), np.zeros(N), np.zeros(N)
    sums = {"qf": 0.0, "qfp": 0.0, "qg": 0.0, "q": 0.0, "norm": 0.0, "g": 0.0, "fp": 0.0,
            "up": 0.0, "fp_up": 0.0, "g_up": 0.0}
    weak = {k: np.zeros(N) for k in WEAK_KEYS}
    wsums = {"qqr": 0.0, "qr_up": 0.0, "rr": 0.0, "r_up": 0.0, "upup": 0.0}
    if y is None:
        y = np.zeros(N)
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
        # ---- the p-wave piece (pwave_trial's lines)
        dd1 = np.einsum("nmij,ni,nj->nm", hess[:, :, :3, :3], u1, u1)      # d_r1^2 psi
        dd2 = np.einsum("nmij,ni,nj->nm", hess[:, :, 3:, 3:], u2, u2)
        e1 = np.einsum("ni,ni->n", u1, vr) / a**3                          # r1hat . (r1 - r2)/r12^3
        e2 = np.einsum("ni,ni->n", u2, vr) / a**3
        c1 = d1 / a1[:, None] ** 2 + (dd1 - lp1) / a1[:, None] - (Z / a1**2)[:, None] * psi + e1[:, None] * psi
        c2 = d2 / a2[:, None] ** 2 + (dd2 - lp2) / a2[:, None] - (Z / a2**2)[:, None] * psi - e2[:, None] * psi
        upsi = MU_P * (d1 + d2)                                            # U_p
        gppsi = MU_P * (c1 + c2)                                           # g_p = (H - E) U_p
        gp += np.einsum("n,nNm,nm->N", ww, val, gppsi)
        sums["up"] += np.einsum("n,nm,nm->", ww, psi, upsi)
        sums["fp_up"] += np.einsum("n,nm,nm->", ww, ppsi, upsi)
        sums["g_up"] += np.einsum("n,nm,nm->", ww, gpsi, upsi)
        # ---- the weak form (new in this file)
        res = -0.5 * (lp1 + lp2) + (V - E0)[:, None] * psi                # R = (H - E) psi
        qres = Q[:, None] * res
        hphi = -0.5 * (l1 + l2) + (V - E0)[:, None, None] * val           # (H - E) Phi_n
        weak["qr"] += np.einsum("n,nNm,nm->N", ww, val, qres)             # <Phi_n|Q R>
        weak["gpw"] += np.einsum("n,nNm,nm->N", ww, hphi, upsi)           # <(H - E) Phi_n|U_p>
        gu1, gu2 = grad_up(u1, u2, a1, a2, grad, hess)
        weak["gpw_kin"] += (0.5 * np.einsum("n,nNmj,nmj->N", ww, g1, gu1) + 0.5 * np.einsum("n,nNmj,nmj->N", ww, g2, gu2)
                            + np.einsum("n,nNm,nm->N", ww * (V - E0), val, upsi))
        weak["gq_lap"] += np.einsum("n,nNm,nm->N", ww, hphi, qpsi)        # <(H - E) Phi_n|Q psi>
        weak["gq_pt"] += np.einsum("n,nNm,nm->N", ww, val, gpsi + qres)   # <Phi_n|(H - E)(Q psi)> at the points
        uy = np.einsum("nNm,N->nm", val, y)
        weak["gy"] += np.einsum("n,nNm,nm->N", ww, hphi, uy)              # check D
        wsums["qqr"] += np.einsum("n,nm,nm->", ww, qpsi, qres)
        wsums["qr_up"] += np.einsum("n,nm,nm->", ww, qres, upsi)
        wsums["rr"] += np.einsum("n,nm,nm->", ww, res, res)
        wsums["r_up"] += np.einsum("n,nm,nm->", ww, res, upsi)
        wsums["upup"] += np.einsum("n,nm,nm->", ww, upsi, upsi)
    scale = 1 / (2 * math.pi**2)
    sums = {k: v * scale for k, v in sums.items()}
    sums.update({k: v * scale for k, v in wsums.items()})
    return b * scale, bp * scale, gv * scale, gp * scale, sums, {k: v * scale for k, v in weak.items()}


def to_float(M):
    return np.array([[float(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())])


def committed_trial(omega, n, chunk):
    f = TRIAL_ROWS / f"omega{omega}_n{n}_chunk{chunk}.json"
    return json.loads(f.read_text()) if f.exists() else None


def trial_row(omega, n=8, chunk=1500, prec=512):
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    N = len(st.basis)
    y = np.random.default_rng(Y_SEED).standard_normal(N)
    b, bp, gv, gp, sums, weak = vectors_weak(st, st.energy.mid(), n=n, chunk=chunk, y=y)
    t_q = time.time()
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    c = sp1.QPRIME_OVER_Q
    gvw = gv + weak["qr"]
    A = b - gv                      # SP1's ket side
    Ap = b - gv - gp                # SP3's ket side
    Bq = bp - c * gv                # SP1's and SP3's bra side
    Aw = b - gvw - weak["gpw"]      # the weak form's ket side
    Bqw = bp - c * gvw              # the weak form's bra side
    Ay = b - weak["gy"]             # check D: the ket side transformed with u_y only
    Sf, Hf = to_float(S), to_float(H)
    E0 = float(st.energy.mid())
    exact_gy = Hf @ y - E0 * (Sf @ y)
    Ay_exact = b - exact_gy         # the same with (H - E S) y from the exact matrices (tests the assembly only)
    rng = np.random.default_rng(NOISE_SEED)
    noise = [c_ * (1 + NOISE_EPS * rng.standard_normal(N)) for c_ in (Ap, Bq, Aw, Bqw)]
    cols = [A, Bq, b, bp, Ap, Aw, Bqw, Ay] + noise + [Ay_exact]
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols, prec=prec)
    hr, hrp = means[2], means[3]
    qbar = sums["q"] / s
    upbar = sums["up"] / s
    qf = sums["qf"] / s - qbar * hr                 # <u_Q|P f>
    qfp = sums["qfp"] / s - qbar * hrp              # <f'|P u_Q>
    p_fp = sums["fp_up"] / s - hrp * upbar          # <f'|P u_p>
    # SP3's form (pwave_trial.trial_row's lines)
    psi_g = float(x @ gv) / s
    qg = sums["qg"] / s - qbar * psi_g
    scal_sp1 = -c * qf - qfp + c * qg
    t_sp1 = 0.5 * (G[1][0] + G[0][1]) + scal_sp1
    p_g = sums["g_up"] / s - psi_g * upbar
    scal_p = scal_sp1 - p_fp + c * p_g
    t_p = 0.5 * (G[1][4] + G[4][1]) + scal_p
    t_p_noise = 0.5 * (G[9][8] + G[8][9]) + scal_p
    # the weak form
    psi_gw = float(x @ gvw) / s                      # <g_Q|psi>/s = <Q psi|R>/s
    qg_w = (sums["qg"] + sums["qqr"]) / s - qbar * psi_gw
    p_g_w = (sums["g_up"] + sums["qr_up"]) / s - psi_gw * upbar
    scal_w = -c * qf - qfp + c * qg_w - p_fp + c * p_g_w
    t_w = 0.5 * (G[6][5] + G[5][6]) + scal_w
    t_w_noise = 0.5 * (G[11][10] + G[10][11]) + scal_w
    # check D
    dev_gy = float(np.max(np.abs(weak["gy"] - exact_gy)) / np.max(np.abs(exact_gy)))
    xSy = float(x @ (Sf @ y))
    pu_y = float(bp @ y) / s - hrp * xSy / s        # <f'|P u_y>
    t_y = 0.5 * (G[3][7] + G[7][3]) - pu_y
    t_y_exact = 0.5 * (G[3][12] + G[12][3]) - pu_y
    t_plain = 0.5 * (G[3][2] + G[2][3])
    # checks C1, C2
    dev_c1 = float(np.max(np.abs(weak["gpw"] - weak["gpw_kin"])) / np.max(np.abs(weak["gpw"])))
    dev_c2 = float(np.max(np.abs(weak["gq_lap"] - weak["gq_pt"])) / np.max(np.abs(weak["gq_pt"])))
    ref = committed_trial(omega, n, chunk)
    out = {"state": "2^3P", "omega": omega, "N": N, "E": st.energy.str(22, radius=False), "quadrature_n": n,
           "chunk": chunk, "rule": "log",
           "S_HR_weak": f"{t_w:.12f}", "S_HR_pwave": f"{t_p:.12f}", "S_HR_SP1_form": f"{t_sp1:.12f}",
           "S_HR_plain": f"{t_plain:.12f}",
           "noise_change_weak": t_w_noise - t_w, "noise_change_pwave": t_p_noise - t_p, "noise_eps": NOISE_EPS,
           "asymmetry_weak": G[6][5] - G[5][6],
           "psi_gp": float(x @ gp) / s, "psi_gp_weak": float(x @ weak["gpw"]) / s, "R_U_p": sums["r_up"] / s,
           "psi_g": psi_g, "psi_g_weak": psi_gw, "residual_norm2": sums["rr"] / s, "U_p_norm2": sums["upup"] / s,
           "scalar_weak": scal_w, "scalar_pwave": scal_p, "smooth_weak": 0.5 * (G[6][5] + G[5][6]),
           "checkC1_rel": dev_c1, "checkC2_rel": dev_c2, "checkD_gy_rel": dev_gy,
           "checkD_T_dev": t_y - t_plain, "checkD_T_dev_exact": t_y_exact - t_plain, "checkD_T_scale": abs(pu_y),
           "norm_ratio": sums["norm"] / s, "ortho_check": ortho,
           "committed_trial_S_HR_pwave": ref["S_HR_pwave"] if ref else None,
           "checkE_dev": (t_p - float(ref["S_HR_pwave"])) if ref else None,
           "seconds_quadrature": round(t_q - t0), "seconds": round(time.time() - t0),
           "label": "TRIAL (exploratory, not a rule): S_HR of 2^3P with SP3's p-wave piece in the weak form"}
    return out


SP3_ROWS = HERE / "sp2_rows"


def summarize(rows_dir=WEAK_ROWS):
    """The trial rows side by side (summary.json, summary_output.txt), with SP3's committed rows at Omega = 8 and 10
    for orientation (our own earlier values; no printed value is read)."""
    rows = sorted((json.loads(f.read_text()) for f in pathlib.Path(rows_dir).glob("omega*_n*_chunk*.json")),
                  key=lambda r: (r["omega"], r["quadrature_n"]))
    keys = ("omega", "N", "quadrature_n", "S_HR_weak", "S_HR_pwave", "S_HR_SP1_form", "psi_gp", "psi_gp_weak",
            "noise_change_weak", "noise_change_pwave", "checkC1_rel", "checkC2_rel", "checkD_gy_rel", "checkD_T_dev",
            "checkD_T_dev_exact", "checkD_T_scale",
            "checkE_dev", "seconds")
    out = {"label": "TRIAL (exploratory, not a rule): S_HR of 2^3P, SP3's p-wave piece in the weak form",
           "rows": [{k: r[k] for k in keys} for r in rows]}
    lines = [out["label"], "",
             "Omega  N    order  weak form          SP3's form         SP1's form         <psi|g_p>    x.g_p(weak)  "
             "C1       C2       D"]
    for r in rows:
        lines.append(f"{r['omega']:<6d} {r['N']:<4d} {r['quadrature_n']:<6d} {r['S_HR_weak']:<18s} {r['S_HR_pwave']:<18s} "
                     f"{r['S_HR_SP1_form']:<18s} {r['psi_gp']:+.2e}    {r['psi_gp_weak']:+.2e}    "
                     f"{r['checkC1_rel']:.1e}  {r['checkC2_rel']:.1e}  {r['checkD_gy_rel']:.1e}")
    o8 = [r for r in rows if r["quadrature_n"] == 8]
    steps = []
    for r0, r1 in zip(o8, o8[1:]):
        st = {"from": r0["omega"], "to": r1["omega"]}
        for k in ("S_HR_weak", "S_HR_pwave", "S_HR_SP1_form"):
            st[k] = float(r1[k]) - float(r0[k])
        dx = r1["psi_gp"] - r0["psi_gp"]
        # a reading, not a result: how far each form moves per unit change of SP3's <psi|g_p> (NOTES 13e's K)
        st["K_weak"] = st["S_HR_weak"] / dx
        st["K_pwave"] = st["S_HR_pwave"] / dx
        steps.append(st)
    out["steps_order8"] = steps
    lines += ["", "Steps at order 8 (weak, SP3's, SP1's form), and each form's step over the step of SP3's <psi|g_p>",
              "(a reading of NOTES 13e's K, not a result):"]
    for st in steps:
        lines.append(f"  {st['from']} -> {st['to']}: {st['S_HR_weak']:+.3e}  {st['S_HR_pwave']:+.3e}  {st['S_HR_SP1_form']:+.3e}"
                     f"    K_weak {st['K_weak']:+.1f}  K_SP3 {st['K_pwave']:+.1f}")
    sp3 = []
    for f in sorted(SP3_ROWS.glob("omega*_n8_chunk1500.json")):
        r = json.loads(f.read_text())["rows"][0]
        sp3.append({k: r[k] for k in ("omega", "N", "S_HR_pwave", "S_HR_SP1_form", "psi_gp")})
    out["sp3_committed_rows"] = sp3
    lines += ["", "For orientation, SP3's committed rows (run 5; the weak form was not run at these bases):"]
    for r in sorted(sp3, key=lambda r: r["omega"]):
        lines.append(f"  Omega {r['omega']}: SP3's form {r['S_HR_pwave']}, SP1's form {r['S_HR_SP1_form']}, "
                     f"<psi|g_p> {r['psi_gp']:+.2e}")
    d = pathlib.Path(rows_dir)
    (d / "summary.json").write_text(json.dumps(out, indent=1) + "\n")
    (d / "summary_output.txt").write_text("\n".join(lines) + "\n")
    return out, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--omega", type=int)
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--chunk", type=int, default=1500)
    ap.add_argument("--out")
    ap.add_argument("--summarize", action="store_true", help="write summary.json and summary_output.txt of the rows")
    a = ap.parse_args()
    if a.summarize:
        print("\n".join(summarize()[1]))
        return
    if a.omega is None or a.out is None:
        ap.error("--omega and --out are needed for a row")
    row = trial_row(a.omega, n=a.n, chunk=a.chunk)
    pathlib.Path(a.out).write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps(row, indent=1))


if __name__ == "__main__":
    main()
