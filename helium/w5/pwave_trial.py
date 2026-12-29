#!/usr/bin/env python3
"""Task W5, run 4: a TRIAL (exploratory, not a rule) of a second transformation for S_HR of 2^3P.

    python helium/w5/pwave_trial.py --omega 4 --n 8 --out FILE.json

Why. Rule SP1 (sp1_shr_p.py) converges slowly with the basis (its steps were -0.0030 and -0.0020
from Omega = 6 to 8 to 10). A reading of why: SP1's Q = (Z^2/2)(ln r1 + ln r2) removes the 1/r_a^2
terms that the s-wave part of psi gives at a nucleus, but not those of a p-wave part. For psi ~
r_a^j B^j near r_a = 0, H_R psi has -(Z/4)(1/r_a^2) d_{r_a} psi = -(Z/4) r_a^j B^j/r_a^3, and the basis
cannot describe the perturbed function's r_a-hat^j B^j behaviour there.

What this trial adds (a non-multiplicative piece of U, on the H_R side only):

    U_p = mu sum_a d_{r_a} psi,   d_r = r-hat . grad,   mu = -Z/4,
    g_p = (H - E) U_p = mu sum_a [H, d_{r_a}] psi   (exact state),
    [H_0, d_{r_1}] psi = (1/r1^2) d_{r1} psi + (d_{r1}^2 psi - lap1 psi)/r1 - (Z/r1^2) psi
                         + (r1-hat . (r1 - r2)/r12^3) psi,
    [H_0, d_{r_2}] psi = (1/r2^2) d_{r2} psi + (d_{r2}^2 psi - lap2 psi)/r2 - (Z/r2^2) psi
                         - (r2-hat . (r1 - r2)/r12^3) psi,

from [lap, d_r] = (2/r^2) d_r - 2 L^2/r^3 and [V, d_r] = -(d_r V). Near r_a = 0 the 1/r_a^2 part of
g_p is zero on the s-wave part (cusp -Z: the three 1/r^2 terms are -Z A, +2 Z A, -Z A) and is
(1/r_a^2) d_{r_a} psi on a p-wave part, so f - g_Q - g_p has no 1/r_a^2 term of either kind. The H_R'
side keeps SP1's Q' = -8Q only: transforming it too would need <d_r psi|lap1 lap2 psi>, that is
third derivatives of psi. With u'_c = Q' part and u_d = Q part + U_p, SH1's bilinear identity gives

    S_HR = <f' + 8 g_Q|G'|f - g_Q - g_p> + 8 <u_Q|f> - <f'|u> - 8 <g_Q|u>,   u = u_Q + u_p,

exact for the exact state. The same run also gives SP1's value (without g_p and u_p), which must
equal SP1's committed row at the same (Omega, order, chunk) bit for bit.

Status: a trial, written after SP1's value and its comparison were seen. Its rows are exploratory
and may not enter any rule; a rule for this method (SP2) would have to use rows that nobody has seen.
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
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import sh1_shr as sh  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

MU_P = -so.Z / 4


def vectors_pwave(state, energy, n=8, chunk=1500, rule="log"):
    """sh1_shr.vectors_shr (its lines unchanged, in its order) plus gp_n = <Phi_n|g_p> and the
    integrals <psi|U_p>, <H_R' psi|U_p>, <g_Q|U_p> (all divided by 2 pi^2)."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule == "symmetric" else ep.log_rule(n)
    N = len(state.basis)
    b, bp, gv, gp = np.zeros(N), np.zeros(N), np.zeros(N), np.zeros(N)
    sums = {"qf": 0.0, "qfp": 0.0, "qg": 0.0, "q": 0.0, "norm": 0.0, "g": 0.0, "fp": 0.0,
            "up": 0.0, "fp_up": 0.0, "g_up": 0.0}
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
        # ---- the p-wave piece (new)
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
    scale = 1 / (2 * math.pi**2)
    return b * scale, bp * scale, gv * scale, gp * scale, {k: v * scale for k, v in sums.items()}



def check_gp(omega, n, prec=256):
    """max |gp_n - alt_n| / max |gp_n|, where alt_n = <(H - E) Phi_n|U_p> + mu sum_a <d_{r_a} Phi_n
    + (2/r_a) Phi_n|R>, R = (H - E) psi: the same matrix element of [H, d_r] psi by Hermiticity and one
    integration by parts, for any psi (the second term is the state's residual, zero for the exact state)."""
    st, S, H = sp1.solve_p(omega, prec=prec)
    E0, Z = float(st.energy.mid()), so.Z
    _, _, _, gp, _ = vectors_pwave(st, E0, n=n)
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    alt = np.zeros(len(st.basis))
    for s0 in range(0, r1.size, 1500):
        sl = slice(s0, s0 + 1500)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        psi, grad, hess = cartesian_derivatives(ev, "P", a1, a2, a)
        v1, v2, _ = qd.frame(a1, a2, a)
        u1, u2 = v1 / a1[:, None], v2 / a2[:, None]
        d1 = np.einsum("nmi,ni->nm", grad[:, :, :3], u1)
        d2 = np.einsum("nmi,ni->nm", grad[:, :, 3:], u2)
        val, g1, g2, l1, l2 = so.basis_fields(st.basis, "P", a1, a2, a)
        V = -Z / a1 - Z / a2 + 1 / a
        hphi = -0.5 * (l1 + l2) + (V - E0)[:, None, None] * val
        lp1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
        lp2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
        res = -0.5 * (lp1 + lp2) + (V - E0)[:, None] * psi
        dphi = (np.einsum("nNmi,ni->nNm", g1, u1) + 2 * val / a1[:, None, None]
                + np.einsum("nNmi,ni->nNm", g2, u2) + 2 * val / a2[:, None, None])
        ww = w[sl] / 3
        alt += np.einsum("n,nNm,nm->N", ww, hphi, d1 + d2) + np.einsum("n,nNm,nm->N", ww, dphi, res)
    alt *= MU_P / (2 * math.pi**2)
    return float(np.max(np.abs(gp - alt)) / np.max(np.abs(gp)))

def trial_row(omega, n=8, chunk=1500, prec=512):
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    b, bp, gv, gp, sums = vectors_pwave(st, st.energy.mid(), n=n, chunk=chunk)
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    c = sp1.QPRIME_OVER_Q
    A = b - gv                      # SP1's ket side
    Ap = b - gv - gp                # this trial's ket side
    Bq = bp - c * gv                # bra side (both)
    G, means, ortho = sh.gram(S, H, st.x, st.energy, [A, Bq, b, bp, Ap], prec=prec)
    hr, hrp = means[2], means[3]
    qbar = sums["q"] / s
    psi_g = float(x @ gv) / s
    qf = sums["qf"] / s - qbar * hr
    qfp = sums["qfp"] / s - qbar * hrp
    qg = sums["qg"] / s - qbar * psi_g
    scal_sp1 = -c * qf - qfp + c * qg
    t_sp1 = 0.5 * (G[1][0] + G[0][1]) + scal_sp1
    upbar = sums["up"] / s
    p_fp = sums["fp_up"] / s - hrp * upbar          # <f'|u_p>
    p_g = sums["g_up"] / s - psi_g * upbar          # <g_Q|u_p>
    scal_p = scal_sp1 - p_fp + c * p_g
    t_p = 0.5 * (G[1][4] + G[4][1]) + scal_p
    psi_gp = float(x @ gp) / s
    return {"omega": omega, "N": len(st.basis), "quadrature_n": n, "chunk": chunk,
            "S_HR_SP1_form": f"{t_sp1:.12f}", "S_HR_pwave": f"{t_p:.12f}",
            "S_HR_plain": f"{0.5 * (G[3][2] + G[2][3]):.12f}",
            "asymmetry_pwave": G[1][4] - G[4][1], "psi_gp": psi_gp, "U_p_mean": upbar,
            "p_fp": p_fp, "p_g": p_g, "H_R_prime": hrp, "ortho_check": ortho,
            "seconds": round(time.time() - t0),
            "label": "TRIAL (exploratory, not a rule): S_HR of 2^3P with the p-wave piece U_p on the H_R side"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega", type=int, required=True)
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--chunk", type=int, default=1500)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    row = trial_row(a.omega, n=a.n, chunk=a.chunk)
    pathlib.Path(a.out).write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps(row, indent=1))


if __name__ == "__main__":
    main()
