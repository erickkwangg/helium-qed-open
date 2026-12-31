#!/usr/bin/env python3
"""Task W5, run 47: a TRIAL (exploratory, not a rule) of S_HR of 2^3P with a p-wave piece that takes no derivative
of the state, on both sides of the sum (NOTES 55h item 2).

    python helium/w5/pfree_trial.py --omega 4 --n 8 --out FILE.json   # one row, with its checks
    python helium/w5/pfree_trial.py --summarize                       # the committed rows side by side

Why. S_HR(2^3P) is about 70 % of the u of 2^3P's preregistered total (NOTES 54b). Rule SP3's p-wave piece
U_p = mu sum_a d_{r_a} psi (pwave_trial.py) removes the p-wave 1/r_a^2 terms of H_R psi, but (H - E) U_p needs third
derivatives of psi, so SP3 forms it as a commutator, which follows the basis state's residual (NOTES 13e); run 46's
weak form (pweak_trial.py) avoids the commutator but keeps about a third of that sensitivity (NOTES 55d). And no form
so far transforms the H_R' side, whose p-wave term -2 Z (1/r_a^2) d_{r_a} psi every form leaves in place.

The piece tried here (NOTES 55h). hessian.cartesian_derivatives writes the state as psi^m = x1_m F - x2_m G, with
F = phi(r1, r2, r12) and G = phi(r2, r1, r12). Take each term's own Cartesian factor over its own r_a:

    U''^m = mu [r1hat_m F - r2hat_m G],   mu = -Z/4 (pwave_trial.MU_P).

Near r1 = 0 the 2p electron's own term x1_m F has d_{r1}(x1_m F) = r1hat_m F + O(r1), so U'' has U_p's leading
behaviour there, and -(1/2) lap1 (r1hat_m F) = r1hat_m F / r1^2 + O(1/r1) (lap rhat_m = -2 rhat_m / r^2) cancels H_R
psi's -(Z/4) r1hat_m F / r1^2 for this mu. Unlike U_p it does not act on the other term's s-wave part (that is Q's
job). Its value, gradient and Laplacians need only F's and G's value, gradient and Hessian, so (H - E) U'' is formed
exactly at the points, for any F: g = (H - E) u holds for the basis state's own u, and the identity has no residual
term. The bra side takes the same piece with kappa = 8: H_R' psi = -2 Z sum_a (1/r_a^2) d_{r_a} psi (sp1's ppsi) has
8 times H_R psi's p-wave coefficient -Z/4.

The identity (SH1's, with general pieces; G' = P (E - H)^-1 P, P = 1 - |psi><psi|/s):

    S_HR = <f' - g'|G'|f - g> - <f'|P u> - <P u'|f> + <g'|P u>,
    u = Q psi + a U'',  u' = c Q psi + k U'',  c = -8 (sp1.QPRIME_OVER_Q),  g = (H - E) u,  g' = (H - E) u',

with g_Q = [H, Q] psi + Q R (run 46's weak g_Q, exact at the points; R = (H - E) psi) and g_P = (H - E) U'' at the
points; the basis projections <Phi_n|g_P> are taken as <(H - E) Phi_n|U''> with the basis functions' Laplacians.
<P U''|f> needs <U''|lap1 lap2 psi>, taken by parts as (1/8)(<lap1 U''|lap2 psi> + <lap2 U''|lap1 psi>), the form the
code uses for b; it needs only second derivatives of F and G. Variants: "Q only" (a = 0, k = 0, the weak g_Q alone),
"ket" (a = 1, k = 0), "bra" (a = 0, k = 8), "both" (a = 1, k = 8). One pass copies pweak_trial.vectors_weak's lines in
their order (with psi assembled from F and G as cartesian_derivatives does), so each row also gives run 46's weak
form, SP3's form and SP1's form.

Checks (none uses a printed number):
  C3. <(H - E) Phi_n|U''> by the Laplacians against <Phi_n|(H - E) U''> at the points, and against the kinetic form
      (1/2) <grad Phi_n . grad U''> + <Phi_n (V - E) U''> (tests U'''s gradient and Laplacians, and the by parts);
  C4. Hermiticity by the quadrature: <g_P|Q psi> against <U''|g_Q>, <g_P|U''> against the kinetic form of
      <U''|(H - E)|U''>, and <lap1 U''|psi> against -<grad1 U''.grad1 psi> (by parts across the 1/r1^2 term of
      lap1 U''). (<lap1 U''|lap2 psi> = <lap2 U''|lap1 psi> holds at the points by the point set's 1 <-> 2 symmetry,
      since U'' and psi are both odd under it, so it is recorded but tests nothing.)
  D2. with U'' replaced by u_y = sum_m y_m Phi_m on both sides (u = u_y, u' = k u_y, y random, fixed seed) and the exact
      (H - E S) y, the assembled value must equal the plain sum (an identity in the basis; it tests the two-sided
      assembly, its projector and the factor k);
  E2. the copied lines give run 46's weak form, SP3's form and SP1's form; they must equal run 46's committed trial
      rows (pweak_trial_rows/) at the same (Omega, order, chunk).

Status: a trial, written after SP1's and SP3's values, run 46's trial rows and the printed value were seen. Its rows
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
import hessian as hs  # noqa: E402
import pweak_trial as pk  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import sh1_shr as sh  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2  # noqa: E402

MU_P = pk.MU_P
KAPPA = (-2 * so.Z) / MU_P      # = 8: H_R' psi's p-wave coefficient -2 Z over H_R psi's -Z/4 (MU_P)
Y_SEED = pk.Y_SEED
NOISE_SEED = pk.NOISE_SEED
NOISE_SEED_FREE = 20261232
NOISE_EPS = pk.NOISE_EPS
WEAK_ROWS = pk.WEAK_ROWS                     # run 46's committed trial rows (check E2)
FREE_ROWS = HERE / "pfree_trial_rows"        # this trial's rows
FREE_KEYS = ("gP_lap", "gP_pt", "gP_kin")
FREE_SUMS = ("U", "fpU", "Uf", "Uf_l12", "Uf_l21", "L1Upsi", "gU1gp1", "gQU", "gPq", "gPU", "gPpsi", "UR", "UkU", "UU")


def phi_fields(ev, r1, r2, r12):
    """F = phi(r1, r2, r12), G = phi(r2, r1, r12) with their gradients (n, 6) and Hessians (n, 6, 6) in the six
    Cartesian coordinates: hessian.cartesian_derivatives' lines up to its two _chain calls, unchanged."""
    n = r1.size
    v1, v2, vr = qd.frame(r1, r2, r12)
    u1, u2, ur = v1 / r1[:, None], v2 / r2[:, None], vr / r12[:, None]
    eye = np.eye(3)[None]
    J = np.zeros((n, 3, 6))
    J[:, 0, :3] = u1
    J[:, 1, 3:] = u2
    J[:, 2, :3] = ur
    J[:, 2, 3:] = -ur
    K = np.zeros((n, 3, 6, 6))
    K[:, 0, :3, :3] = (eye - u1[:, :, None] * u1[:, None, :]) / r1[:, None, None]
    K[:, 1, 3:, 3:] = (eye - u2[:, :, None] * u2[:, None, :]) / r2[:, None, None]
    M = (eye - ur[:, :, None] * ur[:, None, :]) / r12[:, None, None]
    K[:, 2, :3, :3] = M
    K[:, 2, 3:, 3:] = M
    K[:, 2, :3, 3:] = -M
    K[:, 2, 3:, :3] = -M
    F, gF, hF = hs._chain(ev(r1, r2, r12), J, K)
    G, gG, hG = hs._chain(hs._swap_partials(ev(r2, r1, r12)), J, K)
    return v1, v2, F, gF, hF, G, gG, hG


def psi_from_phi(v1, v2, F, gF, hF, G, gG, hG):
    """psi^m = x1_m F - x2_m G, its gradient and Hessian: cartesian_derivatives' lines for sym 'P', unchanged."""
    n = F.size
    X = np.concatenate([v1, v2], axis=1)  # (n, 6)
    psi = np.empty((n, 3))
    grad = np.empty((n, 3, 6))
    hess = np.empty((n, 3, 6, 6))
    for m in range(3):
        e1 = np.zeros(6)
        e1[m] = 1.0
        e2 = np.zeros(6)
        e2[3 + m] = 1.0
        x1, x2 = X[:, m], X[:, 3 + m]
        psi[:, m] = x1 * F - x2 * G
        grad[:, m] = e1 * F[:, None] + x1[:, None] * gF - e2 * G[:, None] - x2[:, None] * gG
        hess[:, m] = (x1[:, None, None] * hF + e1[None, :, None] * gF[:, None, :] + gF[:, :, None] * e1[None, None, :]
                      - x2[:, None, None] * hG - e2[None, :, None] * gG[:, None, :] - gG[:, :, None] * e2[None, None, :])
    return psi, grad, hess


def upp_fields(u1, u2, a1, a2, F, gF, hF, G, gG, hG, mu=MU_P):
    """U''^m = mu (r1hat_m F - r2hat_m G): value (n, m), gradient (n, m, 6), lap1 and lap2 (n, m).
    grad1 r1hat_m = (e_m - r1hat_m r1hat)/r1, lap1 r1hat_m = -2 r1hat_m / r1^2, so
    lap1 (r1hat_m F) = r1hat_m lap1 F + 2 (d_{1m} F - r1hat_m r1hat . grad1 F)/r1 - 2 r1hat_m F / r1^2."""
    eye = np.eye(3)[None]
    gF1, gF2, gG1, gG2 = gF[:, :3], gF[:, 3:], gG[:, :3], gG[:, 3:]
    l1F, l2F = np.einsum("nii->n", hF[:, :3, :3]), np.einsum("nii->n", hF[:, 3:, 3:])
    l1G, l2G = np.einsum("nii->n", hG[:, :3, :3]), np.einsum("nii->n", hG[:, 3:, 3:])
    d1F = np.einsum("ni,ni->n", u1, gF1)
    d2G = np.einsum("ni,ni->n", u2, gG2)
    P1 = (eye - u1[:, :, None] * u1[:, None, :]) / a1[:, None, None]        # [n, m, j] = d_{1j} r1hat_m
    P2 = (eye - u2[:, :, None] * u2[:, None, :]) / a2[:, None, None]
    val = mu * (u1 * F[:, None] - u2 * G[:, None])
    g1 = mu * (P1 * F[:, None, None] + u1[:, :, None] * gF1[:, None, :] - u2[:, :, None] * gG1[:, None, :])
    g2 = mu * (u1[:, :, None] * gF2[:, None, :] - P2 * G[:, None, None] - u2[:, :, None] * gG2[:, None, :])
    lap1 = mu * (u1 * l1F[:, None] + 2 * (gF1 - u1 * d1F[:, None]) / a1[:, None] - 2 * u1 * (F / a1**2)[:, None]
                 - u2 * l1G[:, None])
    lap2 = mu * (u1 * l2F[:, None] - u2 * l2G[:, None] - 2 * (gG2 - u2 * d2G[:, None]) / a2[:, None]
                 + 2 * u2 * (G / a2**2)[:, None])
    return val, np.concatenate([g1, g2], axis=2), lap1, lap2


def vectors_free(state, energy, n=8, chunk=1500, y=None, starts=None):
    """pweak_trial.vectors_weak (its lines copied unchanged, in its order; psi from F and G as cartesian_derivatives
    forms it) plus U'''s vectors and sums. Returns b, bp, gv, gp, sums, weak (as vectors_weak), free (dict of
    N-vectors) and fsums (dict of scalars), all divided by 2 pi^2.
    starts (added in run 48 for rule SP4, sp4_shr_p.py): the first points of the chunks to sum, a subset of
    range(0, number of points, chunk); None (the default, every trial row) takes them all. The sums are additive
    over chunks, so the parts of a row add up to the whole row up to the order of the additions."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    N = len(state.basis)
    b, bp, gv, gp = np.zeros(N), np.zeros(N), np.zeros(N), np.zeros(N)
    sums = {"qf": 0.0, "qfp": 0.0, "qg": 0.0, "q": 0.0, "norm": 0.0, "g": 0.0, "fp": 0.0,
            "up": 0.0, "fp_up": 0.0, "g_up": 0.0}
    weak = {k: np.zeros(N) for k in pk.WEAK_KEYS}
    wsums = {"qqr": 0.0, "qr_up": 0.0, "rr": 0.0, "r_up": 0.0, "upup": 0.0}
    free = {k: np.zeros(N) for k in FREE_KEYS}
    fsums = {k: 0.0 for k in FREE_SUMS}
    if y is None:
        y = np.zeros(N)
    E0, Z = float(energy), so.Z
    lam = Z**2 / 2
    eye = np.eye(3)[None]
    for s in (range(0, r1.size, chunk) if starts is None else starts):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        phis = phi_fields(ev, a1, a2, a)
        psi, grad, hess = psi_from_phi(*phis)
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
        # ---- the weak form (pweak_trial's lines)
        res = -0.5 * (lp1 + lp2) + (V - E0)[:, None] * psi                # R = (H - E) psi
        qres = Q[:, None] * res
        hphi = -0.5 * (l1 + l2) + (V - E0)[:, None, None] * val           # (H - E) Phi_n
        weak["qr"] += np.einsum("n,nNm,nm->N", ww, val, qres)             # <Phi_n|Q R>
        weak["gpw"] += np.einsum("n,nNm,nm->N", ww, hphi, upsi)           # <(H - E) Phi_n|U_p>
        gu1, gu2 = pk.grad_up(u1, u2, a1, a2, grad, hess)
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
        # ---- the derivative-free piece U'' (new in this file)
        Uv, gU, L1U, L2U = upp_fields(u1, u2, a1, a2, *phis[2:])
        gU1, gU2 = gU[:, :, :3], gU[:, :, 3:]
        gPv = -0.5 * (L1U + L2U) + (V - E0)[:, None] * Uv                 # g_P = (H - E) U'' at the points
        free["gP_lap"] += np.einsum("n,nNm,nm->N", ww, hphi, Uv)          # <(H - E) Phi_n|U''>
        free["gP_pt"] += np.einsum("n,nNm,nm->N", ww, val, gPv)           # <Phi_n|(H - E) U''>
        free["gP_kin"] += (0.5 * np.einsum("n,nNmj,nmj->N", ww, g1, gU1) + 0.5 * np.einsum("n,nNmj,nmj->N", ww, g2, gU2)
                           + np.einsum("n,nNm,nm->N", ww * (V - E0), val, Uv))
        fsums["U"] += np.einsum("n,nm,nm->", ww, psi, Uv)
        fsums["fpU"] += np.einsum("n,nm,nm->", ww, ppsi, Uv)
        l12 = np.einsum("n,nm,nm->", ww, L1U, lp2)
        l21 = np.einsum("n,nm,nm->", ww, L2U, lp1)
        fsums["Uf"] += (np.einsum("n,nm,nm->", ww, Uv, hpsi) + 0.125 * l12 + 0.125 * l21
                        - np.einsum("n,nmi,nij,nmj->", ww, gU1, K, gp2))
        fsums["Uf_l12"] += l12
        fsums["Uf_l21"] += l21
        fsums["L1Upsi"] += np.einsum("n,nm,nm->", ww, L1U, psi)          # <lap1 U''|psi>
        fsums["gU1gp1"] += np.einsum("n,nmj,nmj->", ww, gU1, gp1)         # <grad1 U''.grad1 psi>
        fsums["gQU"] += np.einsum("n,nm,nm->", ww, gpsi + qres, Uv)       # <g_Q|U''>, weak g_Q
        fsums["gPq"] += np.einsum("n,nm,nm->", ww, gPv, qpsi)             # <g_P|Q psi>
        fsums["gPU"] += np.einsum("n,nm,nm->", ww, gPv, Uv)               # <g_P|U''>
        fsums["gPpsi"] += np.einsum("n,nm,nm->", ww, gPv, psi)            # <g_P|psi> at the points
        fsums["UR"] += np.einsum("n,nm,nm->", ww, Uv, res)                # <U''|R>
        fsums["UkU"] += (0.5 * np.einsum("n,nmj,nmj->", ww, gU, gU)
                         + np.einsum("n,nm,nm->", ww * (V - E0), Uv, Uv))  # <U''|(H - E)|U''>, kinetic form
        fsums["UU"] += np.einsum("n,nm,nm->", ww, Uv, Uv)
    scale = 1 / (2 * math.pi**2)
    sums = {k: v * scale for k, v in sums.items()}
    sums.update({k: v * scale for k, v in wsums.items()})
    return (b * scale, bp * scale, gv * scale, gp * scale, sums, {k: v * scale for k, v in weak.items()},
            {k: v * scale for k, v in free.items()}, {k: v * scale for k, v in fsums.items()})


def scalars_free(a, k, c, sc):
    """-<f'|P u> - <P u'|f> + <g'|P u> for u = Q psi + a U'', u' = c Q psi + k U'' (each term already with P and /s)."""
    return (-sc["qfp"] - a * sc["Ufp"] - c * sc["qf"] - k * sc["Uf"] + c * sc["qg_w"] + c * a * sc["gQ_U"]
            + k * sc["gP_Q"] + k * a * sc["gP_U"])


VARIANTS = {"Q_only": (0, 0), "ket": (1, 0), "bra": (0, 1), "both": (1, 1)}   # (a, k / KAPPA)


def trial_row(omega, n=8, chunk=1500, prec=512, vectors=None, noise_draws=1, noise_eps=None, noise_ld=False):
    """One row. vectors and noise_draws were added in run 48 for rule SP4 (sp4_shr_p.py); their defaults give every
    trial row unchanged. vectors: vectors_free's eight outputs, already summed over the parts of a split row (then
    no quadrature runs here). noise_draws > 1: that many draws of the noise term of the "both" form, the first being
    the trial's own draw and the others the next numbers of the same generator, in extra columns after the trial's,
    recorded as noise_changes_both (with <H_R> and <H_R'>).
    noise_eps (added in run 52 for rule SP6, sp6_shr_p_ld.py): the relative size of every noise column; None (the
    default) is NOISE_EPS, so every earlier row is unchanged.
    noise_ld (added in run 52 for rule SP7): form each noise factor 1 + eps x (standard normal) in long double, as
    rule SH2 does; in double (False, the default) a factor at eps = 1e-16 rounds to 1 or 1 +- 1.1e-16 or 1 + 2.2e-16."""
    eps = NOISE_EPS if noise_eps is None else noise_eps
    if noise_ld:
        factor = lambda r: 1 + np.longdouble(eps) * r.astype(np.longdouble)      # noqa: E731
    else:
        factor = lambda r: 1 + eps * r                                             # noqa: E731
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    N = len(st.basis)
    y = np.random.default_rng(Y_SEED).standard_normal(N)
    if vectors is None:
        vectors = vectors_free(st, st.energy.mid(), n=n, chunk=chunk, y=y)
    b, bp, gv, gp, sums, weak, free, fsums = vectors
    t_q = time.time()
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    c = sp1.QPRIME_OVER_Q
    # ---- pweak_trial.trial_row's columns and forms (its lines, in its order)
    gvw = gv + weak["qr"]
    A = b - gv                      # SP1's ket side
    Ap = b - gv - gp                # SP3's ket side
    Bq = bp - c * gv                # SP1's and SP3's bra side
    Aw = b - gvw - weak["gpw"]      # the weak form's ket side
    Bqw = bp - c * gvw              # the weak form's bra side
    Ay = b - weak["gy"]             # check D: the ket side transformed with u_y only
    Sf, Hf = pk.to_float(S), pk.to_float(H)
    E0 = float(st.energy.mid())
    exact_gy = Hf @ y - E0 * (Sf @ y)
    Ay_exact = b - exact_gy
    rng = np.random.default_rng(NOISE_SEED)
    noise = [c_ * factor(rng.standard_normal(N)) for c_ in (Ap, Bq, Aw, Bqw)]
    cols = [A, Bq, b, bp, Ap, Aw, Bqw, Ay] + noise + [Ay_exact]
    # ---- this file's columns (indices 13 to 18)
    gP = free["gP_lap"]
    Aq = b - gvw                    # ket side, weak g_Q only
    Af = b - gvw - gP               # ket side with U''
    Bf = bp - c * gvw - KAPPA * gP  # bra side with U''
    By_exact = bp - KAPPA * exact_gy
    rng2 = np.random.default_rng(NOISE_SEED_FREE)
    noise2 = [c_ * factor(rng2.standard_normal(N)) for c_ in (Af, Bf)]
    cols += [Aq, Af, Bf, By_exact] + noise2
    for _ in range(noise_draws - 1):                # rule SP4's extra draws (columns 19, 20, ...); none by default
        cols += [c_ * factor(rng2.standard_normal(N)) for c_ in (Af, Bf)]
    G, means, ortho = sh.gram(S, H, st.x, st.energy, cols, prec=prec)
    hr, hrp = means[2], means[3]
    qbar = sums["q"] / s
    upbar = sums["up"] / s
    qf = sums["qf"] / s - qbar * hr                 # <u_Q|P f>
    qfp = sums["qfp"] / s - qbar * hrp              # <f'|P u_Q>
    p_fp = sums["fp_up"] / s - hrp * upbar          # <f'|P u_p>
    psi_g = float(x @ gv) / s
    qg = sums["qg"] / s - qbar * psi_g
    scal_sp1 = -c * qf - qfp + c * qg
    t_sp1 = 0.5 * (G[1][0] + G[0][1]) + scal_sp1
    p_g = sums["g_up"] / s - psi_g * upbar
    scal_p = scal_sp1 - p_fp + c * p_g
    t_p = 0.5 * (G[1][4] + G[4][1]) + scal_p
    psi_gw = float(x @ gvw) / s
    qg_w = (sums["qg"] + sums["qqr"]) / s - qbar * psi_gw
    p_g_w = (sums["g_up"] + sums["qr_up"]) / s - psi_gw * upbar
    scal_w = -c * qf - qfp + c * qg_w - p_fp + c * p_g_w
    t_w = 0.5 * (G[6][5] + G[5][6]) + scal_w
    t_plain = 0.5 * (G[3][2] + G[2][3])
    # ---- this file's forms
    Ubar = fsums["U"] / s
    psi_gP = float(x @ gP) / s                       # <(H - E) psi|U''>/s = <R|U''>/s
    sc = {"qf": qf, "qfp": qfp, "qg_w": qg_w,
          "Ufp": fsums["fpU"] / s - Ubar * hrp,      # <f'|P U''>
          "Uf": fsums["Uf"] / s - Ubar * hr,         # <P U''|f>
          "gQ_U": fsums["gQU"] / s - psi_gw * Ubar,  # <g_Q|P U''>
          "gP_Q": fsums["gPq"] / s - psi_gP * qbar,  # <g_P|P u_Q>
          "gP_U": fsums["gPU"] / s - psi_gP * Ubar}  # <g_P|P U''>
    iA = {0: 13, 1: 14}
    iB = {0: 6, 1: 15}
    forms = {}
    for name, (a_, kk) in VARIANTS.items():
        sm = 0.5 * (G[iB[kk]][iA[a_]] + G[iA[a_]][iB[kk]])
        forms[name] = {"value": sm + scalars_free(a_, kk * KAPPA, c, sc), "smooth": sm,
                       "scalar": scalars_free(a_, kk * KAPPA, c, sc), "asymmetry": G[iB[kk]][iA[a_]] - G[iA[a_]][iB[kk]]}
    sm_noise = 0.5 * (G[18][17] + G[17][18])
    noise_change_both = sm_noise - forms["both"]["smooth"]
    # check D2: u = u_y on the ket side and k u_y on the bra side, with the exact (H - E S) y
    xSy = float(x @ (Sf @ y))
    sc_y = {"qf": 0.0, "qfp": 0.0, "qg_w": 0.0,
            "Ufp": float(bp @ y) / s - hrp * xSy / s, "Uf": float(b @ y) / s - hr * xSy / s,
            "gQ_U": 0.0, "gP_Q": 0.0,
            "gP_U": float(exact_gy @ y) / s - (float(x @ exact_gy) / s) * (xSy / s)}
    t_y2 = 0.5 * (G[16][12] + G[12][16]) + scalars_free(1, KAPPA, c, sc_y)
    d2_scale = max(abs(KAPPA * sc_y["Uf"]), abs(sc_y["Ufp"]), abs(KAPPA * sc_y["gP_U"]))
    # checks C3, C4
    dev_c3 = float(np.max(np.abs(free["gP_lap"] - free["gP_pt"])) / np.max(np.abs(free["gP_pt"])))
    dev_c3k = float(np.max(np.abs(free["gP_lap"] - free["gP_kin"])) / np.max(np.abs(free["gP_lap"])))
    c4_q = (fsums["gPq"] - fsums["gQU"]) / max(abs(fsums["gPq"]), abs(fsums["gQU"]))
    c4_u = (fsums["gPU"] - fsums["UkU"]) / max(abs(fsums["gPU"]), abs(fsums["UkU"]))
    c4_l = (fsums["L1Upsi"] + fsums["gU1gp1"]) / max(abs(fsums["L1Upsi"]), abs(fsums["gU1gp1"]))
    sym_l = fsums["Uf_l12"] - fsums["Uf_l21"]       # zero by the point set's 1 <-> 2 symmetry (recorded, not a check)
    ref = committed_weak(omega, n, chunk)
    out = {"state": "2^3P", "omega": omega, "N": N, "E": st.energy.str(22, radius=False), "quadrature_n": n,
           "chunk": chunk, "rule": "log", "kappa": KAPPA, "mu": MU_P,
           "S_HR_free_both": f"{forms['both']['value']:.12f}", "S_HR_free_ket": f"{forms['ket']['value']:.12f}",
           "S_HR_free_bra": f"{forms['bra']['value']:.12f}", "S_HR_Q_only_weak": f"{forms['Q_only']['value']:.12f}",
           "S_HR_weak": f"{t_w:.12f}", "S_HR_pwave": f"{t_p:.12f}", "S_HR_SP1_form": f"{t_sp1:.12f}",
           "S_HR_plain": f"{t_plain:.12f}",
           "forms": {k_: {kk_: float(vv) for kk_, vv in v.items()} for k_, v in forms.items()},
           "noise_change_both": noise_change_both, "noise_eps": eps,
           "psi_gp": float(x @ gp) / s, "psi_gP": psi_gP, "gP_psi_points": fsums["gPpsi"] / s, "U_R": fsums["UR"] / s,
           "U_norm2": fsums["UU"] / s, "U_mean": Ubar, "scalars": sc,
           "checkC3_rel": dev_c3, "checkC3_kin_rel": dev_c3k, "checkC4_gPq_rel": c4_q, "checkC4_gPU_rel": c4_u,
           "checkC4_lap_rel": c4_l, "lap12_minus_lap21": sym_l, "checkD2_dev": t_y2 - t_plain, "checkD2_scale": d2_scale,
           "norm_ratio": sums["norm"] / s, "ortho_check": ortho,
           "committed_weak_row": ({k_: ref[k_] for k_ in ("S_HR_weak", "S_HR_pwave", "S_HR_SP1_form")} if ref else None),
           "checkE2_dev": ({k_: float(v) - float(ref[k_]) for k_, v in (("S_HR_weak", t_w), ("S_HR_pwave", t_p),
                                                                         ("S_HR_SP1_form", t_sp1))} if ref else None),
           "seconds_quadrature": round(t_q - t0), "seconds": round(time.time() - t0),
           "label": "TRIAL (exploratory, not a rule): S_HR of 2^3P with a derivative-free p-wave piece U'' on both sides"}
    if noise_ld:
        out["noise_ld"] = True
    if noise_draws > 1:
        out["noise_changes_both"] = [0.5 * (G[18 + 2 * d][17 + 2 * d] + G[17 + 2 * d][18 + 2 * d]) - forms["both"]["smooth"]
                                     for d in range(noise_draws)]
        out["H_R"], out["H_R_prime"] = hr, hrp
    return out


def committed_weak(omega, n, chunk):
    """Run 46's committed trial row at (Omega, order, chunk), from pweak_trial_rows/ or its order_check/, if any."""
    for d in (WEAK_ROWS, WEAK_ROWS / "order_check"):
        f = d / f"omega{omega}_n{n}_chunk{chunk}.json"
        if f.exists():
            return json.loads(f.read_text())
    return None


SUMMARY_FORMS = ("S_HR_free_both", "S_HR_free_ket", "S_HR_free_bra", "S_HR_Q_only_weak", "S_HR_weak", "S_HR_pwave",
                 "S_HR_SP1_form")


def summarize(rows_dir=FREE_ROWS):
    """The trial rows side by side (summary.json, summary_output.txt): each form's value and its steps with Omega,
    and each step over the step of SP3's <psi|g_p> (a reading of NOTES 13e's K, not a result)."""
    files = list(pathlib.Path(rows_dir).glob("omega*_n*_chunk*.json"))
    files += list((pathlib.Path(rows_dir) / "order_check").glob("omega*_n*_chunk*.json"))
    rows = sorted((json.loads(f.read_text()) for f in files), key=lambda r: (r["omega"], r["quadrature_n"]))
    keys = ("omega", "N", "quadrature_n") + SUMMARY_FORMS + (
        "psi_gp", "psi_gP", "noise_change_both", "checkC3_rel", "checkC3_kin_rel", "checkC4_gPq_rel",
        "checkC4_gPU_rel", "checkC4_lap_rel", "checkD2_dev", "checkD2_scale", "checkE2_dev", "seconds")
    out = {"label": "TRIAL (exploratory, not a rule): S_HR of 2^3P, a derivative-free p-wave piece U'' on both sides",
           "rows": [{k: r[k] for k in keys} for r in rows]}
    short = {"S_HR_free_both": "both", "S_HR_free_ket": "ket", "S_HR_free_bra": "bra", "S_HR_Q_only_weak": "Q only",
             "S_HR_weak": "weak (run 46)", "S_HR_pwave": "SP3's", "S_HR_SP1_form": "SP1's"}
    lines = [out["label"], "", "Values (order 8 unless marked):",
             "Omega  N    order  " + "  ".join(f"{short[k]:<17s}" for k in SUMMARY_FORMS)]
    for r in rows:
        lines.append(f"{r['omega']:<6d} {r['N']:<4d} {r['quadrature_n']:<6d} "
                     + "  ".join(f"{float(r[k]):<17.9f}" for k in SUMMARY_FORMS))
    lines += ["", "Checks: C3 (Laplacians vs points, vs kinetic), C4 (Hermiticity: <g_P|Q psi>, <g_P|U''>, lap1 by parts),"
              " D2 (dev, scale), E2 (max |dev| of the three earlier forms against run 46's rows)"]
    for r in rows:
        e2 = max(abs(v) for v in r["checkE2_dev"].values()) if r["checkE2_dev"] else None
        lines.append(f"  Omega {r['omega']} order {r['quadrature_n']}: C3 {r['checkC3_rel']:.1e} {r['checkC3_kin_rel']:.1e};"
                     f" C4 {r['checkC4_gPq_rel']:+.1e} {r['checkC4_gPU_rel']:+.1e} {r['checkC4_lap_rel']:+.1e};"
                     f" D2 {r['checkD2_dev']:+.1e} (scale {r['checkD2_scale']:.1e});"
                     f" E2 {('%.1e' % e2) if e2 is not None else 'no row'}; noise(both) {r['noise_change_both']:+.1e};"
                     f" {r['seconds']} s")
    o8 = [r for r in rows if r["quadrature_n"] == 8 and r["omega"] >= 3]
    steps = []
    for r0, r1 in zip(o8, o8[1:]):
        st = {"from": r0["omega"], "to": r1["omega"]}
        dx = r1["psi_gp"] - r0["psi_gp"]
        for k in SUMMARY_FORMS:
            st[k] = float(r1[k]) - float(r0[k])
            st["K_" + k] = st[k] / dx
        steps.append(st)
    out["steps_order8"] = steps
    lines += ["", "Steps at order 8, each form (same column order), and each step over the step of SP3's <psi|g_p>",
              "(a reading of NOTES 13e's K, not a result):"]
    for st in steps:
        lines.append(f"  {st['from']} -> {st['to']}: " + "  ".join(f"{st[k]:+.2e}" for k in SUMMARY_FORMS))
        lines.append("           K: " + "  ".join(f"{st['K_' + k]:+9.1f}" for k in SUMMARY_FORMS))
    pairs = (("S_HR_free_both", "S_HR_free_ket"), ("S_HR_free_both", "S_HR_weak"), ("S_HR_free_bra", "S_HR_Q_only_weak"),
             ("S_HR_free_ket", "S_HR_Q_only_weak"), ("S_HR_Q_only_weak", "S_HR_SP1_form"))
    diffs = [{"omega": r["omega"], "quadrature_n": r["quadrature_n"],
              **{f"{p}-{q}": float(r[p]) - float(r[q]) for p, q in pairs}} for r in rows]
    out["differences"] = diffs
    lines += ["", "Differences between forms in the same row (" + ", ".join(f"{short[p]} - {short[q]}" for p, q in pairs) + "):"]
    for dd in diffs:
        lines.append(f"  Omega {dd['omega']} order {dd['quadrature_n']}: "
                     + "  ".join(f"{dd[f'{p}-{q}']:+.3e}" for p, q in pairs))
    o2 = sorted((r for r in rows if r["omega"] == 2), key=lambda r: r["quadrature_n"])
    if len(o2) > 1:
        lines += ["", "Order steps at Omega = 2 (each form, same column order as the values):"]
        for r0, r1 in zip(o2, o2[1:]):
            lines.append(f"  order {r0['quadrature_n']} -> {r1['quadrature_n']}: "
                         + "  ".join(f"{float(r1[k]) - float(r0[k]):+.2e}" for k in SUMMARY_FORMS))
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
