#!/usr/bin/env python3
"""Task W5, run 52: S_HR of helium 2^3P by rule SP6: rule SP5's row at the value's basis with the basis-function sums
in long double, which measures the rounding that SP5's noise term only models (estimates).

    OMP_NUM_THREADS=1 python helium/w5/sp6_shr_p_ld.py part --part 0 --of 4   # one part of the row (10, 8, 1500)
    python helium/w5/sp6_shr_p_ld.py combine                                  # the row from its parts
    python helium/w5/sp6_shr_p_ld.py value                                    # rule SP6 on the row

Why (NOTES 60e, 60i item 2). Since rule S13 the per-term table compares rule SQ1's S_HR(2^3P) = 190.798614871
(u 2.72e-4) with PYP21 Table 3's 190.798218(3): d = +3.97e-4, U = 2.75e-4, "in between", which section 2 of the
preregistration says to refine. 86 % of that u is SP5's noise term (2.34e-4): the largest change of the "both" value
when every component of both right-hand sides at (Omega, order, chunk) = (10, 8, 1500) is multiplied by
1 + 1e-13 x (standard normal). That is a model of how the double-precision rounding of the basis-function sums is
amplified by the nearly dependent directions of the Omega = 10 basis, not a measurement (NOTES 35b, 59i). This rule
measures it: the same row with every sum that depends on the basis function in long double (64-bit mantissa on
x86-64, eps 1.1e-19 against 2.2e-16), as R3 (run 8) and rule SH2 did for 2^3S.

The code (`vectors_free_ld`): pfree_trial.vectors_free's lines for everything that depends on the point only (psi and
its derivatives, U'', the other fields, the weights, the unit vectors and the Cartesian factors r1_m, r2_m), in
double precision and unchanged; and the 13 basis vectors (b, bp, gv, gp, the six weak and the three free vectors) in
long double. Each basis vector is written as point coefficients of the basis function's value, Laplacians and
gradients; the Cartesian and gradient indices are contracted with those coefficients first (in double: functions of
the point only, the same for every basis function, so their rounding is not amplified), which leaves six
long-double factors per primitive and orientation, phi (1, l1, l2, d1, d2, d12), with second_order's formulas
(`contract_coefficients`, `primitive_factors`). Before this rule was written, the 13 vectors were compared with
vectors_free's on chunks of the Omega = 2 and Omega = 8 rows (first, middle and last chunks; not a production row):
every vector agrees to 4e-16 to 4e-15 of its largest entry (double rounding), and every scalar sum is identical.
An end-to-end dry run at Omega = 2 with quadrature order 2 (four parts, then `combine`) gives every form of the
double trial row at the same settings to 1.4e-13, and the stored (hi, lo) pairs give the long doubles back exactly.
The rule's arithmetic was run once on a made-up row (the committed double row with its "both" value moved by 5e-6
and made-up noise changes), and agreed with the same arithmetic by hand; with the value moved by 3e-4, check 3 fails.

RULE SP6 (written and pushed before its row existed; PREREGISTRATION.md section 2, in the form of SP5 and SQ1):
  - Production row, fixed now: (Omega, quadrature order, chunk) = (10, 8, 1500), ea_prime.log_rule, run 47's "both"
    form (pfree_trial.VARIANTS["both"], a = 1, k = 8), N = 572, basis-function sums in long double. It is the sum of
    K = 4 parts over the quadrature's chunks (sp4_shr_p.chunk_starts, as SP4), one process and one thread each; each
    part stores its long-double vectors exactly, as pairs of doubles (hi, lo). `combine` adds the parts in long double
    in the order k = 0, ..., 3 and passes the sums to pfree_trial.trial_row (unchanged except for its new optional
    noise size), which solves the basis again and does the 512-bit solve (sh1_shr.gram, which takes long doubles
    exactly). Nothing else counts as a row of SP6.
  - Value: S = s_LD + SQ1's correction, where s_LD is the "both" value of that row and SQ1's correction is the
    order correction D8 + d10 + d12 = 8.999e-5 that rule SQ1 stored for 2^3P (sq1_value.json), unchanged.
  - u, added linearly:
      twice |s_LD - s_8|, the Omega step, with s_8 the "both" value of SP4's committed double row (8, 8, 1500);
      SQ1's order term for 2^3P as SQ1 stored it (1.63e-6);
      the noise term of the new row: the largest |change| of s_LD in three draws, each component of both right-hand
        sides (pfree_trial's Af and Bf) multiplied by 1 + 1e-16 x (standard normal), seed
        pfree_trial.NOISE_SEED_FREE as SP4 (1e-16 is SH2's size for long-double sums: about a thousand ulps);
      the Omega = 8 rounding allowance: 3 x the largest |noise change| stored in SP4's double rows (8, 8, 1500) and
        (8, 10, 1500) (their model at 1e-13, 1.2e-6), because s_8 enters the Omega step once and those two rows
        enter SQ1's D8;
      half the |asymmetry| of the "both" form at the new row.
  - Checks; if one fails, the rule gives no value:
    (1) the row is made of exactly the parts 0, ..., 3 of 4, which cover each of its chunks once, and every part and
        the row have the same N and the same energy (22 digits);
    (2) the quadrature reproduces the state's exact norm, |<psi|psi>_quadrature / s - 1| <= 1e-6;
    (3) the same pass reproduces SP4's committed double row at (10, 8, 1500): <H_R> and <H_R'> to 1e-9 relative, and
        |s_LD - s_double| at most the largest |noise change| stored in that row (2.34e-4): the double row's noise
        model must cover the rounding measured here;
    (4) check C3 <= 1e-3 and each of the three parts of check C4 <= 1e-5 in absolute value (SP4's);
    (5) check D2 <= 1e-4 x its scale (SP5's) and the solve's orthogonality check <= 1e-10;
    (6) the noise term and the half asymmetry each below 1 % of |value| (SP4's);
    (7) the rounding measured in (3), scaled to long double's epsilon (x 2^-11), is at most the new noise term;
    (8) SQ1's file passes its guards; its 2^3P value rule is SP5 at (10, 8, 1500), its s_v equals the "both" value
        of SP4's committed (10, 8, 1500) row exactly, and its correction equals D8 + d10 + d12 to 1e-15.
  - Also printed (not part of the value): s_LD - s_double, the measured effect of double rounding on SP5's value row;
    the other forms of the new row and their change from the double row; SP6 - SQ1 with both u.
  - What a later rule does with SP6 (fixed now, before the row): a later rule S14 (not yet written) puts SP6's value
    and u in place of SQ1's S_HR(2^3P) if and only if SP6's u is smaller than SQ1's (2.72e-4); and if
    |SP6 - SQ1| > u(SP6) + u(SQ1), S14 adds |SP6 - SQ1| to the u it uses. Otherwise SQ1 stays.
A rule that gives no value is not changed afterwards; a new rule would say what it knew. SQ1, SP5 and S13 stand as
applied; SP6 changes none of them, and nothing here changes a total or the per-term table.

RULE SP7 (written and pushed in run 52 after SP6 had been applied once, and before SP7's row was combined; SP6 is not
changed and stands as applied). Why: SP6's noise term is not the one its text describes. pfree_trial.trial_row forms
each factor 1 + eps x (standard normal) in double precision; at eps = 1e-16 that rounds to 1 for most components and
to 1 - 1.1e-16, 1 + 2.2e-16 or 1 - 2.2e-16 for the others, so SP6's three draws (largest 5.12e-8) are of a quantized
perturbation, not of 1e-16 x (standard normal). Rule SH2 forms the factor in long double. My mistake, found when the
three draws did not scale with SP4's double draws. What SP7 knew: SP6's row and output in full (s_LD =
190.798525836956, the value 190.798615831 with u 4.34e-5, every check passing, the measured rounding +9.6e-7);
nothing of the noise term formed in long double.
  - SP7 is SP6 with one change: the noise factor is formed in long double (trial_row's new noise_ld=True), on SP6's
    committed parts (sp6_rows/parts/), combined again into SP7's row (sp7_rows/). Row, value, u, checks and printed
    lines are SP6's, word for word, with SP7 in place of SP6, and so is what a later rule S14 does with the value.
  - One more check: (9) SP7's row equals SP6's committed row in every form's value and asymmetry, <H_R>, <H_R'>, the
    norm and checks C3, C4 and D2, exactly (only the noise columns differ).

Not blind, and it cannot be. SP5's, SP4's and SQ1's rows and values, the printed value, S13's table (the row is
"in between") and NOTES 60e were known. 60e's arithmetic on committed numbers also says what to expect: if the
measured rounding is small, u falls to about 4e-5, and the row's |d| = 4.0e-4 would be about 9 U, "more than 3U
apart". The rule fixes the row, the arithmetic, the checks and the use rule before the row exists; the value of
the new row is what nobody has seen. Everything here is an **estimate** (quadrature; convergence with the basis).
"""

import argparse
import json
import math
import os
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
import pfree_trial as pf  # noqa: E402
import pweak_trial as pk  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
import sp4_shr_p as sp4  # noqa: E402
from hessian import Evaluator2  # noqa: E402

LD = np.longdouble
TARGETS = (("b", "b"), ("b", "bp"), ("b", "gv"), ("b", "gp")) + tuple(("weak", k) for k in pk.WEAK_KEYS) \
    + tuple(("free", k) for k in pf.FREE_KEYS)
N_FACTORS = 6          # phi times: 1, l1, l2, d1, d2, d12 (l = lap phi / phi, d = d phi / phi; second_order's formulas)


class BasisLD:
    """The primitives r1^a r2^b r12^c exp(-al r1 - be r2) of a basis, with their integer powers and exact rational
    exponents in long double (ea_prime.vectors_regularized_ld's set-up lines)."""

    def __init__(self, basis):
        self.ia = np.array([f.a for f in basis])
        self.ib = np.array([f.b for f in basis])
        self.ic = np.array([f.c for f in basis])
        self.A, self.B, self.C = self.ia.astype(LD), self.ib.astype(LD), self.ic.astype(LD)
        exact = lambda q: LD(int(q.p)) / LD(int(q.q))        # noqa: E731  an exact rational exponent, to long double
        self.al = np.array([exact(f.alpha) for f in basis], dtype=LD)
        self.be = np.array([exact(f.beta) for f in basis], dtype=LD)
        pairs = sorted({(f.alpha, f.beta) for f in basis})
        self.ie = np.array([pairs.index((f.alpha, f.beta)) for f in basis])
        self.pal = np.array([exact(p[0]) for p in pairs], dtype=LD)
        self.pbe = np.array([exact(p[1]) for p in pairs], dtype=LD)
        self.kpow = np.arange(int(max(self.ia.max(), self.ib.max(), self.ic.max())) + 1)


def orientation_factors(P1, P2, P12, EX, ia, ib, ic, ie, A, B, C, al, be, inv1, inv2, inv12, cos1, cos2):
    """For one orientation of the primitives, at the points (rows) and for every primitive (columns), in long double:
    phi times (1, l1, l2, d1, d2, d12), where d1 = (d phi/d r1)/phi = A/r1 - al, d2 = B/r2 - be, d12 = C/r12 and
    l1, l2 = (lap1 phi)/phi, (lap2 phi)/phi: second_order._primitive_derivs' formulas, in its order of terms."""
    phi = P1[:, ia] * P2[:, ib]
    phi *= P12[:, ic]
    phi *= EX[:, ie]
    d1 = A * inv1 - al
    d2 = B * inv2 - be
    d12 = C * inv12
    common = (d12 * d12 - C * (inv12 * inv12)) + 2 * d12 * inv12
    l1 = (d1 * d1 - A * (inv1 * inv1)) + 2 * d1 * inv1 + common + 2 * d1 * d12 * cos1
    l2 = (d2 * d2 - B * (inv2 * inv2)) + 2 * d2 * inv2 + common - 2 * d2 * d12 * cos2
    return (phi, phi * l1, phi * l2, phi * d1, phi * d2, phi * d12)


def contract_coefficients(v1, v2, u1, u2, ur, c_val, c_l1, c_l2, c_g1, c_g2):
    """The coefficients of the six factors for the direct and the swapped primitive, for targets
    T_N = sum_p sum_m [val c_val + l1 c_l1 + l2 c_l2 + g1 . c_g1 + g2 . c_g2] of the P-state basis functions
    Phi_N^m = r1_m phi_N(r1, r2, r12) - r2_m phi_N(r2, r1, r12) (second_order.basis_fields):
      val = v1_m P - v2_m Q,  g1[m, i] = delta_mi P + v1_m G1_i - v2_m H1_i,  g2[m, i] = -delta_mi Q + v1_m G2_i - v2_m H2_i,
      l1[m] = v1_m L1 + 2 G1_m - v2_m M1,  l2[m] = v1_m L2 - v2_m M2 - 2 H2_m,
    with G1 = P (d1 u1 + d12 ur), G2 = P (d2 u2 - d12 ur) and the same for Q with the swapped d's. So
      T_N = sum_p [sum_k a_k F_k(P)] - sum_p [sum_k s_k F_k(Q)], F = phi (1, l1, l2, d1, d2, d12),
    a = (v1.c_val + tr c_g1, v1.c_l1, v1.c_l2, 2 u1.c_l1 + u1.X1, u2.X2, 2 ur.c_l1 + ur.X1 - ur.X2),
    s = (v2.c_val + tr c_g2, v2.c_l1, v2.c_l2, u1.Y1, 2 u2.c_l2 + u2.Y2, ur.Y1 - 2 ur.c_l2 - ur.Y2),
    X1_i = sum_m v1_m c_g1[m, i], X2_i = sum_m v1_m c_g2[m, i], Y1_i = sum_m v2_m c_g1[m, i], Y2_i = sum_m v2_m c_g2[m, i].
    Inputs (double; functions of the point only): c_val, c_l1, c_l2 (p, m, T), c_g1, c_g2 (p, m, 3, T).
    Returns a, s (6, p, T), double."""
    dot = lambda v, c: np.einsum("pm,pmt->pt", v, c)          # noqa: E731
    X1 = np.einsum("pm,pmit->pit", v1, c_g1)
    X2 = np.einsum("pm,pmit->pit", v1, c_g2)
    Y1 = np.einsum("pm,pmit->pit", v2, c_g1)
    Y2 = np.einsum("pm,pmit->pit", v2, c_g2)
    tr1 = np.einsum("pmmt->pt", c_g1)
    tr2 = np.einsum("pmmt->pt", c_g2)
    a = np.stack([dot(v1, c_val) + tr1, dot(v1, c_l1), dot(v1, c_l2), 2 * dot(u1, c_l1) + dot(u1, X1), dot(u2, X2),
                  2 * dot(ur, c_l1) + dot(ur, X1) - dot(ur, X2)])
    s = np.stack([dot(v2, c_val) + tr2, dot(v2, c_l1), dot(v2, c_l2), dot(u1, Y1), 2 * dot(u2, c_l2) + dot(u2, Y2),
                  dot(ur, Y1) - 2 * dot(ur, c_l2) - dot(ur, Y2)])
    return a, s


def primitive_factors(bl, a1, a2, a):
    """The six factors F = phi (1, l1, l2, d1, d2, d12) of both orientations at the points, long double (p, N) each:
    Fd for phi_N(r1, r2, r12), Fs for phi_N(r2, r1, r12) (second_order._primitive_derivs with swapped=True: the roles
    of (a, al) and (b, be) exchanged), from the positions as given (doubles, exact in long double)."""
    R1, R2, R12 = a1.astype(LD)[:, None], a2.astype(LD)[:, None], a.astype(LD)[:, None]
    P1, P2, P12 = R1**bl.kpow, R2**bl.kpow, R12**bl.kpow
    inv1, inv2, inv12 = 1 / R1, 1 / R2, 1 / R12
    cos1 = (R1 * R1 + (R12 - R2) * (R12 + R2)) / (2 * R1 * R12)       # r1hat . rhat
    cos2 = (R1 * R1 - R2 * R2 - R12 * R12) / (2 * R2 * R12)           # r2hat . rhat
    geo = (inv1, inv2, inv12, cos1, cos2)
    Fd = orientation_factors(P1, P2, P12, np.exp(-R1 * bl.pal - R2 * bl.pbe), bl.ia, bl.ib, bl.ic, bl.ie,
                             bl.A, bl.B, bl.C, bl.al, bl.be, *geo)
    Fs = orientation_factors(P1, P2, P12, np.exp(-R1 * bl.pbe - R2 * bl.pal), bl.ib, bl.ia, bl.ic, bl.ie,
                             bl.B, bl.A, bl.C, bl.be, bl.al, *geo)
    return Fd, Fs


def apply_coefficients(Fd, Fs, a_coef, s_coef):
    """sum_p [sum_k a_k F_k(P)] - sum_p [sum_k s_k F_k(Q)] for every primitive and target, long double (T, N)."""
    out = np.zeros((a_coef.shape[2], Fd[0].shape[1]), dtype=LD)
    for k in range(N_FACTORS):
        out += a_coef[k].T.astype(LD) @ Fd[k]
        out -= s_coef[k].T.astype(LD) @ Fs[k]
    return out


def vectors_free_ld(state, energy, n=8, chunk=1500, y=None, starts=None):
    """pfree_trial.vectors_free with every sum that depends on the basis function in long double: the vectors b, bp,
    gv, gp, weak[...] and free[...] (long-double arrays). Quantities that depend on the point only (psi, its
    derivatives, U'' and the other fields of the state, the weights, the unit vectors and the Cartesian factors r1_m,
    r2_m) are formed in double precision by vectors_free's own lines, as R3 and SH2 did for 2^3S
    (ea_prime.vectors_regularized_ld): an error in them is the same for every basis function, so it is not amplified
    by the nearly dependent directions of the basis. The scalar sums are vectors_free's, in double, unchanged.
    Returns the eight outputs of vectors_free, divided by 2 pi^2. u_y (check D2's field) is formed in long double
    from the same primitives."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    N = len(state.basis)
    bl = BasisLD(state.basis)
    T = len(TARGETS)
    tsum = np.zeros((T, N), dtype=LD)
    sums = {"qf": 0.0, "qfp": 0.0, "qg": 0.0, "q": 0.0, "norm": 0.0, "g": 0.0, "fp": 0.0,
            "up": 0.0, "fp_up": 0.0, "g_up": 0.0}
    wsums = {"qqr": 0.0, "qr_up": 0.0, "rr": 0.0, "r_up": 0.0, "upup": 0.0}
    fsums = {k: 0.0 for k in pf.FREE_SUMS}
    if y is None:
        y = np.zeros(N)
    yl = np.asarray(y).astype(LD)
    E0, Z = float(energy), so.Z
    lam = Z**2 / 2
    eye = np.eye(3)[None]
    idx = {t: i for i, t in enumerate(TARGETS)}
    for s in (range(0, r1.size, chunk) if starts is None else starts):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        phis = pf.phi_fields(ev, a1, a2, a)
        psi, grad, hess = pf.psi_from_phi(*phis)
        nc = psi.shape[1]
        p = psi.shape[0]
        gp1, gp2 = grad[:, :, :3], grad[:, :, 3:]
        lp1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
        lp2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
        v1, v2, vr = qd.frame(a1, a2, a)
        u1, u2, ur = v1 / a1[:, None], v2 / a2[:, None], vr / a[:, None]
        V = -Z / a1 - Z / a2 + 1 / a
        ww = w[sl] / nc
        d1 = np.einsum("nmi,ni->nm", gp1, u1)                 # r1hat . grad1 psi
        d2 = np.einsum("nmi,ni->nm", gp2, u2)
        hpsi = -0.5 * (E0 - V)[:, None] ** 2 * psi - (Z / 4) * (d1 / a1[:, None] ** 2 + d2 / a2[:, None] ** 2)
        ppsi = -2 * Z * (d1 / a1[:, None] ** 2 + d2 / a2[:, None] ** 2)          # H_R' psi
        K = (eye + ur[:, :, None] * ur[:, None, :]) / (2 * a)[:, None, None]
        gpsi = -(lam / 2) * (1 / a1**2 + 1 / a2**2)[:, None] * psi - lam * (d1 / a1[:, None] + d2 / a2[:, None])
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
        upsi = pf.MU_P * (d1 + d2)                                         # U_p
        gppsi = pf.MU_P * (c1 + c2)                                        # g_p = (H - E) U_p
        sums["up"] += np.einsum("n,nm,nm->", ww, psi, upsi)
        sums["fp_up"] += np.einsum("n,nm,nm->", ww, ppsi, upsi)
        sums["g_up"] += np.einsum("n,nm,nm->", ww, gpsi, upsi)
        # ---- the weak form (pweak_trial's lines)
        res = -0.5 * (lp1 + lp2) + (V - E0)[:, None] * psi                # R = (H - E) psi
        qres = Q[:, None] * res
        gu1, gu2 = pk.grad_up(u1, u2, a1, a2, grad, hess)
        wsums["qqr"] += np.einsum("n,nm,nm->", ww, qpsi, qres)
        wsums["qr_up"] += np.einsum("n,nm,nm->", ww, qres, upsi)
        wsums["rr"] += np.einsum("n,nm,nm->", ww, res, res)
        wsums["r_up"] += np.einsum("n,nm,nm->", ww, res, upsi)
        wsums["upup"] += np.einsum("n,nm,nm->", ww, upsi, upsi)
        # ---- the derivative-free piece U''
        Uv, gU, L1U, L2U = pf.upp_fields(u1, u2, a1, a2, *phis[2:])
        gU1, gU2 = gU[:, :, :3], gU[:, :, 3:]
        gPv = -0.5 * (L1U + L2U) + (V - E0)[:, None] * Uv                 # g_P = (H - E) U'' at the points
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
        # ---- the basis-function sums, in long double. Each target of vectors_free as point coefficients of
        # val, l1, l2, g1 and g2 (vectors_free's einsums; hphi = -(l1 + l2)/2 + (V - E) val):
        c_val = np.zeros((p, nc, T))
        c_l1 = np.zeros((p, nc, T))
        c_l2 = np.zeros((p, nc, T))
        c_g1 = np.zeros((p, nc, 3, T))
        c_g2 = np.zeros((p, nc, 3, T))
        wv = (ww * (V - E0))[:, None]
        W = ww[:, None]

        def hphi_of(t, field):            # <(H - E) Phi_n|field>
            c_l1[:, :, t] += -0.5 * W * field
            c_l2[:, :, t] += -0.5 * W * field
            c_val[:, :, t] += wv * field

        t = idx[("b", "b")]
        c_val[:, :, t] = W * hpsi
        c_l1[:, :, t] = 0.125 * W * lp2
        c_l2[:, :, t] = 0.125 * W * lp1
        c_g1[:, :, :, t] = -ww[:, None, None] * np.einsum("nij,nmj->nmi", K, gp2)
        c_val[:, :, idx[("b", "bp")]] = W * ppsi
        c_val[:, :, idx[("b", "gv")]] = W * gpsi
        c_val[:, :, idx[("b", "gp")]] = W * gppsi
        c_val[:, :, idx[("weak", "qr")]] = W * qres
        hphi_of(idx[("weak", "gpw")], upsi)
        t = idx[("weak", "gpw_kin")]
        c_g1[:, :, :, t] = 0.5 * ww[:, None, None] * gu1
        c_g2[:, :, :, t] = 0.5 * ww[:, None, None] * gu2
        c_val[:, :, t] = wv * upsi
        hphi_of(idx[("weak", "gq_lap")], qpsi)
        c_val[:, :, idx[("weak", "gq_pt")]] = W * (gpsi + qres)
        hphi_of(idx[("free", "gP_lap")], Uv)
        c_val[:, :, idx[("free", "gP_pt")]] = W * gPv
        t = idx[("free", "gP_kin")]
        c_g1[:, :, :, t] = 0.5 * ww[:, None, None] * gU1
        c_g2[:, :, :, t] = 0.5 * ww[:, None, None] * gU2
        c_val[:, :, t] = wv * Uv
        # check D's field u_y = sum_N y_N Phi_N, from the same primitives in long double, then used as a field of the
        # point (vectors_free forms it in double from the basis values: einsum("nNm,N->nm", val, y))
        Fd, Fs = primitive_factors(bl, a1, a2, a)
        uy = v1.astype(LD) * (Fd[0] @ yl)[:, None] - v2.astype(LD) * (Fs[0] @ yl)[:, None]
        hphi_of(idx[("weak", "gy")], uy.astype(float))
        a_coef, s_coef = contract_coefficients(v1, v2, u1, u2, ur, c_val, c_l1, c_l2, c_g1, c_g2)
        tsum += apply_coefficients(Fd, Fs, a_coef, s_coef)
    scale = 1 / (2 * math.pi**2)
    sums = {k: v * scale for k, v in sums.items()}
    sums.update({k: v * scale for k, v in wsums.items()})
    vec = {tg: tsum[i] * LD(scale) for i, tg in enumerate(TARGETS)}
    return (vec[("b", "b")], vec[("b", "bp")], vec[("b", "gv")], vec[("b", "gp")],
            sums, {k: vec[("weak", k)] for k in pk.WEAK_KEYS}, {k: vec[("free", k)] for k in pf.FREE_KEYS},
            {k: v * scale for k, v in fsums.items()})


# ---------------------------------------------------------------------------------------------------- rule SP6
ROWS_DIR = HERE / "sp6_rows"
PARTS_DIR = ROWS_DIR / "parts"
VALUE_FILE = HERE / "sp6_value.json"
OUTPUT_FILE = HERE / "sp6_value_output.txt"
SP7_ROWS_DIR = HERE / "sp7_rows"                  # rule SP7's row, combined from SP6's parts
VALUE_FILES = {"SP6": (VALUE_FILE, OUTPUT_FILE), "SP7": (HERE / "sp7_value.json", HERE / "sp7_value_output.txt")}
ROWS_DIRS = {"SP6": ROWS_DIR, "SP7": SP7_ROWS_DIR}
NOISE_LD = {"SP6": False, "SP7": True}            # rule SP7's one change (docstring)
SAME_AS_SP6 = ("norm_ratio", "checkC3_rel", "checkC3_kin_rel", "checkC4_gPq_rel", "checkC4_gPU_rel", "checkC4_lap_rel",
               "checkD2_dev", "checkD2_scale", "H_R", "H_R_prime", "E", "N", "S_HR_free_both", "S_HR_weak",
               "S_HR_pwave", "S_HR_SP1_form", "S_HR_plain")
SP4_ROWS = sp4.ROWS_DIR
SQ1_FILE = HERE / "sq1_value.json"
VALUE_ROW = (10, 8, 1500)
OMEGA8_ROWS = ((8, 8, 1500), (8, 10, 1500))
K_PARTS = 4
NOISE_DRAWS = 3
NOISE_EPS_LD = 1e-16
EPS_RATIO = 2.0**-11          # long double's epsilon over double's (2^-63 / 2^-52)
OMEGA8_FACTOR = 3
TOL_NORM, TOL_H, TOL_C3, TOL_C4, TOL_D2, TOL_ORTHO, TOL_SHARE = 1e-6, 1e-9, 1e-3, 1e-5, 1e-4, 1e-10, 1e-2
TOL_SQ1_CORRECTION = 1e-15
VEC_KEYS = ("b", "bp", "gv", "gp")


def split_ld(v):
    """A long-double array as two lists of doubles (hi, lo) with hi + lo == v exactly (64-bit mantissa)."""
    v = np.asarray(v, dtype=LD)
    hi = v.astype(np.float64)
    lo = (v - hi.astype(LD)).astype(np.float64)
    return hi.tolist(), lo.tolist()


def join_ld(hi, lo):
    return np.asarray(hi, dtype=np.float64).astype(LD) + np.asarray(lo, dtype=np.float64).astype(LD)


def part_file(omega, n, chunk, part, of, d=PARTS_DIR):
    return pathlib.Path(d) / f"omega{omega}_n{n}_chunk{chunk}_part{part}of{of}.json"


def row_file(omega, n, chunk, d=ROWS_DIR):
    return pathlib.Path(d) / f"omega{omega}_n{n}_chunk{chunk}.json"


def run_part(omega=10, n=8, chunk=1500, part=0, of=K_PARTS, prec=512):
    """vectors_free_ld's eight outputs over one part's chunks (sp4.run_part's lines with the long-double vectors)."""
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    N = len(st.basis)
    y = np.random.default_rng(pf.Y_SEED).standard_normal(N)
    n_points = ep.log_rule(n)[0].size
    starts, (lo, hi), C = sp4.chunk_starts(n_points, chunk, part, of)
    t1 = time.time()
    b, bp, gv, gp, sums, weak, free, fsums = vectors_free_ld(st, st.energy.mid(), n=n, chunk=chunk, y=y, starts=starts)
    vec = {"b": b, "bp": bp, "gv": gv, "gp": gp}
    return {"state": "2^3P", "omega": omega, "N": N, "E": st.energy.str(22, radius=False), "quadrature_n": n,
            "chunk": chunk, "part": part, "of": of, "chunk_range": [lo, hi], "n_chunks": C, "n_points": n_points,
            "threads": os.environ.get("OMP_NUM_THREADS"), "arithmetic": "longdouble",
            "longdouble_mantissa_bits": int(np.finfo(LD).nmant) + 1,
            "vectors": {k: split_ld(v) for k, v in vec.items()},
            "sums": sums, "weak": {k: split_ld(v) for k, v in weak.items()},
            "free": {k: split_ld(v) for k, v in free.items()}, "fsums": fsums,
            "seconds_matrices": round(t1 - t0), "seconds": round(time.time() - t0),
            "label": "rule SP6's part of a row (sp6_shr_p_ld.py): vectors_free_ld over this part's chunks; each "
                     "long-double vector as [hi, lo] with hi + lo exact"}


def add_parts(parts):
    """vectors_free_ld's eight outputs summed over the parts in the order given, the vectors in long double."""
    p0 = parts[0]
    vec = {k: join_ld(*p0["vectors"][k]) for k in VEC_KEYS}
    sums = dict(p0["sums"])
    weak = {k: join_ld(*v) for k, v in p0["weak"].items()}
    free = {k: join_ld(*v) for k, v in p0["free"].items()}
    fsums = dict(p0["fsums"])
    for p in parts[1:]:
        for k in VEC_KEYS:
            vec[k] = vec[k] + join_ld(*p["vectors"][k])
        for k in sums:
            sums[k] = sums[k] + p["sums"][k]
        for k in weak:
            weak[k] = weak[k] + join_ld(*p["weak"][k])
        for k in free:
            free[k] = free[k] + join_ld(*p["free"][k])
        for k in fsums:
            fsums[k] = fsums[k] + p["fsums"][k]
    return vec["b"], vec["bp"], vec["gv"], vec["gp"], sums, weak, free, fsums


def combine(omega=10, n=8, chunk=1500, of=K_PARTS, parts_dir=PARTS_DIR, prec=512, noise_ld=False):
    parts = [json.loads(part_file(omega, n, chunk, k, of, parts_dir).read_text()) for k in range(of)]
    ok, msg = sp4.parts_check(parts, of)
    if not ok:
        raise SystemExit("combine: " + msg)
    if any(p.get("arithmetic") != "longdouble" for p in parts):
        raise SystemExit("combine: a part is not in long double")
    row = pf.trial_row(omega, n=n, chunk=chunk, prec=prec, vectors=add_parts(parts), noise_draws=NOISE_DRAWS,
                       noise_eps=NOISE_EPS_LD, **({"noise_ld": True} if noise_ld else {}))
    row["label"] = ("rule SP6's row (sp6_shr_p_ld.py): S_HR of 2^3P in run 47's forms, basis-function sums in long "
                    "double, from " + str(of) + " parts over the quadrature points")
    row["arithmetic"] = "longdouble"
    row["sp6_parts"] = {"of": of, "check": msg, "E_parts": parts[0]["E"], "N_parts": parts[0]["N"],
                        "threads": [p["threads"] for p in parts], "seconds_parts": [p["seconds"] for p in parts]}
    return row


def load_json(f):
    f = pathlib.Path(f)
    return json.loads(f.read_text()) if f.exists() else None


def same_as_sp6(row, sp6_row):
    """Check (9) of rule SP7: its row equals SP6's committed row except in the noise columns."""
    if sp6_row is None:
        return False
    if any(row.get(k) != sp6_row.get(k) for k in SAME_AS_SP6):
        return False
    return all(row["forms"][f][k] == sp6_row["forms"][f][k] for f in FORMS for k in ("value", "asymmetry"))


def apply_rule(row, sp4_rows, sq1, rule="SP6", sp6_row=None):
    """Rule SP6 (or SP7) on its row, SP4's committed double rows ({(Omega, n, chunk): row}) and SQ1's file (and for
    SP7, SP6's committed row). Returns a dict with the checks, and the value and u if every check passes."""
    checks, notes = {}, []
    if row is None:
        return {"value": None, "checks": {"row_present": False}, "notes": ["missing row %s" % (VALUE_ROW,)]}
    need = (VALUE_ROW,) + OMEGA8_ROWS
    if any(sp4_rows.get(k) is None for k in need) or sq1 is None:
        return {"value": None, "checks": {"inputs_present": False}, "notes": ["missing SP4 rows or SQ1's file"]}
    dbl = sp4_rows[VALUE_ROW]
    s_ld = row["forms"]["both"]["value"]
    s_dbl = dbl["forms"]["both"]["value"]
    s_8 = sp4_rows[OMEGA8_ROWS[0]]["forms"]["both"]["value"]
    # (1) parts
    pp = row.get("sp6_parts", {})
    checks["1_parts"] = (pp.get("of") == K_PARTS and pp.get("check", "").startswith("parts 0..")
                         and pp.get("E_parts") == row["E"] and pp.get("N_parts") == row["N"]
                         and row.get("arithmetic") == "longdouble"
                         and (row["omega"], row["quadrature_n"], row["chunk"]) == VALUE_ROW
                         and row["N"] == dbl["N"] and row["E"] == dbl["E"])
    # (2) norm
    checks["2_norm"] = abs(row["norm_ratio"] - 1) <= TOL_NORM
    # (3) SP4's double row reproduced, within its own noise model
    dbl_noise = max(abs(x) for x in dbl["noise_changes_both"])
    rounding = s_ld - s_dbl
    c3 = abs(rounding) <= dbl_noise
    notes.append("check 3: s_LD - s_double at %s = %+.3e (at most %.2e, the double row's noise term)"
                 % (VALUE_ROW, rounding, dbl_noise))
    for k in ("H_R", "H_R_prime"):
        rel = (float(row[k]) - float(dbl[k])) / abs(float(dbl[k]))
        notes.append("check 3: <%s> relative %+.2e (at most %.0e)" % (k, rel, TOL_H))
        c3 = c3 and abs(rel) <= TOL_H
    checks["3_double_row_reproduced"] = bool(c3)
    # (4) C3 and C4
    checks["4_c3_c4"] = (row["checkC3_rel"] <= TOL_C3 and abs(row["checkC4_gPq_rel"]) <= TOL_C4
                         and abs(row["checkC4_gPU_rel"]) <= TOL_C4 and abs(row["checkC4_lap_rel"]) <= TOL_C4)
    # (5) D2 and orthogonality
    checks["5_d2_ortho"] = (abs(row["checkD2_dev"]) <= TOL_D2 * row["checkD2_scale"] and row["ortho_check"] <= TOL_ORTHO)
    noise = max(abs(x) for x in row["noise_changes_both"])
    half_asym = 0.5 * abs(row["forms"]["both"]["asymmetry"])
    # (8) SQ1's file
    q = sq1.get("states", {}).get("2^3P", {})
    stp = q.get("steps", {})
    corr = q.get("correction")
    c8 = (sq1.get("rule") == "SQ1" and sq1.get("all_guards_pass") is True and q.get("value_rule") == "SP5"
          and q.get("value_row") == str(VALUE_ROW) and q.get("s_v") == s_dbl and corr is not None
          and all(k in stp for k in ("D8", "d10", "d12"))
          and abs(corr - (stp["D8"] + stp["d10"] + stp["d12"])) <= TOL_SQ1_CORRECTION
          and "order_term" in q.get("u_parts", {}))
    checks["8_sq1"] = bool(c8)
    if rule == "SP7":
        checks["9_same_as_sp6"] = bool(row.get("noise_ld") is True and same_as_sp6(row, sp6_row))
    if not c8:
        return {"value": None, "checks": checks, "notes": notes + ["SQ1's file does not pass guard 8"]}
    value = s_ld + corr
    omega8 = max(abs(x) for k in OMEGA8_ROWS for x in sp4_rows[k]["noise_changes_both"])
    parts = {"omega_step_x2": 2 * abs(s_ld - s_8), "order_term_sq1": q["u_parts"]["order_term"],
             "noise_ld": noise, "omega8_rounding": OMEGA8_FACTOR * omega8, "half_asymmetry": half_asym}
    # (6) shares
    checks["6_noise_asymmetry"] = noise < TOL_SHARE * abs(value) and half_asym < TOL_SHARE * abs(value)
    # (7) the measured rounding, scaled to long double, within the new noise term
    checks["7_scaled_rounding"] = abs(rounding) * EPS_RATIO <= noise
    notes.append("check 7: |s_LD - s_double| x 2^-11 = %.2e (at most the noise term %.2e)"
                 % (abs(rounding) * EPS_RATIO, noise))
    out = {"checks": checks, "notes": notes, "u_parts": parts, "s_LD": s_ld, "s_double": s_dbl, "s_8": s_8,
           "rounding_measured": rounding, "double_noise_term": dbl_noise, "sq1_correction": corr,
           "sq1_value": q.get("value"), "sq1_u": q.get("u")}
    if all(checks.values()):
        out["value"] = value
        out["u"] = sum(parts.values())
    else:
        out["value"] = None
    return out


FORMS = ("both", "ket", "bra", "Q_only")
OTHER_FORMS = ("S_HR_weak", "S_HR_pwave", "S_HR_SP1_form", "S_HR_plain")


def value(rows_dir=None, sp4_dir=SP4_ROWS, sq1_file=SQ1_FILE, write=True, value_file=None, output_file=None,
          rule="SP6", sp6_rows_dir=ROWS_DIR):
    rows_dir = ROWS_DIRS[rule] if rows_dir is None else rows_dir
    value_file = VALUE_FILES[rule][0] if value_file is None else value_file
    output_file = VALUE_FILES[rule][1] if output_file is None else output_file
    row = load_json(row_file(*VALUE_ROW, d=rows_dir))
    sp4_rows = {k: load_json(sp4.row_file(*k, d=sp4_dir)) for k in (VALUE_ROW,) + OMEGA8_ROWS}
    sq1 = load_json(sq1_file)
    sp6_row = load_json(row_file(*VALUE_ROW, d=sp6_rows_dir)) if rule == "SP7" else None
    res = apply_rule(row, sp4_rows, sq1, rule=rule, sp6_row=sp6_row)
    res["rule"] = rule
    lines = [f"W5 run 52: S_HR of 2^3P by rule {rule} (helium/w5/sp6_shr_p_ld.py): rule SP5's value row with the "
             "basis-function sums in long double; estimates; no printed number here", ""]
    if rule == "SP7":
        lines[0] += "; the noise factor formed in long double"
    if row is None or res["checks"].get("inputs_present") is False:
        lines += res["notes"]
    else:
        dbl = sp4_rows[VALUE_ROW]
        lines.append("forms at (10, 8, 1500): long double (this rule), double (SP4's row), difference")
        for f in FORMS:
            a_, b_ = row["forms"][f]["value"], dbl["forms"][f]["value"]
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        for f in OTHER_FORMS:
            a_, b_ = float(row[f]), float(dbl[f])
            lines.append(f"  {f:<14s} {a_:.12f}  {b_:.12f}  {a_ - b_:+.3e}")
        lines += ["", f"checks of the row: norm - 1 {row['norm_ratio'] - 1:+.1e}, C3 {row['checkC3_rel']:.1e}, C4 "
                  f"{row['checkC4_gPq_rel']:+.1e} {row['checkC4_gPU_rel']:+.1e} {row['checkC4_lap_rel']:+.1e}, D2 "
                  f"{row['checkD2_dev'] / row['checkD2_scale']:+.1e} of its scale, ortho {row['ortho_check']:.1e}",
                  ("noise changes (both, at 1e-16, the factor in long double): [" if rule == "SP7" else
                   "noise changes (both, at 1e-16): [") + ", ".join(f"{x:+.2e}" for x in row["noise_changes_both"])
                  + f"]; parts {row['sp6_parts']['seconds_parts']} s", ""]
        lines += res["notes"] + [""]
        lines.append("checks: " + ", ".join(f"{k} {'pass' if ok else 'FAIL'}" for k, ok in res["checks"].items()))
        lines.append("")
        if res["value"] is None:
            lines.append(f"S_HR(2^3P): no value (a check failed; rule {rule} gives no value and is not changed)")
        else:
            lines.append(f"S_HR(2^3P) = {res['value']:.9f}, u = {res['u']:.2e} (rule {rule}; estimate)")
            lines.append(f"  = s_LD {res['s_LD']:.12f} + SQ1's correction {res['sq1_correction']:+.6e}")
            lines.append("  u parts: " + ", ".join(f"{k} {v_:.2e}" for k, v_ in res["u_parts"].items()))
            d = res["value"] - res["sq1_value"]
            res["minus_sq1"] = d
            lines.append(f"  {rule} - SQ1 = {d:+.2e} (u: {rule} {res['u']:.2e}, SQ1 {res['sq1_u']:.2e}; sum "
                         f"{res['u'] + res['sq1_u']:.2e})")
    if write:
        pathlib.Path(value_file).write_text(json.dumps(res, indent=1, default=str) + "\n")
        pathlib.Path(output_file).write_text("\n".join(lines) + "\n")
    return res, lines


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("what", choices=("part", "combine", "value"))
    ap.add_argument("--part", type=int)
    ap.add_argument("--of", type=int, default=K_PARTS)
    ap.add_argument("--outdir", help="rows folder (default sp6_rows/); parts go to its parts/ subfolder")
    ap.add_argument("--rule", choices=("SP6", "SP7"), default="SP6",
                    help="combine and value: SP7 combines SP6's parts with the noise factor in long double")
    a = ap.parse_args()
    omega, n, chunk = VALUE_ROW
    rows_dir = ROWS_DIR if a.outdir is None else pathlib.Path(a.outdir)
    parts_dir = rows_dir / "parts"
    if a.what == "value":
        print("\n".join(value(rows_dir=None if a.outdir is None else rows_dir, rule=a.rule)[1]))
        return
    if a.rule == "SP7" and a.what == "combine":
        out = row_file(omega, n, chunk, SP7_ROWS_DIR if a.outdir is None else rows_dir)
        out.parent.mkdir(parents=True, exist_ok=True)
        row = combine(omega, n, chunk, a.of, parts_dir=PARTS_DIR, noise_ld=True)
        row["label"] += "; rule SP7: the same parts, the noise factor formed in long double"
        out.write_text(json.dumps(row, indent=1) + "\n")
        print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "N", "norm_ratio", "noise_changes_both")}))
        return
    if a.what == "part":
        if a.part is None:
            ap.error("--part is needed")
        out = part_file(omega, n, chunk, a.part, a.of, parts_dir)
        out.parent.mkdir(parents=True, exist_ok=True)
        res = run_part(omega, n, chunk, a.part, a.of)
        out.write_text(json.dumps(res) + "\n")
        print(out, res["seconds"], "s")
        return
    out = row_file(omega, n, chunk, rows_dir)
    out.parent.mkdir(parents=True, exist_ok=True)
    row = combine(omega, n, chunk, a.of, parts_dir=parts_dir)
    out.write_text(json.dumps(row, indent=1) + "\n")
    print(json.dumps({k: row[k] for k in ("omega", "quadrature_n", "N", "norm_ratio", "checkC3_rel", "seconds")}))


if __name__ == "__main__":
    main()
