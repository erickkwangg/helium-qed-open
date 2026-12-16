#!/usr/bin/env python3
"""Task R3 (W2): E'_A = <H'_A (E - H)^-1' H'_A> of helium 2^3S in the S state's own basis.

    python helium/w2/ea_prime.py --omegas 4 6 8 --n 6 --regularized --out FILE.json
    python helium/w2/ea_prime.py --omegas 4 6 --n 10 --out FILE.json          # the plain sum only

H'_A is the regularized Breit operator of P06 (arXiv:physics/0610122v3) eq. (11), PYP21's H_R
(arXiv:2103.01037v2 eq. (13)); its action on psi and the vector b_n = <Phi_n|H'_A psi>/(2 pi^2) are
H5's `helium/checks/h5/second_order.vectors` (double-precision quadrature, order n).

Plain sum. The perturbed function chi = (E - H)^-1' (H'_A - <H'_A>) psi is expanded in the basis
{Phi_n} of psi itself: c solves (E S - H + S x x^T S) c = b - (x^T b / s) S x in arb (the rank-one
term removes the null direction x), and E'_A = c^T b / s with s = x^T S x. Also returned:
<H'_A> = x^T b / s, which must equal E^(4) (the m alpha^4 row; eq_23S.json has it).
  - 2^3S is the lowest state of its symmetry, so E - H is negative on the functions orthogonal to
    psi. For the exact psi the finite-basis value therefore lies ABOVE the exact E'_A and falls
    as the basis grows (Hylleraas' principle for a second-order energy).
  - chi is logarithmic at the nuclei: near r1 = 0, H'_A psi = -(Z^2/4) psi/r1^2 + O(1/r1), and
    lap ln r = 1/r^2, so chi = -(Z^2/2) ln(r1) psi + ... . Powers of r1 times two fixed exponentials
    describe that poorly, and the plain sum converges very slowly (NOTES.md 11b).

Transformed sum (--regularized; run 5, NOTES.md 11c). With Q = (Z^2/2)(ln r1 + ln r2),
g = [H, Q] psi = (H - E) Q psi, f = (H'_A - <H'_A>) psi and ft = f - g:
    E'_A = <ft|G'|ft> - 2 <psi|(Q - <Q>)|f> + <psi|(Q - <Q>)|g> ,
an identity for the exact psi (checked in exact arithmetic on matrices by the tests). ft has no
1/r1^2 term at the nuclei, so its perturbed function has no logarithm there and the second-order
part converges in the ordinary basis; the logarithm sits in two expectation values, which are
quadratures. Everything here is an **estimate**.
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
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
sys.path.insert(0, str(HERE.parents[0] / "checks" / "h5"))
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from rayleigh import build_components  # noqa: E402
from states import solve_state  # noqa: E402


LD = np.longdouble


def to_arb(v):
    """A float or a long double as an arb, exactly (a long double is the sum of two doubles; call
    it with the working precision set, as `second_order_energy` does). arbs pass through."""
    if isinstance(v, flint.arb):
        return v
    hi = float(v)
    lo = float(LD(v) - LD(hi))
    return flint.arb(hi) + flint.arb(lo) if lo else flint.arb(hi)


def second_order_energy(S, H, x, energy, b, prec=512):
    """(<H' G' H'>, <H'>, x^T S c / s) for b_n = <Phi_n|H' psi> (floats or arb), x the eigenvector
    (arb), S and H exact. The third value must be zero: the perturbed function is orthogonal to psi."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        xa = flint.arb_mat([[v] for v in x])
        Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
        Sx = Sa * xa
        s = (xa.transpose() * Sx)[0, 0]
        bm = flint.arb_mat([[to_arb(v)] for v in b])
        xb = (xa.transpose() * bm)[0, 0]
        rhs = bm - Sx * (xb / s)
        c = (Sa * energy - Ha + Sx * Sx.transpose()).solve(rhs)
        ea = (bm.transpose() * c)[0, 0] / s
        ortho = (Sx.transpose() * c)[0, 0] / s
        return ea, xb / s, ortho
    finally:
        flint.ctx.prec = old


LOG_FRACTIONS = (1e-12, 1e-10, 1e-8, 1e-6, 1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.3, 0.7)


def log_rule(n=8, rmax=90.0, power=4, fractions=LOG_FRACTIONS):
    """quadrature.symmetric_rule with more panels where an electron meets a nucleus.

    The integrands of the transformed sum hold ln r1 (and ln r2) times functions that already use
    up the powers of r1 in the measure, so they behave like ln r1 at r1 = 0. Gauss-Legendre panels
    integrate that with an error of about (width of the first panel)/n^2. symmetric_rule's first
    panel of the middle variable is [0, r12/1000]; this rule copies quadrature.triangle_rule and
    only adds panels down to r12 * 1e-12 (`fractions`), so that error falls by nine more orders.
    Found in run 5: with symmetric_rule the two logarithmic expectation values moved by 2.2e-3
    between orders 6 and 8 (NOTES.md 11d)."""
    ro, wo = qd._composite(0.0, rmax, list(qd.OUTER_BREAKS), n)
    near = (0.003, 0.01, 0.03, 0.1, 0.4, 1.0, 2.0, 4.0)
    R1, R2, R, W = [], [], [], []
    for r, wr in zip(ro, wo):
        m_in, w_in = qd._composite(0.0, r, sorted({r * f for f in fractions} | {r - d for d in near if d < r}), n)
        m_out, w_out = qd._composite(r, r + rmax, sorted({r + d for d in near} | {r + b for b in qd.OFFSET_BREAKS}), n)
        for r1, w1 in zip(np.concatenate([m_in, m_out]), np.concatenate([w_in, w_out])):
            lo, hi = abs(r1 - r), r1 + r
            breaks = [lo + b for b in qd.OFFSET_BREAKS]
            if lo < 0.05:
                breaks += [lo * f for f in (2.0, 4.0, 8.0, 16.0, 32.0, 64.0) if lo * f < 0.1]
            nodes, wi = qd._composite(lo, hi, sorted(breaks), n)
            R1.append(np.full(nodes.shape, r1))
            R2.append(nodes)
            R.append(np.full(nodes.shape, r))
            W.append(wr * w1 * wi)
    r1, r2, r12 = np.concatenate(R1), np.concatenate(R2), np.concatenate(R)
    w = np.concatenate(W) * 8 * math.pi**2 * r1 * r2 * r12
    chi = r2**power / (r1**power + r2**power)
    return (np.concatenate([r1, r2]), np.concatenate([r2, r1]), np.concatenate([r12, r12]),
            np.concatenate([w * chi, w * chi]))


def vectors_regularized(state, energy, n=10, chunk=1500, rule="symmetric", mu=0.0):
    """The vector b of second_order.vectors, and what the transformed sum needs (NOTES.md 11c).

    With Q = lam (ln r1 + ln r2), lam = Z^2/2, and g = [H, Q] psi = -(1/2)(lap Q) psi - grad Q . grad psi
    (both electrons), the function H'_A psi - g has no 1/r1^2 or 1/r2^2 term at the nuclei, so its
    perturbed function has no logarithm there. Returns b_n = <Phi_n|H'_A psi>, gv_n = <Phi_n|g>, and
    the integrals <Q psi|H'_A psi>, <Q psi|g>, <psi|Q|psi>, <psi|psi>, <psi|g>; all divided by 2 pi^2,
    like the solver's matrices. <Q psi|H'_A psi> uses the same integrations by parts as b_n, with
    grad1 (Q psi) = Q grad1 psi + psi lam r1hat/r1 and lap1 (Q psi) = Q lap1 psi + 2 lam (r1hat . grad1
    psi)/r1 + lam psi/r1^2 (lap ln r = 1/r^2 in three dimensions; checked in SymPy by the tests).

    mu (run 8, NOTES.md 14c): Q also holds mu/r12, the term for the point where the electrons meet
    (mu = -1/4 is `MU_EE`). grad1 (mu/r) = -mu rhat/r^2 = -grad2 (mu/r) and lap (1/r) = 0 away from
    r = 0, where a triplet psi vanishes; so g gains mu (rhat . grad1 psi - rhat . grad2 psi)/r^2. The
    returned integrals then also hold `gq` = <psi|(|grad1 Q|^2 + |grad2 Q|^2)/2|psi>, which equals
    <psi|(Q - <Q>)|g> for the exact state (a check without any reference value)."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule == "symmetric" else log_rule(n)
    N = len(state.basis)
    b, gv = np.zeros(N), np.zeros(N)
    sums = {"qf": 0.0, "qg": 0.0, "q": 0.0, "norm": 0.0, "g": 0.0, "gq": 0.0}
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
        K = (eye + ur[:, :, None] * ur[:, None, :]) / (2 * a)[:, None, None]
        b += np.einsum("n,nNm,nm->N", ww, val, hpsi)
        b += 0.125 * np.einsum("n,nNm,nm->N", ww, l1, lp2) + 0.125 * np.einsum("n,nNm,nm->N", ww, l2, lp1)
        b -= np.einsum("n,nNmi,nij,nmj->N", ww, g1, K, gp2)
        gpsi = -(lam / 2) * (1 / a1**2 + 1 / a2**2)[:, None] * psi - lam * (d1 / a1[:, None] + d2 / a2[:, None])
        e1 = np.einsum("nmi,ni->nm", gp1, ur)                 # rhat . grad1 psi
        e2 = np.einsum("nmi,ni->nm", gp2, ur)
        if mu:
            gpsi = gpsi + mu * (e1 - e2) / a[:, None] ** 2
        gv += np.einsum("n,nNm,nm->N", ww, val, gpsi)
        Q = lam * (np.log(a1) + np.log(a2)) + mu / a
        gq1 = lam * u1 / a1[:, None] - mu * ur / a[:, None] ** 2          # grad1 Q
        gq2 = lam * u2 / a2[:, None] + mu * ur / a[:, None] ** 2
        qpsi = Q[:, None] * psi
        qg1 = Q[:, None, None] * gp1 + psi[:, :, None] * gq1[:, None, :]
        ql1 = Q[:, None] * lp1 + 2 * lam * d1 / a1[:, None] - 2 * mu * e1 / a[:, None] ** 2 + lam * psi / a1[:, None] ** 2
        ql2 = Q[:, None] * lp2 + 2 * lam * d2 / a2[:, None] + 2 * mu * e2 / a[:, None] ** 2 + lam * psi / a2[:, None] ** 2
        sums["gq"] += np.einsum("n,nm,nm->", ww * 0.5 * (np.sum(gq1**2, axis=1) + np.sum(gq2**2, axis=1)), psi, psi)
        sums["qf"] += (np.einsum("n,nm,nm->", ww, qpsi, hpsi) + 0.125 * np.einsum("n,nm,nm->", ww, ql1, lp2)
                       + 0.125 * np.einsum("n,nm,nm->", ww, ql2, lp1)
                       - np.einsum("n,nmi,nij,nmj->", ww, qg1, K, gp2))
        sums["qg"] += np.einsum("n,nm,nm->", ww, qpsi, gpsi)
        sums["q"] += np.einsum("n,nm,nm->", ww, qpsi, psi)
        sums["norm"] += np.einsum("n,nm,nm->", ww, psi, psi)
        sums["g"] += np.einsum("n,nm,nm->", ww, psi, gpsi)
    scale = 1 / (2 * math.pi**2)
    return b * scale, gv * scale, {k: v * scale for k, v in sums.items()}


def _ld_orientation(P1, P2, P12, EX, ia, ib, ic, ie, A, B, C, al, be, inv1, inv2, inv12, cos1, cos2,
                    c1, s1, sr, c2, c3, cg):
    """Sums over the points of one chunk, in long double, for the primitives r1^a r2^b r12^c
    exp(-al r1 - be r2) (the formulas of second_order._primitive_derivs): returns
    sum_p [phi (c1 - d1 s1 - d12 sr) + (lap1 c2 + lap2 c3)/8] and sum_p phi cg, one entry per primitive.
    The c's and s's are functions of the point only (column vectors)."""
    phi = P1[:, ia] * P2[:, ib]
    phi *= P12[:, ic]
    phi *= EX[:, ie]
    d1 = A * inv1 - al                                    # (d phi/d r1)/phi
    d2 = B * inv2 - be
    d12 = C * inv12
    common = d12 * d12 - C * (inv12 * inv12) + 2 * d12 * inv12
    l1 = d1 * d1 - A * (inv1 * inv1) + 2 * d1 * inv1 + common + 2 * d1 * d12 * cos1     # (lap1 phi)/phi
    l2 = d2 * d2 - B * (inv2 * inv2) + 2 * d2 * inv2 + common - 2 * d2 * d12 * cos2
    w = c1 - d1 * s1 - d12 * sr + 0.125 * (l1 * c2 + l2 * c3)
    return (phi * w).sum(axis=0), (phi * cg).sum(axis=0)


def vectors_regularized_ld(state, energy, n=10, chunk=250, rule="log", mu=0.0):
    """`vectors_regularized` with everything that depends on the basis function in long double
    (run 8, NOTES.md 14a): the values, gradients and Laplacians of the basis functions at the points,
    their exponents (4/5 is not a binary fraction), and the sums over the points. Quantities that
    depend on the point only (psi and its derivatives, the weights, the unit vectors) stay in double
    precision: an error in them is the same for every basis function, so it acts like a small change
    of the function H'_A psi - g and is not amplified by the nearly dependent directions of the basis.
    On x86-64 long double has 64 mantissa bits (eps 1.1e-19). S states only. Returns b, gv as
    long-double arrays and the same integrals as `vectors_regularized`."""
    assert state.sym == "S"
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule == "symmetric" else log_rule(n)
    basis = state.basis
    N = len(basis)
    ia = np.array([f.a for f in basis])
    ib = np.array([f.b for f in basis])
    ic = np.array([f.c for f in basis])
    A, B, C = ia.astype(LD), ib.astype(LD), ic.astype(LD)
    exact = lambda q: LD(int(q.p)) / LD(int(q.q))        # an exact rational exponent, to long double
    al = np.array([exact(f.alpha) for f in basis], dtype=LD)
    be = np.array([exact(f.beta) for f in basis], dtype=LD)
    pairs = sorted({(f.alpha, f.beta) for f in basis})
    ie = np.array([pairs.index((f.alpha, f.beta)) for f in basis])
    pal = np.array([exact(p[0]) for p in pairs], dtype=LD)
    pbe = np.array([exact(p[1]) for p in pairs], dtype=LD)
    kpow = np.arange(int(max(ia.max(), ib.max(), ic.max())) + 1)
    b, gv = np.zeros(N, dtype=LD), np.zeros(N, dtype=LD)
    sums = {k: LD(0) for k in ("qf", "qg", "q", "norm", "g", "gq")}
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
        d1 = np.einsum("ni,ni->n", gp1, u1)                   # r1hat . grad1 psi
        d2 = np.einsum("ni,ni->n", gp2, u2)
        hpsi = -0.5 * (E0 - V) ** 2 * psi - (Z / 4) * (d1 / a1**2 + d2 / a2**2)
        K = (eye + ur[:, :, None] * ur[:, None, :]) / (2 * a)[:, None, None]
        t = np.einsum("nij,nj->ni", K, gp2)
        gpsi = -(lam / 2) * (1 / a1**2 + 1 / a2**2) * psi - lam * (d1 / a1 + d2 / a2)
        e1 = np.einsum("ni,ni->n", gp1, ur)                   # rhat . grad1 psi
        e2 = np.einsum("ni,ni->n", gp2, ur)
        if mu:
            gpsi = gpsi + mu * (e1 - e2) / a**2
        # the part that depends on the basis function, in long double
        R1, R2, R12 = a1.astype(LD)[:, None], a2.astype(LD)[:, None], a.astype(LD)[:, None]
        P1, P2, P12 = R1**kpow, R2**kpow, R12**kpow
        inv1, inv2, inv12 = 1 / R1, 1 / R2, 1 / R12
        cos1 = (R1 * R1 + (R12 - R2) * (R12 + R2)) / (2 * R1 * R12)       # r1hat . rhat
        cos2 = (R1 * R1 - R2 * R2 - R12 * R12) / (2 * R2 * R12)           # r2hat . rhat
        col = lambda v: v.astype(LD)[:, None]
        args = (inv1, inv2, inv12, cos1, cos2, col(ww * hpsi), col(ww * np.einsum("ni,ni->n", u1, t)),
                col(ww * np.einsum("ni,ni->n", ur, t)), col(ww * lp2), col(ww * lp1), col(ww * gpsi))
        direct = _ld_orientation(P1, P2, P12, np.exp(-R1 * pal - R2 * pbe), ia, ib, ic, ie, A, B, C, al, be, *args)
        swapped = _ld_orientation(P1, P2, P12, np.exp(-R1 * pbe - R2 * pal), ib, ia, ic, ie, B, A, C, be, al, *args)
        b += direct[0] - swapped[0]
        gv += direct[1] - swapped[1]
        # the integrals over psi alone: the formulas of `vectors_regularized`, in double precision
        Q = lam * (np.log(a1) + np.log(a2)) + mu / a
        gq1 = lam * u1 / a1[:, None] - mu * ur / a[:, None] ** 2          # grad1 Q
        gq2 = lam * u2 / a2[:, None] + mu * ur / a[:, None] ** 2
        qpsi = Q * psi
        qg1 = Q[:, None] * gp1 + psi[:, None] * gq1
        ql1 = Q * lp1 + 2 * lam * d1 / a1 - 2 * mu * e1 / a**2 + lam * psi / a1**2
        ql2 = Q * lp2 + 2 * lam * d2 / a2 + 2 * mu * e2 / a**2 + lam * psi / a2**2
        sums["gq"] += LD(np.sum(ww * 0.5 * (np.sum(gq1**2, axis=1) + np.sum(gq2**2, axis=1)) * psi * psi))
        sums["qf"] += LD(np.sum(ww * (qpsi * hpsi + 0.125 * ql1 * lp2 + 0.125 * ql2 * lp1
                                      - np.einsum("ni,ni->n", qg1, t))))
        sums["qg"] += LD(np.sum(ww * qpsi * gpsi))
        sums["q"] += LD(np.sum(ww * qpsi * psi))
        sums["norm"] += LD(np.sum(ww * psi * psi))
        sums["g"] += LD(np.sum(ww * psi * gpsi))
    scale = 1 / (2 * math.pi**2)
    return b * LD(scale), gv * LD(scale), {k: float(v) * scale for k, v in sums.items()}


MU_EE = -0.25      # Q gains MU_EE/r12: H'_A psi -> -(1/2) psi/r^3 where the electrons meet (NOTES.md 14c)


def ea_prime_regularized(omega, n=10, prec=512, log=print, rule="symmetric", arithmetic="double", chunk=None, mu=0.0):
    """E'_A by the transformed sum (NOTES.md 11c), and by the plain sum from the same b:
        E'_A = <ft|G'|ft> - 2 <psi|(Q - <Q>)|f> + <psi|(Q - <Q>)|g>,   f = (H'_A - <H'_A>) psi, ft = f - g."""
    t0 = time.time()
    st = solve_state("2^3S", omega, prec=prec)
    comp = build_components(st.basis, triplet=True)
    H = comp.T - 2 * comp.V + comp.W
    if arithmetic == "longdouble":
        b, gv, sums = vectors_regularized_ld(st, st.energy.mid(), n=n, rule=rule, chunk=chunk or 250, mu=mu)
    else:
        b, gv, sums = vectors_regularized(st, st.energy.mid(), n=n, rule=rule, chunk=chunk or 1500, mu=mu)
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    plain, hr, _ = second_order_energy(comp.S, H, st.x, st.energy, b, prec=prec)
    smooth, _, ortho = second_order_energy(comp.S, H, st.x, st.energy, b - gv, prec=prec)
    hr = float(hr.mid())
    qbar = sums["q"] / s
    qf = sums["qf"] / s - qbar * hr
    qg = sums["qg"] / s - qbar * float(x @ gv) / s
    total = float(smooth.mid()) - 2 * qf + qg
    log(f"  Omega = {omega}: N = {len(st.basis)}, plain {float(plain.mid()):.9f}, transformed {total:.9f} "
        f"= {float(smooth.mid()):.9f} - 2 x {qf:.9f} + {qg:.9f}  ({time.time() - t0:.0f} s)")
    return {"omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False), "quadrature_n": n,
            "rule": rule, **({"arithmetic": arithmetic, "chunk": chunk or 250} if arithmetic != "double" else {}),
            **({"mu": mu, "Q_g_check": f"{sums['gq'] / s:.12f}"} if mu else {}),
            "EA_prime_plain": plain.str(14, radius=False), "EA_prime_transformed": f"{total:.12f}",
            "smooth_second_order": smooth.str(14, radius=False), "Q_f": f"{qf:.12f}", "Q_g": f"{qg:.12f}",
            "H_A_prime": f"{hr:.12f}", "Q_mean": f"{qbar:.12f}", "norm_ratio": sums["norm"] / s,
            "psi_g": float(x @ gv) / s, "psi_g_direct": sums["g"] / s, "ortho_check": float(abs(ortho.mid())),
            "seconds": round(time.time() - t0)}


def ea_prime(omega, n=10, prec=512, log=print):
    t0 = time.time()
    st = solve_state("2^3S", omega, prec=prec)
    comp = build_components(st.basis, triplet=True)
    H = comp.T - 2 * comp.V + comp.W
    log(f"  Omega = {omega}: N = {len(st.basis)}, state solved ({time.time() - t0:.0f} s)")
    t1 = time.time()
    b, *_ = so.vectors(st, st.energy.mid(), n=n)
    log(f"  b = <Phi|H'_A psi> by quadrature of order {n} ({time.time() - t1:.0f} s)")
    t2 = time.time()
    ea, hr, ortho = second_order_energy(comp.S, H, st.x, st.energy, b, prec=prec)
    log(f"  solve ({time.time() - t2:.0f} s): E'_A = {float(ea.mid()):.9f}, <H'_A> = {float(hr.mid()):.10f}")
    return {"omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False), "quadrature_n": n,
            "EA_prime": ea.str(14, radius=False), "H_A_prime": hr.str(14, radius=False),
            "ortho_check": float(abs(ortho.mid())), "b_norm": float(np.linalg.norm(b)),
            "seconds": round(time.time() - t0)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omegas", type=int, nargs="+", required=True)
    ap.add_argument("--n", type=int, default=10)
    ap.add_argument("--prec", type=int, default=512)
    ap.add_argument("--regularized", action="store_true",
                    help="also the transformed sum without the logarithm at the nuclei (NOTES.md 11c)")
    ap.add_argument("--rule", choices=["symmetric", "log"], default="symmetric",
                    help="with --regularized: H5's symmetric_rule, or log_rule (more panels at the nuclei)")
    ap.add_argument("--arithmetic", choices=["double", "longdouble"], default="double",
                    help="with --regularized: longdouble evaluates the basis functions and their sums over the "
                         "points in long double (run 8, NOTES.md 14a)")
    ap.add_argument("--chunk", type=int, help="points per chunk of the sums (default 1500, or 250 in long double)")
    ap.add_argument("--ee", action="store_true",
                    help="with --regularized: Q also holds -1/(4 r12), the term for the point where the electrons "
                         "meet (run 8, NOTES.md 14c)")
    ap.add_argument("--out")
    args = ap.parse_args()
    rows = []
    for omega in args.omegas:
        if args.regularized:
            rows.append(ea_prime_regularized(omega, n=args.n, prec=args.prec, rule=args.rule,
                                             arithmetic=args.arithmetic, chunk=args.chunk,
                                             mu=MU_EE if args.ee else 0.0))
        else:
            rows.append(ea_prime(omega, n=args.n, prec=args.prec))
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps({
                "label": "helium 2^3S: E'_A = <H'_A G' H'_A> in the S basis itself (estimates; "
                         "convergence data, NOT a result; no comparison made)",
                "rows": rows}, indent=1) + "\n")
    print(json.dumps(rows, indent=1))


if __name__ == "__main__":
    main()
