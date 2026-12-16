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
                    c1, s1, sr, c2, c3, cg, cg3=None):
    """Sums over the points of one chunk, in long double, for the primitives r1^a r2^b r12^c
    exp(-al r1 - be r2) (the formulas of second_order._primitive_derivs): returns
    sum_p [phi (c1 - d1 s1 - d12 sr) + (lap1 c2 + lap2 c3)/8] and sum_p phi cg, one entry per primitive
    (and sum_p phi cg3 when cg3 is given: run 9, the third term).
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
    if cg3 is None:
        return (phi * w).sum(axis=0), (phi * cg).sum(axis=0)
    return (phi * w).sum(axis=0), (phi * cg).sum(axis=0), (phi * cg3).sum(axis=0)


def _ld_values(P1, P2, P12, EX, ia, ib, ic, ie, cg, cg3):
    """sum_p phi cg and sum_p phi cg3 in long double (the vectors of a right-hand side that is formed at
    the points; used by `vectors_regularized_ld` when the vector b itself is not wanted)."""
    phi = P1[:, ia] * P2[:, ib]
    phi *= P12[:, ic]
    phi *= EX[:, ie]
    return (phi * cg).sum(axis=0), (phi * cg3).sum(axis=0)


def vectors_regularized_ld(state, energy, n=10, chunk=250, rule="log", mu=0.0, third=False, basis=True, part=None):
    """`vectors_regularized` with everything that depends on the basis function in long double
    (run 8, NOTES.md 14a): the values, gradients and Laplacians of the basis functions at the points,
    their exponents (4/5 is not a binary fraction), and the sums over the points. Quantities that
    depend on the point only (psi and its derivatives, the weights, the unit vectors) stay in double
    precision: an error in them is the same for every basis function, so it acts like a small change
    of the function H'_A psi - g and is not amplified by the nearly dependent directions of the basis.
    On x86-64 long double has 64 mantissa bits (eps 1.1e-19). S states only. Returns b, gv as
    long-double arrays and the same integrals as `vectors_regularized`.

    third (run 9, NOTES.md 15a): the third term of NOTES.md 14e. U3 = -(Z/4)(r1hat . grad1 + r2hat . grad2) psi
    and g3 = (H - E) U3 are formed at the points in double precision (`ea_pointwise.third_term_terms`), like
    every other quantity that depends on the point only. Returned then: (b, gv, gv3, integrals) with
    gv3_n = <Phi_n|g3> in long double, and in the integrals also u3 = <psi|U3>, u3f = <U3|H'_A psi> with
    H'_A psi formed at the points (`ea_pointwise.PointwiseState`), fpw = <psi|H'_A psi> and qfpw =
    <Q psi|H'_A psi> the same way (checks of `f` and `qf`, which integrate by parts), u3gq = <U3|g>,
    qg3 = <Q psi|g3>, u3g3 = <U3|g3>, g3 = <psi|g3>, inv = <psi|1/r1 + 1/r2|psi> and u3d = <psi|U3> with
    U3 from H5's derivatives. `f` = <psi|H'_A psi> by the integrations by parts of b (it equals x . b).
    basis=False: only the integrals (no basis function is evaluated; b, gv, gv3 are returned as zeros).
    part=(k, m): only the k-th of m contiguous blocks of the quadrature points (k = 0 .. m-1); the vectors and
    integrals of the m blocks add up to the whole (used to keep one job under the sandbox's time guide)."""
    assert state.sym == "S"
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n) if rule == "symmetric" else log_rule(n)
    if part is not None:
        block = np.array_split(np.arange(r1.size), part[1])[part[0]]
        r1, r2, r, w = r1[block], r2[block], r[block], w[block]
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
    b, gv, gv3 = np.zeros(N, dtype=LD), np.zeros(N, dtype=LD), np.zeros(N, dtype=LD)
    sums = {k: LD(0) for k in ("qf", "qg", "q", "norm", "g", "gq", "f")}
    E0, Z = float(energy), so.Z
    lam = Z**2 / 2
    eye = np.eye(3)[None]
    if third:
        sys.path.insert(0, str(HERE))
        import ea_pointwise as epw
        pw = epw.PointwiseState(state)
        w3u, w3h = (pw.psi.weights(rows) for rows in epw.third_term_terms())
        sums.update({k: LD(0) for k in ("u3", "u3f", "fpw", "qfpw", "u3gq", "qg3", "u3g3", "g3", "inv", "u3d")})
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
        if third:
            # U3, g3 = (H - E) U3 and H'_A psi at the points (double precision; functions of the point only)
            vals = pw.psi.values(a1, a2, a)
            comb = lambda wt: epw.sso.Primitives.combine(vals, *wt, a1, a2, a)
            u3raw = comb(w3u)
            U3 = -(Z / 4) * u3raw
            g3 = -(Z / 4) * (comb(w3h) - E0 * u3raw)
            HA = (-0.5 * (E0 - V) ** 2 * (vals @ pw.psi.x) - (Z / 4) * comb(pw.w["rad"])
                  + 0.25 * comb(pw.w["lap1lap2"]) + comb(pw.w["oo"]))
        if basis:
            # the part that depends on the basis function, in long double
            R1, R2, R12 = a1.astype(LD)[:, None], a2.astype(LD)[:, None], a.astype(LD)[:, None]
            P1, P2, P12 = R1**kpow, R2**kpow, R12**kpow
            inv1, inv2, inv12 = 1 / R1, 1 / R2, 1 / R12
            cos1 = (R1 * R1 + (R12 - R2) * (R12 + R2)) / (2 * R1 * R12)       # r1hat . rhat
            cos2 = (R1 * R1 - R2 * R2 - R12 * R12) / (2 * R2 * R12)           # r2hat . rhat
            col = lambda v: v.astype(LD)[:, None]
            args = (inv1, inv2, inv12, cos1, cos2, col(ww * hpsi), col(ww * np.einsum("ni,ni->n", u1, t)),
                    col(ww * np.einsum("ni,ni->n", ur, t)), col(ww * lp2), col(ww * lp1), col(ww * gpsi))
            if third:
                args += (col(ww * g3),)
            direct = _ld_orientation(P1, P2, P12, np.exp(-R1 * pal - R2 * pbe), ia, ib, ic, ie, A, B, C, al, be, *args)
            swapped = _ld_orientation(P1, P2, P12, np.exp(-R1 * pbe - R2 * pal), ib, ia, ic, ie, B, A, C, be, al, *args)
            b += direct[0] - swapped[0]
            gv += direct[1] - swapped[1]
            if third:
                gv3 += direct[2] - swapped[2]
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
        sums["f"] += LD(np.sum(ww * (psi * hpsi + 0.25 * lp1 * lp2 - np.einsum("ni,ni->n", gp1, t))))
        if third:
            sums["u3"] += LD(np.sum(ww * psi * U3))
            sums["u3f"] += LD(np.sum(ww * U3 * HA))
            sums["fpw"] += LD(np.sum(ww * psi * HA))
            sums["qfpw"] += LD(np.sum(ww * qpsi * HA))
            sums["u3gq"] += LD(np.sum(ww * U3 * gpsi))
            sums["qg3"] += LD(np.sum(ww * qpsi * g3))
            sums["u3g3"] += LD(np.sum(ww * U3 * g3))
            sums["g3"] += LD(np.sum(ww * psi * g3))
            sums["inv"] += LD(np.sum(ww * psi * psi * (1 / a1 + 1 / a2)))
            sums["u3d"] += LD(np.sum(ww * psi * (-(Z / 4)) * (d1 + d2)))
    scale = 1 / (2 * math.pi**2)
    out = {k: float(v) * scale for k, v in sums.items()}
    if third:
        return b * LD(scale), gv * LD(scale), gv3 * LD(scale), out
    return b * LD(scale), gv * LD(scale), out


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


def third_term_parts(sums, s, qbar, psi_g):
    """The expectation values that the third term adds (NOTES.md 15a), from the integrals of
    `vectors_regularized_ld(third=True)`: with U3' = U3 - <U3> psi,
        X_f3 = <U3'|H'_A psi>  (H'_A psi formed at the points; <psi|f> = 0 in the same quadrature),
        X_g3 = <Q' psi|g3> + <U3'|g> + <U3'|g3>   (Q' = Q - <Q>; g = [H, Q] psi, g3 = (H - E) U3),
    and the checks: <psi|U3> against (Z/4)<1/r1 + 1/r2> (an integration by parts, true for any psi) and
    against the same integral with H5's derivatives; <Q' psi|g3> against <U3'|g> (equal for the exact
    state); <psi|g3> (zero for the exact state); <H'_A> and <Q psi|H'_A psi> formed at the points against
    their integrations by parts."""
    u3bar, pg3 = sums["u3"] / s, sums["g3"] / s
    hr_pw = sums["fpw"] / s
    xf3 = sums["u3f"] / s - u3bar * hr_pw
    qg3 = sums["qg3"] / s - qbar * pg3
    u3gq = sums["u3gq"] / s - u3bar * psi_g
    u3g3 = sums["u3g3"] / s - u3bar * pg3
    return {"X_f3": xf3, "X_g3": qg3 + u3gq + u3g3,
            "third": {"U3_mean": u3bar, "U3_mean_minus_virial": u3bar - (so.Z / 4) * sums["inv"] / s,
                      "U3_mean_minus_h5": u3bar - sums["u3d"] / s, "Q_g3": qg3, "U3_g": u3gq, "U3_g3": u3g3,
                      "psi_g3": pg3, "H_A_prime_pointwise": hr_pw, "H_A_prime_by_parts": sums["f"] / s,
                      "Q_f_pointwise_minus_by_parts": (sums["qfpw"] - sums["qf"]) / s - qbar * (hr_pw - sums["f"] / s)}}


def third_vectors_part(omega, n, part, path, prec=512, chunk=None):
    """One block of the quadrature points for `ea_prime_third` (part = (k, m)), stored in `path` (.npz, long
    double vectors and the integrals); `ea_prime_third(..., parts=[paths])` adds the blocks up."""
    t0 = time.time()
    st = solve_state("2^3S", omega, prec=prec)
    b, gv, gv3, sums = vectors_regularized_ld(st, st.energy.mid(), n=n, rule="log", chunk=chunk or 250, mu=MU_EE,
                                              third=True, part=part)
    np.savez(path, b=b, gv=gv, gv3=gv3, keys=np.array(sorted(sums)), sums=np.array([sums[k] for k in sorted(sums)]),
             meta=np.array([omega, n, part[0], part[1], chunk or 250]), seconds=time.time() - t0)


def ea_prime_third(omega, n=8, prec=512, log=print, chunk=None, psi_only=False, parts=None):
    """E'_A with three terms taken out of the second-order sum (run 9, NOTES.md 15a): U = Q' psi + U3',
    Q = (Z^2/2)(ln r1 + ln r2) - 1/(4 r12), U3 = -(Z/4)(r1hat . grad1 + r2hat . grad2) psi, and
        E'_A = <ft|G'|ft> - 2 <U|f> + <U|g + g3>,   ft = f - g - g3,
    the identity of NOTES.md 11c and 12c. log_rule, long double. psi_only: the expectation values only
    (no basis function is evaluated and nothing is solved), for quadrature orders that would be slow."""
    t0 = time.time()
    st = solve_state("2^3S", omega, prec=prec)
    seconds_parts = 0.0
    if parts:
        loaded = [np.load(f) for f in parts]
        m = int(loaded[0]["meta"][3])
        if (sorted(int(d["meta"][2]) for d in loaded) != list(range(m))
                or any([int(v) for v in d["meta"]][:2] + [int(d["meta"][3]), int(d["meta"][4])] != [omega, n, m, chunk or 250]
                       for d in loaded)):
            raise ValueError("the stored blocks are not the m blocks of this row")
        b, gv, gv3 = (sum((d[k] for d in loaded[1:]), loaded[0][k]) for k in ("b", "gv", "gv3"))
        sums = {str(k): float(sum(d["sums"][i] for d in loaded)) for i, k in enumerate(loaded[0]["keys"])}
        seconds_parts = float(sum(d["seconds"] for d in loaded))
    else:
        b, gv, gv3, sums = vectors_regularized_ld(st, st.energy.mid(), n=n, rule="log", chunk=chunk or 250, mu=MU_EE,
                                                  third=True, basis=not psi_only)
    s = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    qbar = sums["q"] / s
    hr = sums["f"] / s if psi_only else None
    psi_g = sums["g"] / s
    row = {"omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False), "quadrature_n": n, "rule": "log",
           "arithmetic": "longdouble", "chunk": chunk or 250, "mu": MU_EE, "third": True, "psi_only": psi_only}
    if not psi_only:
        comp = build_components(st.basis, triplet=True)
        H = comp.T - 2 * comp.V + comp.W
        plain, hr, _ = second_order_energy(comp.S, H, st.x, st.energy, b, prec=prec)
        two, _, _ = second_order_energy(comp.S, H, st.x, st.energy, b - gv, prec=prec)
        smooth, _, ortho = second_order_energy(comp.S, H, st.x, st.energy, b - gv - gv3, prec=prec)
        hr = float(hr.mid())
        psi_g = float(x @ gv) / s
    qf = sums["qf"] / s - qbar * hr
    qg = sums["qg"] / s - qbar * psi_g
    parts = third_term_parts(sums, s, qbar, psi_g)
    expect = -2 * (qf + parts["X_f3"]) + qg + parts["X_g3"]
    row.update({"Q_f": f"{qf:.12f}", "Q_g": f"{qg:.12f}", "Q_g_check": f"{sums['gq'] / s:.12f}",
                "X_f3": f"{parts['X_f3']:.12f}", "X_g3": f"{parts['X_g3']:.12f}", "expectation_part": f"{expect:.12f}",
                "H_A_prime": f"{hr:.12f}", "Q_mean": f"{qbar:.12f}", "norm_ratio": sums["norm"] / s,
                "psi_g": psi_g, "psi_g_direct": sums["g"] / s, "checks_third": parts["third"]})
    if psi_only:
        log(f"  Omega = {omega}, order {n}: expectation part {expect:.9f} = -2 x ({qf:.9f} + {parts['X_f3']:.9f}) "
            f"+ {qg:.9f} + {parts['X_g3']:.9f}  ({time.time() - t0:.0f} s)")
    else:
        total = float(smooth.mid()) + expect
        row.update({"EA_prime_plain": plain.str(14, radius=False), "EA_prime_transformed": f"{total:.12f}",
                    "smooth_second_order": smooth.str(14, radius=False),
                    "smooth_second_order_two_terms": two.str(14, radius=False),
                    "EA_prime_two_terms": f"{float(two.mid()) - 2 * qf + qg:.12f}",
                    "psi_g3_vector": float(x @ gv3) / s, "ortho_check": float(abs(ortho.mid()))})
        log(f"  Omega = {omega}: N = {len(st.basis)}, order {n}: three terms {total:.9f} = {float(smooth.mid()):.9f} "
            f"+ {expect:.9f}; two terms {float(two.mid()) - 2 * qf + qg:.9f} (second-order part "
            f"{float(two.mid()):.9f})  ({time.time() - t0:.0f} s)")
    row["seconds"] = round(time.time() - t0 + seconds_parts)
    if parts:
        row["blocks"] = len(parts)
    return row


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
    ap.add_argument("--third", action="store_true",
                    help="three terms taken out: Q with both terms, and U3 (run 9, NOTES.md 15a); log_rule, long double")
    ap.add_argument("--psi-only", action="store_true",
                    help="with --third: the expectation values only (no basis functions, no solve)")
    ap.add_argument("--part", type=int, nargs=2, metavar=("K", "M"),
                    help="with --third and --save: only block K of M of the quadrature points (K = 0 .. M-1)")
    ap.add_argument("--save", help="with --part: the .npz file for the block")
    ap.add_argument("--from-parts", nargs="+", help="with --third: form the row from the stored blocks")
    ap.add_argument("--out")
    args = ap.parse_args()
    if args.part:
        third_vectors_part(args.omegas[0], args.n, tuple(args.part), args.save, prec=args.prec, chunk=args.chunk)
        return
    rows = []
    for omega in args.omegas:
        if args.third:
            rows.append(ea_prime_third(omega, n=args.n, prec=args.prec, chunk=args.chunk, psi_only=args.psi_only,
                                       parts=args.from_parts))
        elif args.regularized:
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
