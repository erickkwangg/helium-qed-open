#!/usr/bin/env python3
"""Task H5: the second-order sums S_HR = ⟨H_R' G' H_R⟩ and S_EX = ⟨H_exch^(5) G' H_R⟩ (exploratory, D-003).

PYP21 = arXiv:2103.01037v2 (hea7lamb_v2.tex):
  H_R φ = [−½(E0 − V)² − (Z/4)(r⃗1·∇1/r1³ + r⃗2·∇2/r2³) + ¼ ∇1²∇2² + ∇1^i (1/2r)(δ^ij + r^i r^j/r²) ∇2^j] φ
          (eq. 13, lines 278-283), V = −Z/r1 − Z/r2 + 1/r;
  H_R' φ = −2Z (r⃗1·∇1/r1³ + r⃗2·∇2/r2³) φ (line 366);   H_exch^(5) = −(7/6π)/r³ (line 234);
  G' = 1/(E0 − H0)' (the reference state excluded).
S_HR is PYP21 Table 2/3 row 1 and S_EX row 2 (reading A of C0: H_exch^(5) included).

Method (estimates): χ = G'(H_R − ⟨H_R⟩)ψ is expanded in the same Hylleraas basis {Φ_n} as ψ. With
b_n = ⟨Φ_n|H_R ψ⟩/(2π²) (the solvers drop 2π²), c solves (E0 S − H + S x xᵀ S) c = b − (xᵀb/xᵀSx) S x
in 512-bit arb (the rank-one term removes the null direction x; the solution is S-orthogonal to x).
Then S_HR = Σ c_n ⟨ψ|H_R'|Φ_n⟩/(2π² xᵀSx), and likewise S_EX. The pseudo-spectrum is the basis'
own, so the sums converge with Ω like the basis does; the convergence table is the error estimate.
b_n uses integration by parts: ⟨Φ|∇1²∇2²|ψ⟩ = ½[⟨∇1²Φ|∇2²ψ⟩ + ⟨∇2²Φ|∇1²ψ⟩] and
⟨Φ|∇1^i K^ij ∇2^j|ψ⟩ = −⟨∇1^i Φ|K^ij|∇2^j ψ⟩ (K symmetric). For P states every matrix element is the
average over the three components m (equal to the m = z element by rotational invariance).
Check: ⟨H_R⟩ = xᵀb/xᵀSx must equal E⁽⁴⁾ (PYP16, arXiv:1610.04060v1 Table II: −2.164477972 for 2³S,
−1.967358377 for 2³P, as used by C0).
"""

import math
import pathlib
import sys

import flint
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "wavefunctions"))
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

Z = 2.0


def _primitive_derivs(basis, r1, r2, r12, swapped):
    """For every primitive φ_n (columns) at the points (rows): value, gradient (6) and the two
    Laplacians, in the Cartesian frame of quadrature.frame. swapped=True evaluates φ_n(r2, r1, r12)."""
    a = np.array([f.a for f in basis], float)
    b = np.array([f.b for f in basis], float)
    c = np.array([f.c for f in basis], float)
    al = np.array([float(f.alpha) for f in basis])
    be = np.array([float(f.beta) for f in basis])
    if swapped:   # φ(r2, r1, r12): exchange the roles of (a, α) and (b, β)
        a, b, al, be = b, a, be, al
    R1, R2, R12 = r1[:, None], r2[:, None], r12[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        phi = R1**a * R2**b * R12**c * np.exp(-al * R1 - be * R2)
    d1 = a / R1 - al                 # (∂φ/∂r1)/φ
    d2 = b / R2 - be
    d12 = c / R12
    d11 = d1**2 - a / R1**2          # (∂²φ/∂r1²)/φ
    d22 = d2**2 - b / R2**2
    d1212 = d12**2 - c / R12**2
    cos1 = (r1**2 + (r12 - r2) * (r12 + r2)) / (2 * r1 * r12)       # r̂1·r̂
    cos2 = (r1**2 - r2**2 - r12**2) / (2 * r2 * r12)                # r̂2·r̂
    lap1 = phi * (d11 + 2 * d1 / R1 + d1212 + 2 * d12 / R12 + 2 * d1 * d12 * cos1[:, None])
    lap2 = phi * (d22 + 2 * d2 / R2 + d1212 + 2 * d12 / R12 - 2 * d2 * d12 * cos2[:, None])
    v1, v2, vr = qd.frame(r1, r2, r12)
    u1, u2, ur = v1 / r1[:, None], v2 / r2[:, None], vr / r12[:, None]
    g1 = phi[:, :, None] * (d1[:, :, None] * u1[:, None, :] + d12[:, :, None] * ur[:, None, :])
    g2 = phi[:, :, None] * (d2[:, :, None] * u2[:, None, :] - d12[:, :, None] * ur[:, None, :])
    return phi, g1, g2, lap1, lap2, (v1, v2, vr, u1, u2, ur)


def basis_fields(basis, sym, r1, r2, r12):
    """Antisymmetrized basis functions: value (n, N, m), ∇1, ∇2 (n, N, m, 3), ∇1², ∇2² (n, N, m)."""
    P, G1, G2, L1, L2, geo = _primitive_derivs(basis, r1, r2, r12, False)
    Q, H1, H2, M1, M2, _ = _primitive_derivs(basis, r1, r2, r12, True)
    v1, v2 = geo[0], geo[1]
    if sym == "S":
        return ((P - Q)[:, :, None], (G1 - H1)[:, :, None, :], (G2 - H2)[:, :, None, :],
                (L1 - M1)[:, :, None], (L2 - M2)[:, :, None])
    eye = np.eye(3)
    val = v1[:, None, :] * P[:, :, None] - v2[:, None, :] * Q[:, :, None]
    g1 = (eye[None, None] * P[:, :, None, None] + v1[:, None, :, None] * G1[:, :, None, :]
          - v2[:, None, :, None] * H1[:, :, None, :])
    g2 = (-eye[None, None] * Q[:, :, None, None] + v1[:, None, :, None] * G2[:, :, None, :]
          - v2[:, None, :, None] * H2[:, :, None, :])
    # ∇1²(r1_m φ) = r1_m ∇1²φ + 2 ∂_{1m} φ ;  ∇2²(r2_m φ_sw) = r2_m ∇2²φ_sw + 2 ∂_{2m} φ_sw
    l1 = v1[:, None, :] * L1[:, :, None] + 2 * G1 - v2[:, None, :] * M1[:, :, None]
    l2 = v1[:, None, :] * L2[:, :, None] - v2[:, None, :] * M2[:, :, None] - 2 * H2
    return val, g1, g2, l1, l2


def vectors(state, energy, n=10, chunk=1500):
    """b_n = ⟨Φ_n|H_R ψ⟩, dR_n = ⟨ψ|H_R'|Φ_n⟩, dX_n = ⟨ψ|H_exch^(5)|Φ_n⟩, all divided by 2π²."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n)   # H_R is singular at r1 = 0 and r2 = 0
    N = len(state.basis)
    b = np.zeros(N)
    dR = np.zeros(N)
    dX = np.zeros(N)
    dRb = np.zeros(N)
    E0 = float(energy)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        psi, grad, hess = cartesian_derivatives(ev, state.sym, a1, a2, a)
        nc = psi.shape[1]
        gp1, gp2 = grad[:, :, :3], grad[:, :, 3:]
        lp1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
        lp2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
        val, g1, g2, l1, l2 = basis_fields(state.basis, state.sym, a1, a2, a)
        v1, v2, vr = qd.frame(a1, a2, a)
        u1, u2, ur = v1 / a1[:, None], v2 / a2[:, None], vr / a[:, None]
        V = -Z / a1 - Z / a2 + 1 / a
        ww = w[sl] / nc
        # H_R ψ pieces that act as multiplications or first derivatives on ψ
        radial_psi = (np.einsum("nmi,ni->nm", gp1, u1) / a1[:, None] ** 2
                      + np.einsum("nmi,ni->nm", gp2, u2) / a2[:, None] ** 2)        # r̂·∇ψ / r²
        hpsi = -0.5 * (E0 - V)[:, None] ** 2 * psi - (Z / 4) * radial_psi           # (n, m)
        b += np.einsum("n,nNm,nm->N", ww, val, hpsi)
        b += 0.125 * np.einsum("n,nNm,nm->N", ww, l1, lp2) + 0.125 * np.einsum("n,nNm,nm->N", ww, l2, lp1)
        K = (np.eye(3)[None] + ur[:, :, None] * ur[:, None, :]) / (2 * a)[:, None, None]
        b -= np.einsum("n,nNmi,nij,nmj->N", ww, g1, K, gp2)
        # ⟨ψ|H_R'|Φ_n⟩ = −2Z ∫ ψ (r̂1·∇1Φ/r1² + r̂2·∇2Φ/r2²)
        radial_phi = (np.einsum("nNmi,ni->nNm", g1, u1) / a1[:, None, None] ** 2
                      + np.einsum("nNmi,ni->nNm", g2, u2) / a2[:, None, None] ** 2)
        dR += -2 * Z * np.einsum("n,nm,nNm->N", ww, psi, radial_phi)
        dX += -(7 / (6 * math.pi)) * np.einsum("n,nm,nNm->N", ww / a**3, psi, val)
        # the other reading: H_R' applied to the bra state, ⟨H_R'ψ|Φ_n⟩
        dRb += -2 * Z * np.einsum("n,nNm,nm->N", ww, val, radial_psi)
    scale = 1 / (2 * math.pi**2)
    return b * scale, dR * scale, dX * scale, dRb * scale


def second_order(state, H, S, n=10, prec=512):
    """Returns {H_R: ⟨H_R⟩, S_HR, S_EX, S_HR_bra} (estimates). S_HR_bra is ⟨H_R'ψ|G' H_R ψ⟩."""
    b, dR, dX, dRb = vectors(state, state.energy.mid(), n=n)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        x = flint.arb_mat([[v] for v in state.x])
        Sa = flint.arb_mat(S)
        Ha = flint.arb_mat(H)
        Sx = Sa * x
        s = (x.transpose() * Sx)[0, 0]
        bm = flint.arb_mat([[float(v)] for v in b])
        xb = (x.transpose() * bm)[0, 0]
        rhs = bm - Sx * (xb / s)
        M = Sa * state.energy - Ha + Sx * Sx.transpose()
        c = M.solve(rhs)
        dRm = flint.arb_mat([[float(v)] for v in dR])
        dXm = flint.arb_mat([[float(v)] for v in dX])
        shr = (dRm.transpose() * c)[0, 0] / s
        sex = (dXm.transpose() * c)[0, 0] / s
        dRbm = flint.arb_mat([[float(v)] for v in dRb])
        shr_bra = (dRbm.transpose() * c)[0, 0] / s
        hr = xb / s
        return {"H_R": float(hr.mid()), "S_HR": float(shr.mid()), "S_EX": float(sex.mid()),
                "S_HR_bra": float(shr_bra.mid())}
    finally:
        flint.ctx.prec = old
