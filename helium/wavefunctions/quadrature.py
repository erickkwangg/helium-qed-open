"""Numerical expectation values of singular two-electron operators (task H3).

Everything here is double-precision numerics: the results are **estimates**. Their accuracy is
checked by comparing with exact values (norm, ⟨1/r1⟩, ⟨1/r12⟩, ⟨T⟩) and by changing the
quadrature order (helium/checks/h3/REPORT.md).

Coordinates
-----------
Every integrand depends on the triangle (r1, r2, r = r12) only, after averaging over the
orientation of the whole atom (and, for P states, over the three components m). The measure is
d³r1 d³r2 = 8π² r1 r2 r dr1 dr2 dr over the triangle region |r1 − r2| ≤ r ≤ r1 + r2.

The quadrature is a tensor product of composite Gauss–Legendre rules:
outer r ∈ (0, R_max), middle r1 ∈ (0, r) ∪ (r, r + R_max), inner r2 ∈ (|r1 − r|, r1 + r).
The density is a polynomial times exponentials in (r1, r2, r12) in every cell, so the rule converges
fast; the kink of the inner lower limit at r1 = r is a cell boundary. Integrating r2 at fixed
(r, r1) is integrating over the angle between r⃗1 and r⃗ at fixed lengths, i.e. "angles first" around
r1 = 0, which is the spherical prescription C4a requires for Q62 and Q63.

Local values
------------
For each point a frame is chosen with r⃗1 = r1 ẑ and r⃗2 in the xz plane. F and its partial
derivatives F_1 = ∂F/∂r1, F_2, F_12 are evaluated at (r1, r2, r12) and at the swapped point
(r2, r1, r12), and the Cartesian gradients are assembled from
  ∇1 G(r1, r2, r12) = G_1 r̂1 + G_12 r̂,  ∇2 G = G_2 r̂2 − G_12 r̂,  r⃗ = r⃗1 − r⃗2,
  S: Ψ = F − F_sw;   P: Ψ_m = r1_m F − r2_m F_sw,  ∇1(r1_m F) = e_m F + r1_m ∇1 F, etc.
Here F_sw(r1, r2, r12) = F(r2, r1, r12), so ∂F_sw/∂r1 = F_2 evaluated at the swapped point.
∇_r = (∇1 − ∇2)/2 and ∇_R = ∇1 + ∇2 (p = −i∇_r, P = −i∇_R).
"""

import math

import numpy as np

__all__ = ["Evaluator", "triangle_rule", "expectation_values", "EULER_GAMMA"]

EULER_GAMMA = 0.57721566490153286060651209008240243


def _gl(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return x, w


def _composite(lo, hi, breaks, n):
    """Composite Gauss–Legendre nodes and weights on [lo, hi] with interior breakpoints."""
    edges = [lo] + [b for b in breaks if lo < b < hi] + [hi]
    x, w = _gl(n)
    nodes, weights = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        nodes.append(0.5 * (b - a) * x + 0.5 * (b + a))
        weights.append(0.5 * (b - a) * w)
    return np.concatenate(nodes), np.concatenate(weights)


OUTER_BREAKS = (1e-3, 0.01, 0.03, 0.1, 0.4, 1.0, 2.0, 4.0, 7.0, 12.0, 20.0, 32.0, 50.0)
OFFSET_BREAKS = (0.1, 0.4, 1.0, 2.0, 4.0, 8.0, 15.0, 25.0, 40.0)


def triangle_rule(n=16, rmax=90.0, rmin=0.0):
    """Points (r1, r2, r) and weights (including 8π² r1 r2 r) on the triangle region.

    Returns arrays r1, r2, r, w and `outer_index`, the index of each point's outer r node,
    plus the outer nodes and weights (for operators that need the shell function h(r)).
    rmin > 0 restricts the outer variable to r12 > rmin (used by the tests for cutoff definitions).
    """
    ro, wo = _composite(rmin, rmax, [b for b in OUTER_BREAKS if b > rmin], n)
    R1, R2, R, W, IDX = [], [], [], [], []
    for io, (r, wr) in enumerate(zip(ro, wo)):
        # middle variable r1 on (0, r) and (r, r + rmax)
        # (breaks approach r1 = r from both sides, where the inner interval starts at r2 = 0)
        near = (0.003, 0.01, 0.03, 0.1, 0.4, 1.0, 2.0, 4.0)
        m_in, w_in = _composite(0.0, r, sorted({r * f for f in (1e-3, 0.01, 0.05, 0.3, 0.7)}
                                               | {r - d for d in near if d < r}), n)
        m_out, w_out = _composite(r, r + rmax, sorted({r + d for d in near} | {r + b for b in OFFSET_BREAKS}), n)
        mids = np.concatenate([m_in, m_out])
        mw = np.concatenate([w_in, w_out])
        for r1, w1 in zip(mids, mw):
            lo, hi = abs(r1 - r), r1 + r
            # breakpoints near the low end resolve the 1s-like inner electron; when the interval
            # starts close to r2 = 0, geometric breaks resolve the 1/r2 behaviour of r̂1·r̂2
            breaks = [lo + b for b in OFFSET_BREAKS]
            if lo < 0.05:
                breaks += [lo * f for f in (2.0, 4.0, 8.0, 16.0, 32.0, 64.0) if lo * f < 0.1]
            nodes, wi = _composite(lo, hi, sorted(breaks), n)
            R1.append(np.full(nodes.shape, r1))
            R2.append(nodes)
            R.append(np.full(nodes.shape, r))
            W.append(wr * w1 * wi)
            IDX.append(np.full(nodes.shape, io))
    r1 = np.concatenate(R1)
    r2 = np.concatenate(R2)
    r12 = np.concatenate(R)
    w = np.concatenate(W) * 8 * math.pi**2 * r1 * r2 * r12
    return r1, r2, r12, w, np.concatenate(IDX), ro, wo


class Evaluator:
    """Evaluate F, F_1, F_2, F_12 (F = Σ x_f φ_f) at arrays of points, in double precision."""

    def __init__(self, coefficients):
        # coefficients: {(alpha, beta): {(a, b, c): x}}
        self.groups = []
        for (alpha, beta), coeffs in coefficients.items():
            mons = sorted(set(coeffs) | {(a - 1, b, c) for a, b, c in coeffs if a > 0}
                          | {(a, b - 1, c) for a, b, c in coeffs if b > 0}
                          | {(a, b, c - 1) for a, b, c in coeffs if c > 0})
            index = {m: k for k, m in enumerate(mons)}
            al, be = float(alpha), float(beta)
            C = np.zeros((len(mons), 4))
            for (a, b, c), x in coeffs.items():
                k = index[(a, b, c)]
                C[k, 0] += x
                C[k, 1] += -al * x
                C[k, 2] += -be * x
                if a:
                    C[index[(a - 1, b, c)], 1] += a * x
                if b:
                    C[index[(a, b - 1, c)], 2] += b * x
                if c:
                    C[index[(a, b, c - 1)], 3] += c * x
            powers = np.array(mons, dtype=int)
            self.groups.append((al, be, powers, C))

    def __call__(self, r1, r2, r12, chunk=40000):
        """Return array (npts, 4): F, F_1, F_2, F_12."""
        out = np.zeros((r1.size, 4))
        for start in range(0, r1.size, chunk):
            sl = slice(start, start + chunk)
            a1, a2, a12 = r1[sl], r2[sl], r12[sl]
            for al, be, powers, C in self.groups:
                top = powers.max(axis=0)
                p1 = a1[:, None] ** np.arange(top[0] + 1)
                p2 = a2[:, None] ** np.arange(top[1] + 1)
                p12 = a12[:, None] ** np.arange(top[2] + 1)
                mon = p1[:, powers[:, 0]] * p2[:, powers[:, 1]] * p12[:, powers[:, 2]]
                out[sl] += (mon @ C) * np.exp(-al * a1 - be * a2)[:, None]
        return out


def frame(r1, r2, r12):
    """Vectors r⃗1 = r1 ẑ, r⃗2 in the xz plane (y = 0, x ≥ 0) and r⃗ = r⃗1 − r⃗2, from the three lengths.

    The x component r2 sin θ = 2·area/r1 comes from Heron's formula with the differences of the
    sides formed first, and the z components from factored differences of squares, so that the
    vectors stay accurate when r12 (or r1) is very small; sqrt(1 − cos²θ) would lose half the digits.
    """
    n = r1.size
    area4 = np.sqrt(np.maximum(0.0, (r1 + r2 + r12) * (r2 + r12 - r1) * (r1 + r12 - r2) * (r1 + r2 - r12)))
    x2 = area4 / (2 * r1)                                  # r2 sin θ  (4·area / (2 r1))
    z2 = (r1**2 + (r2 - r12) * (r2 + r12)) / (2 * r1)      # r2 cos θ
    zr = (r1**2 + (r12 - r2) * (r12 + r2)) / (2 * r1)      # z component of r⃗1 − r⃗2
    zero = np.zeros(n)
    v1 = np.stack([zero, zero, r1], axis=1)
    v2 = np.stack([x2, zero, z2], axis=1)
    vr = np.stack([-x2, zero, zr], axis=1)
    return v1, v2, vr


def cos_r1_r(r1, r2, r):
    """cos of the angle between r⃗1 and r⃗ = r⃗1 − r⃗2: (r1² + r² − r2²)/(2 r1 r), with the difference factored."""
    return (r1**2 + (r - r2) * (r + r2)) / (2 * r1 * r)


def local_quantities(ev, sym, r1, r2, r12):
    """Densities at the points, averaged over m for P states.

    Returns dict with rho (|Ψ|²), grad_r2 (|∇_r Ψ|²), grad_R2 (|∇_R Ψ|²),
    rgrad_R2 ((r̂·∇_R Ψ)²), grad1_2 + grad2_2 (|∇1Ψ|² + |∇2Ψ|²).
    """
    Fd = ev(r1, r2, r12)
    Fs = ev(r2, r1, r12)
    F, F1, F2, F12 = Fd.T
    G, G1, G2, G12 = Fs[:, 0], Fs[:, 2], Fs[:, 1], Fs[:, 3]  # G(r1,r2,r12) = F(r2,r1,r12)
    n = r1.size
    v1, v2, vr = frame(r1, r2, r12)
    u1 = v1 / r1[:, None]
    u2 = v2 / r2[:, None]
    ur = vr / r12[:, None]
    if sym == "S":
        P1, P2, P12 = F1 - G1, F2 - G2, F12 - G12
        psi = (F - G)[:, None]                                  # (n, 1): one "component"
        g1 = (P1[:, None] * u1 + P12[:, None] * ur)[:, None, :]  # (n, 1, 3)
        g2 = (P2[:, None] * u2 - P12[:, None] * ur)[:, None, :]
        ncomp = 1
    else:
        eye = np.eye(3)[None, :, :]                             # e_m as rows: (1, 3 m, 3 i)
        gradF1 = F1[:, None] * u1 + F12[:, None] * ur           # (n, 3)
        gradF2 = F2[:, None] * u2 - F12[:, None] * ur
        gradG1 = G1[:, None] * u1 + G12[:, None] * ur
        gradG2 = G2[:, None] * u2 - G12[:, None] * ur
        psi = v1 * F[:, None] - v2 * G[:, None]                 # (n, 3 m)
        g1 = (eye * F[:, None, None] + v1[:, :, None] * gradF1[:, None, :]
              - v2[:, :, None] * gradG1[:, None, :])
        g2 = (-eye * G[:, None, None] + v1[:, :, None] * gradF2[:, None, :]
              - v2[:, :, None] * gradG2[:, None, :])
        ncomp = 3
    gr = 0.5 * (g1 - g2)
    gR = g1 + g2
    rho = (psi**2).sum(axis=1) / ncomp
    out = {
        "rho": rho,
        "grad_r2": (gr**2).sum(axis=(1, 2)) / ncomp,
        "grad_R2": (gR**2).sum(axis=(1, 2)) / ncomp,
        "rgrad_R2": (np.einsum("nmi,ni->nm", gR, ur) ** 2).sum(axis=1) / ncomp,
        "grad12_2": ((g1**2).sum(axis=(1, 2)) + (g2**2).sum(axis=(1, 2))) / ncomp,
    }
    return out


def _integrands(loc, r1, r2, r):
    """Operator integrands (to be weighted and summed) at the points."""
    rho, gr2, gR2, rgR2 = loc["rho"], loc["grad_r2"], loc["grad_R2"], loc["rgrad_R2"]
    lnr = np.log(r) + EULER_GAMMA
    x = cos_r1_r(r1, r2, r)  # cos of the angle between r⃗1 and r⃗ = r⃗1 − r⃗2
    return {
        "norm": rho,
        "Q7": rho / r,
        "Q53": rho / r1,
        "Q9": rho / r**3,
        "Q10": rho / r**4,
        "Q59": rho / (r1 * r**3),
        "Q18": rho * x / (r1**2 * r**2),
        "Q58": rho * x * lnr / (r1**2 * r**2),
        "Q62": rho * (1 - 3 * x**2) / (r1**3 * r),
        "Q63": rho * (1 - 3 * x**2) * lnr / (r1**3 * r),
        "Q61": gR2 / r**3,
        "Q25": (3 * rgR2 - gR2) / r**3,
        "T": 0.5 * loc["grad12_2"],
        "T_rR": gr2 + 0.25 * gR2,
        "V_nuc": rho * (1 / r1 + 1 / r2),
    }


def expectation_values(state, n=16, rmax=90.0, q6t=None, chunk=20000):
    """Numerical expectation values for a TripletState (estimates; double precision).

    q6t: the exact Q6T, used in the counterterms of Q55 and Q60 (if None, the value fitted from
    the gradient density is used). All values are divided by the quadrature norm; the exact norm
    2π² xᵀSx is returned as a check.
    """
    ev = Evaluator(state.float_coefficients())
    r1, r2, r, w, idx, ro, wo = triangle_rule(n, rmax)
    nout = ro.size
    sums = {}
    h_rho = np.zeros(nout)
    h_gr = np.zeros(nout)
    for start in range(0, r1.size, chunk):
        sl = slice(start, start + chunk)
        loc = local_quantities(ev, state.sym, r1[sl], r2[sl], r[sl])
        for key, vals in _integrands(loc, r1[sl], r2[sl], r[sl]).items():
            sums[key] = sums.get(key, 0.0) + float(np.sum(w[sl] * vals))
        h_rho += np.bincount(idx[sl], weights=w[sl] * loc["rho"], minlength=nout)
        h_gr += np.bincount(idx[sl], weights=w[sl] * loc["grad_r2"], minlength=nout)
    norm = sums.pop("norm")
    res = {key: val / norm for key, val in sums.items()}
    res["norm_quadrature"] = norm
    res["norm_exact"] = 2 * math.pi**2 * float(state.s.mid())
    # Shell functions of r = r12: h(r) = ∫ density δ(r12 − r), so ⟨K(r)⟩ = ∫ h(r) K(r) dr.
    h_rho = h_rho / wo / norm
    h_gr = h_gr / wo / norm
    # C4a [D3] and checklist: f2 = lim h/r⁴ = Q6T/3; lim h_g/r² = Q6T (h_g from |∇_r Ψ|²).
    win = (ro > 1e-3) & (ro < 0.1)
    res["f2_from_density"] = float(np.polyfit(ro[win], h_rho[win] / ro[win] ** 4, 3)[-1])
    res["Q6T_from_gradient"] = float(np.polyfit(ro[win], h_gr[win] / ro[win] ** 2, 3)[-1])
    q6t_used = q6t if q6t is not None else res["Q6T_from_gradient"]
    f2 = q6t_used / 3
    inner = ro < 1.0
    lnr = np.log(ro) + EULER_GAMMA
    # Q54 = ∫ h (ln r + γ)/r⁴ dr: convergent; the ln r endpoint behaviour is subtracted on (0, 1),
    # using ∫₀¹ (ln r + γ) dr = γ − 1.
    res["Q54"] = float(np.sum(wo * (h_rho / ro**4 - np.where(inner, f2, 0.0)) * lnr) + f2 * (EULER_GAMMA - 1))
    # Q55 = lim_a [∫_a h/r⁵ dr + (Q6T/3)(γ + ln a)]   (C4a checklist, PYP20 lines 1891-1905)
    res["Q55"] = float(np.sum(wo * (h_rho / ro**5 - np.where(inner, f2 / ro, 0.0))) + f2 * EULER_GAMMA)
    # Q60 = lim_a [∫_a h_g/r³ dr + Q6T (γ + ln a)]   (C4a: as Q56 with f -> angular average of ∇ψ*·∇ψ)
    res["Q60"] = float(np.sum(wo * (h_gr / ro**3 - np.where(inner, q6t_used / ro, 0.0)))
                       + q6t_used * EULER_GAMMA)
    res["npoints"] = int(r1.size)
    return res


def symmetric_rule(n=12, rmax=90.0, power=4):
    """A rule that resolves singularities at r1 = 0 and at r2 = 0 alike (task H5).

    triangle_rule integrates r2 innermost, which resolves r1 → 0 well but r2 → 0 poorly. The
    mirrored rule (labels r1 and r2 exchanged; the measure 8π² r1 r2 r12 is symmetric) does the
    opposite. With the smooth partition χ = r2^p/(r1^p + r2^p), which vanishes like r2^p at r2 = 0,
    ∫ f = Σ_std w f χ + Σ_mirrored w f (1 − χ), and each part is integrated by the ordering that
    resolves its singularity. Returns r1, r2, r12, w, outer_index, ro, wo like triangle_rule.
    """
    r1, r2, r12, w, idx, ro, wo = triangle_rule(n, rmax)
    chi = r2**power / (r1**power + r2**power)
    # mirrored point P' = (r2, r1, r12) carries w(P)(1 − χ(P')) = w(P) χ(P)
    return (np.concatenate([r1, r2]), np.concatenate([r2, r1]), np.concatenate([r12, r12]),
            np.concatenate([w * chi, w * chi]), np.concatenate([idx, idx]), ro, wo)
