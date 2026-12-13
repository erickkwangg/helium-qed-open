"""Cartesian value, gradient and Hessian of the triplet wave functions at given points (task H5).

Double precision; results are estimates. For a point given by the triangle (r1, r2, r12), the frame
of quadrature.frame is used (r⃗1 on the z axis, r⃗2 in the xz plane). The six Cartesian coordinates
are X = (r⃗1, r⃗2). For a function f(u) of u = (r1, r2, r12) the chain rule gives

    ∂f/∂X_i      = Σ_a f_a J_ai,
    ∂²f/∂X_i∂X_j = Σ_ab f_ab J_ai J_bj + Σ_a f_a K_aij,

with J_a = ∂u_a/∂X and K_a = ∂²u_a/∂X∂X:
    r1:  J = (r̂1, 0),          K = [[(1 − r̂1 r̂1)/r1, 0], [0, 0]]
    r2:  J = (0, r̂2),          K = [[0, 0], [0, (1 − r̂2 r̂2)/r2]]
    r12: J = (r̂, −r̂),          K = [[M, −M], [−M, M]],  M = (1 − r̂ r̂)/r12,  r⃗ = r⃗1 − r⃗2.

The partial derivatives f_a, f_ab of F = Σ x φ are polynomials times the same exponentials and are
built exactly from the coefficients (Evaluator2). For S states Ψ = F(u) − F(u_sw); for P states
Ψ_m = r1_m F(u) − r2_m F(u_sw), whose Hessian follows from the product rule. Checked against
finite differences in tests/test_h5_operators.py.
"""

import numpy as np

from quadrature import frame

__all__ = ["Evaluator2", "cartesian_derivatives", "PARTIALS"]

# partial derivatives of F computed by Evaluator2: '' is F itself; '1' is ∂/∂r1, '12' is ∂/∂r12,
# '1,12' is ∂²/∂r1∂r12, etc.
PARTIALS = ["", "1", "2", "12", "1,1", "2,2", "12,12", "1,2", "1,12", "2,12"]
_INDEX = {"1": 0, "2": 1, "12": 2}


def _derive(coeffs, var, al, be):
    """d/dr_var of Σ c r1^a r2^b r12^c e^(−al r1 − be r2), as a new coefficient dict."""
    out = {}
    for (a, b, c), x in coeffs.items():
        if var == "1":
            if a:
                out[(a - 1, b, c)] = out.get((a - 1, b, c), 0.0) + a * x
            out[(a, b, c)] = out.get((a, b, c), 0.0) - al * x
        elif var == "2":
            if b:
                out[(a, b - 1, c)] = out.get((a, b - 1, c), 0.0) + b * x
            out[(a, b, c)] = out.get((a, b, c), 0.0) - be * x
        else:
            if c:
                out[(a, b, c - 1)] = out.get((a, b, c - 1), 0.0) + c * x
    return out


class Evaluator2:
    """F and its partial derivatives up to second order in (r1, r2, r12), in double precision."""

    def __init__(self, coefficients):
        self.groups = []
        for (alpha, beta), coeffs in coefficients.items():
            al, be = float(alpha), float(beta)
            polys = {}
            for name in PARTIALS:
                p = dict(coeffs)
                for var in (name.split(",") if name else []):
                    p = _derive(p, var, al, be)
                polys[name] = p
            mons = sorted(set().union(*[set(p) for p in polys.values()]))
            index = {m: k for k, m in enumerate(mons)}
            C = np.zeros((len(mons), len(PARTIALS)))
            for j, name in enumerate(PARTIALS):
                for m, x in polys[name].items():
                    C[index[m], j] += x
            self.groups.append((al, be, np.array(mons, dtype=int), C))

    def __call__(self, r1, r2, r12):
        """Array (npts, len(PARTIALS))."""
        out = np.zeros((r1.size, len(PARTIALS)))
        for al, be, powers, C in self.groups:
            top = powers.max(axis=0)
            p1 = r1[:, None] ** np.arange(top[0] + 1)
            p2 = r2[:, None] ** np.arange(top[1] + 1)
            p12 = r12[:, None] ** np.arange(top[2] + 1)
            mon = p1[:, powers[:, 0]] * p2[:, powers[:, 1]] * p12[:, powers[:, 2]]
            out += (mon @ C) * np.exp(-al * r1 - be * r2)[:, None]
        return out


def _chain(vals, J, K):
    """Value, gradient (n, 6) and Hessian (n, 6, 6) of f from its u-partials."""
    f = vals[:, 0]
    d1 = vals[:, 1:4]                          # f_a, a = r1, r2, r12
    d2 = np.zeros((vals.shape[0], 3, 3))
    for name, (a, b) in (("1,1", (0, 0)), ("2,2", (1, 1)), ("12,12", (2, 2)),
                         ("1,2", (0, 1)), ("1,12", (0, 2)), ("2,12", (1, 2))):
        v = vals[:, PARTIALS.index(name)]
        d2[:, a, b] = v
        d2[:, b, a] = v
    grad = np.einsum("na,nai->ni", d1, J)
    hess = np.einsum("nab,nai,nbj->nij", d2, J, J) + np.einsum("na,naij->nij", d1, K)
    return f, grad, hess


def _swap_partials(vals):
    """u-partials of G(r1, r2, r12) = F(r2, r1, r12) from F's partials evaluated at (r2, r1, r12)."""
    rename = {"": "", "1": "2", "2": "1", "12": "12", "1,1": "2,2", "2,2": "1,1", "12,12": "12,12",
              "1,2": "1,2", "1,12": "2,12", "2,12": "1,12"}
    out = np.empty_like(vals)
    for j, name in enumerate(PARTIALS):
        out[:, j] = vals[:, PARTIALS.index(rename[name])]
    return out


def cartesian_derivatives(ev, sym, r1, r2, r12):
    """Ψ (n, m), ∇Ψ (n, m, 6) and Hessian (n, m, 6, 6) in the 6 Cartesian coordinates (r⃗1, r⃗2).

    m runs over 1 component for S states and 3 (x, y, z) for P states.
    """
    n = r1.size
    v1, v2, vr = frame(r1, r2, r12)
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
    F, gF, hF = _chain(ev(r1, r2, r12), J, K)
    G, gG, hG = _chain(_swap_partials(ev(r2, r1, r12)), J, K)
    if sym == "S":
        return (F - G)[:, None], (gF - gG)[:, None, :], (hF - hG)[:, None, :, :]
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
