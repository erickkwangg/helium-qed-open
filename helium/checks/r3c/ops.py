"""R3c (blind checker): first-order m alpha^6 operators of P06 eq. (08) for helium 2³S, own code.

Written for the blind check R3c without opening helium/w2/, R3's notes or the lead's tests. The
formulas are read from P06 = K. Pachucki, Phys. Rev. A 74, 062510 (2006), arXiv:physics/0610122v3
(LaTeX source h6hel.tex, dated 14 Nov 2007): eq. label `08` (the operators of E^(6)), `03` (H^(4)),
and the E_R1, E_R2 formulas after eq. label `11`. Double-precision numerics: every number here is an
**estimate**; its uncertainty comes from basis-size convergence (and quadrature checks).

Wave function: Psi = F(r1, r2, r) - F(r2, r1, r), F = sum_f x_f r1^a r2^b r^c exp(-alpha r1 - beta r2),
from helium/wavefunctions/solver.py (task S8, shared) via solve_states.py.

Quadrature (my own scheme; not helium/wavefunctions/quadrature.py): the measure is
d^3r1 d^3r2 = 8 pi^2 r1 r2 r dr1 dr2 dr on |r1 - r2| < r < r1 + r2. Variables: R = max(r1, r2)
(composite Gauss-Legendre), q = min/max in (0, 1) (composite Gauss-Legendre, panels refined
geometrically toward q = 1, where the electrons can meet), and t = ln r on [ln R(1-q), ln R(1+q)]
(Gauss-Legendre), which resolves the 1/r^2 and 1/r^3 peaks at coalescence. Both orderings r1 < r2
and r1 > r2 are summed (the second is the first with r1 and r2 exchanged).

Cartesian derivatives: in the frame r1_vec = r1 z, r2_vec in the xz plane; gradient and Hessian in the
six coordinates (r1_vec, r2_vec) by the chain rule from the partials in (r1, r2, r).
"""
import json
import math

import numpy as np
from numpy.polynomial.legendre import leggauss

# --------------------------------------------------------------------------------------------
# wave function


def load_state(path):
    with open(path) as fh:
        d = json.load(fh)
    prims = d["primitives"]
    x = np.array([float(v) for v in d["x"]])
    groups = {}
    omega = d["omega"]
    for (a, b, c, al, be), xv in zip(prims, x):
        key = (al, be)
        if key not in groups:
            groups[key] = np.zeros((omega + 1, omega + 1, omega + 1))
        groups[key][a, b, c] += xv
    out = []
    for (al, be), C in groups.items():
        out.append((_frac(al), _frac(be), C))
    norm_exact = 2.0 * math.pi ** 2 * float(d["xSx"])
    return {"groups": out, "E": float(d["energy"]), "norm": norm_exact, "omega": omega,
            "N": d["N"], "kind": d["kind"], "x": x, "prims": prims}


def _frac(s):
    if "/" in s:
        p, q = s.split("/")
        return int(p) / int(q)
    return float(s)


def _dtensor(C, axis):
    """Coefficient tensor of the derivative of the polynomial sum C[a,b,c] r1^a r2^b r^c."""
    n = C.shape[axis]
    D = np.zeros_like(C)
    idx = np.arange(1, n)
    sl_src = [slice(None)] * 3
    sl_dst = [slice(None)] * 3
    sl_src[axis] = slice(1, n)
    sl_dst[axis] = slice(0, n - 1)
    shape = [1, 1, 1]
    shape[axis] = n - 1
    D[tuple(sl_dst)] = C[tuple(sl_src)] * idx.reshape(shape)
    return D


DERIVS = ["0", "1", "2", "r", "11", "22", "rr", "12", "1r", "2r"]


def _poly_eval(tensors, r1, r2, r):
    """Evaluate several coefficient tensors (k, n, n, n) at points; returns (k, M)."""
    k, n = tensors.shape[0], tensors.shape[1]
    P1 = np.power.outer(r1, np.arange(n)).T  # (n, M)
    P2 = np.power.outer(r2, np.arange(n)).T
    P3 = np.power.outer(r, np.arange(n)).T
    # stage 1: contract a
    T = tensors.transpose(0, 2, 3, 1).reshape(k * n * n, n) @ P1  # (k*n*n, M) over (b, c)
    T = T.reshape(k, n, n, -1)
    U = np.einsum("kbcm,bm->kcm", T, P2)
    return np.einsum("kcm,cm->km", U, P3)


def F_partials(state, r1, r2, r):
    """Partials of F = sum x phi in (r1, r2, r): dict over DERIVS, arrays of shape (M,)."""
    out = {d: np.zeros_like(r1) for d in DERIVS}
    for al, be, C in state["groups"]:
        C1 = _dtensor(C, 0)
        C2 = _dtensor(C, 1)
        Cr = _dtensor(C, 2)
        stack = np.stack([C, C1, C2, Cr, _dtensor(C1, 0), _dtensor(C2, 1), _dtensor(Cr, 2),
                          _dtensor(C1, 1), _dtensor(C1, 2), _dtensor(C2, 2)])
        P = dict(zip(DERIVS, _poly_eval(stack, r1, r2, r)))
        E = np.exp(-al * r1 - be * r2)
        out["0"] += E * P["0"]
        out["1"] += E * (P["1"] - al * P["0"])
        out["2"] += E * (P["2"] - be * P["0"])
        out["r"] += E * P["r"]
        out["11"] += E * (P["11"] - 2 * al * P["1"] + al * al * P["0"])
        out["22"] += E * (P["22"] - 2 * be * P["2"] + be * be * P["0"])
        out["rr"] += E * P["rr"]
        out["12"] += E * (P["12"] - be * P["1"] - al * P["2"] + al * be * P["0"])
        out["1r"] += E * (P["1r"] - al * P["r"])
        out["2r"] += E * (P["2r"] - be * P["r"])
    return out


SWAP = {"0": "0", "1": "2", "2": "1", "r": "r", "11": "22", "22": "11", "rr": "rr", "12": "12",
        "1r": "2r", "2r": "1r"}


def psi_partials(state, r1, r2, r):
    """Partials of Psi(r1, r2, r) = F(r1, r2, r) - F(r2, r1, r) in (r1, r2, r)."""
    A = F_partials(state, r1, r2, r)
    B = F_partials(state, r2, r1, r)
    return {d: A[d] - B[SWAP[d]] for d in DERIVS}


# --------------------------------------------------------------------------------------------
# Cartesian value, gradient and Hessian


def cartesian(p, r1, r2, r):
    """Psi, gradient (M, 6) and Hessian (M, 6, 6) in (r1_vec, r2_vec), plus the frame vectors."""
    M = r1.shape[0]
    cos12 = (r1 * r1 + r2 * r2 - r * r) / (2 * r1 * r2)
    cos12 = np.clip(cos12, -1.0, 1.0)
    sin12 = np.sqrt(np.maximum(0.0, 1 - cos12 * cos12))
    v1 = np.zeros((M, 3))
    v1[:, 2] = r1
    v2 = np.zeros((M, 3))
    v2[:, 0] = r2 * sin12
    v2[:, 2] = r2 * cos12
    vr = v1 - v2
    n1 = v1 / r1[:, None]
    n2 = v2 / r2[:, None]
    nr = vr / r[:, None]
    J = np.zeros((3, M, 6))
    J[0, :, 0:3] = n1
    J[1, :, 3:6] = n2
    J[2, :, 0:3] = nr
    J[2, :, 3:6] = -nr
    I3 = np.eye(3)
    K = np.zeros((3, M, 6, 6))
    K[0, :, 0:3, 0:3] = (I3[None] - n1[:, :, None] * n1[:, None, :]) / r1[:, None, None]
    K[1, :, 3:6, 3:6] = (I3[None] - n2[:, :, None] * n2[:, None, :]) / r2[:, None, None]
    Mr = (I3[None] - nr[:, :, None] * nr[:, None, :]) / r[:, None, None]
    K[2, :, 0:3, 0:3] = Mr
    K[2, :, 3:6, 3:6] = Mr
    K[2, :, 0:3, 3:6] = -Mr
    K[2, :, 3:6, 0:3] = -Mr
    first = [p["1"], p["2"], p["r"]]
    second = [[p["11"], p["12"], p["1r"]], [p["12"], p["22"], p["2r"]], [p["1r"], p["2r"], p["rr"]]]
    grad = sum(first[a][:, None] * J[a] for a in range(3))
    hess = np.zeros((M, 6, 6))
    for a in range(3):
        hess += first[a][:, None, None] * K[a]
        for b in range(3):
            hess += second[a][b][:, None, None] * (J[a][:, :, None] * J[b][:, None, :])
    return p["0"], grad, hess, v1, v2, vr


# --------------------------------------------------------------------------------------------
# quadrature


def _gl(n, lo, hi):
    x, w = leggauss(n)
    return 0.5 * (hi - lo) * x + 0.5 * (hi + lo), 0.5 * (hi - lo) * w


def _composite(breaks, n):
    xs, ws = [], []
    for lo, hi in zip(breaks[:-1], breaks[1:]):
        x, w = _gl(n, lo, hi)
        xs.append(x)
        ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


R_BREAKS = [0, 0.125, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5.5, 7.5, 10, 13, 17, 22, 28, 35, 43, 52, 62]


def rule(nR=16, nq=16, nr=32, q_levels=12, R_breaks=None, graded0=0):
    """Points (r1, r2, r) and weights (with 8 pi^2 r1 r2 r) for the ordering r1 < r2.

    graded0 > 0 adds geometric breakpoints 2^-k (k = 3..graded0) toward R = 0 and q = 0, for basis
    functions with large exponents (the 'ladder' basis)."""
    Rb = list(R_BREAKS if R_breaks is None else R_breaks)
    low = [0.5 ** k for k in range(graded0, 2, -1)] if graded0 else []
    if low:
        Rb = [0.0] + low + [v for v in Rb if v > low[-1]]
    R, wR = _composite(Rb, nR)
    qb = [0.0] + [0.5 ** k for k in range(graded0, 2, -1)] + [0.25, 0.5] + \
        [1 - 0.5 ** k for k in range(2, q_levels + 1)] + [1.0]
    q, wq = _composite(qb, nq)
    t, wt = leggauss(nr)
    pts, wts = [], []
    for Ri, wRi in zip(R, wR):
        lo = np.log(Ri * (1 - q))
        hi = np.log(Ri * (1 + q))
        T = 0.5 * (hi - lo)[:, None] * t[None, :] + 0.5 * (hi + lo)[:, None]
        WT = 0.5 * (hi - lo)[:, None] * wt[None, :]
        rr = np.exp(T)
        r1 = np.repeat((q * Ri)[:, None], nr, axis=1)
        r2 = np.full_like(rr, Ri)
        w = (wRi * Ri * wq)[:, None] * WT * rr  # dR, dr1 = R dq, dr = r dt
        w = w * 8 * math.pi ** 2 * r1 * r2 * rr
        pts.append(np.stack([r1.ravel(), r2.ravel(), rr.ravel()]))
        wts.append(w.ravel())
    P = np.concatenate(pts, axis=1)
    return P[0], P[1], P[2], np.concatenate(wts)


# --------------------------------------------------------------------------------------------
# integrands

NAMES = ["norm", "T", "1/r1", "1/r", "1/r^2", "1/r^3", "1/r1^2", "1/(r1 r2)", "1/(r1 r)",
         "1/(r1 r2 r)", "1/(r1^2 r2)", "1/(r1^2 r)", "1/(r1 r^2)", "Q18", "Q19", "Q20",
         "Q21", "Q22", "Q23", "Q24", "Q25", "Q26", "p1^4", "Q27", "Q28", "Q29", "Q30", "OO"]


def integrands(state, r1, r2, r):
    p = psi_partials(state, r1, r2, r)
    psi, g, H, v1, v2, vr = cartesian(p, r1, r2, r)
    g1, g2 = g[:, 0:3], g[:, 3:6]
    gP = g1 + g2
    n = vr / r[:, None]
    A = H[:, 0:3, 3:6]
    lap1 = np.trace(H[:, 0:3, 0:3], axis1=1, axis2=2)
    lap2 = np.trace(H[:, 3:6, 3:6], axis1=1, axis2=2)
    rho = psi * psi
    dot = lambda a, b: np.einsum("mi,mi->m", a, b)
    g1n, g2n, gPn = dot(g1, n), dot(g2, n), dot(gP, n)
    r1dotr = dot(v1, vr)
    r2dotr = dot(v2, vr)
    r1dotr2 = dot(v1, v2)
    g2r1 = dot(g2, v1)
    g2r = dot(g2, vr)
    An = np.einsum("mij,mj->mi", A, n)
    Atn = np.einsum("mji,mj->mi", A, n)
    nAn = dot(n, An)
    cross = np.stack([A[:, 1, 2] - A[:, 2, 1], A[:, 2, 0] - A[:, 0, 2], A[:, 0, 1] - A[:, 1, 0]],
                     axis=1)
    out = {
        "norm": rho,
        "T": 0.5 * (dot(g1, g1) + dot(g2, g2)),
        "1/r1": rho / r1,
        "1/r": rho / r,
        "1/r^2": rho / r ** 2,
        "1/r^3": rho / r ** 3,
        "1/r1^2": rho / r1 ** 2,
        "1/(r1 r2)": rho / (r1 * r2),
        "1/(r1 r)": rho / (r1 * r),
        "1/(r1 r2 r)": rho / (r1 * r2 * r),
        "1/(r1^2 r2)": rho / (r1 ** 2 * r2),
        "1/(r1^2 r)": rho / (r1 ** 2 * r),
        "1/(r1 r^2)": rho / (r1 * r ** 2),
        "Q18": rho * r1dotr / (r1 ** 3 * r ** 3),
        "Q19": rho * r1dotr / (r1 ** 3 * r ** 2),
        "Q20": rho * (r1dotr * r2dotr - 3 * r1dotr2 * r ** 2) / (r1 ** 3 * r2 ** 3 * r),
        "Q21": dot(g2, g2) / r1 ** 2,
        "Q22": dot(g1, g1) / r1 ** 2,
        "Q23": dot(g1, g1) / r ** 2,
        "Q24": (g1n * g2n + dot(g1, g2)) / (r1 * r),
        "Q25": (3 * gPn ** 2 - dot(gP, gP)) / r ** 3,
        "Q26": (dot(g2, g2) * r1dotr - 2 * g2r1 * g2r - r1dotr * g2r ** 2 / r ** 2) / (r1 ** 3 * r),
        "p1^4": lap1 ** 2,
        "Q27": lap1 * lap2,
        "Q28": lap1 * lap2 / r1,
        "Q29": dot(cross, cross) / r,
        "Q30": (-dot(Atn, Atn) - dot(An, An) + 3 * nAn ** 2) / r,
        "OO": (dot(g1, g2) + g1n * g2n) / r,
    }
    return out


def expectation_values(state, quad, chunk=40000):
    r1, r2, r, w = quad
    tot = {k: 0.0 for k in NAMES}
    for order in (0, 1):  # r1 < r2, then r1 > r2 (same points with r1 and r2 exchanged)
        a, b = (r1, r2) if order == 0 else (r2, r1)
        for s in range(0, len(w), chunk):
            sl = slice(s, s + chunk)
            vals = integrands(state, a[sl], b[sl], r[sl])
            for k in NAMES:
                tot[k] += float(np.dot(w[sl], vals[k]))
    norm = tot["norm"]
    return {k: (v / norm if k != "norm" else v) for k, v in tot.items()}


# --------------------------------------------------------------------------------------------
# delta-function terms (one-dimensional integrals at r1 = 0 and at r = 0)


def delta_terms(state, n=48):
    """Q1 = <4 pi delta(r1)>, Q3 = <4 pi delta(r1)/r2>, Q4 = <4 pi delta(r1) p2^2>,
    Q6p = <4 pi p delta(r) p> with p = (p1 - p2)/2; normalized with the quadrature-free norm."""
    x, w = _composite(R_BREAKS, n)
    z = np.zeros_like(x)
    # g0(rho) = Psi(r1 = 0, r2 = rho, r = rho); g0' = d/drho
    A = F_partials(state, z, x, x)      # F at (0, rho, rho)
    B = F_partials(state, x, z, x)      # F at (rho, 0, rho)
    g0 = A["0"] - B["0"]
    dg0 = (A["2"] + A["r"]) - (B["1"] + B["r"])
    # Psi_1 at (R, R, 0): F_1(R, R, 0) - F_2(R, R, 0)
    C = F_partials(state, x, x, z)
    psi1 = C["1"] - C["2"]
    norm = state["norm"]
    f = 16 * math.pi ** 2 / norm
    return {
        "Q1": f * float(np.dot(w, x * x * g0 * g0)),
        "Q3": f * float(np.dot(w, x * g0 * g0)),
        "Q4": f * float(np.dot(w, x * x * dg0 * dg0)),
        "Q6p": f * float(np.dot(w, x * x * psi1 * psi1)),
    }
