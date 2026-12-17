"""R3c (blind checker), run 11: the matrix elements of E_D's coalescence function (NOTES.md 5v). No E_D value is formed here.

derive_ed_coal.py shows that chi_D = chi_y + chi_z,

    chi_y = P[r r] y,   y = psi/(8 r^3),        chi_z = P[M] z,   z = (psi_1 - psi_2)/(8 (r1 + r2) r),   M = r1 r1 - r2 r2,

answers the 1/r^2 part of E_D's source Q_D psi = -(3/2) P[r r] psi/r^5 where the electrons meet (with coefficient 1 each),
so that what is left grows only like 1/r. Both are antisymmetric (³Dᵉ), bounded, and finite at the nuclei. They are added
to de.py's response basis with free coefficients (one for chi_D, or one each for chi_y and chi_z). Their elements:

  a_k  = <F_k|H - E|chi> = Int chi : (H - E) F_k     (Green's identity; (H - E) F_k from de.py's channel couplings, exact
                                                        partials of the basis function; chi needs no derivative),
  beta = Int chi : Q_D psi,                           alpha = <chi|H - E|chi>  (gradient form, Cartesian, below).

chi : (sum_c P[t_c] g_c) = sum_c g_c (y w_c + z v_c), with w_c = P[t_c] : P[r r] (run_ed.w_values) and v_c = P[t_c] : P[M]
in forms that keep their accuracy where the electrons meet (p = r1 . r2, ds = r1^2 - r2^2, u1 = r1 . r, u2 = r2 . r):
    v_1 = u1 (r1^2 + p) - ds r1^2/3,   v_2 = u2 (p + r2^2) - ds r2^2/3,   v_3 = (4/3) p ds
(tests: against de.CONTRACTIONS). For beta: P[r r] : P[r r] = (2/3) r^4 and P[M] : P[r r] = (2/3) ds r^2.

Gradient form, for tensor fields F = sum_m P[X_m] f_m (X_m one of t_1, t_2, t_3, r r, M; f_m a function of r1, r2, r):
    k(F, G) = Int { (1/2) sum_{e = 1, 2} sum_alpha d_{e alpha} F : d_{e alpha} G + (V - E) F : G },
built point by point in the frame r1 = (0, 0, r1), r = r (sin th, 0, cos th), r2 = r1 - r, with cos th and sin th in
factored forms (no cancellation where the electrons meet), d_{e alpha} P[X] = delta u + u delta - (2/3) delta u_alpha for
the vector u of X and electron e, and grad_1 f = f_1 r1-hat + f_r r-hat, grad_2 f = f_2 r2-hat - f_r r-hat. The tests check
k against de.py's exact pi^2 (H - E S) for ordinary basis functions, and a_k against the gradient form (Green's identity).
Units: those of run_ed (b_k = Int F_k : Q_D psi dtau with the 8 pi^2 r1 r2 r measure; de.py's matrices times pi^2).
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ops  # noqa: E402
import run_ed  # noqa: E402

Z = 2.0


def chi_parts(state, x1, x2, x):
    """y, z (normalized psi, the factors 1/8 included) and their partials: two tuples (v, v_1, v_2, v_r)."""
    p = ops.psi_partials(state, x1, x2, x)
    n8 = 1.0 / (8.0 * math.sqrt(state["norm"]))
    x3 = x ** 3
    y = n8 * p["0"] / x3
    y1, y2 = n8 * p["1"] / x3, n8 * p["2"] / x3
    yr = n8 * (p["r"] / x3 - 3 * p["0"] / (x3 * x))
    sg = x1 + x2
    d = p["1"] - p["2"]
    den = sg * x
    z = n8 * d / den
    z1 = n8 * ((p["11"] - p["12"]) / den - d / (sg * den))
    z2 = n8 * ((p["12"] - p["22"]) / den - d / (sg * den))
    zr = n8 * ((p["1r"] - p["2r"]) / den - d / (den * x))
    return (y, y1, y2, yr), (z, z1, z2, zr)


def v_values(x1, x2, x):
    """v_c = P[t_c] : P[M], M = r1 r1 - r2 r2, in the stable forms above."""
    ds = (x1 - x2) * (x1 + x2)
    r2 = x * x
    u1 = (ds + r2) / 2
    u2 = (ds - r2) / 2
    p = (x1 * x1 + x2 * x2 - r2) / 2
    return u1 * (x1 * x1 + p) - ds * x1 * x1 / 3, u2 * (p + x2 * x2) - ds * x2 * x2 / 3, 4 * p * ds / 3


# ------------------------------------------------------------------------------------------------------------------
# (H - E) F_k in channel form, from de.py's couplings, with the exact partials of the basis function


def _phi(a, b, c, al, be, x1, x2, x):
    """phi = r1^a r2^b r^c exp(-al r1 - be r2) and its partials, each (N, M): dict."""
    P = np.exp(a[:, None] * np.log(x1) + b[:, None] * np.log(x2) + c[:, None] * np.log(x) - al[:, None] * x1
               - be[:, None] * x2)
    d1 = a[:, None] / x1 - al[:, None]
    d2 = b[:, None] / x2 - be[:, None]
    dr = c[:, None] / x
    return {"0": P, "1": d1 * P, "2": d2 * P, "r": dr * P, "11": (d1 ** 2 - a[:, None] / x1 ** 2) * P,
            "22": (d2 ** 2 - b[:, None] / x2 ** 2) * P, "rr": (dr ** 2 - c[:, None] / x ** 2) * P,
            "1r": d1 * dr * P, "2r": d2 * dr * P}


def _hs_minus_e(f, x1, x2, x, E):
    """(H_S - E) f, H_S the S-form of H (derive_pe.py, identity (0))."""
    c1 = ((x1 - x2) * (x1 + x2) + x ** 2) / (2 * x1 * x)
    c2 = ((x1 - x2) * (x1 + x2) - x ** 2) / (2 * x2 * x)
    lap1 = f["11"] + 2 * f["1"] / x1 + f["rr"] + 2 * f["r"] / x + 2 * c1 * f["1r"]
    lap2 = f["22"] + 2 * f["2"] / x2 + f["rr"] + 2 * f["r"] / x - 2 * c2 * f["2r"]
    V = -Z / x1 - Z / x2 + 1 / x
    return -0.5 * (lap1 + lap2) + (V - E) * f["0"]


def _arrays(basis):
    kinds = np.array([k for k, _ in basis])
    a = np.array([f.a for _, f in basis], dtype=float)
    b = np.array([f.b for _, f in basis], dtype=float)
    c = np.array([f.c for _, f in basis], dtype=float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for _, f in basis])
    be = np.array([float(f.beta.p) / float(f.beta.q) for _, f in basis])
    return kinds, a, b, c, al, be


def heff_channels(arrs, x1, x2, x, E):
    """Channels g_1, g_2, g_3 of (H - E) F_k (each (N, M)) for de.py's basis functions (kinds 1 and 3)."""
    kinds, a, b, c, al, be = arrs
    ph = _phi(a, b, c, al, be, x1, x2, x)
    ps = _phi(b, a, c, be, al, x1, x2, x)          # phi_k(2, 1) as a function of (r1, r2, r)
    one = (kinds == 1)[:, None]
    # kind 1: F = P[t_1] phi - P[t_2] phi^s
    g1_k1 = _hs_minus_e(ph, x1, x2, x, E) - 2 * ph["1"] / x1 - 2 * ph["r"] / x
    g2_k1 = -(_hs_minus_e(ps, x1, x2, x, E) - 2 * ps["2"] / x2 - 2 * ps["r"] / x)
    g3_k1 = (ph["r"] - ps["r"]) / x
    # kind 3: G = P[t_3] f, f = phi - phi^s
    f = {k: ph[k] - ps[k] for k in ph}
    g12_k3 = 2 * f["r"] / x
    g3_k3 = _hs_minus_e(f, x1, x2, x, E) - f["1"] / x1 - f["2"] / x2 - 2 * f["r"] / x
    return (np.where(one, g1_k1, g12_k3), np.where(one, g2_k1, g12_k3), np.where(one, g3_k1, g3_k3))


def b_and_a(state, basis, quad, chunk=10000):
    """b_k (run_ed's source vector), a_y, a_z (N each), beta_y, beta_z: one pass over the rule's points."""
    E = state["E"]
    arrs = _arrays(basis)
    kinds, a, b, c, al, be = arrs
    one = (kinds == 1)[:, None]
    r1q, r2q, rq, wq = quad
    nb = len(basis)
    bv, ay, az = np.zeros(nb), np.zeros(nb), np.zeros(nb)
    beta_y = beta_z = 0.0
    nrm = 1.0 / math.sqrt(state["norm"])
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            (y, *_), (z, *_) = chi_parts(state, x1, x2, x)
            w1, w2, w3 = run_ed.w_values(x1, x2, x)
            v1, v2, v3 = v_values(x1, x2, x)
            g1, g2, g3 = heff_channels(arrs, x1, x2, x, E)
            ay += (g1 * w1 + g2 * w2 + g3 * w3) @ (wt * y)
            az += (g1 * v1 + g2 * v2 + g3 * v3) @ (wt * z)
            psi = ops.psi_partials(state, x1, x2, x)["0"] * nrm
            src = -1.5 * psi / x ** 5
            ph = np.exp(a[:, None] * np.log(x1) + b[:, None] * np.log(x2) + c[:, None] * np.log(x) - al[:, None] * x1
                        - be[:, None] * x2)
            phs = np.exp(b[:, None] * np.log(x1) + a[:, None] * np.log(x2) + c[:, None] * np.log(x) - be[:, None] * x1
                         - al[:, None] * x2)
            bv += np.where(one, w1 * ph - w2 * phs, w3 * (ph - phs)) @ (wt * src)
            ds = (x1 - x2) * (x1 + x2)
            beta_y += np.sum(wt * src * y * (2.0 / 3.0) * x ** 4)
            beta_z += np.sum(wt * src * z * (2.0 / 3.0) * ds * x ** 2)
    return bv, ay, az, beta_y, beta_z


# ------------------------------------------------------------------------------------------------------------------
# Run 12 (NOTES.md 5y): chi_D times a damping factor g(r) = (1 + gamma r)^-k, which is 1 + O(r) where the electrons meet
# (derive_ed_coal.check_damping: the 1/r^2 cancellation is kept) and makes chi fall faster where one electron is far.


def damp(x, d):
    """g(r) and dg/dr for d = (gamma, k); d None: g = 1."""
    if d is None:
        return np.ones_like(x), np.zeros_like(x)
    gam, k = float(d[0]), float(d[1])
    base = 1.0 + gam * x
    g = base ** (-k)
    return g, -k * gam * g / base


def damped_parts(parts, g, gp):
    """(f, f_1, f_2, f_r) of g(r) f."""
    f, f1, f2, fr = parts
    return g * f, g * f1, g * f2, g * fr + gp * f


def a_beta_damped(state, basis, quad, damps, chunk=10000):
    """a_y, a_z (D, N) and beta (D, 2) of g_d chi_y and g_d chi_z for each d in damps, in one pass over the rule's points
    (as b_and_a, without b)."""
    E = state["E"]
    arrs = _arrays(basis)
    r1q, r2q, rq, wq = quad
    D, nb = len(damps), len(basis)
    ay, az, beta = np.zeros((D, nb)), np.zeros((D, nb)), np.zeros((D, 2))
    nrm = 1.0 / math.sqrt(state["norm"])
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            (y, *_), (z, *_) = chi_parts(state, x1, x2, x)
            G = np.stack([damp(x, d)[0] for d in damps], axis=1)                  # (M, D)
            w1, w2, w3 = run_ed.w_values(x1, x2, x)
            v1, v2, v3 = v_values(x1, x2, x)
            g1, g2, g3 = heff_channels(arrs, x1, x2, x, E)
            ay += ((g1 * w1 + g2 * w2 + g3 * w3) @ ((wt * y)[:, None] * G)).T
            az += ((g1 * v1 + g2 * v2 + g3 * v3) @ ((wt * z)[:, None] * G)).T
            psi = ops.psi_partials(state, x1, x2, x)["0"] * nrm
            src = -1.5 * psi / x ** 5
            ds = (x1 - x2) * (x1 + x2)
            beta[:, 0] += (wt * src * y * (2.0 / 3.0) * x ** 4) @ G
            beta[:, 1] += (wt * src * z * (2.0 / 3.0) * ds * x ** 2) @ G
    return ay, az, beta


def chi_fields_damped(state, x1, x2, x, vecs, d):
    """chi_y and chi_z times g(r), as fields (value, gradient)."""
    yp, zp = chi_parts(state, x1, x2, x)
    g, gp = damp(x, d)
    return (field([("rr", damped_parts(yp, g, gp))], x1, x2, x, vecs),
            field([("M", damped_parts(zp, g, gp))], x1, x2, x, vecs))


def alpha_damped(state, quad, damps, chunk=20000):
    """alpha (D, 2, 2) of (g_d chi_y, g_d chi_z) by the gradient form, for each d in damps."""
    E = state["E"]
    r1q, r2q, rq, wq = quad
    out = np.zeros((len(damps), 2, 2))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            vecs = frame(x1, x2, x)
            yp, zp = chi_parts(state, x1, x2, x)
            for i, d in enumerate(damps):
                g, gp = damp(x, d)
                Fy = field([("rr", damped_parts(yp, g, gp))], x1, x2, x, vecs)
                Fz = field([("M", damped_parts(zp, g, gp))], x1, x2, x, vecs)
                out[i, 0, 0] += wt @ k_density(Fy, Fy, x1, x2, x, E)
                out[i, 0, 1] += wt @ k_density(Fy, Fz, x1, x2, x, E)
                out[i, 1, 1] += wt @ k_density(Fz, Fz, x1, x2, x, E)
    out[:, 1, 0] = out[:, 0, 1]
    return out


def alpha_family(state, quad, damps, chunk=20000):
    """Run 12 (NOTES.md 5aa): the full gradient-form matrix (2D x 2D) of the functions g_d chi_y, g_d chi_z, ordered
    [(y, d_0), (z, d_0), (y, d_1), ...]; its 2 x 2 diagonal blocks are alpha_damped's."""
    E = state["E"]
    r1q, r2q, rq, wq = quad
    n = 2 * len(damps)
    out = np.zeros((n, n))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            vecs = frame(x1, x2, x)
            yp, zp = chi_parts(state, x1, x2, x)
            fs = []
            for d in damps:
                g, gp = damp(x, d)
                fs.append(field([("rr", damped_parts(yp, g, gp))], x1, x2, x, vecs))
                fs.append(field([("M", damped_parts(zp, g, gp))], x1, x2, x, vecs))
            for i in range(n):
                for j in range(i, n):
                    out[i, j] += wt @ k_density(fs[i], fs[j], x1, x2, x, E)
    return np.triu(out) + np.triu(out, 1).T


# ------------------------------------------------------------------------------------------------------------------
# Cartesian gradient form


def frame(x1, x2, x):
    """r1, r2, r (each (M, 3)) in the frame r1 = (0, 0, r1), r = r (sin th, 0, cos th), r2 = r1 - r."""
    ct = ((x1 - x2) * (x1 + x2) + x * x) / (2 * x1 * x)
    one_m = (x2 - x1 + x) * (x2 + x1 - x) / (2 * x1 * x)
    one_p = (x1 + x - x2) * (x1 + x + x2) / (2 * x1 * x)
    st = np.sqrt(np.maximum(one_m * one_p, 0.0))
    zero = np.zeros_like(x1)
    rv = np.stack([x * st, zero, x * ct], axis=1)
    r1v = np.stack([zero, zero, x1], axis=1)
    r2v = r1v - rv
    return r1v, r2v, rv


_EYE = np.eye(3)


def _tensor_and_grad(kind, r1v, r2v, rv):
    """P[X] (M, 3, 3) and d_{e alpha} P[X] (M, 6, 3, 3) for X = t1, t2, t3, rr or M."""
    if kind == "t1":
        X, us = np.einsum("mi,mj->mij", r1v, r1v), (r1v, None)
    elif kind == "t2":
        X, us = np.einsum("mi,mj->mij", r2v, r2v), (None, r2v)
    elif kind == "t3":
        X, us = np.einsum("mi,mj->mij", r1v, r2v), (r2v, r1v)
        X = X + X.transpose(0, 2, 1)
    elif kind == "rr":
        X, us = np.einsum("mi,mj->mij", rv, rv), (rv, -rv)
    elif kind == "M":
        Rv = r1v - 0.5 * rv
        X = np.einsum("mi,mj->mij", Rv, rv)
        X, us = X + X.transpose(0, 2, 1), (r1v, -r2v)
    else:
        raise ValueError(kind)
    tr = np.trace(X, axis1=1, axis2=2)
    PX = X - tr[:, None, None] * _EYE / 3
    M = len(r1v)
    dP = np.zeros((M, 6, 3, 3))
    for e, u in enumerate(us):
        if u is None:
            continue
        for al in range(3):
            d = np.zeros((M, 3, 3))
            d[:, al, :] += u
            d[:, :, al] += u
            d -= (2.0 / 3.0) * u[:, al][:, None, None] * _EYE
            dP[:, 3 * e + al] = d
    return PX, dP


def field(terms, x1, x2, x, vecs):
    """Value (M, 3, 3) and gradient (M, 6, 3, 3) of sum_m P[X_m] f_m; terms = [(kind, (f, f_1, f_2, f_r))]."""
    r1v, r2v, rv = vecs
    h1 = r1v / x1[:, None]
    h2 = r2v / x2[:, None]
    hr = rv / x[:, None]
    val = 0.0
    grad = 0.0
    for kind, (f, f1, f2, fr) in terms:
        PX, dP = _tensor_and_grad(kind, r1v, r2v, rv)
        g = np.concatenate([f1[:, None] * h1 + fr[:, None] * hr, f2[:, None] * h2 - fr[:, None] * hr], axis=1)
        val = val + f[:, None, None] * PX
        grad = grad + f[:, None, None, None] * dP + g[:, :, None, None] * PX[:, None, :, :]
    return val, grad


def k_density(F, G, x1, x2, x, E):
    """The integrand of k(F, G) at the points, F and G as (value, gradient) pairs."""
    V = -Z / x1 - Z / x2 + 1 / x
    kin = 0.5 * np.einsum("maij,maij->m", F[1], G[1])
    return kin + (V - E) * np.einsum("mij,mij->m", F[0], G[0])


def chi_fields(state, x1, x2, x, vecs):
    yp, zp = chi_parts(state, x1, x2, x)
    return field([("rr", yp)], x1, x2, x, vecs), field([("M", zp)], x1, x2, x, vecs)


def alpha_matrix(state, quad, chunk=20000):
    """alpha = [[k(chi_y, chi_y), k(chi_y, chi_z)], [., k(chi_z, chi_z)]] by the gradient form."""
    E = state["E"]
    r1q, r2q, rq, wq = quad
    out = np.zeros((2, 2))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            vecs = frame(x1, x2, x)
            Fy, Fz = chi_fields(state, x1, x2, x, vecs)
            out[0, 0] += wt @ k_density(Fy, Fy, x1, x2, x, E)
            out[0, 1] += wt @ k_density(Fy, Fz, x1, x2, x, E)
            out[1, 1] += wt @ k_density(Fz, Fz, x1, x2, x, E)
    out[1, 0] = out[0, 1]
    return out


def basis_field(kind, prim, x1, x2, x, vecs):
    """de.py's basis function as a field (for the tests)."""
    one = lambda v: np.array([float(v)])  # noqa: E731
    a, b, c = one(prim.a), one(prim.b), one(prim.c)
    al = one(float(prim.alpha.p) / float(prim.alpha.q))
    be = one(float(prim.beta.p) / float(prim.beta.q))
    ph = _phi(a, b, c, al, be, x1, x2, x)
    ps = _phi(b, a, c, be, al, x1, x2, x)
    P = lambda f: (f["0"][0], f["1"][0], f["2"][0], f["r"][0])  # noqa: E731
    if kind == 1:
        neg = {k: -v for k, v in ps.items()}
        return field([("t1", P(ph)), ("t2", P(neg))], x1, x2, x, vecs)
    diff = {k: ph[k] - ps[k] for k in ph}
    return field([("t3", P(diff))], x1, x2, x, vecs)


def k_by_gradient(state_E, Fs, Gs_fn, quad, chunk=20000):
    """Matrix of k(F, G) by the gradient form, F and G given as functions (x1, x2, x, vecs) -> field (for the tests)."""
    r1q, r2q, rq, wq = quad
    out = np.zeros((len(Fs), len(Gs_fn)))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            vecs = frame(x1, x2, x)
            fa = [F(x1, x2, x, vecs) for F in Fs]
            ga = [G(x1, x2, x, vecs) for G in Gs_fn]
            for i, F in enumerate(fa):
                for j, G in enumerate(ga):
                    out[i, j] += wt @ k_density(F, G, x1, x2, x, state_E)
    return out


# ------------------------------------------------------------------------------------------------------------------
# Run 25 (NOTES.md 8bd, step (a)): (p1.p2 - k) F_k in channel form, for <F_k|p1.p2 - k|chi> = Int chi : (p1.p2 - k) F_k
# (Green's identity, as a_k uses for H - E). Couplings from de.mp_couplings (derive_eiv.py (8)):
#   M_bb g = -D g + 2 g_r/r,  D g = grad1.grad2 g = C12 g_12 - g_rr - 2 g_r/r - C1 g_1r + C2 g_2r  (pe.MP_action),
#   M_13 = -(g_2/r2 + g_r/r),  M_23 = -(g_1/r1 + g_r/r),  M_31 = -2 (g_1/r1 + g_r/r),  M_32 = -2 (g_2/r2 + g_r/r).


def _mp_diag(f, x1, x2, x):
    """-D f + 2 f_r/r for the partials f of _phi (with f['12'])."""
    c1 = ((x1 - x2) * (x1 + x2) + x ** 2) / (2 * x1 * x)
    c2 = ((x1 - x2) * (x1 + x2) - x ** 2) / (2 * x2 * x)
    c12 = (x1 * x1 + x2 * x2 - x * x) / (2 * x1 * x2)
    D = c12 * f["12"] - f["rr"] - 2 * f["r"] / x - c1 * f["1r"] + c2 * f["2r"]
    return -D + 2 * f["r"] / x


def mp_channels(arrs, x1, x2, x, k):
    """Channels g_1, g_2, g_3 of (p1.p2 - k) F_k (each (N, M)) for de.py's basis functions (kinds 1 and 3)."""
    kinds, a, b, c, al, be = arrs
    ph = _phi(a, b, c, al, be, x1, x2, x)
    ps = _phi(b, a, c, be, al, x1, x2, x)
    for f in (ph, ps):
        f["12"] = f["1"] * f["2"] / f["0"]
    one = (kinds == 1)[:, None]
    # kind 1: F = P[t_1] phi - P[t_2] phi^s
    g1_k1 = _mp_diag(ph, x1, x2, x) - k * ph["0"]
    g2_k1 = -(_mp_diag(ps, x1, x2, x) - k * ps["0"])
    g3_k1 = -(ph["2"] / x2 + ph["r"] / x) + (ps["1"] / x1 + ps["r"] / x)
    # kind 3: G = P[t_3] f, f = phi - phi^s
    f = {key: ph[key] - ps[key] for key in ph}
    g1_k3 = -2 * (f["1"] / x1 + f["r"] / x)
    g2_k3 = -2 * (f["2"] / x2 + f["r"] / x)
    g3_k3 = _mp_diag(f, x1, x2, x) - k * f["0"]
    return (np.where(one, g1_k1, g1_k3), np.where(one, g2_k1, g2_k3), np.where(one, g3_k1, g3_k3))


# Run 25 (NOTES.md 8bd, step (b)): p1.p2 - k with the coalescence functions. Gradient form (p1.p2 = -grad1.grad2, one integration
# by parts, symmetrized): <F|p1.p2 - k|G> = Int { (1/2) sum_alpha [d_1alpha F : d_2alpha G + d_2alpha F : d_1alpha G] - k F : G }.


def mp_density(F, G, k):
    """The integrand of <F|p1.p2 - k|G> at the points, F and G as (value, gradient) pairs (field)."""
    g12 = np.einsum("maij,maij->m", F[1][:, :3], G[1][:, 3:])
    g21 = np.einsum("maij,maij->m", F[1][:, 3:], G[1][:, :3])
    return 0.5 * (g12 + g21) - k * np.einsum("mij,mij->m", F[0], G[0])


def mp_cross(state, basis, quad, damps, k, chunk=10000):
    """<F_k|p1.p2 - k|g_d chi_y> and <F_k|p1.p2 - k|g_d chi_z> (each (D, N)) by Green's identity, Int g_d chi : (p1.p2 - k) F_k,
    with the channels of mp_channels (as a_beta_damped forms a_k from heff_channels)."""
    arrs = _arrays(basis)
    r1q, r2q, rq, wq = quad
    D, nb = len(damps), len(basis)
    my, mz = np.zeros((D, nb)), np.zeros((D, nb))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            (y, *_), (z, *_) = chi_parts(state, x1, x2, x)
            G = np.stack([damp(x, d)[0] for d in damps], axis=1)
            w1, w2, w3 = run_ed.w_values(x1, x2, x)
            v1, v2, v3 = v_values(x1, x2, x)
            g1, g2, g3 = mp_channels(arrs, x1, x2, x, k)
            my += ((g1 * w1 + g2 * w2 + g3 * w3) @ ((wt * y)[:, None] * G)).T
            mz += ((g1 * v1 + g2 * v2 + g3 * v3) @ ((wt * z)[:, None] * G)).T
    return my, mz


def mp_family(state, quad, damps, k, chunk=20000):
    """The matrix (2D x 2D) of p1.p2 - k between g_d chi_y, g_d chi_z, ordered as alpha_family, by the gradient form."""
    r1q, r2q, rq, wq = quad
    n = 2 * len(damps)
    out = np.zeros((n, n))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            vecs = frame(x1, x2, x)
            yp, zp = chi_parts(state, x1, x2, x)
            fs = []
            for d in damps:
                g, gp = damp(x, d)
                fs.append(field([("rr", damped_parts(yp, g, gp))], x1, x2, x, vecs))
                fs.append(field([("M", damped_parts(zp, g, gp))], x1, x2, x, vecs))
            for i in range(n):
                for j in range(i, n):
                    out[i, j] += wt @ mp_density(fs[i], fs[j], k)
    return np.triu(out) + np.triu(out, 1).T
