"""R3c (blind checker), run 28: what a sharper D_D needs (NOTES.md 8bk; steps (c) and (d) of 8bd). No D_D value is formed here.

D_D (the p1.p2 part of PYP16's E_iv, NOTES.md 8au, 8ba) is dE_D/dlambda under H -> H + lambda p1.p2 (E -> E + lambda k,
psi -> psi + lambda phi1). On a fixed response space it is D = w [2 b1^T c + c^T (K - k S) c], c = A^-1 b (dd_rule1.DerivD).
Rule DD-1 used the plain 3D-even basis, whose degree tail is long (8bb). E_D itself needed the coalescence family
K_m[psi] = {g_d chi_y[psi], g_d chi_z[psi]} (ed_sing, g_d = (1 + r/2)^-d, d = 1..m; rule ED-2), and by derive_dd_coal.py (8bd)
the lambda-derivative of the response's singular part is chi[phi1] + chi[psi]. So the response space here is
de.de_set(Omega) plus K_m[psi] plus K_m[phi1] (phi1 with psi's normalization, dx_store.first_order_state), every coefficient
free. With the same dampings in both families, the derivative of sum_d c_d(lambda) g_d chi[psi_lambda]/(1 - lambda) lies in
the space.

Elements, for the states s_0 = psi, s_1 = phi1 and the family X = [K_m[s_0], K_m[s_1]] (each ordered as ed_sing.alpha_family,
[(y, d_1), (z, d_1), (y, d_2), ...]):
  cross_elements:  a (2m S, N) = <F_k|H - E|X_c>,  m (2m S, N) = <F_k|p1.p2 - k|X_c>   (Green's identity: X_c contracted with
                   the channels of (H - E) F_k and (p1.p2 - k) F_k, ed_sing.heff_channels and ed_sing.mp_channels, from one
                   evaluation of each basis function), and b (S, N), the source vector of each state (run_ed.b_vector);
  family_blocks:   alpha, mu, sigma (2m S square): H - E, p1.p2 - k and the overlap between X_c and X_d (the gradient forms of
                   ed_sing.k_density and ed_sing.mp_density, summed as matrix products), and beta (S, 2m S):
                   beta[i, c] = Int X_c : Q_D s_i (b of X_c is beta[0, c], b1 of X_c is beta[1, c]).
E = psi's energy, k = <p1.p2>. Units: as ed_sing (true integrals with the 8 pi^2 r1 r2 r measure; de.py's matrices times pi^2).
The tests (tests/test_r3c_dd_sing.py) check every element against ed_sing's own functions for s_0 and for s_1 alone, the
gradient forms against Green's identity, and linearity in the second state.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ed_sing  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402


def chi_and_source(state, x1, x2, x):
    """ed_sing.chi_parts (the same operations, bitwise) and run_ed.source_values from one evaluation of the state's partials."""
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
    src = -1.5 * p["0"] / x ** 5 / math.sqrt(state["norm"])
    return (y, y1, y2, yr), (z, z1, z2, zr), src


def channels(arrs, x1, x2, x, E, k):
    """(H - E) F_k and (p1.p2 - k) F_k in channel form (each a triple of (N, M) arrays) and the plain values phi, phi^s of F_k
    (for the source vector as run_ed.b_vector forms it), from one evaluation of the basis functions. Element by element the same
    operations as ed_sing.heff_channels and ed_sing.mp_channels, but each kind's formulas only on that kind's functions."""
    kinds, a, b, c, al, be = arrs
    N, M = len(kinds), len(x1)
    heff = tuple(np.empty((N, M)) for _ in range(3))
    mp = tuple(np.empty((N, M)) for _ in range(3))
    ph0, ps0 = np.empty((N, M)), np.empty((N, M))
    hs, md = ed_sing._hs_minus_e, ed_sing._mp_diag
    for kind in (1, 3):
        i = np.nonzero(kinds == kind)[0]
        if len(i) == 0:
            continue
        ph = ed_sing._phi(a[i], b[i], c[i], al[i], be[i], x1, x2, x)
        ps = ed_sing._phi(b[i], a[i], c[i], be[i], al[i], x1, x2, x)
        ph0[i], ps0[i] = ph["0"], ps["0"]
        if kind == 1:            # F = P[t_1] phi - P[t_2] phi^s
            heff[0][i] = hs(ph, x1, x2, x, E) - 2 * ph["1"] / x1 - 2 * ph["r"] / x
            heff[1][i] = -(hs(ps, x1, x2, x, E) - 2 * ps["2"] / x2 - 2 * ps["r"] / x)
            heff[2][i] = (ph["r"] - ps["r"]) / x
            for q in (ph, ps):
                q["12"] = q["1"] * q["2"] / q["0"]
            mp[0][i] = md(ph, x1, x2, x) - k * ph["0"]
            mp[1][i] = -(md(ps, x1, x2, x) - k * ps["0"])
            mp[2][i] = -(ph["2"] / x2 + ph["r"] / x) + (ps["1"] / x1 + ps["r"] / x)
        else:                    # G = P[t_3] f, f = phi - phi^s
            f = {key: ph[key] - ps[key] for key in ph}
            g12 = 2 * f["r"] / x
            heff[0][i], heff[1][i] = g12, g12
            heff[2][i] = hs(f, x1, x2, x, E) - f["1"] / x1 - f["2"] / x2 - 2 * f["r"] / x
            for q in (ph, ps):
                q["12"] = q["1"] * q["2"] / q["0"]
            f = {key: ph[key] - ps[key] for key in ph}
            mp[0][i] = -2 * (f["1"] / x1 + f["r"] / x)
            mp[1][i] = -2 * (f["2"] / x2 + f["r"] / x)
            mp[2][i] = md(f, x1, x2, x) - k * f["0"]
    return heff, mp, (ph0, ps0)


def cross_elements(states, basis, quad, damps, k, chunk=10000):
    """One pass over the rule's points (both orderings). E = states[0]['E']. Returns a dict with 'a' and 'm' (2 D S, N) in the
    family order [K[s_0], K[s_1], ...] and 'b' (S, N)."""
    E = states[0]["E"]
    arrs = ed_sing._arrays(basis)
    kinds = arrs[0]
    one = (kinds == 1)[:, None]
    r1q, r2q, rq, wq = quad
    S, D, nb = len(states), len(damps), len(basis)
    nf = 2 * D * S
    a_out, m_out, b_out = np.zeros((nb, nf)), np.zeros((nb, nf)), np.zeros((nb, S))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            G = np.stack([ed_sing.damp(x, d)[0] for d in damps], axis=1)            # (M, D)
            cols_y = np.zeros((len(wt), nf))
            cols_z = np.zeros((len(wt), nf))
            srcs = np.zeros((len(wt), S))
            for i, st in enumerate(states):
                (y, *_), (z, *_), src = chi_and_source(st, x1, x2, x)
                base = 2 * D * i
                cols_y[:, base:base + 2 * D:2] = (wt * y)[:, None] * G
                cols_z[:, base + 1:base + 2 * D:2] = (wt * z)[:, None] * G
                srcs[:, i] = wt * src
            w1, w2, w3 = run_ed.w_values(x1, x2, x)
            v1, v2, v3 = ed_sing.v_values(x1, x2, x)
            (g1, g2, g3), (h1, h2, h3), (ph0, ps0) = channels(arrs, x1, x2, x, E, k)
            a_out += (g1 * w1 + g2 * w2 + g3 * w3) @ cols_y + (g1 * v1 + g2 * v2 + g3 * v3) @ cols_z
            m_out += (h1 * w1 + h2 * w2 + h3 * w3) @ cols_y + (h1 * v1 + h2 * v2 + h3 * v3) @ cols_z
            b_out += np.where(one, w1 * ph0 - w2 * ps0, w3 * (ph0 - ps0)) @ srcs
    return {"a": a_out.T.copy(), "m": m_out.T.copy(), "b": b_out.T.copy()}


def _fields(states, x1, x2, x, vecs, damps):
    """Value (nf, M, 9) and gradient (nf, M, 54) of the family functions, ordered [K[s_0], K[s_1], ...], and the source values
    (S, M)."""
    vals, grads, srcs, ys, zs = [], [], [], [], []
    for st in states:
        yp, zp, src = chi_and_source(st, x1, x2, x)
        srcs.append(src)
        ys.append(yp[0])
        zs.append(zp[0])
        for d in damps:
            g, gp = ed_sing.damp(x, d)
            for kind, parts in (("rr", yp), ("M", zp)):
                v, gr = ed_sing.field([(kind, ed_sing.damped_parts(parts, g, gp))], x1, x2, x, vecs)
                vals.append(v.reshape(len(x), 9))
                grads.append(gr.reshape(len(x), 54))
    return np.stack(vals), np.stack(grads), np.stack(srcs), ys, zs


def family_blocks(states, quad, damps, k, chunk=20000):
    """alpha (H - E), mu (p1.p2 - k), sigma (overlap), each (nf, nf), nf = 2 D S, between the family functions, by the gradient
    forms (as ed_sing.alpha_family and ed_sing.mp_family, here as matrix products over all pairs), and beta (S, nf):
    beta[i, c] = Int X_c : Q_D s_i. E = states[0]['E']."""
    E = states[0]["E"]
    r1q, r2q, rq, wq = quad
    S, D = len(states), len(damps)
    nf = 2 * D * S
    kin, pot, g12, ov = (np.zeros((nf, nf)) for _ in range(4))
    beta = np.zeros((S, nf))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            vecs = ed_sing.frame(x1, x2, x)
            V, Gr, srcs, ys, zs = _fields(states, x1, x2, x, vecs, damps)
            M = len(wt)
            Vpot = -ed_sing.Z / x1 - ed_sing.Z / x2 + 1 / x
            Gw = Gr * wt[None, :, None]
            kin += Gw.reshape(nf, -1) @ Gr.reshape(nf, -1).T
            Vw = V * wt[None, :, None]
            ov += Vw.reshape(nf, -1) @ V.reshape(nf, -1).T
            pot += (V * (wt * (Vpot - E))[None, :, None]).reshape(nf, -1) @ V.reshape(nf, -1).T
            G4 = Gr.reshape(nf, M, 2, 27)
            g12 += (G4[:, :, 0, :] * wt[None, :, None]).reshape(nf, -1) @ G4[:, :, 1, :].reshape(nf, -1).T
            # beta: X_c : P[r r] = y (2/3) r^4 for chi_y, z (2/3) ds r^2 for chi_z (ed_sing.b_and_a), times the damping
            ds = (x1 - x2) * (x1 + x2)
            Gd = np.stack([ed_sing.damp(x, d)[0] for d in damps], axis=0)          # (D, M)
            contr = np.zeros((nf, M))
            for i in range(S):
                base = 2 * D * i
                contr[base:base + 2 * D:2] = Gd * (ys[i] * (2.0 / 3.0) * x ** 4)[None, :]
                contr[base + 1:base + 2 * D:2] = Gd * (zs[i] * (2.0 / 3.0) * ds * x ** 2)[None, :]
            beta += (srcs * wt[None, :]) @ contr.T
    sym = lambda A: (A + A.T) / 2  # noqa: E731
    alpha = sym(0.5 * kin + pot)
    mu = sym(0.5 * (g12 + g12.T) - k * ov)
    return {"alpha": alpha, "mu": mu, "sigma": sym(ov), "beta": beta}
