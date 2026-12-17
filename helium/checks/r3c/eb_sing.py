"""R3c (blind checker), run 8: groundwork for rule EB-1 (NOTES.md 5k). No E_B value is formed here.

E_B's source is Q_B psi = -i (r1 x r2) G_B, and its electron-electron part G_B2 = -(3/4)(psi_1/r1 - psi_2/r2)/r^3 grows like
1/r^3 where the electrons meet (5e, 5f). Write it as G_B2 = -2 B / r^3 with B = (3/8)(psi_1/r1 - psi_2/r2), and take

    chi_s = (r1 x r2) y_s,   y_s = B / r.

By derive_pe.py, (E - H)[(r1 x r2) y] = (r1 x r2)[(E - H) y + y_1/r1 + y_2/r2 + 2 y_r/r]. For y = B/r the radial part of the
Laplacian gives y_rr + 2 y_r/r = B_rr/r (1/r is harmonic), and 2 y_r/r = 2 B_r/r^2 - 2 B/r^3. So (E - H) chi_s carries
exactly the 1/r^3 term of the source, and Q_B psi - (E - H) chi_s grows only like 1/r^2 in G (checked in SymPy in
tests/test_r3c_eb_sing.py). Adding chi_s, with a free coefficient, to the P-even response basis lets the response hold
its (r1 x r2)/r12 part, which the powers r12^c with c >= 0 cannot (5e). For a fixed psi the second-order value still
falls as the response space grows (E - H is negative definite on the P-even space).

Matrix elements by quadrature (ops.rule, both orderings, as run_ebc.b_vector), with the symmetric (gradient) form of
K = H - E, which needs only first derivatives of y (so second derivatives of psi):

  k(f, y) = Int { (1/2)[ 2 (r1^2 + r2^2) f y + f w Y(y) + y w Y(f) + w (f_1 y_1 + f_2 y_2 + 2 f_r y_r
                        + c1 (f_1 y_r + f_r y_1) + c2 (f_2 y_r + f_r y_2)) ] + (V - E) w f y } dtau,

  Y(g) = g_1/r1 + g_2/r2 + 2 g_r/r, w = |r1 x r2|^2, c1 = (r1^2 - r2^2 + r^2)/(2 r1 r), c2 = (r2^2 - r1^2 + r^2)/(2 r2 r),
  V = -Z/r1 - Z/r2 + 1/r,

for the vector fields (r1 x r2) f and (r1 x r2) y summed over their components. It uses sum_j |grad_1 (r1 x r2)_j|^2 = 2 r2^2
and sum_j (r1 x r2)_j grad_1 (r1 x r2)_j = r2 x (r1 x r2), whose products with r1-hat and r-hat are w/r1 and w/r. The tests
check k against pe.py's exact H - E S for ordinary basis functions, and against the non-symmetric form
Int w [(H_eff - E) f] y_s for the singular one (Green's identity; no boundary term survives).

Units: the same as run_ebc (b_k = Int w f_k G dtau with the 8 pi^2 r1 r2 r measure; pe.py's matrices times pi^2).
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ops  # noqa: E402

Z = 2.0


def ys_values(state, r1, r2, r, kind="r"):
    """y_s = B/r and its partials (y, y_1, y_2, y_r) for the normalized psi. kind 'r': B = (3/8)(psi_1/r1 - psi_2/r2) (5k);
    kind 'sum' (5m): B' = (3/4)(psi_1 - psi_2)/(r1 + r2), equal to B where r1 = r2 (so at coalescence), but finite where
    r1 or r2 -> 0, where B grows like 1/r1 (psi_1 -> -Z psi there)."""
    p = ops.psi_partials(state, r1, r2, r)
    nrm = 1.0 / math.sqrt(state["norm"])
    if kind == "sum":
        c = 0.75 * nrm
        s = r1 + r2
        d = p["1"] - p["2"]
        B = c * d / s
        B1 = c * ((p["11"] - p["12"]) / s - d / s ** 2)
        B2 = c * ((p["12"] - p["22"]) / s - d / s ** 2)
        Br = c * (p["1r"] - p["2r"]) / s
    else:
        c = 0.375 * nrm
        B = c * (p["1"] / r1 - p["2"] / r2)
        B1 = c * (p["11"] / r1 - p["1"] / r1 ** 2 - p["12"] / r2)
        B2 = c * (p["12"] / r1 - p["22"] / r2 + p["2"] / r2 ** 2)
        Br = c * (p["1r"] / r1 - p["2r"] / r2)
    return B / r, B1 / r, B2 / r, Br / r - B / r ** 2


def weight(x1, x2, x):
    """w = |r1 x r2|^2 = r1^2 r2^2 - (r1^2 + r2^2 - r^2)^2/4, in the factored form (r^2 - (r1 - r2)^2)((r1 + r2)^2 - r^2)/4.
    The expanded form loses all accuracy where r and |r1 - r2| are tiny (its terms are of size r1^2 r2^2), and the
    integrands of alpha and beta, about w/r^4 there, turn that rounding into errors of 1e-4 at q_levels = 40 (NOTES.md 5n)."""
    d = x1 - x2
    return (x - d) * (x + d) * ((x1 + x2) ** 2 - x ** 2) / 4


def _coefs(x1, x2, x, E, y, y1, y2, yr):
    """Coefficients of (f, f_1, f_2, f_r) in the integrand of k(f, y), without the quadrature weight."""
    w = weight(x1, x2, x)
    d, s = x1 - x2, x1 + x2
    c1 = (d * s + x ** 2) / (2 * x1 * x)
    c2 = (x ** 2 - d * s) / (2 * x2 * x)
    V = -Z / x1 - Z / x2 + 1 / x
    Y = y1 / x1 + y2 / x2 + 2 * yr / x
    cf = (x1 ** 2 + x2 ** 2) * y + 0.5 * w * Y + (V - E) * w * y
    cf1 = 0.5 * w * (y / x1 + y1 + c1 * yr)
    cf2 = 0.5 * w * (y / x2 + y2 + c2 * yr)
    cfr = 0.5 * w * (2 * y / x + 2 * yr + c1 * y1 + c2 * y2)
    return cf, cf1, cf2, cfr


def _basis_arrays(basis):
    a = np.array([f.a for f in basis], dtype=float)
    b = np.array([f.b for f in basis], dtype=float)
    c = np.array([f.c for f in basis], dtype=float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in basis])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in basis])
    return a, b, c, al, be


def _basis_partials(arrs, sign, x1, x2, x):
    """f, f_1, f_2, f_r of f_k = phi_k(r1, r2, r) + sign phi_k(r2, r1, r) at the points; each (N, M)."""
    a, b, c, al, be = arrs
    l1, l2, l3 = np.log(x1), np.log(x2), np.log(x)
    P = np.exp(a[:, None] * l1 + b[:, None] * l2 + c[:, None] * l3 - al[:, None] * x1 - be[:, None] * x2)
    Qs = sign * np.exp(b[:, None] * l1 + a[:, None] * l2 + c[:, None] * l3 - be[:, None] * x1 - al[:, None] * x2)
    f = P + Qs
    f1 = (a[:, None] / x1 - al[:, None]) * P + (b[:, None] / x1 - be[:, None]) * Qs
    f2 = (b[:, None] / x2 - be[:, None]) * P + (a[:, None] / x2 - al[:, None]) * Qs
    fr = (c[:, None] / x) * f
    return f, f1, f2, fr


def k_matrix(basis, sign, E, quad, ybasis=None, chunk=4000):
    """k(f_k, f_l) by quadrature for ordinary basis functions (a test of the formula against pe.py); (N, N')."""
    ybasis = basis if ybasis is None else ybasis
    A, Bq = _basis_arrays(basis), _basis_arrays(ybasis)
    r1q, r2q, rq, wq = quad
    out = np.zeros((len(basis), len(ybasis)))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            f, f1, f2, fr = _basis_partials(A, sign, x1, x2, x)
            g, g1, g2, gr = _basis_partials(Bq, sign, x1, x2, x)
            for j in range(len(ybasis)):
                cf, cf1, cf2, cfr = _coefs(x1, x2, x, E, g[j], g1[j], g2[j], gr[j])
                out[:, j] += (f * cf + f1 * cf1 + f2 * cf2 + fr * cfr) @ wt
    return out


def singular_elements(state, basis, quad, chunk=20000, kind="r"):
    """For chi_s: a_k = k(f_k, y_s) (N,), alpha = k(y_s, y_s), beta = Int w G_B y_s, and s_k = Int w f_k y_s (overlap).
    E is psi's energy; the basis is P-even with sign +1 (E_B's space)."""
    E = state["E"]
    arrs = _basis_arrays(basis)
    r1q, r2q, rq, wq = quad
    a_k = np.zeros(len(basis))
    s_k = np.zeros(len(basis))
    alpha = 0.0
    beta = 0.0
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            y, y1, y2, yr = ys_values(state, x1, x2, x, kind)
            cf, cf1, cf2, cfr = _coefs(x1, x2, x, E, y, y1, y2, yr)
            f, f1, f2, fr = _basis_partials(arrs, +1, x1, x2, x)
            a_k += (f * cf + f1 * cf1 + f2 * cf2 + fr * cfr) @ wt
            w = weight(x1, x2, x)
            s_k += f @ (wt * w * y)
            alpha += np.sum(wt * (y * cf + y1 * cf1 + y2 * cf2 + yr * cfr))
            beta += np.sum(wt * w * y * _gb(state, x1, x2, x))
    return a_k, alpha, beta, s_k


def _gb(state, x1, x2, x):
    sys.path.insert(0, HERE)
    import run_ebc
    return run_ebc.g_values(state, x1, x2, x, "B")


def heff_apply(arrs, sign, E, x1, x2, x):
    """(H_eff - E) f_k at the points, from the analytic second partials of f_k (for the Green's-identity test);
    H_eff f = -(1/2)(lap_1 + lap_2) f + V f - f_1/r1 - f_2/r2 - 2 f_r/r."""
    a, b, c, al, be = arrs
    out = np.zeros((len(a), len(x1)))
    for (p1, p2, e1, e2, s) in ((a, b, al, be, 1.0), (b, a, be, al, float(sign))):
        P = s * np.exp(p1[:, None] * np.log(x1) + p2[:, None] * np.log(x2) + c[:, None] * np.log(x)
                       - e1[:, None] * x1 - e2[:, None] * x2)
        d1 = p1[:, None] / x1 - e1[:, None]
        d2 = p2[:, None] / x2 - e2[:, None]
        dr = c[:, None] / x
        f1, f2, fr = d1 * P, d2 * P, dr * P
        f11 = (d1 ** 2 - p1[:, None] / x1 ** 2) * P
        f22 = (d2 ** 2 - p2[:, None] / x2 ** 2) * P
        frr = (dr ** 2 - c[:, None] / x ** 2) * P
        f1r, f2r = d1 * dr * P, d2 * dr * P
        c1 = ((x1 - x2) * (x1 + x2) + x ** 2) / (2 * x1 * x)
        c2 = (x ** 2 - (x1 - x2) * (x1 + x2)) / (2 * x2 * x)
        lap1 = f11 + 2 * f1 / x1 + frr + 2 * fr / x + 2 * c1 * f1r
        lap2 = f22 + 2 * f2 / x2 + frr + 2 * fr / x + 2 * c2 * f2r
        V = -Z / x1 - Z / x2 + 1 / x
        out += -0.5 * (lap1 + lap2) + (V - E) * P - f1 / x1 - f2 / x2 - 2 * fr / x
    return out


def augmented_solve(A_exact, b, a_k, alpha, beta, idx, prec=320, probes=()):
    """E = b'^T (A')^{-1} b' on the subset idx of the basis plus chi_s, with A = E S - H (exact, times pi^2, an arb_mat)
    and the chi_s row -a_k, corner -alpha, source beta. probes: extra (b, a_k, alpha, beta) tuples, solved the same way.
    Returns the values (without the weight 2/3) and the coefficient of chi_s for the first."""
    import flint
    flint.ctx.prec = prec
    K = len(idx)
    M = flint.arb_mat(K + 1, K + 1)
    sets = [(b, a_k, alpha, beta)] + list(probes)
    out = []
    coef = None
    for n_set, (bb, aa, al, be) in enumerate(sets):
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = A_exact[i, j]
            M[p, K] = flint.arb(repr(float(-aa[i])))
            M[K, p] = flint.arb(repr(float(-aa[i])))
        M[K, K] = flint.arb(repr(float(-al)))
        rhs = flint.arb_mat(K + 1, 1)
        for p, i in enumerate(idx):
            rhs[p, 0] = flint.arb(repr(float(bb[i])))
        rhs[K, 0] = flint.arb(repr(float(be)))
        sol = M.solve(rhs, nonstop=True)
        tot = flint.arb(0)
        for p in range(K + 1):
            tot += rhs[p, 0] * sol[p, 0]
        out.append(float(tot.mid()))
        if n_set == 0:
            coef = float(sol[K, 0].mid())
    return out, coef
