"""R3c (blind checker), run 26: what a sharper D_B needs (NOTES.md 8be): chi_s' and its first-order partner inside the p1.p2
derivative of E_B. No D_B value is formed here.

D_B (8au, 8av) is dE_B/dlambda under H -> H + lambda p1.p2 (E -> E + lambda k, psi -> psi + lambda phi1). On a fixed response
space it is D = w [2 b1^T c + c^T (K - k S) c], c = A^-1 b (dx_rule1.Deriv). Rule DX-2 used the plain P-even ladder, whose
degree tail is long (8bc). E_B itself needed chi_s' = (r1 x r2) y_s[psi] (eb_sing, kind 'sum'), and by derive_dd_coal.py (8bd)
the singular part of the response at lambda is chi[psi_lambda]/(1 - lambda), whose lambda-derivative is chi[phi1] + chi[psi].
So the response space here is the plain ladder plus chi0 = chi_s'[psi] and chi1 = chi_s'[phi1] (phi1 with psi's
normalization, dx_store.first_order_state), each with a free coefficient. Besides what is stored (b, b1 on the ladder; a_k,
alpha, beta of chi0, rule EB-2's stores) this needs, by quadrature (ops.rule, both orderings, as eb_sing):

  a1_k = <F_k|H - E|chi1>, alpha_01, alpha_11 (eb_sing's gradient form of H - E, E = psi's energy),
  m_jk = <F_k|p1.p2 - k|chi_j>, mu_ij = <chi_i|p1.p2 - k|chi_j> (the gradient form below),
  beta_ij = Int w G_B[state i] y_j (state 0 = psi, 1 = phi1): b of chi_j is beta_0j, b1 of chi_j is beta_1j.

Gradient form of p1.p2 for the vector fields u = (r1 x r2) f, v = (r1 x r2) g, summed over their components:
<u|p1.p2|v> = Int sum_j grad1 u_j . grad2 v_j, and with grad1 (r1 x r2)_j = e_m eps_jml r2_l, grad2 (r1 x r2)_j = e_m eps_jkm r1_k,
sum_j eps_jml eps_jkm summed over m = -2 delta_lk, r2 x (r1 x r2) . grad2 g = -(w/r) g_r and (r1 x r2) x r1 . grad1 f = -(w/r) f_r,
the symmetrized density is

  -2 (r1.r2) f g - (w/r)(f g_r + g f_r) + (w/2)[C12 (f_1 g_2 + f_2 g_1) - C1 (f_1 g_r + f_r g_1) + C2 (f_2 g_r + f_r g_2) - 2 f_r g_r],

w = |r1 x r2|^2, C12 = r1^.r2^, C1 = r1^.r^, C2 = r2^.r^ (pe.py's C1, C2), r = r1 - r2. It needs first derivatives of y only.
The test checks it against pe.build_mp on plain functions (exact), and the plain-chi elements against Green's identity with
pe.MP_action's bracket applied to the plain functions (mp_green below); the wrong sign of the first term fails.
Units: as eb_sing (true integrals; pe.py's matrices times pi^2).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import eb_sing  # noqa: E402


def mp_coefs(x1, x2, x, k, g, g1, g2, gr, first_sign=1.0):
    """Coefficients of (f, f_1, f_2, f_r) in the symmetric density of p1.p2 - k between (r1 x r2) f and (r1 x r2) g, without
    the quadrature weight. first_sign = -1 flips the -2 (r1.r2) f g term (a control for the tests only)."""
    w = eb_sing.weight(x1, x2, x)
    d, s = x1 - x2, x1 + x2
    C1 = (d * s + x ** 2) / (2 * x1 * x)
    C2 = (d * s - x ** 2) / (2 * x2 * x)
    C12 = (x1 ** 2 + x2 ** 2 - x ** 2) / (2 * x1 * x2)
    dot = (x1 ** 2 + x2 ** 2 - x ** 2) / 2
    hw = 0.5 * w
    cf = -2 * first_sign * dot * g - (w / x) * gr - k * w * g
    cf1 = hw * (C12 * g2 - C1 * gr)
    cf2 = hw * (C12 * g1 + C2 * gr)
    cfr = -(w / x) * g + hw * (-C1 * g1 + C2 * g2 - 2 * gr)
    return cf, cf1, cf2, cfr


def _partials_and_bracket(arrs, sign, x1, x2, x):
    """f, f_1, f_2, f_r of f_k = phi_k(r1, r2, r) + sign phi_k(r2, r1, r) and the bracket of pe.MP_action,
    -C12 f_12 + f_rr + 4 f_r/r + C1 f_1r - C2 f_2r (p1.p2 (r1 x r2) f = (r1 x r2) bracket); each (N, M)."""
    a, b, c, al, be = arrs
    f = np.zeros((len(a), len(x1)))
    f1, f2, fr, br = (np.zeros_like(f) for _ in range(4))
    d, s = x1 - x2, x1 + x2
    C1 = (d * s + x ** 2) / (2 * x1 * x)
    C2 = (d * s - x ** 2) / (2 * x2 * x)
    C12 = (x1 ** 2 + x2 ** 2 - x ** 2) / (2 * x1 * x2)
    for (p1, p2, e1, e2, sg) in ((a, b, al, be, 1.0), (b, a, be, al, float(sign))):
        P = sg * np.exp(p1[:, None] * np.log(x1) + p2[:, None] * np.log(x2) + c[:, None] * np.log(x)
                        - e1[:, None] * x1 - e2[:, None] * x2)
        d1 = p1[:, None] / x1 - e1[:, None]
        d2 = p2[:, None] / x2 - e2[:, None]
        dr = c[:, None] / x
        f += P
        f1 += d1 * P
        f2 += d2 * P
        fr += dr * P
        frr = (dr ** 2 - c[:, None] / x ** 2) * P
        br += -C12 * d1 * d2 * P + frr + 4 * dr * P / x + C1 * d1 * dr * P - C2 * d2 * dr * P
    return f, f1, f2, fr, br


def mp_matrix_plain(basis, sign, k, quad, chunk=4000, first_sign=1.0):
    """<F_i|p1.p2 - k|F_j> by quadrature of the gradient form, for plain basis functions (the test against pe.build_mp)."""
    arrs = eb_sing._basis_arrays(basis)
    r1q, r2q, rq, wq = quad
    out = np.zeros((len(basis), len(basis)))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            f, f1, f2, fr, _ = _partials_and_bracket(arrs, sign, x1, x2, x)
            for j in range(len(basis)):
                cf, cf1, cf2, cfr = mp_coefs(x1, x2, x, k, f[j], f1[j], f2[j], fr[j], first_sign)
                out[:, j] += (f * cf + f1 * cf1 + f2 * cf2 + fr * cfr) @ wt
    return out


def mp_green_plain(basis, sign, k, quad, chunk=4000):
    """<F_i|p1.p2 - k|F_j> = Int w f_i (bracket_j - k f_j), the non-symmetric form (a test of _partials_and_bracket)."""
    arrs = eb_sing._basis_arrays(basis)
    r1q, r2q, rq, wq = quad
    out = np.zeros((len(basis), len(basis)))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            f, _, _, _, br = _partials_and_bracket(arrs, sign, x1, x2, x)
            w = eb_sing.weight(x1, x2, x)
            out += (f * (wt * w)) @ (br - k * f).T
    return out


def y_and_gb(state, x1, x2, x):
    """(y, y_1, y_2, y_r) of chi_s' (eb_sing.ys_values, kind 'sum') and G_B (run_ebc.g_values, 'B') from one evaluation of
    psi's partials (the two functions each evaluate them; the test checks equality with both)."""
    import ops
    p = ops.psi_partials(state, x1, x2, x)
    nrm = 1.0 / np.sqrt(state["norm"])
    c = 0.75 * nrm
    s = x1 + x2
    d = p["1"] - p["2"]
    B = c * d / s
    B1 = c * ((p["11"] - p["12"]) / s - d / s ** 2)
    B2 = c * ((p["12"] - p["22"]) / s - d / s ** 2)
    Br = c * (p["1r"] - p["2r"]) / s
    Z = eb_sing.Z
    G = ((Z / 4) * p["r"] / x * (1 / x2 ** 3 - 1 / x1 ** 3) - 0.75 * (p["1"] / x1 - p["2"] / x2) / x ** 3) * nrm
    return (B / x, B1 / x, B2 / x, Br / x - B / x ** 2), G


def two_state_elements(s0, s1, basis, quad, k, chunk=20000):
    """Every element of chi0 = chi_s'[s0] and chi1 = chi_s'[s1] (kind 'sum') that the derivative on the plain P-even ladder
    (sign +1) plus chi0, chi1 needs, in one pass over the rule's points. E = s0's energy. Returns a dict:
      'a' (2, N): <F_k|H - E|chi_j>;  'm' (2, N): <F_k|p1.p2 - k|chi_j> (gradient form);  'mg' (2, N): the same by Green's
      identity (the bracket on F_k);  's' (2, N): <F_k|chi_j>;
      'alpha', 'mu', 'sigma' (2, 2): H - E, p1.p2 - k and the overlap between chi_i and chi_j;
      'beta' (2, 2): beta[i, j] = Int w G_B[s_i] y_j."""
    E = s0["E"]
    arrs = eb_sing._basis_arrays(basis)
    N = len(basis)
    r1q, r2q, rq, wq = quad
    out = {key: np.zeros((2, N)) for key in ("a", "m", "mg", "s")}
    out.update({key: np.zeros((2, 2)) for key in ("alpha", "mu", "sigma", "beta")})
    states = (s0, s1)
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, wt = X1[sl], X2[sl], rq[sl], wq[sl]
            w = eb_sing.weight(x1, x2, x)
            YG = [y_and_gb(st, x1, x2, x) for st in states]
            Y = [t[0] for t in YG]
            G = [t[1] for t in YG]
            f, f1, f2, fr, br = _partials_and_bracket(arrs, +1, x1, x2, x)
            for j in range(2):
                y, y1, y2, yr = Y[j]
                hc = eb_sing._coefs(x1, x2, x, E, y, y1, y2, yr)
                mc = mp_coefs(x1, x2, x, k, y, y1, y2, yr)
                out["a"][j] += (f * hc[0] + f1 * hc[1] + f2 * hc[2] + fr * hc[3]) @ wt
                out["m"][j] += (f * mc[0] + f1 * mc[1] + f2 * mc[2] + fr * mc[3]) @ wt
                out["mg"][j] += (br - k * f) @ (wt * w * y)
                out["s"][j] += f @ (wt * w * y)
                for i in range(2):
                    z, z1, z2, zr = Y[i]
                    out["alpha"][i, j] += np.sum(wt * (z * hc[0] + z1 * hc[1] + z2 * hc[2] + zr * hc[3]))
                    out["mu"][i, j] += np.sum(wt * (z * mc[0] + z1 * mc[1] + z2 * mc[2] + zr * mc[3]))
                    out["sigma"][i, j] += np.sum(wt * w * z * y)
                    out["beta"][i, j] += np.sum(wt * w * G[i] * y)
    return out


def extended(A, Kd, b, b1, el, idx):
    """The bordered system on the subset idx of the ladder plus chi0, chi1 (numpy float arrays; for the tests): A = (E S - H)
    pi^2 and Kd = (K - k S) pi^2 on the ladder, b, b1 the ladder sources, el two_state_elements' dict. Returns (A', Kd', b',
    b1')."""
    n = len(idx)
    Ae = np.zeros((n + 2, n + 2))
    Ke = np.zeros((n + 2, n + 2))
    Ae[:n, :n] = A[np.ix_(idx, idx)]
    Ke[:n, :n] = Kd[np.ix_(idx, idx)]
    for j in range(2):
        Ae[:n, n + j] = Ae[n + j, :n] = -el["a"][j][idx]
        Ke[:n, n + j] = Ke[n + j, :n] = el["m"][j][idx]
    Ae[n:, n:] = -el["alpha"]
    Ke[n:, n:] = el["mu"]
    be = np.concatenate([b[idx], el["beta"][0]])
    b1e = np.concatenate([b1[idx], el["beta"][1]])
    return Ae, Ke, be, b1e


def deriv_value(Ae, Ke, be, b1e, w):
    """D = w [2 b1^T c + c^T Kd c], c = A^-1 b, and the plain second-order value w b^T c (float, for the tests)."""
    c = np.linalg.solve(Ae, be)
    return w * (2 * b1e @ c + c @ Ke @ c), w * (be @ c)
