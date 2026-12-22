#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), E_L1, run 26 (2026-12-22): P_pwf(k), the perturbed-wave-function half of the
response of E_L1, for the 2^3P state, on the three even families of intermediate states (pfam.py). Every
number from this file is an **estimate**. Its rows are TRIAL rows (diagnostics): no rule exists yet, this
script forms NO value of E_L1 of 2^3P, no F(K), no fit, and compares nothing with a published number. The
other half, P_ver, is not here.

    python helium/w3/el1_p_pwf.py build --omega-s 6 --omega 4 --workers 4 --out helium/w3/el1_p_pwf_rows/S6_O4.json
    python helium/w3/el1_p_pwf.py table helium/w3/el1_p_pwf_rows/*.json --out helium/w3/el1_p_pwf_trial.txt

DEFINITIONS (YPP18 = arXiv:1808.00806v3, bethe_rel_v4.tex, lines 360-384; el1_pwf.py for 2^3S).
    P_pwf(k) = 2 <eta| P G(k) P |psi>,     eta = G' H_A psi - (Q_Y - <Q_Y>) psi,     P = p1 + p2,
    G' = 1/(E - H)',  G(k) = 1/(E - H - k),  Q_Y = -(1/4)(Z/r1 + Z/r2 - 2/r),
averaged over the three components psi_m of the P state. As for the constant A_1 (el1_p_a1.py, rule A1P)
the part of G' H_A psi that the basis cannot hold is taken off in closed form with the multiplier BY PART,
    Q_A psi = [q_1(r1) + q_0(r2)] A + [q_0(r1) + q_1(r2)] B,   q_0 = (Z^2/2) ln r,  q_1 = (Z^2/3) ln r - (Z/4)/r,
    g_A = (H - E) Q_A psi,     ft = (H_A - <H_A>) psi - g_A,     chi_ft = G' ft  (in the state's own basis),
    G' H_A psi = chi_ft - (Q_A psi - <Q_A> psi),
    eta = chi_ft - (Q_A psi - <Q_A> psi) - (Q_Y - <Q_Y>) psi.
With d = grad_1 + grad_2 (P = -i d) the response is  P_pwf(k) = 2 sum_i <d_i eta| G(k) |d_i psi>.

NEW AGAINST 2^3S: THE VECTOR <Phi_n|H_A psi> OVER A 3P^o BASIS (`s_side`). For 2^3S it is R3's
`ea_prime.vectors_regularized`; no such routine existed for a P state (rules A1P and S2P put the perturbed
function on the other operator). Here, for Phi_n,m = r_1m P_n - r_2m Q_n with P_n = phi_n(r1, r2, r12) and
Q_n = phi_n(r2, r1, r12), the integrand of el1_a1.integrands' "plain" with chi = Phi_n,m,
    sum_m { Phi_n,m h0_m + (1/8)[lap_1 Phi_n,m lap_2 psi_m + lap_2 Phi_n,m lap_1 psi_m] - grad_1 Phi_n,m . Kg_m },
is summed for all n at once from closed forms of the derivatives of a Hylleraas primitive
(`primitive_forms`; f = r1^a r2^b r^c exp(-al r1 - be r2), rvec = r1vec - r2vec):
    grad_1 f = f [u1 r1vec + (c/r^2) rvec],   u1 = a/r1^2 - al/r1;      grad_2 f = f [u2 r2vec - (c/r^2) rvec],
    lap_1 f = f [a(a+1)/r1^2 - 2 al (a+1)/r1 + al^2 + c(c+1)/r^2 + 2 u1 (c/r^2) r1vec.rvec],
    lap_2 f = f [b(b+1)/r2^2 - 2 be (b+1)/r2 + be^2 + c(c+1)/r^2 - 2 u2 (c/r^2) r2vec.rvec],
    lap_1 (r_1m f) = r_1m lap_1 f + 2 d_1m f,   lap_2 (r_1m f) = r_1m lap_2 f,   d_1i (r_1m f) = delta_im f + r_1m d_1i f.
`reference_vector` forms the same vector for single basis functions through hessian.cartesian_derivatives
and el1_a1.integrands (the tested pointwise route); the test file compares the two.

THE SOURCE OVER A FAMILY. With the exact dipole matrix G of pfam.dipole_matrix_exact (b = G x is pfam's
exact dipole vector) and c the coefficients of chi_ft,
    a_N = [G c]_N - q_N + <Q> b_N,     q_N = sum_im <B_N,im| d_i (Q psi)_m>/(2 pi^2)  (`family_vectors`, quadrature
    on el2_helium.steep_rule),     Q psi = Q_A psi + Q_Y psi,   <Q> = <Q_A> + <Q_Y>,
    d (Q_Y psi_m) = Q_Y d psi_m + psi_m (Z/4)(r1vec/r1^3 + r2vec/r2^3)       (the 1/r term has no gradient under d),
and with the pseudostates of each family (el2_pl2.spectrum; alpha = projections of a, beta of b)
    P_pwf(k) = -2 sum_f sum_n alpha_fn beta_fn / [3 s c_f (omega_fn + k)],       c_f = 3, 2, 1   (pfam.FAMILIES).
The 3S^e family holds 2^3S below the reference state: one negative omega, a pole of k P_pwf at k = 0.042.

BUILT-IN CHECKS of a row (stored; none looks at a published number):
 S side (identities of the quadrature): the norm; the vector <Phi_n|psi> against the exact S x; x.hv/s against
   the pointwise <H_A>; x.gv/s against the pointwise <psi|g_A>; <chi_ft|psi> = 0 in the 512-bit solve;
 A_1 FROM THE H_A SIDE: -2 [c^T P2 x/s - (<Q_A psi|P^2 psi> - <Q_A><P^2>)] + 2 <(Q_Y - <Q_Y>) P^2> with the
   exact matrix P2 = 2 T + 2 p1.p2. In the same basis this is rule A1P's A_1 (which has its perturbed function
   on the P^2 side) up to the quadrature: `own_a1` reads rule A1P's stored row of the same Omega. It tests the
   new vector, g_A, the solve and <Q_A>;
 family side: check 1, b by quadrature against the exact b; the closure -2 sum alpha beta/(3 s c_f) summed
   over the families against the A_1 above (a complete set of families gives it back: it tests eta, q_N, the
   dipole matrix on chi_ft and every factor); the Thomas-Reiche-Kuhn sum; one negative omega.
"""
import argparse
import json
import math
import multiprocessing
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))

Z = 2
CONTRACTION = {"S": 3, "Pe": 2, "D": 1}            # pfam.FAMILIES[...]["contraction"] (asserted in build)
KGRID = [0.01, 0.1, 1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]
_dot = lambda a, b: np.einsum("ni,ni->n", a, b)          # noqa: E731


def basis_arrays(basis):
    """(a, b, c, alpha, beta) of the primitives as float arrays."""
    ia, ib, ic = (np.array([float(getattr(f, k)) for f in basis]) for k in "abc")
    al = np.array([int(f.alpha.p) / int(f.alpha.q) for f in basis])
    be = np.array([int(f.beta.p) / int(f.beta.q) for f in basis])
    return ia, ib, ic, al, be


def primitive_forms(arrays, a1, a2, a):
    """For every primitive at the points (arrays (n, N)): P = phi(r1, r2, r), Q = phi(r2, r1, r) and the factors
    of the docstring: (u1, u2, lap_1/f, lap_2/f) of P and of Q, and c/r^2."""
    ia, ib, ic, al, be = arrays
    R1, R2, R = a1[:, None], a2[:, None], a[:, None]
    l1, l2, lr = np.log(R1), np.log(R2), np.log(R)
    P = np.exp(ia * l1 + ib * l2 + ic * lr - al * R1 - be * R2)
    Q = np.exp(ib * l1 + ia * l2 + ic * lr - be * R1 - al * R2)
    r1r = (R1**2 + R**2 - R2**2) / 2                       # r1vec . rvec
    r2r = (R1**2 - R2**2 - R**2) / 2                       # r2vec . rvec
    cr2, cc = ic / R**2, ic * (ic + 1) / R**2

    def forms(p, ap, q, aq):                               # electron 1 has (power p, exponent ap)
        u1, u2 = p / R1**2 - ap / R1, q / R2**2 - aq / R2
        lap1 = p * (p + 1) / R1**2 - 2 * ap * (p + 1) / R1 + ap**2 + cc + 2 * u1 * cr2 * r1r
        lap2 = q * (q + 1) / R2**2 - 2 * aq * (q + 1) / R2 + aq**2 + cc - 2 * u2 * cr2 * r2r
        return u1, u2, lap1, lap2

    return P, Q, forms(ia, al, ib, be), forms(ib, be, ia, al), cr2


def psi_point_fields(psi, grad, hess, x1, x2, xr, E0):
    """Of the three components of psi (psi (n, 3), grad (n, 3, 6), hess (n, 3, 6, 6)): h0 (n, 3), lap_1 psi,
    lap_2 psi (n, 3) and Kg (n, 3, 3; [n, m, i]) exactly as el1_a1.integrands forms them for one component."""
    a1, a2, a = (np.sqrt(_dot(v, v)) for v in (x1, x2, xr))
    u1, u2, ur = x1 / a1[:, None], x2 / a2[:, None], xr / a[:, None]
    V = -Z / a1 - Z / a2 + 1 / a
    n = psi.shape[0]
    h0, Kg = np.empty((n, 3)), np.empty((n, 3, 3))
    for m in range(3):
        gp1, gp2 = grad[:, m, :3], grad[:, m, 3:]
        h0[:, m] = -0.5 * (E0 - V)**2 * psi[:, m] - (Z / 4) * (_dot(gp1, u1) / a1**2 + _dot(gp2, u2) / a2**2)
        Kg[:, m] = (gp2 + ur * _dot(ur, gp2)[:, None]) / (2 * a)[:, None]
    lp1 = np.einsum("nmii->nm", hess[:, :, :3, :3])
    lp2 = np.einsum("nmii->nm", hess[:, :, 3:, 3:])
    return h0, lp1, lp2, Kg


def ha_vector_sums(arrays, x1, x2, xr, w, h0, lp1, lp2, Kg):
    """sum over the points and m of w times the "plain" integrand with chi = Phi_n,m, for all n: (N,)."""
    a1, a2, a = (np.sqrt(_dot(v, v)) for v in (x1, x2, xr))
    P, Q, (u1P, _, lap1P, lap2P), (u1Q, u2Q, lap1Q, lap2Q), cr2 = primitive_forms(arrays, a1, a2, a)
    col = lambda v: (w * v)[:, None]                        # noqa: E731
    sh1, sh2 = col(_dot(x1, h0)), col(_dot(x2, h0))
    a12, b12, c12 = col(_dot(x1, lp2) / 8), col(_dot(xr, lp2) / 8), col(_dot(x2, lp2) / 8)
    a11, b11, c11 = col(_dot(x1, lp1) / 8), col(_dot(xr, lp1) / 8), col(_dot(x2, lp1) / 8)
    k0 = col(np.einsum("nmm->n", Kg))
    k11, kr1 = col(np.einsum("nm,nmi,ni->n", x1, Kg, x1)), col(np.einsum("nm,nmi,ni->n", x1, Kg, xr))
    k12, kr2 = col(np.einsum("nm,nmi,ni->n", x2, Kg, x1)), col(np.einsum("nm,nmi,ni->n", x2, Kg, xr))
    XP = sh1 + (lap1P + 2 * u1P) * a12 + 2 * cr2 * b12 + lap2P * a11 - k0 - u1P * k11 - cr2 * kr1
    XQ = -sh2 - lap1Q * c12 - (lap2Q + 2 * u2Q) * c11 + 2 * cr2 * b11 + u1Q * k12 + cr2 * kr2
    return np.einsum("nN,nN->N", P, XP) + np.einsum("nN,nN->N", Q, XQ), P, Q


_W = {}


def _s_worker(span):
    import el1_p_a1
    import quadrature as qd
    from el1_a1 import integrands
    from el1_p_s2 import A_SIDE, multiplied
    ev, arrays, (r1, r2, r, wq), chunk, E0 = _W["ev"], _W["arrays"], _W["rule"], _W["chunk"], _W["E0"]
    N = arrays[0].size
    hv, gv, sv, sums = np.zeros(N), np.zeros(N), np.zeros(N), {}
    for s0 in range(span[0], span[1], chunk):
        sl = slice(s0, min(s0 + chunk, span[1]))
        b1, b2, b, w = r1[sl], r2[sl], r[sl], wq[sl]
        (A, gA, hA), (B, gB, hB) = el1_p_a1.parts_derivatives(ev, b1, b2, b)
        x1, x2, xr = qd.frame(b1, b2, b)
        psi, grad, hess = A + B, gA + gB, hA + hB
        ga = np.empty_like(psi)
        for m in range(3):
            qa, qgrad, _, _, ga[:, m] = multiplied(A[:, m], gA[:, m], hA[:, m], B[:, m], gB[:, m], hB[:, m],
                                                   x1, x2, xr, E0, *A_SIDE)
            own = integrands(psi[:, m], grad[:, m], hess[:, m], psi[:, m], grad[:, m], hess[:, m], x1, x2, xr, E0)
            D = grad[:, m, :3] + grad[:, m, 3:]
            for key, arr in (("norm", own["norm"]), ("ha", own["plain"]), ("qy", own["qy"]), ("qy_p2", own["qy_p2"]),
                             ("p2", own["p2"]), ("qA", qa * psi[:, m]), ("qA_p2", _dot(qgrad[:, :3] + qgrad[:, 3:], D)),
                             ("psi_gA", psi[:, m] * ga[:, m])):
                sums[key] = sums.get(key, 0.0) + float(np.sum(w * arr))
        h0, lp1, lp2, Kg = psi_point_fields(psi, grad, hess, x1, x2, xr, E0)
        part, P, Q = ha_vector_sums(arrays, x1, x2, xr, w, h0, lp1, lp2, Kg)
        hv += part
        gv += (w * _dot(x1, ga)) @ P - (w * _dot(x2, ga)) @ Q
        sv += (w * _dot(x1, psi)) @ P - (w * _dot(x2, psi)) @ Q
    return hv, gv, sv, sums


def _spans(n, workers):
    edges = np.linspace(0, n, 4 * workers + 1).astype(int)
    return [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])]


def s_side(state, order=10, chunk=4000, workers=1, comps=None):
    """The S side of a row: chi_ft's coefficients (arb), the means and the checks of the docstring."""
    import ea_prime
    import flint
    import mass_polarization
    from el1_d1 import solve_rhs
    from hessian import Evaluator2
    t0 = time.time()
    S, T, V, W, M = comps or mass_polarization.components_p(state.basis, workers=workers)
    rule = ea_prime.log_rule(order)[:4]
    E0, s, N = float(state.energy.mid()), float(state.s.mid()), len(state.basis)
    _W.update(ev=Evaluator2(state.float_coefficients()), arrays=basis_arrays(state.basis), rule=rule, chunk=chunk, E0=E0)
    n = rule[0].size
    if workers <= 1:
        parts = [_s_worker((0, n))]
    else:
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_s_worker, _spans(n, workers))
    scale = 1 / (3 * 2 * math.pi**2)
    hv, gv, sv = (sum(p[i] for p in parts) * scale for i in range(3))
    sums = {k: sum(p[3][k] for p in parts) for k in parts[0][3]}
    q = {k: v / sums["norm"] for k, v in sums.items()}
    norm_rel = sums["norm"] * scale / s - 1
    c, mean = solve_rhs(S, T - Z * V + W, state.x, state.energy, hv - gv)
    xf = np.array([float(v.mid()) for v in state.x])
    old = flint.ctx.prec
    flint.ctx.prec = 512
    try:
        xa, ca = flint.arb_mat([[v] for v in state.x]), flint.arb_mat([[v] for v in c])
        Sx = flint.arb_mat(S) * xa
        d = (flint.arb_mat(T) * 2 + flint.arb_mat(M) * 2) * xa
        p2 = float(((xa.transpose() * d)[0, 0] / state.s).mid())
        chi_p2 = float(((ca.transpose() * d)[0, 0] / state.s).mid())
        chi_psi = float(((ca.transpose() * Sx)[0, 0] / state.s).mid())
        Sxf = np.array([float(Sx[i, 0].mid()) for i in range(N)])
    finally:
        flint.ctx.prec = old
    qy_exact = -0.25 * (2 * Z * float(state.exact["Q53"].mid()) - 2 * float(state.exact["Q7"].mid()))
    second = 2 * (q["qy_p2"] - q["qy"] * p2)
    # chi_ft's term over the QUADRATURE norm, like the other terms (hv and gv are quadrature sums): only then is
    # the number rule A1P's in the same basis at any order. The six rows of run 26 were built before this line
    # had the factor: their stored A1_HA_side used the exact norm here, a difference of 2 |c^T P2 x/s| |norm_rel|
    # (6.5e-13 at order 10, below the scatter of 2e-12 between builds that sum in another order; 1.8e-10 on
    # the first small row at order 8); found by the slow test at order 6, where it is 4e-8.
    x_parts = chi_p2 / (1 + norm_rel) - (q["qA_p2"] - q["qA"] * p2)
    return {"c": c, "omega": state.omega, "N": N, "order": order, "points": int(n), "E": E0, "s": s,
            "QA_mean": q["qA"], "QY_mean": q["qy"], "Q_mean": q["qA"] + q["qy"], "H_A_mean": q["ha"], "P2_exact": p2,
            "A1_HA_side": -2 * x_parts + second, "QY_term": second, "chi_ft_P2": chi_p2,
            "checks": {"norm_rel": norm_rel,
                       "vec_psi": float(np.max(np.abs(sv - Sxf)) / np.max(np.abs(Sxf))),
                       "ha_vec_rel": float(xf @ hv) / s / (1 + norm_rel) / q["ha"] - 1,
                       "psi_gA_vec_minus_pointwise": float(xf @ gv) / s / (1 + norm_rel) - q["psi_gA"],
                       "psi_gA": q["psi_gA"], "chi_ft_psi": chi_psi, "ft_mean_from_vectors": mean,
                       "qy_minus_exact": q["qy"] - qy_exact, "p2_minus_exact": q["p2"] - p2},
            "seconds": time.time() - t0}


def reference_vector(state, indices, order=6, chunk=20000):
    """For tests: <Phi_n|H_A psi>/(3 * 2 pi^2) for the basis functions `indices`, each through
    hessian.cartesian_derivatives of the single function and el1_a1.integrands' "plain" (the tested pointwise
    route of rules A1P and S2P), on ea_prime.log_rule(order)."""
    import flint
    import ea_prime
    import quadrature as qd
    from el1_a1 import coefficient_dict, integrands
    from hessian import Evaluator2, cartesian_derivatives
    r1, r2, r, wq = ea_prime.log_rule(order)[:4]
    ev = Evaluator2(state.float_coefficients())
    E0 = float(state.energy.mid())
    out = np.zeros(len(indices))
    for j, n in enumerate(indices):
        unit = [flint.arb(1 if i == n else 0) for i in range(len(state.basis))]
        ev_n = Evaluator2(coefficient_dict(state.basis, unit))
        for i in range(0, r1.size, chunk):
            sl = slice(i, i + chunk)
            psi, grad, hess = cartesian_derivatives(ev, "P", r1[sl], r2[sl], r[sl])
            chi, cgrad, chess = cartesian_derivatives(ev_n, "P", r1[sl], r2[sl], r[sl])
            x1, x2, xr = qd.frame(r1[sl], r2[sl], r[sl])
            for m in range(3):
                vals = integrands(psi[:, m], grad[:, m], hess[:, m], chi[:, m], cgrad[:, m], chess[:, m], x1, x2, xr, E0)
                out[j] += float(np.sum(wq[sl] * vals["plain"]))
    return out / (3 * 2 * math.pi**2)


def _f_worker(span):
    import el1_p_a1
    import pfam
    import quadrature as qd
    from el1_p_s2 import A_SIDE, multiplied
    ev, groups, (r1, r2, r, wq), chunk, E0 = _W["ev"], _W["groups"], _W["rule"], _W["chunk"], _W["E0"]
    out = {key: [np.zeros((arr[0].size, 2)), np.zeros((arr[0].size, 2))] for key, arr in groups.items()}
    kinds = sorted({k for _, kind in groups for k in (kind, pfam.SWAPPED[kind])})
    for s0 in range(span[0], span[1], chunk):
        sl = slice(s0, min(s0 + chunk, span[1]))
        b1, b2, b, w = r1[sl], r2[sl], r[sl], wq[sl]
        (A, gA, hA), (B, gB, hB) = el1_p_a1.parts_derivatives(ev, b1, b2, b)
        x1, x2, xr = qd.frame(b1, b2, b)
        QY = -0.25 * (Z / b1 + Z / b2 - 2 / b)
        dQY = (Z / 4) * (x1 / b1[:, None]**3 + x2 / b2[:, None]**3)
        dq, g = np.empty((b1.size, 3, 3)), np.empty((b1.size, 3, 3))          # [n, m, i]
        for m in range(3):
            _, qgrad, _, _, _ = multiplied(A[:, m], gA[:, m], hA[:, m], B[:, m], gB[:, m], hB[:, m], x1, x2, xr, E0, *A_SIDE)
            psi, gpsi = A[:, m] + B[:, m], gA[:, m] + gB[:, m]
            g[:, m] = gpsi[:, :3] + gpsi[:, 3:]
            dq[:, m] = qgrad[:, :3] + qgrad[:, 3:] + QY[:, None] * g[:, m] + psi[:, None] * dQY
        sc = {}
        for kind in kinds:
            T = pfam.tensor_fields(kind, x1, x2)[0]
            sc[kind] = w[:, None] * np.stack([np.einsum("nim,nmi->n", T, dq), np.einsum("nim,nmi->n", T, g)], axis=1)
        for key, arr in groups.items():
            P, Q = pfam._phi(arr, b1, b2, b)
            out[key][0] += P.T @ sc[key[1]]
            out[key][1] += Q.T @ sc[pfam.SWAPPED[key[1]]]
    return out


def family_vectors(state, bases, rule, chunk=2000, workers=1):
    """{family: {"q": q_N, "b": b_N by the same quadrature}} of the docstring, one pass over the points for all
    families. bases: {family: [(kind, Primitive)]}."""
    import pfam
    from hessian import Evaluator2
    index = {(fam, k): [i for i, (kk, _) in enumerate(basis) if kk == k]
             for fam, basis in bases.items() for k in sorted({k for k, _ in basis})}
    groups = {key: pfam._arrays([bases[key[0]][i][1] for i in idx]) for key, idx in index.items()}
    _W.update(ev=Evaluator2(state.float_coefficients()), groups=groups, rule=tuple(rule[:4]), chunk=chunk,
              E0=float(state.energy.mid()))
    n = rule[0].size
    if workers <= 1:
        parts = [_f_worker((0, n))]
    else:
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_f_worker, _spans(n, workers))
    scale = 1 / (2 * math.pi**2)
    out = {fam: {"q": np.zeros(len(basis)), "b": np.zeros(len(basis))} for fam, basis in bases.items()}
    for key, idx in index.items():
        sigma = pfam.FAMILIES[key[0]]["sigma"]
        tot = sum(p[key][0] for p in parts) + sigma * sum(p[key][1] for p in parts)
        out[key[0]]["q"][idx], out[key[0]]["b"][idx] = tot[:, 0] * scale, tot[:, 1] * scale
    return out


def own_a1(omega, order=10):
    """Rule A1P's stored A_1 (route by parts) of the 2^3P state at this Omega, or None."""
    rows = json.loads((HERE / "el1_a1_23P.json").read_text()).get("rows", [])
    hit = [r for r in rows if r.get("omega") == omega and r.get("order") == order]
    return float(hit[0]["A1"]) if hit else None


def build(args):
    import flint
    import el2_helium as el2
    import el2_p_pl2
    import el2_pl2
    import mass_polarization
    import pfam
    from states import solve_state
    assert {k: v["contraction"] for k, v in pfam.FAMILIES.items()} == CONTRACTION
    t0 = time.time()
    st = solve_state("2^3P", args.omega_s)
    s = float(st.s.mid())
    side = s_side(st, order=args.s_order, workers=args.workers,
                  comps=mass_polarization.components_p(st.basis, workers=args.workers))
    c = side.pop("c")
    print(f"2^3P Omega = {args.omega_s} (N = {side['N']}); S side at order {args.s_order} ({side['points']} points): "
          f"{side['seconds']:.0f} s; A_1 from the H_A side {side['A1_HA_side']:.9f}; rule A1P's row "
          f"{own_a1(args.omega_s)}; checks {side['checks']}", flush=True)
    bases = el2_p_pl2.families(args.omega, args.rungs, cross=args.cross, steep_omega=args.steep_omega, amax=args.amax,
                               cplus=args.cplus, spectators=tuple(args.spectator))
    radii = el2_pl2.steep_radii(args.rungs + ["2"]) if args.rungs else []
    rule = el2.steep_rule(args.order, radii)
    t1 = time.time()
    vec = family_vectors(st, bases, rule, workers=args.workers)
    t2 = time.time()
    print(f"q_N on {rule[0].size} points (order {args.order}) for {sum(map(len, bases.values()))} functions: {t2 - t1:.0f} s",
          flush=True)
    row = {"label": "TRIAL row (estimates, diagnostics); no value of E_L1; P_pwf only", "driver": "el1_p_pwf.py",
           "omega_s": args.omega_s, "N_state": side["N"], "E": side["E"], "s": s, "s_order": args.s_order,
           "omega": args.omega, "steep_omega": args.omega if args.steep_omega is None else args.steep_omega,
           "rungs": args.rungs, "order": args.order, "cross": bool(args.cross), "amax": args.amax, "cplus": args.cplus,
           "spectators": list(args.spectator), "points": int(rule[0].size), "s_side": side,
           "A1_own_rule_A1P_row": own_a1(args.omega_s), "families": {}}
    ks = np.array(KGRID)
    tot = {"closure": 0.0, "closure_chi_ft": 0.0, "closure_minus_Q_psi": 0.0, "closure_Q_mean": 0.0, "trk": 0.0, "sum_w": 0.0}
    old = flint.ctx.prec
    for fam, basis in bases.items():
        t3 = time.time()
        S, T, V, W = pfam.exact_components(fam, basis, workers=args.workers)
        G = pfam.dipole_matrix_exact(basis, st.basis)
        flint.ctx.prec = 512
        try:
            Ga = flint.arb_mat(G)
            bcol, gcol = Ga * flint.arb_mat([[v] for v in st.x]), Ga * flint.arb_mat([[v] for v in c])
        finally:
            flint.ctx.prec = old
        bx = [bcol[i, 0] for i in range(len(basis))]
        bxf = np.array([float(v.mid()) for v in bx])
        gcf = np.array([float(gcol[i, 0].mid()) for i in range(len(basis))])
        a = gcf - vec[fam]["q"] + side["Q_mean"] * bxf
        omegas, (alpha, beta, a_chi, a_q, beta_q), info = el2_pl2.spectrum(
            T - Z * V + W, S, st.energy, [list(a), bx, list(gcf), list(vec[fam]["q"]), list(vec[fam]["b"])])
        cf = CONTRACTION[fam] * 3 * s
        w = beta**2 / cf
        part = {"N": len(basis), "lowest_omega": float(omegas.min()), "highest_omega": float(omegas.max()),
                "negative_omegas": int(np.sum(omegas < 0)),
                "check1_b_quadrature_error": float(np.max(np.abs(vec[fam]["b"] - bxf)) / np.max(np.abs(bxf))),
                "orthonormality": info["orthonormality"],
                "closure": -2 * float(np.sum(alpha * beta)) / cf,
                "closure_chi_ft": -2 * float(np.sum(a_chi * beta)) / cf,
                "closure_minus_Q_psi": 2 * float(np.sum(a_q * beta)) / cf,
                "closure_Q_mean": -2 * side["Q_mean"] * float(np.sum(beta * beta)) / cf,
                "closure_quadrature_b": -2 * float(np.sum(alpha * beta_q)) / cf,
                "sum_w": float(np.sum(w)), "trk": (2 / 3) * float(np.sum(w / omegas)),
                "seconds": time.time() - t3,
                "omegas": [float(x) for x in omegas], "alpha": [float(x) for x in alpha], "beta": [float(x) for x in beta]}
        for key in tot:
            tot[key] += part[key]
        row["families"][fam] = part
        print(f"{fam}: N = {part['N']}, omega from {part['lowest_omega']:+.6f} to {part['highest_omega']:.3e}; check 1 "
              f"{part['check1_b_quadrature_error']:.1e}; closure {part['closure']:.6f}; {part['seconds']:.0f} s", flush=True)
    row.update(tot)
    row["closure_minus_A1_HA_side"] = tot["closure"] - side["A1_HA_side"]
    row["kgrid"], row["k_P_pwf"] = KGRID, [float(v) for v in kp(row, ks)]
    row["seconds_total"] = time.time() - t0
    print(f"closure {tot['closure']:.6f} (chi_ft {tot['closure_chi_ft']:.6f}, -Q psi {tot['closure_minus_Q_psi']:.6f}, "
          f"<Q> {tot['closure_Q_mean']:.6f}); A_1 from the H_A side {side['A1_HA_side']:.6f}; difference "
          f"{row['closure_minus_A1_HA_side']:+.6f}; Thomas-Reiche-Kuhn {tot['trk']:.8f}; sum w {tot['sum_w']:.7f} "
          f"of <P^2> {side['P2_exact']:.7f}")
    print("  k:        " + "".join("%12g" % k for k in KGRID))
    print("  k P_pwf:  " + "".join("%12.5f" % v for v in row["k_P_pwf"]))
    print(f"total {row['seconds_total']:.0f} s", flush=True)
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row) + "\n")
    return row


def poles(row):
    """(omega_n, r_n) over all families: P_pwf(k) = - sum_n r_n/(omega_n + k), r_n = 2 alpha_n beta_n/(3 s c_f)."""
    om, res = [], []
    for fam, part in row["families"].items():
        cf = CONTRACTION[fam] * 3 * row["s"]
        om.append(np.array(part["omegas"], float))
        res.append(2 * np.array(part["alpha"], float) * np.array(part["beta"], float) / cf)
    return np.concatenate(om), np.concatenate(res)


def kp(row, ks):
    """k P_pwf(k) of a stored row (pointwise; the 3S^e family has a pole at k = -omega_1 = 0.042)."""
    om, r = poles(row)
    ks = np.atleast_1d(np.asarray(ks, float))
    return -ks * np.sum(r / (om + ks[:, None]), axis=1)


def low_integral(row, K):
    """The principal value of int_0^K k P_pwf(k) dk of a stored row, in closed form (el2_p_pl2.pv_kernel: per
    pseudostate K - omega ln|1 + K/omega|). A reading function for the rule to come; run 26 applied it to no
    helium row."""
    import el2_p_pl2
    om, r = poles(row)
    return float(-np.sum(r * el2_p_pl2.pv_kernel(om, K)))


def table(files, out=None):
    """The stored trial rows side by side and, next to them, the exactly known P_pwf of He+(1s) (run 1's
    hydrogen_el.responses at Z = 2) scaled by the density at the nucleus, B_1(2^3P)/(sqrt(2) Z^5): the
    one-electron shape that the high-k part of helium's response should follow. A pointwise look: no fit, no
    F(K), no value, nothing compared with a published number."""
    import flint
    import hydrogen_el as hel
    rows = [(pathlib.Path(f).stem, json.loads(pathlib.Path(f).read_text())) for f in files]
    rows.sort(key=lambda t: (t[1]["omega_s"], sum(p["N"] for p in t[1]["families"].values())))
    ks = [1, 10, 100, 1000, 1e4, 1e5]
    b1 = json.loads((HERE / "el1_b1_c1_23P.json").read_text())["B1"]["value"]
    ratio = b1 / (math.sqrt(2) * Z**5)
    old = flint.ctx.prec
    flint.ctx.prec = 256
    try:
        hyd = [float((flint.arb(k) * hel.responses(2, k, parts=(1,))["pwf"]).mid()) for k in ks]
    finally:
        flint.ctx.prec = old
    L = ["W3 run 26: P_pwf(k) of helium 2^3P, the stored TRIAL rows of el1_p_pwf.py (estimates; diagnostics; no value of",
         "E_L1 is formed; P_ver is not included; no F(K), no fit; nothing here is compared with a published number)", ""]
    for name, r in rows:
        sd, chk, fam = r["s_side"], r["s_side"]["checks"], r["families"]
        own = r["A1_own_rule_A1P_row"]
        L.append(f"{name}: state Omega = {r['omega_s']} (N = {r['N_state']}, order {r['s_order']}); families Omega = {r['omega']}, "
                 f"rungs {r['rungs'][0]} to {r['rungs'][-1]}, N = " + " + ".join(str(p["N"]) for p in fam.values())
                 + f" (order {r['order']}); {r['seconds_total']:.0f} s")
        L.append(f"   S side: norm {chk['norm_rel']:.1e}, <Phi|psi> against S x {chk['vec_psi']:.1e}, x.hv against <H_A> "
                 f"{chk['ha_vec_rel']:.1e}, x.gv against <psi|g_A> {chk['psi_gA_vec_minus_pointwise']:.1e}, <chi_ft|psi> "
                 f"{chk['chi_ft_psi']:.1e}")
        L.append(f"   A_1 from the H_A side {sd['A1_HA_side']:.9f}"
                 + ("" if own is None else f";  rule A1P's row of this Omega {own:.9f};  difference {sd['A1_HA_side'] - own:+.1e}"))
        L.append("   check 1 (b by quadrature against the exact b): " + ", ".join(f"{k} {p['check1_b_quadrature_error']:.1e}"
                                                                                  for k, p in fam.items())
                 + f";  Thomas-Reiche-Kuhn {r['trk']:.8f};  lowest omega {fam['S']['lowest_omega']:+.6f}")
        L.append(f"   closure -2 sum alpha beta/(3 s c_f) = {r['closure']:.6f} (" + ", ".join(f"{k} {p['closure']:.6f}"
                                                                                           for k, p in fam.items())
                 + f");  closure - A_1 from the H_A side = {r['closure_minus_A1_HA_side']:+.6f}")
        L.append(f"   closure by parts: chi_ft {r['closure_chi_ft']:.6f}, -(Q psi) {r['closure_minus_Q_psi']:.6f}, <Q> term "
                 f"{r['closure_Q_mean']:.6f}")
    L += ["", "k P_pwf(k)", "%-22s" % "row" + "".join("%13g" % k for k in ks)]
    for name, r in rows:
        L.append("%-22s" % name + "".join("%13.6f" % v for v in kp(r, ks)))
    L.append("%-22s" % "He+(1s), exact" + "".join("%13.6f" % v for v in hyd))
    L += ["", f"(A_1 from the H_A side of the row's state) - k P_pwf(k): the part still to come above k; He+: -2 Z^4 - k P_pwf, "
          f"times {ratio:.6f}", "%-22s" % "row" + "".join("%13g" % k for k in ks)]
    for name, r in rows:
        L.append("%-22s" % name + "".join("%13.6f" % (r["s_side"]["A1_HA_side"] - v) for v in kp(r, ks)))
    L.append("%-22s" % "He+(1s), scaled" + "".join("%13.6f" % (ratio * (-2 * Z**4 - v)) for v in hyd))
    text = "\n".join(L) + "\n"
    print(text)
    if out:
        pathlib.Path(out).write_text(text)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("table")
    t.add_argument("files", nargs="+")
    t.add_argument("--out")
    b = sub.add_parser("build")
    b.add_argument("--omega-s", type=int, default=6, help="Omega of the 2^3P state")
    b.add_argument("--s-order", type=int, default=10, help="order of ea_prime.log_rule for the S side")
    b.add_argument("--omega", type=int, default=3, help="Omega of the families' bulk sets (el2_p_pl2.families)")
    b.add_argument("--rungs", nargs="*", default=["5", "10", "20", "40", "80", "160", "320", "640", "1280", "2560", "5120"])
    b.add_argument("--steep-omega", type=int)
    b.add_argument("--amax", type=int, default=1)
    b.add_argument("--cplus", type=int, default=0)
    b.add_argument("--cross", action="store_true")
    b.add_argument("--spectator", nargs="*", default=[])
    b.add_argument("--order", type=int, default=8, help="order of el2_helium.steep_rule for q_N")
    b.add_argument("--workers", type=int, default=1)
    b.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "table":
        table(args.files, args.out)
    else:
        build(args)


if __name__ == "__main__":
    main()
