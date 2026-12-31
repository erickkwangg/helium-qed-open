#!/usr/bin/env python3
"""Task W5, run 44: a transformed second-order sum for the two P^o spin rows of helium 2^3P (a tool; every
number from it is an **estimate**: double-precision quadrature, convergence with the basis).

    python helium/w5/pt_transformed_p.py trial --omega 4 --n 8 [--out FILE.json]   # one row, with its checks

Why. Rule PS1 (ps1_spin_rows_p.py, run 6) gives PYP21 Table 3's Q_B and Q_C rows of 2^3P as plain sums. Their
u is set by the slow tails of those sums (NOTES 35b): 3P^o (Q_B) 1.9e-3 and 1P^o (Q_C) 6.0e-4 of the spin rows'
3.0e-3, about 40 % of the u of 2^3P's preregistered total. The sources Q Psi behave like 1/r_a^2 at a nucleus
(and Q_B's like 1/r^2 where the electrons meet), so they are not square integrable and the plain sums converge
slowly. A transformed sum, as R3 and rule SO1 used for 2^3S (spin_second_order.py, so1_spin_rows.py), removes
those terms. This file builds it for the two P^o families, where it is needed most. The D^o rows (u 1.1e-4
together) and PS2's Q_D rows are left to PS1 and PS2.

The identity (R3's and SO1's, for a reduced resolvent as in SH1). For one family with resolvent G (G' for
3P^o, with 2^3P excluded), unit sources f_c (c = 'N', 'E': ps_sources.UNITS), any explicit functions u_c of the
family's symmetry and g_c = (H - E) u_c:

    <f_c|G|f_d> = <f_c - g_c|G|f_d - g_d> - <f_c|P u_d> - <P u_c|f_d> + <g_c|P u_d>,

with P = 1 for 1P^o, and for 3P^o the projector off the state (G' g = -P u, because H commutes with P). For
3P^o, <g_c|P u_d> = <g_c|u_d> - <g_c|Psi><Psi|u_d>/<Psi|Psi>; <g_c|Psi> = <u_c|(H - E) Psi> is zero for the
exact state and is kept here with the basis state (it is x . s_g, recorded). The first term is the basis sum,
the rest are quadratures.

Weak form (no third derivative of Psi is needed). The basis projections of g are taken with H on the basis
function, s_g[n] = sum_k <(H - E) B_n^k|u^k>, from the basis functions' Laplacians (second_order._primitive_derivs,
as second_order.basis_fields does for the triplet, here also with the singlet sign), and
<g_c|u_d> = (1/2) <grad u_c . grad u_d> + <u_c (V - E) u_d> (kinetic form). Both need only u and its
gradient, which take Psi's Hessian (hessian.cartesian_derivatives). Both integrations by parts hold because u is
bounded and decays; each is tested below.

The source and u (vector parts; the P^o families take the L = 1 part of the tensor F^{ji} of ps_sources). A term
of F^{ji} = c [v x D Psi^i]^j, with a position vector v, a gradient D and a scalar c, has the vector part
a^k = (1/2) eps^{kji} F^{ji} = (c/2) [sum_i v^i D_k Psi^i - v^k sum_i D_i Psi^i]. The unit operators (sign2 = +1
for Q_B, -1 for Q_C, as in ps_sources.unit_tensors):

    'N': (r1, grad1, 1/r1^3) + sign2 (r2, grad2, 1/r2^3)          'E': (r, grad1 - sign2 grad2, 1/r^3)

u keeps each term's v and D and replaces c:

    'N': 1/r1^3 -> 1/r1, 1/r2^3 -> 1/r2 (SO1's nuclear part; -(1/2) lap1 of the direction-dependent constant
         that r1 x grad1 Psi / r1 tends to at r1 = 0 gives F's 1/r1^2 term);
    'E', Q_B only: 1/r^3 -> w/(2 r), w = 4 r1^2 r2^2/(r1^2 + r2^2)^2. Where the electrons meet, the kinetic
         energy of the relative motion is -lap_r, so -lap_r of r x grad_r Psi / r gives 2 (r x grad_r Psi)/r^3,
         which is F_E's 1/r^2 term; w = 1 - O(r^2) there, and w ~ r_a^2 at each nucleus, so u has no
         direction-dependent constant at a nucleus (SO1's first choice had one and converged more slowly than
         the plain sum, NOTES 12c; SO1 used another factor with the same two properties, 2 r1^2/(r1^2 + r2^2) on
         one part);
    'E', Q_C: u = 0. Its source is only 1/r where the electrons meet, because the state is a triplet (SO1 left it
         alone for the same reason).

So f - g has at most 1/r_a and 1/r terms: it is square integrable. u has the family's exchange symmetry and
parity for both families (checked numerically below, through check C).

Checks built in (no published number is used):
  A. the vector part a^k by the formula above equals ps_sources.split(unit_tensors(...)) (the source code PS1 used);
  B. the source vectors s_a projected with this file's basis fields equal ps_sources.project's (the families'
     conventions);
  C. s_g by the Laplacian route equals s_g by the kinetic route (tests grad u and both integrations by parts);
  D. with u replaced by a basis combination u = sum_m y_m B_m (y random, fixed seed): s_g equals 3 (H - E S) y
     from the exact matrices, and the transformed sum equals the plain sum (an identity in the basis; it tests
     the assembly, P, the normalization and the weak form);
  E. the plain rows reproduce PS1's committed rows at the same Omega and order, where they exist;
  F. the quadrature gives the state's norm.

Normalization as ps_sources.unit_forms (T_P = (2/9) s'^T (E S - H)^-1 s / s_ref, rows (f/pi) T, f = 2/3 for Q_B,
1/3 for Q_C): with full sums over components divided by 2 pi^2, <f|G|f>_full = s^T M s / 3, so

    T_cd = (2/9) (s_a - s_g)_c^T M (s_a - s_g)_d / s_ref
           + (2/(3 s_ref)) [ - <a_c|P u_d> - <P u_c|a_d> + (1/2)(<g_c|P u_d> + <g_d|P u_c>) ].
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
ROOT = HERE.parents[1]
for sub in ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))
import ea_prime as ep  # noqa: E402
import ps_sources as ps  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import sh1_shr as sh  # noqa: E402
import singlet_p  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

TWO_PI2 = 2 * math.pi**2
Z = 2.0
UNITS = ps.UNITS
# family -> (sign2 of the operator, exchange sign of the basis: -1 triplet, +1 singlet, row label, prefactor f)
FAMILIES = {"B": (1, -1, "3Po", 2.0 / 3.0), "C": (-1, 1, "1Po", 1.0 / 3.0)}
PS1_ROWS = HERE / "ps1_rows"
Y_SEED = 20261230


def primitive_fields(basis, r1, r2, r12):
    """second_order._primitive_derivs of the primitives and of the swapped primitives (shared by both signs)."""
    return (so._primitive_derivs(basis, r1, r2, r12, False), so._primitive_derivs(basis, r1, r2, r12, True))


def basis_fields_p(basis, r1, r2, r12, sigma, prims=None):
    """B_m = r1_m phi + sigma r2_m phi~ (sigma = -1 triplet, as second_order.basis_fields 'P'; +1 singlet):
    value (n, N, m), grad1, grad2 (n, N, m, 3), lap1, lap2 (n, N, m)."""
    if prims is None:
        prims = primitive_fields(basis, r1, r2, r12)
    (P, G1, G2, L1, L2, geo), (Q, H1, H2, M1, M2, _) = prims
    v1, v2 = geo[0], geo[1]
    s = float(sigma)
    eye = np.eye(3)
    val = v1[:, None, :] * P[:, :, None] + s * v2[:, None, :] * Q[:, :, None]
    g1 = (eye[None, None] * P[:, :, None, None] + v1[:, None, :, None] * G1[:, :, None, :]
          + s * v2[:, None, :, None] * H1[:, :, None, :])
    g2 = (s * eye[None, None] * Q[:, :, None, None] + v1[:, None, :, None] * G2[:, :, None, :]
          + s * v2[:, None, :, None] * H2[:, :, None, :])
    l1 = v1[:, None, :] * L1[:, :, None] + 2 * G1 + s * v2[:, None, :] * M1[:, :, None]
    l2 = v1[:, None, :] * L2[:, :, None] + s * v2[:, None, :] * M2[:, :, None] + 2 * s * H2
    return val, g1, g2, l1, l2


def contractions(prims, sigma, ww, Vm, u, du=None):
    """Sums over the points of ww x (basis field . u), the same as einsum over basis_fields_p's arrays but
    without building them: s_val[N] = sum <B_N^k u^k>, s_lap[N] = sum <(H - E)_kin+pot B_N^k u^k> with the
    Laplacians (Vm = V - E at the points), and, if du is given, s_kin[N] = (1/2) sum <grad B_N^k . grad u^k>
    + sum <(V - E) B_N^k u^k>. With B = r1_k P + s r2_k Q: grad1 B = delta P + r1_k grad1 P + s r2_k grad1 Q,
    grad2 B = s delta Q + r1_k grad2 P + s r2_k grad2 Q (second_order.basis_fields' formulas)."""
    (P, G1, G2, L1, L2, geo), (Q, H1, H2, M1, M2, _) = prims
    v1, v2 = geo[0], geo[1]
    sg = float(sigma)
    x1u = np.einsum("nk,nk->n", v1, u)
    x2u = np.einsum("nk,nk->n", v2, u)
    s_val = (ww * x1u) @ P + sg * ((ww * x2u) @ Q)
    # sum_k (l1 + l2)_k u^k = (L1 + L2) x1.u + 2 G1.u + s (M1 + M2) x2.u + 2 s H2.u
    lap = ((ww * x1u) @ (L1 + L2) + 2 * np.einsum("n,nNk,nk->N", ww, G1, u)
           + sg * ((ww * x2u) @ (M1 + M2)) + 2 * sg * np.einsum("n,nNk,nk->N", ww, H2, u))
    pot = (ww * Vm * x1u) @ P + sg * ((ww * Vm * x2u) @ Q)
    out = {"val": s_val, "hb": -0.5 * lap + pot}
    if du is not None:
        d1, d2 = du[:, :, :3], du[:, :, 3:]                     # (n, k, m)
        tr1 = np.einsum("nkk->n", d1)
        tr2 = np.einsum("nkk->n", d2)
        x1d1 = np.einsum("nk,nkm->nm", v1, d1)
        x2d1 = np.einsum("nk,nkm->nm", v2, d1)
        x1d2 = np.einsum("nk,nkm->nm", v1, d2)
        x2d2 = np.einsum("nk,nkm->nm", v2, d2)
        kin1 = ((ww * tr1) @ P + np.einsum("n,nNm,nm->N", ww, G1, x1d1) + sg * np.einsum("n,nNm,nm->N", ww, H1, x2d1))
        kin2 = (sg * ((ww * tr2) @ Q) + np.einsum("n,nNm,nm->N", ww, G2, x1d2)
                + sg * np.einsum("n,nNm,nm->N", ww, H2, x2d2))
        out["kin"] = 0.5 * (kin1 + kin2) + pot
    return out


def combination(prims, sigma, y):
    """u = sum_N y_N B_N at the points (n, 3) and its gradient (n, 3, 6)."""
    (P, G1, G2, L1, L2, geo), (Q, H1, H2, M1, M2, _) = prims
    v1, v2 = geo[0], geo[1]
    sg = float(sigma)
    Py, Qy = P @ y, Q @ y
    G1y, G2y = np.einsum("nNm,N->nm", G1, y), np.einsum("nNm,N->nm", G2, y)
    H1y, H2y = np.einsum("nNm,N->nm", H1, y), np.einsum("nNm,N->nm", H2, y)
    eye = np.eye(3)[None]
    u = v1 * Py[:, None] + sg * v2 * Qy[:, None]
    du1 = eye * Py[:, None, None] + v1[:, :, None] * G1y[:, None, :] + sg * v2[:, :, None] * H1y[:, None, :]
    du2 = sg * eye * Qy[:, None, None] + v1[:, :, None] * G2y[:, None, :] + sg * v2[:, :, None] * H2y[:, None, :]
    return u, np.concatenate([du1, du2], axis=2)


# position vectors and gradients of a term: v's Jacobian (3, 6) and D (3, 6), in X = (r1, r2)
_I, _O = np.eye(3), np.zeros((3, 3))
JAC = {"r1": np.hstack([_I, _O]), "r2": np.hstack([_O, _I]), "r": np.hstack([_I, -_I])}


def d_matrix(kind, sign2=1):
    return {"g1": np.hstack([_I, _O]), "g2": np.hstack([_O, _I]), "g12": np.hstack([_I, -sign2 * _I])}[kind]


def vector_term(v, Dm, c, gc, grad, hess):
    """(c/2)[sum_i v^i D_k Psi^i - v^k sum_i D_i Psi^i] (n, 3) and its gradient (n, 3, 6), for a position
    vector v (n, 3) with Jacobian jv (3, 6) (passed as v = (values, jv)), a gradient D (3, 6), a scalar c (n,)
    with gradient gc (n, 6), and Psi's gradient (n, i, 6) and Hessian (n, i, 6, 6)."""
    vv, jv = v
    DP = np.einsum("kp,nip->nik", Dm, grad)                     # D_k Psi^i
    div = np.einsum("nii->n", DP)                               # sum_i D_i Psi^i
    br = np.einsum("ni,nik->nk", vv, DP) - vv * div[:, None]    # the bracket (n, k)
    if hess is None:
        return 0.5 * c[:, None] * br, None
    dDP = np.einsum("kp,nimp->nikm", Dm, hess)                  # d_m D_k Psi^i
    ddiv = np.einsum("niim->nm", dDP)
    dbr = (np.einsum("im,nik->nkm", jv, DP) + np.einsum("ni,nikm->nkm", vv, dDP)
           - jv[None, :, :] * div[:, None, None] - vv[:, :, None] * ddiv[:, None, :])
    val = 0.5 * c[:, None] * br
    dval = 0.5 * (gc[:, None, :] * br[:, :, None] + c[:, None, None] * dbr)
    return val, dval


def scalars(a1, a2, a, x1, x2, xr):
    """The scalar factors c and their gradients (n, 6) used by the sources and by u."""
    n = a1.size
    z3 = np.zeros((n, 3))
    out = {}
    out["1/r1^3"] = (a1**-3, np.hstack([-3 * x1 / a1[:, None] ** 5, z3]))
    out["1/r2^3"] = (a2**-3, np.hstack([z3, -3 * x2 / a2[:, None] ** 5]))
    out["1/r^3"] = (a**-3, np.hstack([-3 * xr / a[:, None] ** 5, 3 * xr / a[:, None] ** 5]))
    out["1/r1"] = (1 / a1, np.hstack([-x1 / a1[:, None] ** 3, z3]))
    out["1/r2"] = (1 / a2, np.hstack([z3, -x2 / a2[:, None] ** 3]))
    s2 = a1**2 + a2**2
    c = 2 * a1**2 * a2**2 / (s2**2 * a)                         # w/(2 r)
    gl1 = 2 * x1 / a1[:, None] ** 2 - 4 * x1 / s2[:, None] - xr / a[:, None] ** 2
    gl2 = 2 * x2 / a2[:, None] ** 2 - 4 * x2 / s2[:, None] + xr / a[:, None] ** 2
    out["w/2r"] = (c, c[:, None] * np.hstack([gl1, gl2]))
    return out


def terms(fam, which):
    """The terms (v, D, c, coefficient) of the unit sources ('src') or of u ('u') of a family."""
    sign2 = FAMILIES[fam][0]
    if which == "src":
        return {"N": [("r1", "g1", "1/r1^3", 1.0), ("r2", "g2", "1/r2^3", float(sign2))],
                "E": [("r", "g12", "1/r^3", 1.0)]}
    out = {"N": [("r1", "g1", "1/r1", 1.0), ("r2", "g2", "1/r2", float(sign2))]}
    out["E"] = [("r", "g12", "w/2r", 1.0)] if fam == "B" else []
    return out


def fields(fam, which, pos, sc, grad, hess, need_grad=True):
    """Unit fields (n, 3) and their gradients (n, 3, 6), keyed by unit (the gradients only if need_grad)."""
    sign2 = FAMILIES[fam][0]
    n = grad.shape[0]
    out = {}
    for unit, tl in terms(fam, which).items():
        val, dval = np.zeros((n, 3)), np.zeros((n, 3, 6))
        for vname, dname, cname, coef in tl:
            c, gc = sc[cname]
            tv, tdv = vector_term((pos[vname], JAC[vname]), d_matrix(dname, sign2), c, gc, grad,
                                  hess if need_grad else None)
            val += coef * tv
            if need_grad:
                dval += coef * tdv
        out[unit] = (val, dval)
    return out


def quadrature_sums(st, n=8, chunk=1500, check_b=True, log=print, ys=None):
    """All quadrature sums of the two families (full sums over components, divided by 2 pi^2).

    Check D's y: by default (ys None) one y for both families, standard normal from Y_SEED, returned as acc["y"]
    (PT1's code, unchanged). Rule PT10 (run 76) passes ys = {family: y}, one double-precision vector of length N
    per family; each family's check D then uses its own y, returned as acc[(family, "y")], and acc has no "y"."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    basis = st.basis
    pbasis = [("1", f) for f in basis]
    N = len(basis)
    E = float(st.energy.mid())
    if ys is None:
        rng = np.random.default_rng(Y_SEED)
        y = rng.standard_normal(N)
        y_of = {fam: y for fam in FAMILIES}
    else:
        if sorted(ys) != sorted(FAMILIES):
            raise ValueError(f"ys must give one y per family {sorted(FAMILIES)}")
        y_of = {fam: np.array(ys[fam], dtype=float) for fam in FAMILIES}
        if any(v.shape != (N,) or not np.all(np.isfinite(v)) for v in y_of.values()):
            raise ValueError(f"each y must be {N} finite doubles")
    acc = {"norm": 0.0, "checkA": 0.0, "checkA_scale": 0.0}
    for fam in FAMILIES:
        for u in UNITS:
            for key in ("s_a", "s_a_ps", "s_g", "s_g_kin"):
                acc[(fam, key, u)] = np.zeros(N)
            acc[(fam, "psi_a", u)] = 0.0
            acc[(fam, "psi_u", u)] = 0.0
            for d in UNITS:
                acc[(fam, "au", u, d)] = 0.0
                acc[(fam, "guu", u, d)] = 0.0
        acc[(fam, "s_gy")] = np.zeros(N)
        acc[(fam, "s_gy_kin")] = np.zeros(N)
        acc[(fam, "psi_y")] = 0.0
        acc[(fam, "gyy")] = 0.0
        for u in UNITS:
            acc[(fam, "ay", u)] = 0.0
    t0 = time.time()
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / TWO_PI2
        psi, grad, hess = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        pos = {"r1": x1, "r2": x2, "r": xr}
        sc = scalars(a1, a2, a, x1, x2, xr)
        V = -Z / a1 - Z / a2 + 1 / a
        acc["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        if check_b:
            phi, phit = ps.eps.primitives_at([f for _, f in pbasis], a1, a2, a)
        prims = primitive_fields(basis, a1, a2, a)
        Vm = V - E
        for fam, (sign2, sigma, _, _) in FAMILIES.items():
            src = fields(fam, "src", pos, sc, grad, hess, need_grad=False)
            uf = fields(fam, "u", pos, sc, grad, hess)
            F = ps.unit_tensors(grad, x1, x2, xr, a1, a2, a, sign2)
            for c in UNITS:
                av = src[c][0]
                av_ps = ps.split(F[c])[1]
                acc["checkA"] = max(acc["checkA"], float(np.max(np.abs(av - av_ps))))
                acc["checkA_scale"] = max(acc["checkA_scale"], float(np.max(np.abs(av_ps))))
                acc[(fam, "s_a", c)] += contractions(prims, sigma, ww, Vm, av)["val"]
                if check_b:
                    acc[(fam, "s_a_ps", c)] += ps.project(pbasis, x1, x2, phi, phit, av_ps, ww, sigma)
                acc[(fam, "psi_a", c)] += float(np.einsum("n,nk,nk->", ww, psi, av))
                if c in uf:
                    uv, du = uf[c]
                    con = contractions(prims, sigma, ww, Vm, uv, du)
                    acc[(fam, "s_g", c)] += con["hb"]
                    acc[(fam, "s_g_kin", c)] += con["kin"]
                    acc[(fam, "psi_u", c)] += float(np.einsum("n,nk,nk->", ww, psi, uv))
            for c in UNITS:
                for d in UNITS:
                    if d not in uf:
                        continue
                    ud, dud = uf[d]
                    acc[(fam, "au", c, d)] += float(np.einsum("n,nk,nk->", ww, src[c][0], ud))    # <a_c|u_d>
                    if c in uf:
                        uc, duc = uf[c]
                        acc[(fam, "guu", c, d)] += float(0.5 * np.einsum("n,nkm,nkm->", ww, duc, dud)
                                                         + np.einsum("n,nk,nk->", ww * Vm, uc, ud))
            # check D: u = sum_m y_m B_m
            uy, duy = combination(prims, sigma, y_of[fam])
            con = contractions(prims, sigma, ww, Vm, uy, duy)
            acc[(fam, "s_gy")] += con["hb"]
            acc[(fam, "s_gy_kin")] += con["kin"]
            acc[(fam, "psi_y")] += float(np.einsum("n,nk,nk->", ww, psi, uy))
            acc[(fam, "gyy")] += float(0.5 * np.einsum("n,nkm,nkm->", ww, duy, duy)
                                       + np.einsum("n,nk,nk->", ww * Vm, uy, uy))
            for c in UNITS:
                acc[(fam, "ay", c)] += float(np.einsum("n,nk,nk->", ww, src[c][0], uy))
    acc["seconds"] = time.time() - t0
    if ys is None:
        acc["y"] = y
    else:
        for fam in FAMILIES:
            acc[(fam, "y")] = y_of[fam]
    return acc


def to_float(M):
    return np.array([[float(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())])


VARIANTS = {"full": ("N", "E"), "nuclear": ("N",)}     # which units' u enter (Q_C has no u_E in either)


def assemble(st, S, H, acc, prec=512, noise_eps=1e-13, seed=20261231):
    """Both variants: forms and rows (see assemble_variant)."""
    out = {}
    for name, units in VARIANTS.items():
        out[name] = assemble_variant(st, S, H, acc, units, prec=prec, noise_eps=noise_eps, seed=seed)
    return out


def assemble_variant(st, S, H, acc, u_units, prec=512, noise_eps=1e-13, seed=20261231):
    """Transformed and plain T (2 x 2 over the units) of both families, the rows, the checks' numbers; only the
    u of the units in u_units enter (the others are set to zero, which the identity allows)."""
    acc = dict(acc)
    for fam in FAMILIES:
        for c in UNITS:
            if c in u_units:
                continue
            acc[(fam, "s_g", c)] = np.zeros_like(acc[(fam, "s_g", c)])
            acc[(fam, "s_g_kin", c)] = np.zeros_like(acc[(fam, "s_g_kin", c)])
            acc[(fam, "psi_u", c)] = 0.0
            for d in UNITS:
                acc[(fam, "au", d, c)] = 0.0
                acc[(fam, "guu", d, c)] = 0.0
                acc[(fam, "guu", c, d)] = 0.0
    s_ref = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    E = st.energy
    out = {}
    Ss, Ts, Vs, Ws = singlet_p.build_components_p_sigma(st.basis, 1)
    mats = {"B": (S, H), "C": (Ss, Ts - 2 * Vs + Ws)}
    for fam, (_, _, label, f) in FAMILIES.items():
        Sm, Hm = mats[fam]
        sa = [acc[(fam, "s_a", c)] for c in UNITS]
        sg = [acc[(fam, "s_g", c)] for c in UNITS]
        sy = acc[(fam, "s_gy")]
        y = acc[(fam, "y")] if (fam, "y") in acc else acc["y"]   # per family under rule PT10, else PT1's one y
        # check D, part 1: s_g of u = B y against 3 (H - E S) y from the exact matrices
        exact_gy = 3 * (to_float(Hm) @ y - float(E.mid()) * (to_float(Sm) @ y))
        dev_gy = float(np.max(np.abs(sy - exact_gy)) / np.max(np.abs(exact_gy)))
        cols = [sa[i] - sg[i] for i in range(2)] + sa + [sa[i] - sy for i in range(2)]
        rng = np.random.default_rng(seed)
        cols += [(sa[i] - sg[i]) * (1 + noise_eps * rng.standard_normal(sa[i].size)) for i in range(2)]
        reduced = fam == "B"
        if reduced:
            G, means, ortho = sh.gram(S, H, st.x, E, [c / 3 for c in cols], prec=prec)
            Gs = [[2.0 * G[i][j] for j in range(len(cols))] for i in range(len(cols))]
        else:
            G = ps.plain_form(Sm, Hm, E, cols, prec=prec)
            Gs = [[(2.0 / 9.0) / s_ref * G[i][j] for j in range(len(cols))] for i in range(len(cols))]
            means, ortho = None, None
        norm_full = 3 * s_ref
        corr = [[0.0, 0.0], [0.0, 0.0]]
        corr_y = [[0.0, 0.0], [0.0, 0.0]]
        psi_g = {}
        for i, c in enumerate(UNITS):
            psi_g[c] = float(x @ acc[(fam, "s_g", c)])
        psi_gy = float(x @ sy)
        for i, c in enumerate(UNITS):
            for j, d in enumerate(UNITS):
                au_cd = acc.get((fam, "au", c, d), 0.0)
                au_dc = acc.get((fam, "au", d, c), 0.0)
                guu = acc.get((fam, "guu", c, d), 0.0)
                pa_c, pa_d = acc[(fam, "psi_a", c)], acc[(fam, "psi_a", d)]
                pu_c, pu_d = acc[(fam, "psi_u", c)], acc[(fam, "psi_u", d)]
                if reduced:
                    au_cd -= pa_c * pu_d / norm_full
                    au_dc -= pa_d * pu_c / norm_full
                    guu -= 0.5 * (psi_g[c] * pu_d + psi_g[d] * pu_c) / norm_full
                corr[i][j] = (2.0 / (3.0 * s_ref)) * (-au_cd - au_dc + guu)
                # check D, part 2: u_c = u_d = B y for every unit (a test of the assembly only)
                ay_c, ay_d = acc[(fam, "ay", c)], acc[(fam, "ay", d)]
                gyy = acc[(fam, "gyy")]
                py = acc[(fam, "psi_y")]
                if reduced:
                    ay_c -= pa_c * py / norm_full
                    ay_d -= pa_d * py / norm_full
                    gyy -= psi_gy * py / norm_full
                corr_y[i][j] = (2.0 / (3.0 * s_ref)) * (-ay_c - ay_d + gyy)
        T = [[Gs[i][j] + corr[i][j] for j in range(2)] for i in range(2)]
        T_plain = [[Gs[2 + i][2 + j] for j in range(2)] for i in range(2)]
        T_y = [[Gs[4 + i][4 + j] + corr_y[i][j] for j in range(2)] for i in range(2)]
        T_noise = [[Gs[6 + i][6 + j] + corr[i][j] for j in range(2)] for i in range(2)]
        dev_y = max(abs(T_y[i][j] - T_plain[i][j]) for i in range(2) for j in range(2))
        scale_y = max(abs(T_y[i][j]) + abs(corr_y[i][j]) for i in range(2) for j in range(2))
        dev_kin = max(float(np.max(np.abs(acc[(fam, "s_g", c)] - acc[(fam, "s_g_kin", c)])))
                      for c in UNITS if np.any(acc[(fam, "s_g", c)]))
        scale_kin = max(float(np.max(np.abs(acc[(fam, "s_g", c)]))) for c in UNITS if np.any(acc[(fam, "s_g", c)]))
        dev_kin = dev_kin / scale_kin
        dev_gy_kin = float(np.max(np.abs(acc[(fam, "s_gy")] - acc[(fam, "s_gy_kin")])) / np.max(np.abs(exact_gy)))
        if np.any(acc[(fam, "s_a_ps", "N")]):
            dev_proj = max(float(np.max(np.abs(acc[(fam, "s_a", c)] - acc[(fam, "s_a_ps", c)]))) for c in UNITS)
            scale_proj = max(float(np.max(np.abs(acc[(fam, "s_a_ps", c)]))) for c in UNITS)
        else:
            dev_proj, scale_proj = None, None
        out[label] = {"T": T, "T_plain": T_plain, "T_noise": T_noise, "T_smooth": [r[:2] for r in Gs[:2]],
                      "corrections": corr,
                      "psi_g_over_norm": ({c: psi_g[c] / norm_full for c in UNITS} if reduced else None),
                      "checkB_dev": dev_proj, "checkB_scale": scale_proj,
                      "checkC_rel": dev_kin,
                      "checkD_sg_dev": dev_gy, "checkD_sg_kin_dev": dev_gy_kin,
                      "checkD_T_rel": dev_y / scale_y,
                      "first_order": means[:2] if means else None, "ortho": ortho}
    rows = {}
    q = ps.operator_coefficients()
    for fam, (_, _, label, f) in FAMILIES.items():
        def form(T, left, right):
            return sum(q[left][c] * q[right][d] * T[c][d] for c in range(2) for d in range(2))
        qp, qq = f"Q'_{fam}", f"Q_{fam}"
        o = out[label]
        rows[label] = {
            "row": f / math.pi * 0.5 * (form(o["T"], qp, qq) + form(o["T"], qq, qp)),
            "row_plain": f / math.pi * 0.5 * (form(o["T_plain"], qp, qq) + form(o["T_plain"], qq, qp)),
            "row_noise": f / math.pi * 0.5 * (form(o["T_noise"], qp, qq) + form(o["T_noise"], qq, qp)),
            "asymmetry": f / math.pi * (form(o["T"], qp, qq) - form(o["T"], qq, qp)),
            "QQ": form(o["T"], qq, qq), "QpQp": form(o["T"], qp, qp), "QpQ": form(o["T"], qp, qq),
            "QQ_plain": form(o["T_plain"], qq, qq), "QpQp_plain": form(o["T_plain"], qp, qp)}
    return out, rows


def ps1_reference(omega, n):
    """PS1's committed plain rows at (omega, n), from any of its row files with that state basis and order."""
    for f in sorted(PS1_ROWS.glob("*.json")):
        d = json.loads(f.read_text())
        if d["omega"] == omega and d["quadrature_n"] == n:
            return {k: d["rows"][k]["row"] for k in ("3Po", "1Po")}, f.name
    return None, None


def row(omega, n=8, chunk=1500, prec=512, noise_eps=1e-13, check_b=True, log=print):
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    t_m = time.time()
    acc = quadrature_sums(st, n=n, chunk=chunk, check_b=check_b, log=log)
    both = assemble(st, S, H, acc, prec=prec, noise_eps=noise_eps)
    forms = {name: f for name, (f, _) in both.items()}
    rows = {name: r for name, (_, r) in both.items()}
    s_ref = float(st.s.mid())
    ref, ref_file = ps1_reference(omega, n)
    out = {"state": "2^3P", "omega": omega, "N": len(st.basis), "E": st.energy.str(22, radius=False),
           "quadrature_n": n, "chunk": chunk, "rule": "log", "noise_eps": noise_eps, "check_b": check_b,
           "norm_ratio": acc["norm"] / (3 * s_ref),
           "checkA_dev": acc["checkA"], "checkA_scale": acc["checkA_scale"],
           "forms": forms, "rows": rows,
           "ps1_reference": ref, "ps1_reference_file": ref_file,
           "ps1_plain_dev": ({k: rows["full"][k]["row_plain"] - ref[k] for k in ref} if ref else None),
           "seconds_matrices": round(t_m - t0), "seconds_quadrature": round(acc["seconds"]),
           "seconds": round(time.time() - t0)}
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("trial")
    t.add_argument("--omega", type=int, default=4)
    t.add_argument("--n", type=int, default=8)
    t.add_argument("--chunk", type=int, default=1500)
    t.add_argument("--out")
    args = ap.parse_args()
    out = row(args.omega, n=args.n, chunk=args.chunk)
    text = json.dumps(out, indent=1, default=float) + "\n"
    if args.out:
        pathlib.Path(args.out).write_text(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
