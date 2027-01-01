#!/usr/bin/env python3
"""Task W5, run 87: PT1's transformed second-order sum for the two D^o spin rows of helium 2^3P, 3D^o (Q_B) and
1D^o (Q_C) (a tool; every number from it is an **estimate**: double-precision quadrature, convergence with the
basis). It forms no rule's row; a rule, pushed before its rows, must say which rows it takes.

    python helium/w5/do_transformed_p.py trial --omega 4 --omega-d 3 --n 6 [--out FILE.json]

Why. After rule S22, S_spin(2^3P)'s two largest u parts are PT10's 3P^o (Q_B) row (6.3e-5) and rule PS7's plain
3D^o (Q_B) row (5.7e-5; NOTES 92e). PS7's steps fall slowly (ratio about 0.84, a power law with p about 0.93;
ps7_value_output.txt), as PS1's plain P^o rows did before rule PT1 (run 44) transformed them. NOTES 92h asked
whether PT1's u for the Q_B source has a rank-2 part that can be carried over. It has: PT1 builds u term by term
from the full tensor F^{ji} = c [v x D Psi^i]^j, replacing only the scalar c (1/r1^3 -> 1/r1, 1/r2^3 -> 1/r2,
1/r^3 -> w/(2r) for Q_B's electron-electron unit), and the reason each replacement works is a statement about
every component of that tensor (the 1/r_a^2 and 1/r^2 terms of F are -(1/2) lap_a, or -lap_r, of the
direction-dependent constant of c' [v x D Psi^i]^j; pt_transformed_p.py's docstring). The L = 1 part (PT1's
vector a^k) and the L = 2 part (the symmetric traceless S^{ji}, ps_sources.split) are fixed linear maps on the
two indices, which commute with H - E. So the D^o sources S(F) minus (H - E) S(u) are square integrable, as the
P^o ones were. Q_C's electron-electron unit again gets u = 0 (its source is only 1/r where the electrons meet,
because the state is a triplet).

The identity (PT1's, with P = 1: 2^3P is in neither D^o family). Unit sources f_c = S(F_c) (c = 'N', 'E'),
u_c = S(U_c), g_c = (H - E) u_c, G = (E - H)^-1 on the family, so G g = -u:

    <f_c|G|f_d> = <f_c - g_c|G|f_d - g_d> - <f_c|u_d> - <u_c|f_d> + <g_c|u_d>.

Basis functions (odd_states 'n1', ps_sources.d_basis): B = T_n1 phi + c T_n2 phi~, c = sigma x SIGN['n1']
(sigma = -1 for 3D^o, +1 for 1D^o; ps_sources.project's convention). T_n1 = n^i r1^j + n^j r1^i (n = r1 x r2) is
harmonic in each electron's coordinates (odd_states.tensor_checks), so lap_a (T phi) = T lap_a phi
+ 2 grad_a T . grad_a phi, as in the 3F^o tool (fo_transformed_qd_p.py), whose contractions this file reuses
with 9 components in place of 27.

Weak form, checks C and D as PT1's: s_g[N] = sum_c <(H - E) B_N^c|u^c> by H on the basis functions (the Laplacian
route) and by (1/2) <grad B_N . grad u> + <B_N (V - E) u> (the kinetic route); <g_c|u_d> by the kinetic form,
(1/2) <grad u_c . grad u_d> + <u_c (V - E) u_d>, symmetrized.

Normalization (ps_sources.unit_forms, D^o families): with full sums over the nine components divided by 2 pi^2,
the stored exact matrices of singlet_odd.build_components_sigma(d_basis, sigma) are the full sums
(el3_p_sym.CONTRACTION['Do'] = 1) and T_D(c, d) = s_c^T (E S - H)^-1 s_d / (3 s_ref). So here, with
M = (E S - H)^-1,

    T_D(c, d) = [ (s_a - s_g)_c^T M (s_a - s_g)_d - <a_c|u_d> - <u_c|a_d> + (1/2)(<g_c|u_d> + <g_d|u_c>) ] / (3 s_ref),

and the rows follow bilinearly, as ps_sources.rows_from_forms forms them: (f/pi) (1/2)[Q' x Q + Q x Q'], f = 2/3
for 3D^o (Q_B) and 1/3 for 1D^o (Q_C), each entering E_SE^sec once.

Checks built in (no published number is used):
  A. the full tensors of the unit sources by this file's term formula equal ps_sources.unit_tensors' F at every
     point (so their symmetric traceless parts are PS1's and PS7's sources);
  B. the source vectors by this file's contractions equal ps_sources.project's (PS1's and PS7's projection);
  C. s_g by the Laplacian route equals s_g by the kinetic route (tests grad u, grad T and both integrations by
     parts);
  D. with u replaced by a basis combination u = sum_m y_m B_m (y standard normal from pt_transformed_p.Y_SEED):
     s_g equals (H - E S) y from the exact matrices, and the transformed form equals the plain form, per unit
     (an identity in the basis: it tests the assembly, the normalization and the weak form);
  E. the plain rows reproduce a committed D^o row of PS1 (both families) or PS7 (3D^o) at the same
     (Omega, Omega_D, order), where one exists;
  F. the quadrature gives the state's norm.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))
import ea_prime as ep  # noqa: E402
import el3_p_sym as eps  # noqa: E402
import fo_transformed_qd_p as ft  # noqa: E402
import odd_states as od  # noqa: E402
import pe_states as pe  # noqa: E402
import ps_sources as ps  # noqa: E402
import pt_transformed_p as pt  # noqa: E402
import quadrature as qd  # noqa: E402
import singlet_odd  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

TWO_PI2 = 2 * math.pi**2
Z = 2.0
UNITS = ps.UNITS
# family -> (sign2 of the operator, exchange sign of the basis: -1 triplet, +1 singlet, row label, prefactor f)
FAMILIES = {"B": (1, -1, "3Do", 2.0 / 3.0), "C": (-1, 1, "1Do", 1.0 / 3.0)}
NOISE_SEED = {"B": 20261231, "C": 20261232}   # ps_sources.unit_forms' seeds for the D^o families (20261229 + 2 + k)
REFERENCES = (("ps1_rows", "PS1"), ("ps7_rows", "PS7"))
_GRAD = {}


def tensor_gradient(kind, x1, x2):
    """The gradient of T_kind's components in X = (r1, r2), (n, C, 6): odd_states.tensor's polynomials,
    differentiated in SymPy and lambdified (in pe_states' coordinates, as el3_p_sym.tensor_at)."""
    comps = od.tensor(kind)
    f = _GRAD.get(kind)
    if f is None:
        X = list(pe._X1) + list(pe._X2)
        f = _GRAD[kind] = sp.lambdify(X, [sp.diff(t, x) for t in comps for x in X], "numpy")
    n = x1.shape[0]
    vals = f(*x1.T, *x2.T)
    return np.stack([np.broadcast_to(np.asarray(v, float), (n,)) for v in vals], axis=1).reshape(n, len(comps), 6)


def tensor_fields(dbasis, x1, x2, sigma):
    """For every kind K of the basis: (T_K, grad T_K, T_Kbar, grad T_Kbar, c_K, columns), c_K = sigma x SIGN[K]."""
    out = {}
    for k in sorted({kk for kk, _ in dbasis}):
        kb, sign = eps.PARTNER[k]
        cols = np.array([i for i, (kk, _) in enumerate(dbasis) if kk == k])
        out[k] = (eps.tensor_at(k, x1, x2), tensor_gradient(k, x1, x2), eps.tensor_at(kb, x1, x2),
                  tensor_gradient(kb, x1, x2), float(sigma * sign), cols)
    return out


def combination(prims, tens, y, ncomp=9):
    """u = sum_N y_N B_N at the points (n, ncomp) and its gradient (n, ncomp, 6) (the 3F^o tool's, any ncomp)."""
    (P, GP, _), (Q, GQ, _) = prims
    n = P.shape[0]
    u, du = np.zeros((n, ncomp)), np.zeros((n, ncomp, 6))
    for TA, dTA, TB, dTB, c, cols in tens.values():
        yc = y[cols]
        Py, Qy = P[:, cols] @ yc, Q[:, cols] @ yc
        GPy, GQy = np.einsum("nNp,N->np", GP[:, cols], yc), np.einsum("nNp,N->np", GQ[:, cols], yc)
        u += TA * Py[:, None] + c * TB * Qy[:, None]
        du += (dTA * Py[:, None, None] + TA[:, :, None] * GPy[:, None, :]
               + c * (dTB * Qy[:, None, None] + TB[:, :, None] * GQy[:, None, :]))
    return u, du


def tensor_term(v, Dm, c, gc, grad, hess):
    """F^{ji} = c eps^{jkl} v^k D_l Psi^i (n, 3, 3) and its gradient (n, 3, 3, 6), for a position vector
    v = (values (n, 3), Jacobian (3, 6)), a gradient D (3, 6), a scalar c (n,) with gradient gc (n, 6), and Psi's
    gradient (n, i, 6) and Hessian (n, i, 6, 6) (or None: no gradient)."""
    vv, jv = v
    DP = np.einsum("lp,nip->nil", Dm, grad)                     # D_l Psi^i
    br = np.einsum("jkl,nk,nil->nji", ps.EPS, vv, DP)           # [v x D Psi^i]^j
    val = c[:, None, None] * br
    if hess is None:
        return val, None
    dDP = np.einsum("lp,nipm->nilm", Dm, hess)                  # d_m D_l Psi^i
    dbr = (np.einsum("jkl,km,nil->njim", ps.EPS, jv, DP) + np.einsum("jkl,nk,nilm->njim", ps.EPS, vv, dDP))
    dval = gc[:, None, None, :] * br[:, :, :, None] + c[:, None, None, None] * dbr
    return val, dval


def sym_traceless(F, dF=None):
    """ps_sources.split's symmetric traceless part (n, 9), and the same of the gradient (n, 9, 6)."""
    n = F.shape[0]
    tr = np.einsum("njj->n", F)
    S = 0.5 * (F + F.transpose(0, 2, 1)) - tr[:, None, None] * np.eye(3)[None] / 3
    if dF is None:
        return S.reshape(n, 9), None
    dtr = np.einsum("njjm->nm", dF)
    dS = 0.5 * (dF + dF.transpose(0, 2, 1, 3)) - np.eye(3)[None, :, :, None] * dtr[:, None, None, :] / 3
    return S.reshape(n, 9), dS.reshape(n, 9, 6)


def unit_fields(fam, which, pos, sc, grad, hess):
    """The full tensors (n, 3, 3) and their gradients (n, 3, 3, 6) of the unit sources ('src') or of u ('u') of a
    family, keyed by unit (PT1's terms; the gradients only if hess is given)."""
    sign2 = FAMILIES[fam][0]
    n = grad.shape[0]
    out = {}
    for unit, tl in pt.terms(fam, which).items():
        val, dval = np.zeros((n, 3, 3)), (np.zeros((n, 3, 3, 6)) if hess is not None else None)
        for vname, dname, cname, coef in tl:
            c, gc = sc[cname]
            tv, tdv = tensor_term((pos[vname], pt.JAC[vname]), pt.d_matrix(dname, sign2), c, gc, grad, hess)
            val += coef * tv
            if hess is not None:
                dval += coef * tdv
        out[unit] = (val, dval)
    return out


def quadrature_sums(st, dbasis, n=8, chunk=1500, check_b=True, y=None):
    """The quadrature sums of both D^o families (full sums over the nine components, divided by 2 pi^2).
    Check D's y: standard normal from pt.Y_SEED unless given (one y for both families)."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    N = len(dbasis)
    E = float(st.energy.mid())
    if y is None:
        y = np.random.default_rng(pt.Y_SEED).standard_normal(N)
    y = np.asarray(y, dtype=float)
    if y.shape != (N,) or not np.all(np.isfinite(y)):
        raise ValueError(f"y must be {N} finite doubles")
    acc = {"norm": 0.0, "checkA": 0.0, "checkA_scale": 0.0}
    for fam in FAMILIES:
        for c in UNITS:
            for key in ("s_a", "s_a_ps", "s_g", "s_g_kin"):
                acc[(fam, key, c)] = np.zeros(N)
            acc[(fam, "ay", c)] = 0.0
            for d in UNITS:
                acc[(fam, "au", c, d)] = 0.0
                acc[(fam, "guu", c, d)] = 0.0
        acc[(fam, "s_gy")] = np.zeros(N)
        acc[(fam, "s_gy_kin")] = np.zeros(N)
        acc[(fam, "gyy")] = 0.0
        acc[(fam, "uu")] = 0.0
    t0 = time.time()
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / TWO_PI2
        psi, grad, hess = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        pos = {"r1": x1, "r2": x2, "r": xr}
        sc = pt.scalars(a1, a2, a, x1, x2, xr)
        Vm = -Z / a1 - Z / a2 + 1 / a - E
        acc["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        prims = ft.primitive_fields(dbasis, a1, a2, a)
        if check_b:
            phi, phit = eps.primitives_at([f for _, f in dbasis], a1, a2, a)
        for fam, (sign2, sigma, _, _) in FAMILIES.items():
            tens = tensor_fields(dbasis, x1, x2, sigma)
            srcF = unit_fields(fam, "src", pos, sc, grad, None)
            uF = unit_fields(fam, "u", pos, sc, grad, hess)
            F_ps = ps.unit_tensors(grad, x1, x2, xr, a1, a2, a, sign2)
            src = {}
            for c in UNITS:
                dev = float(np.max(np.abs(srcF[c][0] - F_ps[c])))
                acc["checkA"] = max(acc["checkA"], dev)
                acc["checkA_scale"] = max(acc["checkA_scale"], float(np.max(np.abs(F_ps[c]))))
                src[c] = ps.split(F_ps[c])[2]                          # PS1's and PS7's D^o source
                acc[(fam, "s_a", c)] += ft.contractions(prims, tens, N, ww, Vm, src[c])["val"]
                if check_b:
                    acc[(fam, "s_a_ps", c)] += ps.project(dbasis, x1, x2, phi, phit, src[c], ww, sigma)
            uS = {c: sym_traceless(*uF[c]) for c in uF}
            for c in uS:
                con = ft.contractions(prims, tens, N, ww, Vm, uS[c][0], uS[c][1])
                acc[(fam, "s_g", c)] += con["hb"]
                acc[(fam, "s_g_kin", c)] += con["kin"]
            for c in UNITS:
                for d in uS:
                    ud, dud = uS[d]
                    acc[(fam, "au", c, d)] += float(np.einsum("n,nk,nk->", ww, src[c], ud))    # <a_c|u_d>
                    if c in uS:
                        uc, duc = uS[c]
                        acc[(fam, "guu", c, d)] += float(0.5 * np.einsum("n,nkm,nkm->", ww, duc, dud)
                                                         + np.einsum("n,nk,nk->", ww * Vm, uc, ud))
            if "N" in uS:
                acc[(fam, "uu")] += float(np.einsum("n,nk,nk->", ww, uS["N"][0], uS["N"][0]))
            # check D: u = sum_m y_m B_m
            uy, duy = combination(prims, tens, y)
            con = ft.contractions(prims, tens, N, ww, Vm, uy, duy)
            acc[(fam, "s_gy")] += con["hb"]
            acc[(fam, "s_gy_kin")] += con["kin"]
            acc[(fam, "gyy")] += float(0.5 * np.einsum("n,nkm,nkm->", ww, duy, duy)
                                       + np.einsum("n,nk,nk->", ww * Vm, uy, uy))
            for c in UNITS:
                acc[(fam, "ay", c)] += float(np.einsum("n,nk,nk->", ww, src[c], uy))
    acc["seconds"] = time.time() - t0
    acc["y"] = y
    acc["points"] = int(r1.size)
    return acc


def family_matrices(dbasis, sigma):
    """The exact matrices of a D^o family: S and H = T - 2 V + W (ps_sources.unit_forms' combination)."""
    S, T, V, W = singlet_odd.build_components_sigma(dbasis, sigma)
    return S, T - 2 * V + W


def assemble(st, mats, acc, prec=512, noise_eps=1e-13):
    """Per family: the transformed, plain, perturbed and check-D forms T(c, d), and the checks' numbers."""
    s_ref = float(st.s.mid())
    norm_full = 3 * s_ref
    E = st.energy
    Ef = float(E.mid())
    y = acc["y"]
    out = {}
    for fam, (_, sigma, label, _) in FAMILIES.items():
        Sm, Hm = mats[fam]
        sa = [acc[(fam, "s_a", c)] for c in UNITS]
        sg = [acc[(fam, "s_g", c)] for c in UNITS]
        sy = acc[(fam, "s_gy")]
        exact_gy = pt.to_float(Hm) @ y - Ef * (pt.to_float(Sm) @ y)
        scale_gy = float(np.max(np.abs(exact_gy)))
        rng = np.random.default_rng(NOISE_SEED[fam])
        cols = ([sa[i] - sg[i] for i in range(2)] + sa + [sa[i] - sy for i in range(2)]
                + [(sa[i] - sg[i]) * (1 + noise_eps * rng.standard_normal(sa[i].size)) for i in range(2)])
        G = ps.plain_form(Sm, Hm, E, cols, prec=prec)
        T, T_plain, T_noise, T_smooth, corr = ([[0.0, 0.0], [0.0, 0.0]] for _ in range(5))
        T_y, T_y_plain, corr_y = [0.0, 0.0], [0.0, 0.0], [0.0, 0.0]
        for i, c in enumerate(UNITS):
            for j, d in enumerate(UNITS):
                k = (-acc[(fam, "au", c, d)] - acc[(fam, "au", d, c)]
                     + 0.5 * (acc[(fam, "guu", c, d)] + acc[(fam, "guu", d, c)]))
                corr[i][j] = k / norm_full
                T[i][j] = (G[i][j] + k) / norm_full
                T_smooth[i][j] = G[i][j] / norm_full
                T_plain[i][j] = G[2 + i][2 + j] / norm_full
                T_noise[i][j] = (G[6 + i][6 + j] + k) / norm_full
            # check D, per unit: u_c replaced by B y
            k_y = -2 * acc[(fam, "ay", c)] + acc[(fam, "gyy")]
            T_y[i] = (G[4 + i][4 + i] + k_y) / norm_full
            T_y_plain[i] = T_plain[i][i]
            corr_y[i] = k_y / norm_full
        scale_g = max(float(np.max(np.abs(v))) for v in sg)
        dev_kin = (max(float(np.max(np.abs(acc[(fam, "s_g", c)] - acc[(fam, "s_g_kin", c)]))) for c in UNITS)
                   / scale_g if scale_g > 0 else 0.0)
        if any(np.any(acc[(fam, "s_a_ps", c)]) for c in UNITS):
            dev_proj = max(float(np.max(np.abs(acc[(fam, "s_a", c)] - acc[(fam, "s_a_ps", c)]))) for c in UNITS)
            scale_proj = max(float(np.max(np.abs(acc[(fam, "s_a_ps", c)]))) for c in UNITS)
        else:
            dev_proj, scale_proj = None, None
        out[label] = {
            "T": T, "T_plain": T_plain, "T_noise": T_noise, "T_smooth": T_smooth, "correction": corr,
            "checkB_dev": dev_proj, "checkB_scale": scale_proj, "checkC_rel": dev_kin,
            "checkD_sg_dev": float(np.max(np.abs(sy - exact_gy)) / scale_gy),
            "checkD_sg_kin_dev": float(np.max(np.abs(sy - acc[(fam, "s_gy_kin")])) / scale_gy),
            # relative to the size of the terms that cancel, as the 3F^o tool's check D
            "checkD_T_rel": max(abs(T_y[i] - T_y_plain[i]) / (abs(T_y[i]) + abs(corr_y[i])) for i in range(2)),
            "T_y": T_y, "correction_y": corr_y,
            "u_N_norm_over_state": acc[(fam, "uu")] / norm_full,
        }
    return out


def rows_from(forms):
    """The two rows from the unit forms, as ps_sources.rows_from_forms forms them (transformed, plain, noise)."""
    q = ps.operator_coefficients()

    def form(T, left, right):
        return sum(q[left][c] * q[right][d] * T[c][d] for c in range(2) for d in range(2))

    out = {}
    for fam, (_, _, label, f) in FAMILIES.items():
        qp, qq = f"Q'_{fam}", f"Q_{fam}"
        r = {}
        for key, name in (("T", "row"), ("T_plain", "row_plain"), ("T_noise", "row_noise")):
            T = forms[label][key]
            r[name] = f / math.pi * 0.5 * (form(T, qp, qq) + form(T, qq, qp))
        T = forms[label]["T"]
        r["asymmetry"] = f / math.pi * (form(T, qp, qq) - form(T, qq, qp))
        r["QQ"], r["QpQp"], r["QpQ"] = form(T, qq, qq), form(T, qp, qp), form(T, qp, qq)
        Tp = forms[label]["T_plain"]
        r["QQ_plain"], r["QpQp_plain"] = form(Tp, qq, qq), form(Tp, qp, qp)
        out[label] = r
    return out


def reference_rows(omega, omega_d, n):
    """Committed plain D^o rows at (omega, omega_d, n): PS1's (both families) and PS7's (3D^o)."""
    out = {}
    for d, name in REFERENCES:
        for f in sorted((HERE / d).glob("*.json")):
            r = json.loads(f.read_text())
            if r.get("omega") != omega or r.get("omega_d") != omega_d or r.get("quadrature_n") != n:
                continue
            if "rows" in r:
                for label in ("3Do", "1Do"):
                    out.setdefault(label, (r["rows"][label]["row"], f"{d}/{f.name}"))
            else:
                out.setdefault("3Do", (r["row"], f"{d}/{f.name}"))
    return out


def row(omega, omega_d, n=8, chunk=1500, prec=512, noise_eps=1e-13, check_b=True, y=None):
    t0 = time.time()
    st, _, _ = sp1.solve_p(omega, prec=prec)
    dbasis = ps.d_basis(omega_d)
    t_s = time.time()
    mats = {fam: family_matrices(dbasis, sigma) for fam, (_, sigma, _, _) in FAMILIES.items()}
    t_m = time.time()
    acc = quadrature_sums(st, dbasis, n=n, chunk=chunk, check_b=check_b, y=y)
    forms = assemble(st, mats, acc, prec=prec, noise_eps=noise_eps)
    rows = rows_from(forms)
    s_ref = float(st.s.mid())
    refs = reference_rows(omega, omega_d, n)
    for label, r in rows.items():
        ref = refs.get(label)
        r["reference_row"], r["reference_file"] = (ref if ref else (None, None))
        r["reference_plain_dev"] = (r["row_plain"] - ref[0]) if ref else None
    return {"state": "2^3P", "rows_label": "3Do (Q_B), 1Do (Q_C)", "omega": omega, "N": len(st.basis),
            "omega_d": omega_d, "N_d": len(dbasis), "E": st.energy.str(22, radius=False), "quadrature_n": n,
            "points": acc["points"], "chunk": chunk, "rule": "log", "noise_eps": noise_eps, "check_b": check_b,
            "y_default": y is None, "norm_ratio": acc["norm"] / (3 * s_ref),
            "checkA_dev": acc["checkA"], "checkA_scale": acc["checkA_scale"],
            "checkA_rel": acc["checkA"] / acc["checkA_scale"],
            "forms": forms, "rows": rows,
            "seconds_state": round(t_s - t0), "seconds_matrices": round(t_m - t_s),
            "seconds_quadrature": round(acc["seconds"]), "seconds": round(time.time() - t0)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("trial")
    t.add_argument("--omega", type=int, default=4)
    t.add_argument("--omega-d", type=int, default=3)
    t.add_argument("--n", type=int, default=6)
    t.add_argument("--chunk", type=int, default=1500)
    t.add_argument("--out")
    args = ap.parse_args(argv)
    out = row(args.omega, args.omega_d, n=args.n, chunk=args.chunk)
    text = json.dumps(out, indent=1, default=float) + "\n"
    if args.out:
        pathlib.Path(args.out).write_text(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
