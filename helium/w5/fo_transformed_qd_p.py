#!/usr/bin/env python3
"""Task W5, run 81: PT1's transformed second-order sum for the 3F^o (Q_D) spin row of helium 2^3P, with stage
D12's u_D (a tool; every number from it is an **estimate**: double-precision quadrature, convergence with the
basis). It forms no rule's row; a rule, pushed before its rows, must say which rows it takes.

    python helium/w5/fo_transformed_qd_p.py trial --omega 3 --omega-f 2 --n 4 [--out FILE.json]

Why. Rules PS3 to PS6 (ps3_fo_rows_p.py ... ps6_fo_omega11_p.py) give PYP21 Table 3's 3F^o (Q_D) row of 2^3P as a
plain sum. After rule S20 its u (PS6's 5.20e-5, counted twice) is 41 % of S_spin(2^3P)'s u (NOTES 89e). Its
source T3(X), X^{ijk} = Q_D^{ij} Psi^k, behaves like 1/r^2 where the electrons meet, as the 3P^o part T1(X) did
before rule PQ1 (run 79) removed that term with T1(u_D). This file does the same for 3F^o with T3(u_D) (stage
D12, d12_qd_uc.py; qd_u_fields.py evaluates u_D and its gradient), on PS3's basis (ps_sources.f_basis:
odd_states kinds '111' and '112' on the state's exponent pairs).

The identity (PT1's, with P = 1: the state 2^3P is not in the 3F^o family). f = T3(X), u = T3(u_D),
g = (H - E) u, G = (E - H)^-1 on 3F^o, so G g = -u:

    <f|G|f> = <f - g|G|f - g> - 2 <f|u> + <g|u>.

T3 is linear with constant coefficients (el3_p_sym.parts), so it commutes with H - E: the 3F^o part of
X - (H - E) u_D is T3(X) - (H - E) T3(u_D), square integrable as D12 showed for the whole tensor.

Basis functions (triplet, odd_states.py): B = T_K phi - SIGN[K] T_Kbar phi~ (ps_sources.project's sign
convention with sigma = -1), K in {'111', '112'}, Kbar = SWAPPED[K]. Each T_K is a polynomial, harmonic in each
electron's coordinates (odd_states.tensor_checks), so for a = 1, 2

    lap_a (T_K phi) = T_K lap_a phi + 2 grad_a T_K . grad_a phi,

and no second derivative of T_K is needed. T_K's values are el3_p_sym.tensor_at's (the code PS2 and PS3 project
with); its gradient comes from odd_states.tensor's SymPy polynomials, differentiated and lambdified here. The
primitives' fields are second_order._primitive_derivs' (PT1's primitive_fields).

Weak form, checks C and D as PT1's: s_g[N] = sum_c <(H - E) B_N^c|u^c> by H on the basis functions (the Laplacian
route) and by (1/2) <grad B_N . grad u> + <B_N (V - E) u> (the kinetic route); <g|u> = (1/2) <grad u . grad u> +
<u (V - E) u>.

Normalization (PS3's fo_row, ps_sources.qd_forms): with full sums over the 27 components divided by 2 pi^2, the
stored exact matrices of singlet_odd.build_components_sigma(f_basis, -1) are the full sums
(el3_p_sym.CONTRACTION['Fo'] = 1), and T_3Fo = s^T (E S - H)^-1 s / (3 s_ref) (QD_FACTOR['3Fo'] = 1), the row
(1/(3 pi)) T_3Fo, entering E_SE twice. So here, with M = (E S - H)^-1,

    T = [ (s_a - s_g)^T M (s_a - s_g) - 2 <a|u> + <g|u> ] / (3 s_ref),   row = T / (3 pi),

where s_a = s_f and every bracket is a full sum over the components divided by 2 pi^2. Check E tests the
normalization of the plain part; check D tests the corrections' normalization against the plain part.

Checks built in (no published number is used):
  A. the split X = rebuild(T1, T2, T3) (PS2's check) and u_D = rebuild(parts of u_D), at every point;
  B. the source vector by this file's contractions equals ps_sources.project's (PS2's and PS3's projection);
  C. s_g by the Laplacian route equals s_g by the kinetic route (tests grad u, grad T_K and both integrations by
     parts);
  D. with u replaced by a basis combination u = sum_m y_m B_m (y standard normal from pt_transformed_p.Y_SEED):
     s_g equals (H - E S) y from the exact matrices, and the transformed sum equals the plain sum (an identity in
     the basis: it tests the assembly, the normalization and the weak form);
  E. the plain row reproduces a committed 3F^o row of PS2 or PS3 to PS6 at the same (Omega, Omega_F, order),
     where one exists;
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
import odd_states as od  # noqa: E402
import pe_states as pe  # noqa: E402
import ps_sources as ps  # noqa: E402
import pt_transformed_p as pt  # noqa: E402
import qd_u_fields as qf  # noqa: E402
import quadrature as qd  # noqa: E402
import second_order as so  # noqa: E402
import singlet_odd  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

TWO_PI2 = 2 * math.pi**2
Z = 2.0
SIGMA = -1                                   # the 3F^o family of the triplet: B = T_K phi - SIGN[K] T_Kbar phi~
FACTOR = ps.QD_FACTOR["3Fo"]                 # 1
NOISE_SEED = 20261232                        # PS3's seed for 3F^o (ps_sources.qd_forms: 20261230 + 1 + 1)
REFERENCE_DIRS = ("ps2_rows", "ps3_rows", "ps4_rows", "ps5_rows", "ps6_rows")
_GRAD = {}


def tensor_gradient(kind, x1, x2):
    """The gradient of T_kind's 27 components in X = (r1, r2), (n, 27, 6): odd_states.tensor's polynomials,
    differentiated in SymPy and lambdified (in pe_states' coordinates, as el3_p_sym.tensor_at)."""
    f = _GRAD.get(kind)
    if f is None:
        X = list(pe._X1) + list(pe._X2)
        f = _GRAD[kind] = sp.lambdify(X, [sp.diff(t, x) for t in od.tensor(kind) for x in X], "numpy")
    n = x1.shape[0]
    vals = f(*x1.T, *x2.T)
    return np.stack([np.broadcast_to(np.asarray(v, float), (n,)) for v in vals], axis=1).reshape(n, 27, 6)


def tensor_fields(fbasis, x1, x2):
    """For every kind K of the basis: (T_K, grad T_K, T_Kbar, grad T_Kbar, c_K, columns), with
    c_K = SIGMA x SIGN[K] (B = T_K phi + c_K T_Kbar phi~, ps_sources.project's convention)."""
    out = {}
    for k in sorted({kk for kk, _ in fbasis}):
        kb, sign = eps.PARTNER[k]
        cols = np.array([i for i, (kk, _) in enumerate(fbasis) if kk == k])
        out[k] = (eps.tensor_at(k, x1, x2), tensor_gradient(k, x1, x2), eps.tensor_at(kb, x1, x2),
                  tensor_gradient(kb, x1, x2), float(SIGMA * sign), cols)
    return out


def primitive_fields(fbasis, r1, r2, r12):
    """second_order._primitive_derivs of the primitives and of the swapped primitives: value (n, N), gradient
    (n, N, 6) = (grad1, grad2), and lap1 + lap2 (n, N), for phi and for phi~."""
    prims = [f for _, f in fbasis]
    out = []
    for swapped in (False, True):
        P, G1, G2, L1, L2, _ = so._primitive_derivs(prims, r1, r2, r12, swapped)
        out.append((P, np.concatenate([G1, G2], axis=2), L1 + L2))
    return tuple(out)


def contractions(prims, tens, N, ww, Vm, u, du=None):
    """Sums over the points of ww x (basis field . u) for every basis function, u (n, 27), du (n, 27, 6):
    s_val[N] = sum_c <B_N^c u^c>; s_hb[N] = sum_c <[(-1/2)(lap1 + lap2) + V - E] B_N^c u^c> (the Laplacian
    route, with lap_a (T phi) = T lap_a phi + 2 grad_a T . grad_a phi); and, if du is given,
    s_kin[N] = (1/2) sum_c <grad B_N^c . grad u^c> + sum_c <(V - E) B_N^c u^c>."""
    (P, GP, LP), (Q, GQ, LQ) = prims
    out = {"val": np.zeros(N), "hb": np.zeros(N)}
    if du is not None:
        out["kin"] = np.zeros(N)
    for TA, dTA, TB, dTB, c, cols in tens.values():
        Au = np.einsum("nc,nc->n", TA, u)
        Bu = np.einsum("nc,nc->n", TB, u)
        dAu = np.einsum("ncp,nc->np", dTA, u)
        dBu = np.einsum("ncp,nc->np", dTB, u)
        Pc, Qc = P[:, cols], Q[:, cols]
        GPc, GQc = GP[:, cols], GQ[:, cols]
        val = (ww * Au) @ Pc + c * ((ww * Bu) @ Qc)
        lap = ((ww * Au) @ LP[:, cols] + 2 * np.einsum("n,nNp,np->N", ww, GPc, dAu)
               + c * ((ww * Bu) @ LQ[:, cols] + 2 * np.einsum("n,nNp,np->N", ww, GQc, dBu)))
        pot = (ww * Vm * Au) @ Pc + c * ((ww * Vm * Bu) @ Qc)
        out["val"][cols] = val
        out["hb"][cols] = -0.5 * lap + pot
        if du is not None:
            a_A = np.einsum("ncp,ncp->n", dTA, du)
            a_B = np.einsum("ncp,ncp->n", dTB, du)
            b_A = np.einsum("nc,ncp->np", TA, du)
            b_B = np.einsum("nc,ncp->np", TB, du)
            kin = ((ww * a_A) @ Pc + np.einsum("n,nNp,np->N", ww, GPc, b_A)
                   + c * ((ww * a_B) @ Qc + np.einsum("n,nNp,np->N", ww, GQc, b_B)))
            out["kin"][cols] = 0.5 * kin + pot
    return out


def combination(prims, tens, y):
    """u = sum_N y_N B_N at the points (n, 27) and its gradient (n, 27, 6)."""
    (P, GP, _), (Q, GQ, _) = prims
    n = P.shape[0]
    u, du = np.zeros((n, 27)), np.zeros((n, 27, 6))
    for TA, dTA, TB, dTB, c, cols in tens.values():
        yc = y[cols]
        Py, Qy = P[:, cols] @ yc, Q[:, cols] @ yc
        GPy, GQy = np.einsum("nNp,N->np", GP[:, cols], yc), np.einsum("nNp,N->np", GQ[:, cols], yc)
        u += TA * Py[:, None] + c * TB * Qy[:, None]
        du += (dTA * Py[:, None, None] + TA[:, :, None] * GPy[:, None, :]
               + c * (dTB * Qy[:, None, None] + TB[:, :, None] * GQy[:, None, :]))
    return u, du


def quadrature_sums(st, fbasis, n=8, chunk=1500, check_b=True, y=None):
    """The quadrature sums of the 3F^o (Q_D) row (full sums over the 27 components, divided by 2 pi^2).
    Check D's y: standard normal from pt.Y_SEED unless given."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    N = len(fbasis)
    E = float(st.energy.mid())
    if y is None:
        y = np.random.default_rng(pt.Y_SEED).standard_normal(N)
    y = np.asarray(y, dtype=float)
    if y.shape != (N,) or not np.all(np.isfinite(y)):
        raise ValueError(f"y must be {N} finite doubles")
    acc = {"norm": 0.0, "split_X": 0.0, "split_u": 0.0, "max_X": 0.0, "max_u": 0.0}
    for key in ("s_a", "s_a_ps", "s_g", "s_g_kin", "s_gy", "s_gy_kin"):
        acc[key] = np.zeros(N)
    for key in ("au", "guu", "ay", "gyy", "uu"):
        acc[key] = 0.0
    t0 = time.time()
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        npt = a1.size
        ww = w[sl] / TWO_PI2
        psi, grad, hess = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        Vm = -Z / a1 - Z / a2 + 1 / a - E
        acc["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        # the source, as PS2 and PS3 form it (ps_sources.qd_source_vectors, ps3_fo_rows_p.fo_source_vector)
        X = np.einsum("nij,nk->nijk", ps.qd_tensor(xr, a), psi)
        T1, T2, T3 = eps.parts(X)
        err = np.max(np.abs(eps.rebuild(T1, T2, T3) - X)) / (1 + np.max(np.abs(X)))
        acc["split_X"] = max(acc["split_X"], float(err))
        acc["max_X"] = max(acc["max_X"], float(np.max(np.abs(X))))
        src = T3.reshape(npt, 27)
        # u = T3(u_D) and its gradient (qd_u_fields.py, stage D12)
        uD, duD = qf.u_d_tensor(psi, grad, hess, x1, x2, xr, a)
        (t1, _), (t2, _), (t3, dt3) = qf.parts_with_gradient(uD, duD)
        err = np.max(np.abs(eps.rebuild(t1, t2, t3) - uD)) / (1 + np.max(np.abs(uD)))
        acc["split_u"] = max(acc["split_u"], float(err))
        acc["max_u"] = max(acc["max_u"], float(np.max(np.abs(uD))))
        u, du = t3.reshape(npt, 27), dt3.reshape(npt, 27, 6)
        prims = primitive_fields(fbasis, a1, a2, a)
        tens = tensor_fields(fbasis, x1, x2)
        acc["s_a"] += contractions(prims, tens, N, ww, Vm, src)["val"]
        if check_b:
            phi, phit = eps.primitives_at([f for _, f in fbasis], a1, a2, a)
            acc["s_a_ps"] += ps.project(fbasis, x1, x2, phi, phit, src, ww, SIGMA)
        con = contractions(prims, tens, N, ww, Vm, u, du)
        acc["s_g"] += con["hb"]
        acc["s_g_kin"] += con["kin"]
        acc["au"] += float(np.einsum("n,nc,nc->", ww, src, u))
        acc["uu"] += float(np.einsum("n,nc,nc->", ww, u, u))
        acc["guu"] += float(0.5 * np.einsum("n,ncp,ncp->", ww, du, du) + np.einsum("n,nc,nc->", ww * Vm, u, u))
        # check D: u = sum_m y_m B_m
        uy, duy = combination(prims, tens, y)
        con = contractions(prims, tens, N, ww, Vm, uy, duy)
        acc["s_gy"] += con["hb"]
        acc["s_gy_kin"] += con["kin"]
        acc["ay"] += float(np.einsum("n,nc,nc->", ww, src, uy))
        acc["gyy"] += float(0.5 * np.einsum("n,ncp,ncp->", ww, duy, duy) + np.einsum("n,nc,nc->", ww * Vm, uy, uy))
    acc["seconds"] = time.time() - t0
    acc["y"] = y
    acc["points"] = int(r1.size)
    return acc


def assemble(st, S, H, acc, prec=512, noise_eps=1e-13, seed=NOISE_SEED):
    """The transformed, plain, check-D and perturbed forms T, the row and the checks' numbers. S, H: the exact
    3F^o matrices (fmpq_mat, singlet_odd.build_components_sigma(f_basis, -1), H = T - 2 V + W)."""
    s_ref = float(st.s.mid())
    norm_full = 3 * s_ref
    E = float(st.energy.mid())
    sa, sg, sy, y = acc["s_a"], acc["s_g"], acc["s_gy"], acc["y"]
    exact_gy = pt.to_float(H) @ y - E * (pt.to_float(S) @ y)
    scale_gy = float(np.max(np.abs(exact_gy)))
    dev_gy = float(np.max(np.abs(sy - exact_gy)) / scale_gy)
    dev_gy_kin = float(np.max(np.abs(sy - acc["s_gy_kin"])) / scale_gy)
    rng = np.random.default_rng(seed)
    cols = [sa - sg, sa, sa - sy, (sa - sg) * (1 + noise_eps * rng.standard_normal(sa.size))]
    G = ps.plain_form(S, H, st.energy, cols, prec=prec)
    corr = -2 * acc["au"] + acc["guu"]
    corr_y = -2 * acc["ay"] + acc["gyy"]
    T = FACTOR * (G[0][0] + corr) / norm_full
    T_plain = FACTOR * G[1][1] / norm_full
    T_y = FACTOR * (G[2][2] + corr_y) / norm_full
    T_noise = FACTOR * (G[3][3] + corr) / norm_full
    scale_g = float(np.max(np.abs(sg)))
    dev_kin = float(np.max(np.abs(sg - acc["s_g_kin"]))) / scale_g if scale_g > 0 else float(np.max(np.abs(acc["s_g_kin"])))
    if np.any(acc["s_a_ps"]):
        dev_proj = float(np.max(np.abs(sa - acc["s_a_ps"])))
        scale_proj = float(np.max(np.abs(acc["s_a_ps"])))
    else:
        dev_proj, scale_proj = None, None
    form = {"T": T, "T_plain": T_plain, "T_noise": T_noise, "T_smooth": FACTOR * G[0][0] / norm_full,
            "correction": FACTOR * corr / norm_full, "T_y": T_y, "correction_y": FACTOR * corr_y / norm_full,
            "checkB_dev": dev_proj, "checkB_scale": scale_proj, "checkC_rel": dev_kin,
            "checkD_sg_dev": dev_gy, "checkD_sg_kin_dev": dev_gy_kin,
            "checkD_T_rel": abs(T_y - T_plain) / (abs(T_y) + abs(FACTOR * corr_y / norm_full)),
            "u_norm_over_state": acc["uu"] / norm_full}
    row = {"row": T / (3 * math.pi), "row_plain": T_plain / (3 * math.pi), "row_noise": T_noise / (3 * math.pi)}
    return form, row


def reference_row(omega, omega_f, n):
    """A committed plain 3F^o (Q_D) row at (omega, omega_f, n): PS2's (rows['3Fo']) or PS3's to PS6's ('row')."""
    for d in REFERENCE_DIRS:
        for f in sorted((HERE / d).glob("*.json")):
            r = json.loads(f.read_text())
            if r.get("omega") == omega and r.get("omega_f") == omega_f and r.get("quadrature_n") == n:
                return (r["rows"]["3Fo"]["row"] if "rows" in r else r["row"]), f"{d}/{f.name}"
    return None, None


def row(omega, omega_f, n=8, chunk=1500, prec=512, noise_eps=1e-13, check_b=True, y=None):
    t0 = time.time()
    st, _, _ = sp1.solve_p(omega, prec=prec)
    fbasis = ps.f_basis(omega_f)
    t_s = time.time()
    S, Tm, V, W = singlet_odd.build_components_sigma(fbasis, SIGMA)
    H = Tm - 2 * V + W
    t_m = time.time()
    acc = quadrature_sums(st, fbasis, n=n, chunk=chunk, check_b=check_b, y=y)
    form, rw = assemble(st, S, H, acc, prec=prec, noise_eps=noise_eps)
    s_ref = float(st.s.mid())
    ref, ref_file = reference_row(omega, omega_f, n)
    return {"state": "2^3P", "row_label": "3Fo (Q_D)", "omega": omega, "N": len(st.basis), "omega_f": omega_f,
            "N_f": len(fbasis), "E": st.energy.str(22, radius=False), "quadrature_n": n, "points": acc["points"],
            "chunk": chunk, "rule": "log", "noise_eps": noise_eps, "check_b": check_b, "y_default": y is None,
            "norm_ratio": acc["norm"] / (3 * s_ref), "checkA_split_X": acc["split_X"],
            "checkA_split_u": acc["split_u"], "max_abs_X": acc["max_X"], "max_abs_uD": acc["max_u"],
            "form": form, "row": rw, "reference_row": ref, "reference_file": ref_file,
            "reference_plain_dev": (rw["row_plain"] - ref) if ref is not None else None,
            "seconds_state": round(t_s - t0), "seconds_matrices": round(t_m - t_s),
            "seconds_quadrature": round(acc["seconds"]), "seconds": round(time.time() - t0)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("trial")
    t.add_argument("--omega", type=int, default=3)
    t.add_argument("--omega-f", type=int, default=2)
    t.add_argument("--n", type=int, default=4)
    t.add_argument("--chunk", type=int, default=1500)
    t.add_argument("--out")
    args = ap.parse_args(argv)
    out = row(args.omega, args.omega_f, n=args.n, chunk=args.chunk)
    text = json.dumps(out, indent=1, default=float) + "\n"
    if args.out:
        pathlib.Path(args.out).write_text(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
