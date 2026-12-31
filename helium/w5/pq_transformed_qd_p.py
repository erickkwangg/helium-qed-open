#!/usr/bin/env python3
"""Task W5, run 79: PT1's transformed second-order sum for PS2's 3P^o (Q_D) spin row of helium 2^3P, with stage
D12's u_D (a tool; every number from it is an **estimate**: double-precision quadrature, convergence with the
basis).

    python helium/w5/pq_transformed_qd_p.py trial --omega 3 --n 6 [--out FILE.json]   # one row, with its checks

Why. Rule PS2 (ps2_qd_rows_p.py, run 6) gives PYP21 Table 3's 3P^o (Q_D) row of 2^3P as a plain sum, u 3.7e-5
from a slow power-law tail (p = 0.84): X^{ijk} = Q_D^{ij} Psi^k behaves like 1/r^2 where the electrons meet, so
its 3P^o part T1(X) is not square integrable. Stage D12 (d12_qd_uc.py, run 78) derived a u_D for which
X - (H - E) u_D is square integrable; qd_u_fields.py evaluates it and its gradient. This file builds PT1's
transformed sum (pt_transformed_p.py) for the one 3P^o family and the one source of Q_D.

The identity (PT1's, one source f = T1(X), u = T1(u_D), g = (H - E) u; G' the resolvent of the 3P^o family with
2^3P excluded, P the projector off the state, G' g = -P u):

    <f|G'|f> = <f - g|G'|f - g> - 2 <f|P u> + <g|P u>.

The parts T1, T2, T3 of el3_p_sym.parts are linear with constant coefficients, so T1 commutes with H - E: the
3P^o part of X - (H - E) u_D is T1(X) - (H - E) T1(u_D). Weak form, check C and check D as PT1's: s_g by H on
the basis functions (the Laplacian route), <g|u> = (1/2)<grad u . grad u> + <u (V - E) u> (the kinetic route).

Normalization. PS2 (ps_sources.qd_forms): T_P = (20/3) x the reduced form of the per-component vectors s/3, the
row (1/(3 pi)) T_P, entering E_SE twice (Q'_D = 2 Q_D). PT1's 3P^o form is 2 x the same reduced form (the 2/9
of its plain sums), with corrections (2/(3 s_ref)) [...] in full sums over components divided by 2 pi^2. So here

    T = (20/27) (s_a - s_g)^T M (s_a - s_g) / s_ref + (20/(9 s_ref)) [ - 2 <a|P u> + <g|P u> ],
    row = T / (3 pi),

PT1's formula with 2/9 and 2/3 replaced by 20/27 and 20/9 (NOTES 87h). Check E tests it: the plain part must
reproduce PS2's committed rows.

Checks built in (no published number is used):
  A. the split X = rebuild(T1, T2, T3) (PS2's check 2) and u_D = rebuild(parts of u_D), at every point;
  B. the source vector by pt_transformed_p.contractions equals ps_sources.project's (PS2's projection);
  C. s_g by the Laplacian route equals s_g by the kinetic route;
  D. with u replaced by a basis combination u = sum_m y_m B_m (y PT1's, standard normal from Y_SEED): s_g
     equals 3 (H - E S) y from the exact matrices, and the transformed sum equals the plain sum;
  E. the plain row reproduces PS2's committed 3P^o (Q_D) row at the same Omega and order, where it exists;
  F. the quadrature gives the state's norm.
"""

import argparse
import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w5", "helium/w3", "helium/w2", "helium/wavefunctions", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))
import ea_prime as ep  # noqa: E402
import el3_p_sym as eps  # noqa: E402
import ps_sources as ps  # noqa: E402
import pt_transformed_p as pt  # noqa: E402
import qd_u_fields as qf  # noqa: E402
import quadrature as qd  # noqa: E402
import sh1_shr as sh  # noqa: E402
import sp1_shr_p as sp1  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

TWO_PI2 = 2 * math.pi**2
Z = 2.0
SIGMA = -1                                   # the 3P^o family: the 2^3P basis, triplet sign
FACTOR = ps.QD_FACTOR["3Po"]                 # 20/3
PS2_ROWS = HERE / "ps2_rows"
NOISE_SEED = 20261231


def quadrature_sums(st, n=8, chunk=1500, check_b=True, y=None):
    """The quadrature sums of the 3P^o (Q_D) row (full sums over components, divided by 2 pi^2).
    Check D's y: PT1's (standard normal from pt.Y_SEED) unless given."""
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    basis = st.basis
    pbasis = [("1", f) for f in basis]
    N = len(basis)
    E = float(st.energy.mid())
    if y is None:
        y = np.random.default_rng(pt.Y_SEED).standard_normal(N)
    y = np.asarray(y, dtype=float)
    if y.shape != (N,) or not np.all(np.isfinite(y)):
        raise ValueError(f"y must be {N} finite doubles")
    acc = {"norm": 0.0, "split_X": 0.0, "split_u": 0.0, "max_X": 0.0, "max_u": 0.0}
    for key in ("s_a", "s_a_ps", "s_g", "s_g_kin", "s_gy", "s_gy_kin"):
        acc[key] = np.zeros(N)
    for key in ("psi_a", "psi_u", "au", "guu", "psi_y", "gyy", "ay"):
        acc[key] = 0.0
    t0 = time.time()
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / TWO_PI2
        psi, grad, hess = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        V = -Z / a1 - Z / a2 + 1 / a
        Vm = V - E
        acc["norm"] += float(np.einsum("n,nm,nm->", ww, psi, psi))
        # the source, as PS2 forms it (ps_sources.qd_source_vectors)
        X = np.einsum("nij,nk->nijk", ps.qd_tensor(xr, a), psi)
        T1, T2, T3 = eps.parts(X)
        err = np.max(np.abs(eps.rebuild(T1, T2, T3) - X)) / (1 + np.max(np.abs(X)))
        acc["split_X"] = max(acc["split_X"], float(err))
        acc["max_X"] = max(acc["max_X"], float(np.max(np.abs(X))))
        # u = T1(u_D) and its gradient (qd_u_fields.py, stage D12)
        uD, duD = qf.u_d_tensor(psi, grad, hess, x1, x2, xr, a)
        (t1, dt1), (t2, _), (t3, _) = qf.parts_with_gradient(uD, duD)
        err = np.max(np.abs(eps.rebuild(t1, t2, t3) - uD)) / (1 + np.max(np.abs(uD)))
        acc["split_u"] = max(acc["split_u"], float(err))
        acc["max_u"] = max(acc["max_u"], float(np.max(np.abs(uD))))
        prims = pt.primitive_fields(basis, a1, a2, a)
        acc["s_a"] += pt.contractions(prims, SIGMA, ww, Vm, T1)["val"]
        if check_b:
            phi, phit = eps.primitives_at([f for _, f in pbasis], a1, a2, a)
            acc["s_a_ps"] += ps.project(pbasis, x1, x2, phi, phit, T1, ww, SIGMA)
        con = pt.contractions(prims, SIGMA, ww, Vm, t1, dt1)
        acc["s_g"] += con["hb"]
        acc["s_g_kin"] += con["kin"]
        acc["psi_a"] += float(np.einsum("n,nk,nk->", ww, psi, T1))
        acc["psi_u"] += float(np.einsum("n,nk,nk->", ww, psi, t1))
        acc["au"] += float(np.einsum("n,nk,nk->", ww, T1, t1))
        acc["guu"] += float(0.5 * np.einsum("n,nkm,nkm->", ww, dt1, dt1) + np.einsum("n,nk,nk->", ww * Vm, t1, t1))
        # check D: u = sum_m y_m B_m
        uy, duy = pt.combination(prims, SIGMA, y)
        con = pt.contractions(prims, SIGMA, ww, Vm, uy, duy)
        acc["s_gy"] += con["hb"]
        acc["s_gy_kin"] += con["kin"]
        acc["psi_y"] += float(np.einsum("n,nk,nk->", ww, psi, uy))
        acc["gyy"] += float(0.5 * np.einsum("n,nkm,nkm->", ww, duy, duy) + np.einsum("n,nk,nk->", ww * Vm, uy, uy))
        acc["ay"] += float(np.einsum("n,nk,nk->", ww, T1, uy))
    acc["seconds"] = time.time() - t0
    acc["y"] = y
    acc["points"] = int(r1.size)
    return acc


def assemble(st, S, H, acc, prec=512, noise_eps=1e-13, seed=NOISE_SEED):
    """The transformed, plain, check-D and perturbed forms T, the row and the checks' numbers."""
    s_ref = float(st.s.mid())
    x = np.array([float(v.mid()) for v in st.x])
    E = st.energy
    norm_full = 3 * s_ref
    sa, sg, sy, y = acc["s_a"], acc["s_g"], acc["s_gy"], acc["y"]
    exact_gy = 3 * (pt.to_float(H) @ y - float(E.mid()) * (pt.to_float(S) @ y))
    dev_gy = float(np.max(np.abs(sy - exact_gy)) / np.max(np.abs(exact_gy)))
    dev_gy_kin = float(np.max(np.abs(acc["s_gy"] - acc["s_gy_kin"])) / np.max(np.abs(exact_gy)))
    rng = np.random.default_rng(seed)
    cols = [sa - sg, sa, sa - sy, (sa - sg) * (1 + noise_eps * rng.standard_normal(sa.size))]
    G, means, ortho = sh.gram(S, H, st.x, E, [c / 3 for c in cols], prec=prec)
    Gs = [[FACTOR * G[i][j] for j in range(len(cols))] for i in range(len(cols))]
    k = FACTOR / (3.0 * s_ref)                  # (20/3) x (2/(3 s_ref)) / 2 = 20/(9 s_ref)
    pa, pu, py = acc["psi_a"], acc["psi_u"], acc["psi_y"]
    psi_g = float(x @ sg)
    psi_gy = float(x @ sy)
    au = acc["au"] - pa * pu / norm_full
    guu = acc["guu"] - psi_g * pu / norm_full
    corr = k * (-2 * au + guu)
    ay = acc["ay"] - pa * py / norm_full
    gyy = acc["gyy"] - psi_gy * py / norm_full
    corr_y = k * (-2 * ay + gyy)
    T = Gs[0][0] + corr
    T_plain = Gs[1][1]
    T_y = Gs[2][2] + corr_y
    T_noise = Gs[3][3] + corr
    dev_kin = float(np.max(np.abs(sg - acc["s_g_kin"])) / np.max(np.abs(sg)))
    if np.any(acc["s_a_ps"]):
        dev_proj = float(np.max(np.abs(sa - acc["s_a_ps"])))
        scale_proj = float(np.max(np.abs(acc["s_a_ps"])))
    else:
        dev_proj, scale_proj = None, None
    form = {"T": T, "T_plain": T_plain, "T_noise": T_noise, "T_smooth": Gs[0][0], "correction": corr,
            "T_y": T_y, "correction_y": corr_y, "psi_g_over_norm": psi_g / norm_full,
            "checkB_dev": dev_proj, "checkB_scale": scale_proj, "checkC_rel": dev_kin,
            "checkD_sg_dev": dev_gy, "checkD_sg_kin_dev": dev_gy_kin,
            "checkD_T_rel": abs(T_y - T_plain) / (abs(T_y) + abs(corr_y)),
            "first_order": means[:2], "ortho": ortho}
    row = {"row": T / (3 * math.pi), "row_plain": T_plain / (3 * math.pi), "row_noise": T_noise / (3 * math.pi)}
    return form, row


def ps2_reference(omega, n):
    """PS2's committed plain 3P^o (Q_D) row at (omega, n), from any of its row files with that state and order."""
    for f in sorted(PS2_ROWS.glob("*.json")):
        d = json.loads(f.read_text())
        if d["omega"] == omega and d["quadrature_n"] == n:
            return d["rows"]["3Po"]["row"], f.name
    return None, None


def row(omega, n=8, chunk=1500, prec=512, noise_eps=1e-13, check_b=True, y=None):
    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=prec)
    t_m = time.time()
    acc = quadrature_sums(st, n=n, chunk=chunk, check_b=check_b, y=y)
    form, rw = assemble(st, S, H, acc, prec=prec, noise_eps=noise_eps)
    s_ref = float(st.s.mid())
    ref, ref_file = ps2_reference(omega, n)
    return {"state": "2^3P", "row_label": "3Po (Q_D)", "omega": omega, "N": len(st.basis),
            "E": st.energy.str(22, radius=False), "quadrature_n": n, "points": acc["points"], "chunk": chunk,
            "rule": "log", "noise_eps": noise_eps, "check_b": check_b,
            "y_default": y is None, "norm_ratio": acc["norm"] / (3 * s_ref),
            "checkA_split_X": acc["split_X"], "checkA_split_u": acc["split_u"],
            "max_abs_X": acc["max_X"], "max_abs_uD": acc["max_u"],
            "form": form, "row": rw,
            "ps2_reference": ref, "ps2_reference_file": ref_file,
            "ps2_plain_dev": (rw["row_plain"] - ref) if ref is not None else None,
            "seconds_matrices": round(t_m - t0), "seconds_quadrature": round(acc["seconds"]),
            "seconds": round(time.time() - t0)}


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("trial")
    t.add_argument("--omega", type=int, default=3)
    t.add_argument("--n", type=int, default=6)
    t.add_argument("--chunk", type=int, default=1500)
    t.add_argument("--out")
    args = ap.parse_args(argv)
    out = row(args.omega, n=args.n, chunk=args.chunk)
    text = json.dumps(out, indent=1, default=float) + "\n"
    if args.out:
        pathlib.Path(args.out).write_text(text)
    else:
        print(text)


if __name__ == "__main__":
    main()
