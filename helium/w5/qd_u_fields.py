#!/usr/bin/env python3
"""Task W5, run 78: stage D12's u_D for the Q_D sources of 2^3P, at quadrature points, with its gradient (a tool:
it computes no row; every number from it is an **estimate**, double precision).

    python helium/w5/qd_u_fields.py check-c --omega 3 --n 4      # PT1's check C for T1(u_D) on a small basis

What. Stage D12 (d12_qd_uc.py) derived, for X^{ijk} = Q_D^{ij} Psi^k (Q_D^{ij} = (delta^ij/r^3 - 3 r^i r^j/r^5)/2,
r = r1 - r2, as ps_sources.qd_tensor),

    u_D = w U_tl,  U^{ijk} = (1/8)[(delta^ij - n^i n^j) Psi^k/|r| - n^j d_r^i Psi^k - n^i d_r^j Psi^k],
    U_tl = U - (1/3) delta^ij U^{llk},  d_r = (grad1 - grad2)/2,  n = r/|r|,  w = 4 r1^2 r2^2/(r1^2 + r2^2)^2,

so that X - (H - E) u_D is square integrable. This file evaluates u_D and its gradient in the six Cartesian
coordinates (r1, r2) from Psi, its gradient and its Hessian (hessian.cartesian_derivatives' arrays: (n, 3),
(n, 3, 6), (n, 3, 6, 6)), and splits both into the three family parts with el3_p_sym.parts (T1: 3P^o, T2: 3D^o,
T3: 3F^o), as rule PS2 splits X. The parts are linear with constant coefficients, so the gradient of a part is
the part of the gradient. T1(u_D) (n, 3) and its gradient (n, 3, 6) have the shapes that
pt_transformed_p.contractions takes, so PT1's weak form applies to the 3P^o family unchanged.

Gradient, term by term (J = d r/d(r1, r2) = [I, -I]; nJ = n . J): d|r| = nJ, d(1/|r|) = -nJ/|r|^2,
dn^i = (J^i - n^i nJ)/|r|, d(Psi^k) = grad^k, d(d_r^i Psi^k) = (hess^k_{i,.} - hess^k_{3+i,.})/2,
d ln w = (2 r1/r1^2 - 4 r1/(r1^2 + r2^2), 2 r2/r2^2 - 4 r2/(r1^2 + r2^2)) (PT1's 'w/2r' gradient without its 1/r).

Check C here (`check_c`): with T1(u_D) as u on the 3P^o basis (the state's own primitives, triplet sign), s_g by
the Laplacian route (H on the basis function) equals s_g by the kinetic route (grad u, PT1's weak form): it tests
the gradient and both integrations by parts at the quadrature's accuracy. No source vector, sum or row is formed.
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
import el3_p_sym as eps  # noqa: E402

J6 = np.hstack([np.eye(3), -np.eye(3)])         # d r^a / d X_p, X = (r1, r2)


def u_d_tensor(psi, grad, hess, x1, x2, xr=None, r12=None, with_w=True):
    """u_D^{ijk} (n, 3, 3, 3) and its gradient (n, 3, 3, 3, 6) at the points (positions x1, x2: (n, 3)).
    with_w=False gives U_tl (D12's 'U' mode). Pass the quadrature frame's xr and the rule's r12 where r12 can be
    tiny (the log rule goes down to about 1e-12): x1 - x2 would lose the digits there. As ps_sources.qd_tensor,
    the direction is xr/|xr| and the length r12."""
    if xr is None:
        xr = x1 - x2
    n = xr / np.linalg.norm(xr, axis=1)[:, None]
    rho = np.linalg.norm(xr, axis=1) if r12 is None else np.asarray(r12, dtype=float)
    eye = np.eye(3)
    nJ = n @ J6                                                                   # (n, 6)
    dn = (J6[None] - n[:, :, None] * nJ[:, None, :]) / rho[:, None, None]          # (n, 3, 6)
    dinv = -nJ / rho[:, None] ** 2                                                # d(1/rho), (n, 6)
    Dpsi = 0.5 * (grad[:, :, :3] - grad[:, :, 3:]).transpose(0, 2, 1)             # [n, i, k] = d_r^i Psi^k
    dDpsi = 0.5 * (hess[:, :, :3, :] - hess[:, :, 3:, :]).transpose(0, 2, 1, 3)   # [n, i, k, p]
    P = eye[None] - n[:, :, None] * n[:, None, :]                                 # delta - n n, (n, 3, 3)
    dP = -(dn[:, :, None, :] * n[:, None, :, None] + n[:, :, None, None] * dn[:, None, :, :])
    inv = 1.0 / rho
    U = (np.einsum("nij,nk->nijk", P, psi) * inv[:, None, None, None]
         - np.einsum("nj,nik->nijk", n, Dpsi) - np.einsum("ni,njk->nijk", n, Dpsi)) / 8
    dU = (np.einsum("nijp,nk->nijkp", dP, psi) * inv[:, None, None, None, None]
          + np.einsum("nij,nkp->nijkp", P, grad) * inv[:, None, None, None, None]
          + np.einsum("nij,nk,np->nijkp", P, psi, dinv)
          - np.einsum("njp,nik->nijkp", dn, Dpsi) - np.einsum("nj,nikp->nijkp", n, dDpsi)
          - np.einsum("nip,njk->nijkp", dn, Dpsi) - np.einsum("ni,njkp->nijkp", n, dDpsi)) / 8
    tr = np.einsum("nllk->nk", U)
    dtr = np.einsum("nllkp->nkp", dU)
    U = U - np.einsum("ij,nk->nijk", eye, tr) / 3
    dU = dU - np.einsum("ij,nkp->nijkp", eye, dtr) / 3
    if not with_w:
        return U, dU
    s1 = np.einsum("nk,nk->n", x1, x1)
    s2 = np.einsum("nk,nk->n", x2, x2)
    w = 4 * s1 * s2 / (s1 + s2) ** 2
    dlw = np.hstack([2 * x1 / s1[:, None] - 4 * x1 / (s1 + s2)[:, None],
                     2 * x2 / s2[:, None] - 4 * x2 / (s1 + s2)[:, None]])
    dw = w[:, None] * dlw
    return w[:, None, None, None] * U, (w[:, None, None, None, None] * dU
                                        + np.einsum("nijk,np->nijkp", U, dw))


def parts_with_gradient(T, dT):
    """el3_p_sym.parts of T (n, 3, 3, 3) and of each gradient slice of dT (n, 3, 3, 3, 6):
    ((T1, dT1), (T2, dT2), (T3, dT3)) with dT1 (n, 3, 6), dT2 (n, 3, 3, 6), dT3 (n, 3, 3, 3, 6)."""
    n = T.shape[0]
    vals = eps.parts(T)
    flat = np.moveaxis(dT, 4, 1).reshape(n * 6, 3, 3, 3)
    grads = [np.moveaxis(g.reshape((n, 6) + g.shape[1:]), 1, -1) for g in eps.parts(flat)]
    return tuple(zip(vals, grads))


def check_c(omega=3, n=4, chunk=1500, log=print):
    """PT1's check C for T1(u_D) on the 3P^o basis of the 2^3P state at omega: s_g by the Laplacian route and by
    the kinetic route, and their largest difference over the largest |s_g| (no source vector, sum or row)."""
    import ea_prime as ep
    import pt_transformed_p as pt
    import sp1_shr_p as sp1
    from hessian import Evaluator2, cartesian_derivatives
    import quadrature as qd

    t0 = time.time()
    st, S, H = sp1.solve_p(omega, prec=256)
    ev = Evaluator2(st.float_coefficients())
    r1, r2, r, w, *_ = ep.log_rule(n)
    E = float(st.energy.mid())
    N = len(st.basis)
    s_hb, s_kin, s_hb_U, s_kin_U = (np.zeros(N) for _ in range(4))
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        ww = w[sl] / pt.TWO_PI2
        psi, grad, hess = cartesian_derivatives(ev, "P", a1, a2, a)
        x1, x2, xr = qd.frame(a1, a2, a)
        prims = pt.primitive_fields(st.basis, a1, a2, a)
        Vm = -pt.Z / a1 - pt.Z / a2 + 1 / a - E
        for with_w, (hb, kin) in ((True, (s_hb, s_kin)), (False, (s_hb_U, s_kin_U))):
            u, du = u_d_tensor(psi, grad, hess, x1, x2, xr, a, with_w=with_w)
            (t1, dt1), _, _ = parts_with_gradient(u, du)
            con = pt.contractions(prims, -1, ww, Vm, t1, dt1)
            hb += con["hb"]
            kin += con["kin"]
    rel = float(np.max(np.abs(s_hb - s_kin)) / np.max(np.abs(s_hb)))
    rel_U = float(np.max(np.abs(s_hb_U - s_kin_U)) / np.max(np.abs(s_hb_U)))
    out = {"omega": omega, "N": N, "quadrature_n": n, "points": int(r1.size), "checkC_rel": rel,
           "checkC_rel_without_w": rel_U, "max_abs_s_g": float(np.max(np.abs(s_hb))),
           "seconds": round(time.time() - t0)}
    log(f"  check C for T1(u_D), Omega {omega} (N {N}), order {n}: max |s_g(lap) - s_g(kin)| / max |s_g| = "
        f"{rel:.2e} (without w: {rel_U:.2e}); {out['seconds']} s")
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("check-c")
    c.add_argument("--omega", type=int, default=3)
    c.add_argument("--n", type=int, default=4)
    c.add_argument("--out")
    args = ap.parse_args(argv)
    out = check_c(args.omega, args.n)
    if args.out:
        pathlib.Path(args.out).write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
