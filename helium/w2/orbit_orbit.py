#!/usr/bin/env python3
"""Task R3 (W2), run 2: the orbit-orbit expectation value of helium 2^3S,

    O_oo = <p1^i (delta^ij/r + r^i r^j/r^3) p2^j>   (r = r12),

which the Breit-Pauli energy E4 = <H^(4)> needs (w2_formulas.e4_triplet_s) and which is not among
the operators of H3 and H5. Real wave function and p = -i grad, so
O_oo = int (d1_i psi) K_ij (d2_j psi) / int psi^2 with K = (delta_ij + r_i r_j/r^2)/r.
Double-precision quadrature on the symmetric rule of helium/wavefunctions/quadrature.py, as H5's
bulk operators (helium/checks/h5/table4_ops.py). As a check of this code path the script also
computes Q24 = <p1^i (r^i r^j + delta^ij r^2)/(r1 r^3) p2^j>, the same kernel times 1/r1, which
H5 stored (helium/checks/h5/results_h5_23S.json; our own value, not a published one).
All values are **estimates**.

    python helium/w2/orbit_orbit.py --omega 12 --out FILE.json [--n 10 12]
"""

import argparse
import json
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from states import solve_state  # noqa: E402


def orbit_orbit(state, n=10, rmax=90.0, chunk=4000):
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w, *_ = qd.symmetric_rule(n, rmax)
    norm = oo = q24 = 0.0
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        a1, a2, a = r1[sl], r2[sl], r[sl]
        psi, grad, _ = cartesian_derivatives(ev, state.sym, a1, a2, a)
        _, _, vr = qd.frame(a1, a2, a)
        ur = vr / a[:, None]
        g1, g2 = grad[:, :, :3], grad[:, :, 3:]
        kernel = (np.einsum("nmi,nmi->n", g1, g2)
                  + np.einsum("nm,nm->n", np.einsum("nmi,ni->nm", g1, ur), np.einsum("nmi,ni->nm", g2, ur))) / a
        norm += float(np.sum(w[sl] * (psi**2).sum(1)))
        oo += float(np.sum(w[sl] * kernel))
        q24 += float(np.sum(w[sl] * kernel / a1))
    nc = psi.shape[1]
    return {"orbit_orbit": oo / norm, "Q24_check": q24 / norm, "norm_quadrature": norm / nc, "npoints": int(r1.size)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--omega", type=int, required=True)
    ap.add_argument("--n", type=int, nargs="+", default=[10])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    t = time.time()
    st = solve_state("2^3S", args.omega)
    row = {"state": "2^3S", "omega": args.omega, "N": len(st.basis), "E": st.energy.str(25, radius=False),
           "seconds_solve": round(time.time() - t, 1), "quadrature": {}}
    for n in args.n:
        t = time.time()
        res = orbit_orbit(st, n=n)
        res["seconds"] = round(time.time() - t, 1)
        row["quadrature"][str(n)] = res
        print(args.omega, n, res, flush=True)
    pathlib.Path(args.out).write_text(json.dumps(row, indent=1) + "\n")


if __name__ == "__main__":
    main()
