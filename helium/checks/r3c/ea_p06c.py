"""R3c (blind checker), run 4: E'_A from P06's explicit H'_A psi, with and without a cusp correction.

Why (NOTES.md section 4f). P06's explicit h = H'_A psi (eq. label `11`, p06form.py) has, near nucleus 1,
the singular part  [-(Z^2/2) psi - (Z/4) d psi/d r1](r1 = 0) / r1^2  (spherical average; the d/d r1 is
the partial at fixed r2 and r). With the exact cusp, d psi/d r1 = -Z psi at r1 = 0 and the coefficient
is -(Z^2/4) psi(0, r2, r2). A variational psi has the cusp function

    c(rho) = [d psi/d r1 + Z psi](r1 = 0, r2 = rho, r = rho)      (zero for the exact psi),

so its h carries an extra -(Z/4) c(r2) / r1^2 at nucleus 1. The second-order sum responds to a 1/r1^2
source with a ln r1 term, so E'_A is first order in c. The corrected source

    h_c = h + (Z/4) [ c(r2) w(r1) / r1^2 - c(r1) w(r2) / r2^2 ],   w(s) = exp(-gamma s),

equals h for the exact psi (c = 0), and its 1/r1^2 coefficient no longer depends on the slope of psi at
the nucleus. (The second term is the first with the electrons exchanged: c for nucleus 2 is -c by the
antisymmetry of psi.) gamma only shapes how the correction fades away from the nucleus; two values are
computed to show how much that choice matters.

For each state: b (P06 form, h in double at each point, phi_i and the sums in 80-bit long double, as
run_ea.py's _p06ld), the correction vectors bc(gamma) on the same points, and E'_A for b and b + bc(gamma)
with two 1e-17 noise draws each (one arb solve). A diagnostic: no rule for E'_A's value is applied here.

Run:  python helium/checks/r3c/ea_p06c.py helium/checks/r3c/cache/2S3_P_9.json [quad] [--save]
Estimates; nothing here is compared with any published or lead value.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ops  # noqa: E402
import run_ea  # noqa: E402
import ea_defect  # noqa: E402
import p06form  # noqa: E402

DT = np.longdouble
Z = 2
GAMMAS = (4, 16)


def cusp_on(prims, x_ld, values, block=4000):
    """c(rho) for the normalized psi at the given rho values (long double), via ea_defect.at_nucleus."""
    out = np.empty(len(values), dtype=DT)
    for s in range(0, len(values), block):
        v, d1 = ea_defect.at_nucleus(prims, values[s:s + block])
        out[s:s + block] = x_ld @ (d1 + DT(Z) * v)
    return out


def b_vectors(state, prims, quad, gammas=GAMMAS, chunk=1500):
    run_ea.DT = DT
    N = len(prims)
    P = run_ea.prim_arrays(prims)
    idx, sg, a, bb, c, al, be = P
    x_ld = np.array([DT(s) for s in state["x_str"]], dtype=DT) / np.sqrt(DT(state["norm"]))
    r1q, r2q, rq, wq = quad
    # c(rho) on every distinct radius of the rule (both orderings use the same two arrays)
    uniq = np.unique(np.concatenate([r1q, r2q]))
    c_u = cusp_on(state["prims"], x_ld, np.asarray(uniq, dtype=DT))
    c1q = c_u[np.searchsorted(uniq, r1q)]
    c2q = c_u[np.searchsorted(uniq, r2q)]
    b = np.zeros(N, dtype=DT)
    bc = {g: np.zeros(N, dtype=DT) for g in gammas}
    for order in (0, 1):
        A1, A2 = (r1q, r2q) if order == 0 else (r2q, r1q)
        C1, C2 = (c1q, c2q) if order == 0 else (c2q, c1q)
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            r1, r2, r, w = A1[sl], A2[sl], rq[sl], wq[sl]
            h = p06form.h_values(state, r1, r2, r)                  # double
            x1, x2, x3 = (np.asarray(v, dtype=DT) for v in (r1, r2, r))
            f = sg[:, None] * np.exp(a[:, None] * np.log(x1) + bb[:, None] * np.log(x2) + c[:, None] * np.log(x3)
                                     - al[:, None] * x1 - be[:, None] * x2)
            f = f[0::2] + f[1::2]
            wl = np.asarray(w, dtype=DT)
            b += f @ (wl * np.asarray(h, dtype=DT))
            cr1, cr2 = C1[sl], C2[sl]
            for g in gammas:
                corr = DT(Z) / 4 * (cr2 * np.exp(-DT(g) * x1) / (x1 * x1) - cr1 * np.exp(-DT(g) * x2) / (x2 * x2))
                bc[g] += f @ (wl * corr)
    return b, bc, {"c(0.5)": float(cusp_on(state["prims"], x_ld, np.array([0.5], dtype=DT))[0]),
                   "c(1)": float(cusp_on(state["prims"], x_ld, np.array([1.0], dtype=DT))[0]),
                   "c(2)": float(cusp_on(state["prims"], x_ld, np.array([2.0], dtype=DT))[0])}


def main():
    t0 = time.time()
    path = sys.argv[1]
    qname = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else "ladder2"
    state = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    state["x_str"], state["E_str"] = dd["x"], dd["energy"]
    if qname == "ladder2":
        q = ops.rule(nR=10, nq=10, nr=20, graded0=14)
    elif qname == "ladder2fine":
        q = ops.rule(nR=14, nq=14, nr=28, graded0=16)
    else:
        raise SystemExit("quadrature: ladder2 or ladder2fine")
    os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)
    bpath = os.path.join(HERE, "cache", os.path.basename(path).replace(".json", f"_{qname}_p06c_b.npz"))
    if os.path.exists(bpath):
        z = np.load(bpath)
        b = z["b"]
        bc = {g: z[f"bc{g}"] for g in GAMMAS}
        cinfo = json.loads(str(z["cinfo"]))
    else:
        b, bc, cinfo = b_vectors(state, state["prims"], q)
        np.savez(bpath, b=b, cinfo=json.dumps(cinfo), **{f"bc{g}": bc[g] for g in GAMMAS})
    t_b = time.time() - t0
    rng = np.random.default_rng(4)
    names, bs = [], []
    vecs = {"b (P06 form)": b}
    for g in GAMMAS:
        vecs[f"b + bc(gamma={g})"] = b + bc[g]
    for k, vec in vecs.items():
        names.append(k)
        bs.append(vec)
        for j in range(2):
            names.append(k + f" noise{j}")
            bs.append(vec * (DT(1) + (DT(1e-17) * rng.standard_normal(len(vec))).astype(DT)))
    vals, _ = run_ea.second_order_many(path, bs)
    res = {"file": os.path.basename(path), "N": state["N"], "quad": qname, "noise": 1e-17,
           "E'_A": dict(zip(names, vals)),
           "<psi|h> (first order, P06 form)": run_ea.first_order(path, b),
           "<psi|h_c - h>": {str(g): run_ea.first_order(path, bc[g]) for g in GAMMAS},
           "cusp function c(rho) of psi": cinfo,
           "seconds_b": round(t_b, 1), "seconds": round(time.time() - t0, 1)}
    print(json.dumps(res, indent=1))
    if "--save" in sys.argv:
        name = "ea_" + os.path.basename(path)[4:].replace(".json", "") + f"_{qname}_p06c.json"
        with open(os.path.join(HERE, "out", name), "w") as fh:
            json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
