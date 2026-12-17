"""R3c (blind checker), run 22: dQ_i = 2 <p1.p2 (E - H)'^-1 Q_i> for the 27 operators of P06's E_Q, which are those of PYP16's
E_v (NOTES.md 8ai, step 1), by polarization of ops.py's quadratic forms. Own code; no published or lead value is used.

For a symmetric operator Q with quadratic form q(f) = <f|Q|f> (unnormalized), for any t != 0,
    <psi|Q|phi> = [q(psi + t phi) - q(psi - t phi)] / (4 t)      (exact for a quadratic form; tested for t-independence).
ops.expectation_values returns q(f)/n_q(f) and n_q(f) (the quadrature norm); ops.delta_terms returns q(f)/state['norm'].
phi = x'_P = (E - H)'^-1 (p1.p2 - <p1.p2>) psi (recoil4.responses: the bordered arb solve, as m5rec.py), and
    dQ = 2 [<psi|Q|phi> - <Q> <psi|phi>] / <psi|psi>,
with the quadrature norm and overlap for the 3D operators, and the exact ones (2 pi^2 x^T S x, 2 pi^2 x^T S x') for the delta
terms Q1, Q3, Q4, Q6p (as m5rec.py). Then delta_M <Q_i> = -k_i <Q_i> + dQ_i (pyp16_ev.DEGREE, NOTES.md 8ai).
Every number is an estimate (double-precision quadrature on variational wave functions).

    python helium/checks/r3c/dq_pol.py point OMEGA [std|fine|test]   (-> out/dq_point_OMEGA_QUAD.json)
    python helium/checks/r3c/dq_pol.py probe OMEGA SEED              (relative 1e-15 noise on x and x'_P -> out/dq_probe_OMEGA_SEED.json)
"""
import json
import math
import os
import sys
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import mpol  # noqa: E402
import ops  # noqa: E402
import pyp16_ev  # noqa: E402
import recoil4  # noqa: E402

PREC = 512
DELTA_KEYS = ("Q1", "Q3", "Q4", "Q6p")


def forms(prims, c, omega, quad, chunk=20000):
    """q(f) for f with coefficients c: every key of ops.NAMES (q of 'norm' is the quadrature norm) and the delta terms."""
    st = recoil4.make_state(prims, c, omega)
    ev = ops.expectation_values(st, quad, chunk=chunk)
    nq = ev["norm"]
    out = {k: (v * nq if k != "norm" else v) for k, v in ev.items()}
    st["norm"] = 1.0
    out.update(ops.delta_terms(st))
    return out


def bilinear(prims, ca, cb, omega, quad, t=1.0, chunk=20000):
    """<a|Q|b> for every key, by polarization with the step t; also q(a)."""
    qa = forms(prims, ca, omega, quad, chunk)
    qp = forms(prims, ca + t * cb, omega, quad, chunk)
    qm = forms(prims, ca - t * cb, omega, quad, chunk)
    return {k: (qp[k] - qm[k]) / (4 * t) for k in qa}, qa


def assemble(qa, bab, norm_exact, ov_exact):
    """<Q_i>, dQ_i and delta_M <Q_i> for the 27 operators of E_v (PYP16 index -> value)."""
    nq, ovq = qa["norm"], bab["norm"]
    out = {}
    for i, key in pyp16_ev.EQ_KEY.items():
        if key in DELTA_KEYS:
            mean = qa[key] / norm_exact
            dq = 2 * (bab[key] - mean * ov_exact) / norm_exact
        else:
            mean = qa[key] / nq
            dq = 2 * (bab[key] - mean * ovq) / nq
        out[i] = {"key": key, "Q": mean, "dQ": dq, "k": pyp16_ev.DEGREE[i], "dMQ": -pyp16_ev.DEGREE[i] * mean + dq}
    return out


def point(omega, quad="std", probe_seed=None, probe_rel=1e-15, t=None):
    prims_q, d = mpol.load_psi(omega)
    t0 = time.time()
    H, S, _ = recoil4.build_HST(prims_q)
    P = mpol.build_P(prims_q, triplet=True)
    t1 = time.time()
    flint.ctx.prec = PREC
    x = flint.arb_mat([[flint.arb(v)] for v in d["x"]])
    E, res = recoil4.responses(H, S, [P], x)
    t2 = time.time()
    prims = d["primitives"]
    cx = np.array([float(v) for v in d["x"]])
    cP = np.array([float(res[0][1][i, 0].mid()) for i in range(len(prims))])
    if probe_seed is not None:
        rng = np.random.default_rng(probe_seed)
        cx, cP = (c * (1 + probe_rel * rng.standard_normal(len(c))) for c in (cx, cP))
    q = recoil4.quad_rule(quad)
    norm_exact = 2 * math.pi ** 2 * float(d["xSx"])
    flint.ctx.prec = PREC
    xSxp = float(res[0][3].mid())
    if t is None:  # balance the two states: t^2 <phi|phi> = <psi|psi> (exact S)
        Sa = flint.arb_mat(S)
        xp = res[0][1]
        pSp = float((xp.transpose() * (Sa * xp))[0, 0].mid())
        t = math.sqrt(float(d["xSx"]) / pSp)
    bab, qa = bilinear(prims, cx, cP, omega, q, t)
    vals = assemble(qa, bab, norm_exact, 2 * math.pi ** 2 * xSxp)
    t3 = time.time()
    flint.ctx.prec = PREC
    out = {"omega": omega, "N": len(prims), "quad": quad, "npoints": int(len(q[3])), "t": t,
           "E_rayleigh": E.str(40, radius=False), "E_cache": d["energy"],
           "P_mean": res[0][0].str(30, radius=False), "e2_P": res[0][2].str(30, radius=False),
           "border_P": res[0][3].str(5, radius=False), "ov_quad": bab["norm"] / qa["norm"],
           "values": {str(i): v for i, v in vals.items()},
           "seconds": [round(t1 - t0, 1), round(t2 - t1, 1), round(t3 - t2, 1)]}
    name = f"dq_point_{omega}_{quad}.json" if probe_seed is None else f"dq_probe_{omega}_{probe_seed}.json"
    if probe_seed is not None:
        out["probe"] = {"seed": probe_seed, "rel": probe_rel}
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps({k: v for k, v in out.items() if k != "values"}, indent=1))
    return out


def main():
    cmd = sys.argv[1]
    if cmd == "point":
        point(int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else "std")
    elif cmd == "probe":
        point(int(sys.argv[2]), "std", probe_seed=int(sys.argv[3]))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
