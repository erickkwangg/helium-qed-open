"""R3c (blind checker), run 30: trial EI-T1b, the other reading's term of 7c at one point of trial EI-T1 (NOTES.md 8br, pushed
before its point; a diagnostic, no value). PYP16 = arXiv:1610.04060v1, eq. label `Ei`.

X59 = E_i(operator `59` in the middle) - E_i(expression `61`) = 2<H_R G' L0 (P^2/2 - d_M E) phi> = 2 b_L^T c (NOTES.md 8bp),
c = the bordered solution of trial EI-T1 at the same point (b from its stored vector), b_L = ei_source.bl_vectors with
g = ei_source.kphi_values (T in hermitian form), ladder4, long double. Noise: relative 1e-17 on every b_i and b_L_i, two probes.
Writes out/ei_trial1b_<m>_<n>.json.

Run from the repository root (after ei_trial1.py <m> <n>):  python helium/checks/r3c/ei_trial1b.py <m> <n> [smoke] [parts=K]
(smoke: after ei_trial1.py's smoke run; the coarse rule, /tmp only; not a trial point. parts=K, run 34: b_L's chunk ranges over
K processes, ei_source.bl_vectors' parts option; the default, 1, is run 30's serial pass)
"""
import json
import os
import sys
import time

import flint
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ei_deriv  # noqa: E402
import ei_source  # noqa: E402
import ops  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive, build_matrices  # noqa: E402

from ei_trial1 import arb_col  # noqa: E402


def main():
    t0 = time.time()
    m, n = int(sys.argv[1]), int(sys.argv[2])
    path = os.path.join(HERE, "cache", f"2S3_single_{m}.json")
    state = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    state["x_str"], state["E_str"] = dd["x"], dd["energy"]
    smoke = "smoke" in sys.argv[3:]
    parts = int(next((a.split("=")[1] for a in sys.argv[3:] if a.startswith("parts=")), "1"))
    z = np.load(f"/tmp/ei_trial1_{m}_{n}_smoke.npz" if smoke else
                os.path.join(HERE, "out", "b_vectors", f"ei_trial1_{m}_{n}_ladder4.npz"))
    prims = json.loads(str(z["prims"]))
    b = z["b"]
    k = float(flint.arb(str(z["k"])).mid())          # stored as an arb string, about 15 digits
    npsi, N = len(dd["primitives"]), len(prims)
    q = ops.rule(nR=4, nq=4, nr=6, graded0=6) if smoke else ops.rule(nR=10, nq=10, nr=20, graded0=24)
    outdir = "/tmp" if smoke else os.path.join(HERE, "out")
    bl = ei_source.bl_vectors(state, prims, q, lambda r1, r2, r: ei_source.kphi_values(state, r1, r2, r, k), parts=parts)
    t_b = time.time() - t0
    np.savez(os.path.join(outdir, f"ei_trial1b_{m}_{n}_smoke.npz") if smoke else
             os.path.join(HERE, "out", "b_vectors", f"ei_trial1b_{m}_{n}_ladder4.npz"), bl=bl,
             prims=np.array(json.dumps(prims)), k=np.array(str(z["k"])))
    basis = [Primitive(a, bb, c, to_fmpq(al), to_fmpq(be)) for a, bb, c, al, be in prims]
    H, S = build_matrices(basis, 2, triplet=True)
    flint.ctx.prec = 320
    two_pi2 = 2 * flint.arb.pi() ** 2
    Sa, Ha = flint.arb_mat(S), flint.arb_mat(H)
    xp = arb_col(list(dd["x"]) + ["0"] * (N - npsi))
    xh = xp * (1 / (two_pi2 * (xp.transpose() * Sa * xp)[0, 0]).sqrt())
    A = (Sa * flint.arb(dd["energy"]) - Ha) * two_pi2
    u = Sa * xh * two_pi2

    def point(bv, blv):
        c, mu, g = ei_deriv.bordered(A, u, arb_col(bv))
        return {"g": float(g.mid()), "X59": float((2 * (arb_col(blv).transpose() * c)[0, 0]).mid())}

    main_pt = point(b, bl)
    rng = np.random.default_rng(6)
    probes = [point(b * (1 + np.asarray(rng.uniform(-1e-17, 1e-17, size=N), dtype=np.longdouble)),
                    bl * (1 + np.asarray(rng.uniform(-1e-17, 1e-17, size=N), dtype=np.longdouble))) for _ in range(2)]
    out = {"trial": "EI-T1b", "m": m, "n": n, "N": N, "k": str(z["k"]), "parts": parts, "point": main_pt, "probes": probes,
           "noise_X59": max(abs(p["X59"] - main_pt["X59"]) for p in probes),
           "seconds": {"b_L": round(t_b, 1), "total": round(time.time() - t0, 1)}}
    with open(os.path.join(outdir, f"ei_trial1b_{m}_{n}{'_smoke' if smoke else ''}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out["seconds"]))


if __name__ == "__main__":
    main()
