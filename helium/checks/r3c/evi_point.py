"""R3c (blind checker), run 23: the new <Q_i> of PYP16's E_vi on one cached state S(OMEGA) (NOTES.md 8an, 8ao). Own code.

    python helium/checks/r3c/evi_point.py OMEGA [std|fine]      (-> out/vi_point_OMEGA_QUAD.json)

<Q31> (both 1D forms, over the exact norm 2 pi^2 x^T S x), <Q32> .. <Q50> and the by-parts second forms (over the quadrature
norm, as run 1), with ops_vi.py on the quadrature of run 1 (recoil4.quad_rule: 'std' or 'fine'). Every number is an estimate.
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)

import ops  # noqa: E402
import ops_vi  # noqa: E402
import recoil4  # noqa: E402


def point(omega, quad="std", chunk=5000):
    t0 = time.time()
    path = os.path.join(HERE, "cache", f"2S3_single_{omega}.json")
    st = ops.load_state(path)
    q = recoil4.quad_rule(quad)
    ev = ops_vi.expectation_values_vi(st, q, chunk=chunk)
    lt = ops_vi.q31_terms(st)
    out = {"omega": omega, "N": st["N"], "quad": quad, "npoints": int(len(q[3])), "E_cache": st["E"],
           "norm_quad_over_exact": ev["norm"] / st["norm"],
           "values": {k: v for k, v in ev.items() if k != "norm"}, "line": lt,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, f"vi_point_{omega}_{quad}.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    res = point(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else "std")
    print(json.dumps({k: res[k] for k in ("omega", "N", "quad", "npoints", "seconds")}))
