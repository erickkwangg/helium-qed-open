"""R3c (blind checker), run 23: the new <Q_i> of PYP16's E_vi on one cached state S(OMEGA) (NOTES.md 8an, 8ao). Own code.

    python helium/checks/r3c/evi_point.py OMEGA [std|fine]      (-> out/vi_point_OMEGA_QUAD.json)
    python helium/checks/r3c/evi_point.py probe OMEGA SEED       (std quadrature, relative 1e-15 noise on x -> out/vi_probe_OMEGA_SEED.json)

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


def _noisy_state(path, seed, rel=1e-15):
    """The cached state with x_k -> x_k (1 + rel N(0, 1)): the groups rebuilt, the exact norm kept (a rounding probe)."""
    import numpy as np
    st = ops.load_state(path)
    rng = np.random.default_rng(seed)
    x = st["x"] * (1 + rel * rng.standard_normal(len(st["x"])))
    groups = {}
    for (a, b, c, al, be), xv in zip(st["prims"], x):
        key = (al, be)
        if key not in groups:
            groups[key] = np.zeros((st["omega"] + 1,) * 3)
        groups[key][a, b, c] += xv
    st["groups"] = [(ops._frac(al), ops._frac(be), C) for (al, be), C in groups.items()]
    return st


def point(omega, quad="std", chunk=5000, probe_seed=None):
    t0 = time.time()
    path = os.path.join(HERE, "cache", f"2S3_single_{omega}.json")
    st = ops.load_state(path) if probe_seed is None else _noisy_state(path, probe_seed)
    q = recoil4.quad_rule(quad)
    ev = ops_vi.expectation_values_vi(st, q, chunk=chunk)
    lt = ops_vi.q31_terms(st)
    out = {"omega": omega, "N": st["N"], "quad": quad, "npoints": int(len(q[3])), "E_cache": st["E"],
           "norm_quad_over_exact": ev["norm"] / st["norm"],
           "values": {k: v for k, v in ev.items() if k != "norm"}, "line": lt,
           "seconds": round(time.time() - t0, 1)}
    name = f"vi_point_{omega}_{quad}.json" if probe_seed is None else f"vi_probe_{omega}_{probe_seed}.json"
    if probe_seed is not None:
        out["probe"] = {"seed": probe_seed, "rel": 1e-15}
    with open(os.path.join(OUT, name), "w") as fh:
        json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    if sys.argv[1] == "probe":
        res = point(int(sys.argv[2]), "std", probe_seed=int(sys.argv[3]))
    else:
        res = point(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else "std")
    print(json.dumps({k: res[k] for k in ("omega", "N", "quad", "npoints", "seconds")}))
