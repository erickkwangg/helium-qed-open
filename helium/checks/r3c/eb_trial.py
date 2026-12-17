"""R3c (blind checker), run 8: a diagnostic trial of E_B with the singular response function chi_s (NOTES.md 5k).
No E_B value is formed from it; what it is read for was pushed before it ran.

psi = S(10); the P-even ladder of 5d (n = 6, 7, 8 with the pair 10240; sign +1), b by quadrature ladder3 (as 5d), so the
plain values must reproduce 5d. The singular elements of chi_s (eb_sing.singular_elements) by ladder3 with q_levels = 30
(the panels toward q = 1 go down to 2^-30, for the log singularity of k(y_s, y_s) at coalescence), and, as the
quadrature check at n = 8, by a finer rule. Noise probes: relative 1e-13 on b, a_k, alpha and beta (seed 3).

Run from the repository root:
    python helium/checks/r3c/eb_trial.py helium/checks/r3c/cache/2S3_single_10.json   # -> out/eb_trial_run8.json
    python helium/checks/r3c/eb_trial.py <same> sum    # chi_s from B' (NOTES.md 5m) -> out/eb_trial_run8_sum.json
Every number is an estimate.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import eb_sing  # noqa: E402
import ec_rule1  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402

WEIGHT = 2.0 / 3.0
DEEP = (10240,)
QB = dict(nR=10, nq=10, nr=20, graded0=20)                       # ladder3, as 5d
QS = dict(nR=10, nq=10, nr=20, graded0=20, q_levels=30)          # singular elements
QS_FINE = dict(nR=12, nq=12, nr=28, graded0=24, q_levels=40)     # quadrature check at n = 8


def main():
    t0 = time.time()
    path = sys.argv[1]
    kind = sys.argv[2] if len(sys.argv) > 2 else "r"
    state = ops.load_state(path)
    with open(path) as fh:
        E_str = json.load(fh)["energy"]
    basis = run_ebc.ladder_basis(8, +1, DEEP)
    keys = [(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in basis]
    where = {k: i for i, k in enumerate(keys)}
    idx = {n: sorted(where[(f.a, f.b, f.c, str(f.alpha), str(f.beta))] for f in run_ebc.ladder_basis(n, +1, DEEP))
           for n in (6, 7, 8)}
    b = run_ebc.b_vector(state, basis, +1, ops.rule(**QB), "B")
    a_k, alpha, beta, _ = eb_sing.singular_elements(state, basis, ops.rule(**QS), kind=kind)
    print(json.dumps({"stage": "elements", "seconds": round(time.time() - t0, 1)}), flush=True)
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    pl = ec_rule1.Plain(prims, +1, E_str)
    rng = np.random.default_rng(3)
    probes = []
    for _ in range(2):
        e = lambda x: x * (1 + 1e-13 * rng.standard_normal(np.shape(x)))   # noqa: E731
        probes.append((e(b), e(a_k), float(e(np.array(alpha))), float(e(np.array(beta)))))
    rows = {}
    for n in (6, 7, 8):
        plain, _ = eb_sing.augmented_solve(pl.A, b, np.zeros(len(b)), 1.0, 0.0, idx[n])
        vals, coef = eb_sing.augmented_solve(pl.A, b, a_k, alpha, beta, idx[n], probes=probes)
        rows[f"n{n}"] = {"N": len(idx[n]) + 1, "plain": WEIGHT * plain[0], "augmented": WEIGHT * vals[0],
                         "coefficient of chi_s": coef,
                         "noise": WEIGHT * max(abs(v - vals[0]) for v in vals[1:])}
        print(json.dumps({"point": f"n{n}"}), flush=True)    # values are read only after the run
    a2, al2, be2, _ = eb_sing.singular_elements(state, basis, ops.rule(**QS_FINE), kind=kind)
    vals, _ = eb_sing.augmented_solve(pl.A, b, a2, al2, be2, idx[8])
    rows["n8 fine"] = {"augmented": WEIGHT * vals[0]}
    res = {"trial": "NOTES.md 5k (diagnostic; no value)" if kind == "r" else "NOTES.md 5m (diagnostic; no value)",
           "kind": kind, "state": os.path.basename(path), "E": E_str,
           "alpha": alpha, "beta": beta, "alpha fine": al2, "beta fine": be2, "points": rows,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(HERE, "out", "eb_trial_run8.json" if kind == "r" else f"eb_trial_run8_{kind}.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
