"""R3c (blind checker), run 10: a first E_D trial (NOTES.md 5t; what it is read for was fixed and pushed before its points).
A diagnostic: no value of E_D is formed, and nothing is compared with any published or lead value.

psi = S(10); response: de.py's ³Dᵉ basis on the single pair (5/2, 4/5), kinds 1 and 3, every degree Omega = 4 to 8 as
nested subsets of Omega = 8 (330 functions); b by run_ed.b_vector on the rule ladder4q30 and, as the quadrature check, on
ladder4q40 (eb_store.QUADS); S and H exact (de.py) once for Omega = 8, subsets solved in 320-bit arb with two noise probes
(relative 1e-13 on b, seed 3).
    python helium/checks/r3c/ed_trial.py b ladder4q30 ; python helium/checks/r3c/ed_trial.py b ladder4q40   # stores b
    python helium/checks/r3c/ed_trial.py solve                                  # -> out/ed_trial_run10.json
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import de  # noqa: E402
import eb_store  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402

STATE = os.path.join(HERE, "cache", "2S3_single_10.json")
OMEGAS = (4, 5, 6, 7, 8)
PAIR = ("5/2", "4/5")


def bpath(rule):
    return os.path.join(OUT, "b_vectors", f"ed_single_10_de8_{rule}.npz")


def store_b(rule):
    t0 = time.time()
    state = ops.load_state(STATE)
    full = de.de_set(max(OMEGAS), *PAIR)
    b = run_ed.b_vector(state, full, ops.rule(**eb_store.QUADS[rule]))
    with open(STATE) as fh:
        energy = json.load(fh)["energy"]
    np.savez(bpath(rule), b=b, energy=np.array(energy),
             keys=np.array(json.dumps([[k, f.a, f.b, f.c] for k, f in full])))
    print(json.dumps({"rule": rule, "N": len(full), "seconds": round(time.time() - t0, 1)}))


def solve():
    import flint
    t0 = time.time()
    z1, z2 = np.load(bpath("ladder4q30")), np.load(bpath("ladder4q40"))
    assert str(z1["energy"]) == str(z2["energy"]) and str(z1["keys"]) == str(z2["keys"])
    E = str(z1["energy"])
    full = de.de_set(max(OMEGAS), *PAIR)
    assert json.loads(str(z1["keys"])) == [[k, f.a, f.b, f.c] for k, f in full]
    H, S = de.build_matrices(full, 2)
    flint.ctx.prec = 320
    A = (flint.arb_mat(S) * flint.arb(E) - flint.arb_mat(H)) * flint.arb.pi() ** 2
    rng = np.random.default_rng(3)
    b = z1["b"]
    sets = [b] + [b * (1 + 1e-13 * rng.standard_normal(b.shape)) for _ in range(2)] + [z2["b"]]
    rows = {}
    for om in OMEGAS:
        idx = [i for i, (_, f) in enumerate(full) if f.a + f.b + f.c <= om]
        K = len(idx)
        M = flint.arb_mat(K, K)
        for p, i in enumerate(idx):
            for q, j in enumerate(idx):
                M[p, q] = A[i, j]
        rhs = flint.arb_mat(K, len(sets))
        for s, bv in enumerate(sets):
            for p, i in enumerate(idx):
                rhs[p, s] = flint.arb(repr(float(bv[i])))
        sol = M.solve(rhs, nonstop=True)
        vals = []
        for s in range(len(sets)):
            tot = flint.arb(0)
            for p in range(K):
                tot += rhs[p, s] * sol[p, s]
            vals.append(run_ed.WEIGHT * float(tot.mid()))
        rows[f"O{om}"] = {"N": K, "value": vals[0], "noise": max(abs(v - vals[0]) for v in vals[1:3]),
                          "q40 - q30": vals[3] - vals[0]}
        print(json.dumps({"Omega": om, "N": K}), flush=True)     # values are read only after the run
    res = {"trial": "E_D, NOTES.md 5t (diagnostic, no value)", "psi": "S(10)", "pair": PAIR, "rows": rows,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(OUT, "ed_trial_run10.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    if sys.argv[1] == "b":
        store_b(sys.argv[2])
    else:
        solve()
