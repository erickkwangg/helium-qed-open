"""R3c (blind checker), run 7: compute and store the b vector of E_B or E_C on one P-even response basis, without
solving (NOTES.md 5g). A later rule can then form every smaller nested response by subset solves, as rule EA-5 did
for E'_A, without another pass of quadrature.

b_k = Int |r1 x r2|^2 f_k G (run_ebc.b_vector, double precision), on run_ebc.ladder_basis(n, sign, deep, deepcap).
This script prints no E_B or E_C value.

Run from the repository root:
    python helium/checks/r3c/ebc_store_b.py <2S3 state json> <B|C> <n> <quad> [--deep=k1,k2,..] [--deepcap=K]
Writes out/b_vectors/ebc_<term>_<state>_P_<n>[_deep..][_dc..]_<quad>_b.npz with the primitives and b.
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
import run_ebc  # noqa: E402

QUADS = {"ladder3": dict(nR=10, nq=10, nr=20, graded0=20), "ladder4": dict(nR=10, nq=10, nr=20, graded0=24)}


def store(path, which, n, qname, deep=(), deepcap=3, outdir=os.path.join(HERE, "out", "b_vectors"), quad=None):
    """Compute b on ladder_basis(n, sign, deep, deepcap) for the psi of the state file and write it; returns the path.
    quad overrides the named rule (for tests only)."""
    state = ops.load_state(path)
    sign = run_ebc.SIGN[which]
    basis = run_ebc.ladder_basis(n, sign, deep, deepcap)
    b = run_ebc.b_vector(state, basis, sign, quad if quad is not None else ops.rule(**QUADS[qname]), which)
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    tag = os.path.basename(path).replace(".json", "").replace("2S3_", "") + f"_P_{n}" + \
        ("_deep" + "_".join(str(k) for k in deep) if deep else "") + (f"_dc{deepcap}" if deepcap != 3 else "") + \
        f"_{qname}"
    out = os.path.join(outdir, f"ebc_{which}_{tag}_b.npz")
    with open(path) as fh:
        energy = json.load(fh)["energy"]
    np.savez(out, b=b, prims=np.array(json.dumps(prims)), sign=sign, energy=np.array(energy))
    return out, len(basis)


def main():
    t0 = time.time()
    path, which, n, qname = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    deep, deepcap = (), 3
    for a in sys.argv:
        if a.startswith("--deep="):
            deep = tuple(int(v) for v in a[7:].split(","))
        if a.startswith("--deepcap="):
            deepcap = int(a[10:])
    out, N = store(path, which, n, qname, deep, deepcap)
    print(json.dumps({"term": "E_" + which, "N": N, "seconds": round(time.time() - t0, 1),
                      "file": os.path.relpath(out, os.path.join(HERE, "..", "..", ".."))}))


if __name__ == "__main__":
    main()
