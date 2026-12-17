"""R3c (blind checker), run 24: store, without solving, the source vectors of the recoil cross terms of PYP16's E_ii and
E_iii (the third terms of eq. labels `Eii`, `Eiii`): b'_k = Int |r1 x r2|^2 f_k G_R (run_ebc.b_vector, which = 'RB' or 'RC';
derive_eii.py (4), (5)), on the P-even response run_ebc.ladder_basis(n, sign, deep), in the order of the stores of rules
EB-2 (eb_store.py) and EC-2 (ebc_store_b.py), so the same subset solves serve E_B, E_C and the cross terms. which = 'B' or
'C' stores b of E_B or E_C itself (for a rule pair that has no such store yet). This script prints no value of any term.

Run from the repository root (the state must be in cache/, from solve_states.py):
    python helium/checks/r3c/xbc_store.py <2S3 state json> <RB|RC|B|C> <n> <ladder4|ladder5> [--extra=<n0>]
Writes out/b_vectors/xbc_<which>_<state>_P_<n>_deep10240_40960_163840_655360_<quad>[_extra_n<n0>]_b.npz.
--extra=n0 keeps only the functions of the n ladder that the n0 ladder lacks, in their order there (as eb_store.py).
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

DEEP = (10240, 40960, 163840, 655360)
QUADS = {"ladder4": dict(nR=10, nq=10, nr=20, graded0=24), "ladder5": dict(nR=12, nq=12, nr=24, graded0=28)}


def keyed(fs):
    return [(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in fs]


def basis_for(n, sign, extra=None, deep=DEEP):
    basis = run_ebc.ladder_basis(n, sign, deep)
    if extra is not None:
        have = set(keyed(run_ebc.ladder_basis(extra, sign, deep)))
        basis = [f for f in basis if (f.a, f.b, f.c, str(f.alpha), str(f.beta)) not in have]
    return basis


def store(path, which, n, qname, extra=None, deep=DEEP, outdir=os.path.join(HERE, "out", "b_vectors"), quad=None):
    """Compute b' on basis_for(n, sign, extra) for the psi of the state file and write it; returns (file, N).
    quad overrides the named rule (for tests only)."""
    state = ops.load_state(path)
    sign = run_ebc.SIGN[which]
    basis = basis_for(n, sign, extra, deep)
    b = run_ebc.b_vector(state, basis, sign, quad if quad is not None else ops.rule(**QUADS[qname]), which)
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    tag = os.path.basename(path).replace(".json", "").replace("2S3_", "") + f"_P_{n}" + \
        ("_deep" + "_".join(str(k) for k in deep) if deep else "") + f"_{qname}" + \
        ("" if extra is None else f"_extra_n{extra}")
    out = os.path.join(outdir, f"xbc_{which}_{tag}_b.npz")
    with open(path) as fh:
        energy = json.load(fh)["energy"]
    np.savez(out, b=b, prims=np.array(json.dumps(prims)), sign=sign, energy=np.array(energy))
    return out, len(basis)


def main():
    t0 = time.time()
    path, which, n, qname = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    extra = None
    for a in sys.argv:
        if a.startswith("--extra="):
            extra = int(a[8:])
    out, N = store(path, which, n, qname, extra)
    print(json.dumps({"term": which, "N": N, "seconds": round(time.time() - t0, 1),
                      "file": os.path.relpath(out, os.path.join(HERE, "..", "..", ".."))}))


if __name__ == "__main__":
    main()
