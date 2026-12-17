"""R3c (blind checker), run 8: compute and store, without solving, what a rule for E_B needs on one P-even response basis
(sign +1): b (run_ebc.b_vector) and the elements of the singular function chi_s (eb_sing.singular_elements: a_k, alpha,
beta and the overlaps s_k). A later rule can then form every nested response, with and without chi_s, by subset solves,
as rules EA-5 and EC-1 did. This script prints no E_B value.

Run from the repository root:
    python helium/checks/r3c/eb_store.py <2S3 state json> <n> <quad for b> <quad for chi_s> [--deep=k1,k2,..] [--kind=sum]
Writes out/b_vectors/eb_<state>_P_<n>[_deep..]_<quad b>_<quad s>[_sum].npz. Run 9: --kind=sum stores the elements of chi_s'
(B' = (3/4)(psi_1 - psi_2)/(r1 + r2), NOTES.md 5m), the function rule EB-1 uses; --extra=<n0> stores only the functions of the
n ladder that the n0 ladder (same deep pairs) lacks, for a degree check point.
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
import ops  # noqa: E402
import run_ebc  # noqa: E402

QUADS = {"ladder3": dict(nR=10, nq=10, nr=20, graded0=20), "ladder4": dict(nR=10, nq=10, nr=20, graded0=24),
         "ladder3q30": dict(nR=10, nq=10, nr=20, graded0=20, q_levels=30),
         "ladder4q30": dict(nR=10, nq=10, nr=20, graded0=24, q_levels=30),
         "fineq40": dict(nR=12, nq=12, nr=28, graded0=24, q_levels=40),
         # run 9, rule EB-1's quadrature check (NOTES.md 5o): b on a finer rule everywhere; chi_s' with more q points and
         # deeper q panels toward the coalescence, where it is singular
         "ladder5": dict(nR=12, nq=12, nr=24, graded0=28), "ladder4q40": dict(nR=10, nq=12, nr=20, graded0=24, q_levels=40)}


def store(path, n, qb, qs, deep=(), outdir=os.path.join(HERE, "out", "b_vectors"), quads=None, kind="r", extra=None):
    """Compute and write b and chi_s's elements on ladder_basis(n, +1, deep); returns (file, N).
    quads overrides the named rules (for tests only): a dict name -> (r1, r2, r, w). kind: 'r' (chi_s, 5k) or 'sum'
    (chi_s', 5m). extra = n0: only the functions of ladder_basis(n, +1, deep) not in ladder_basis(n0, +1, deep), in
    their order there (alpha and beta are stored too, so a check can compare them with the full store's)."""
    state = ops.load_state(path)
    basis = run_ebc.ladder_basis(n, +1, deep)
    if extra is not None:
        have = {(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in run_ebc.ladder_basis(extra, +1, deep)}
        basis = [f for f in basis if (f.a, f.b, f.c, str(f.alpha), str(f.beta)) not in have]
    rule = (lambda name: quads[name]) if quads is not None else (lambda name: ops.rule(**QUADS[name]))
    b = run_ebc.b_vector(state, basis, +1, rule(qb), "B")
    a_k, alpha, beta, s_k = eb_sing.singular_elements(state, basis, rule(qs), kind=kind)
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    tag = os.path.basename(path).replace(".json", "").replace("2S3_", "") + f"_P_{n}" + \
        ("_deep" + "_".join(str(k) for k in deep) if deep else "") + f"_{qb}_{qs}" + \
        ("" if kind == "r" else f"_{kind}") + ("" if extra is None else f"_extra_n{extra}")
    out = os.path.join(outdir, f"eb_{tag}.npz")
    with open(path) as fh:
        energy = json.load(fh)["energy"]
    np.savez(out, b=b, a_k=a_k, alpha=alpha, beta=beta, s_k=s_k, prims=np.array(json.dumps(prims)),
             energy=np.array(energy), kind=np.array(kind))
    return out, len(basis)


def main():
    t0 = time.time()
    path, n, qb, qs = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
    deep, kind, extra = (), "r", None
    for a in sys.argv:
        if a.startswith("--deep="):
            deep = tuple(int(v) for v in a[7:].split(","))
        if a.startswith("--kind="):
            kind = a[7:]
        if a.startswith("--extra="):
            extra = int(a[8:])
    out, N = store(path, n, qb, qs, deep, kind=kind, extra=extra)
    print(json.dumps({"term": "E_B", "N": N, "seconds": round(time.time() - t0, 1),
                      "file": os.path.relpath(out, os.path.join(HERE, "..", "..", ".."))}))


if __name__ == "__main__":
    main()
