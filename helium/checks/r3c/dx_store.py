"""R3c (blind checker), run 24: store, without solving, what the p1.p2 parts D_B and D_C of PYP16's E_ii and E_iii need
(NOTES.md 8au, 8av): the source b1_k = Int |r1 x r2|^2 f_k G_X[phi1] of E_B or E_C with psi replaced by its first-order
change under H -> H + lambda p1.p2,

    phi1 = (E - H)'^-1 (p1.p2 - <p1.p2>) phi,   (x' of recoil4.responses, via lkm.first_order: x^T S x' = 0),

on the P-even ladder of the stores of rules EB-2 and EC-2 (same functions, same order), with phi's normalization (b is linear in
psi, so b1 = d b / d lambda). Also writes <p1.p2> of the 2³S state (from the same solve). This script prints no value.

Run from the repository root (the state must be in cache/, from solve_states.py):
    python helium/checks/r3c/dx_store.py <m> <B|C> <n> <ladder4|ladder5> [--extra=<n0>]
Writes out/b_vectors/dx_<B|C>_single_<m>_P_<n>_deep..._<quad>[_extra_n<n0>]_b1.npz.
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
import xbc_store  # noqa: E402

DEEP = xbc_store.DEEP


class _Mean:
    """Stands in for the arb <p1.p2> of lkm.first_order when it is read back from the cache file."""

    def __init__(self, s):
        self.s = s

    def mid(self):
        return self

    def str(self, *args, **kw):
        return self.s


def cached_first_order(m):
    """lkm.first_order(m), kept in cache/fo_<m>.json (x' to 60 digits, <p1.p2> to 30) so that each store need not solve."""
    import lk_he
    import lkm
    fo = os.path.join(HERE, "cache", f"fo_{m}.json")
    if not os.path.exists(fo):
        prims, x, xpq, E, p_mean = lkm.first_order(m)
        with open(fo, "w") as fh:
            json.dump({"xp": [str(v) for v in xpq], "p_mean": p_mean.mid().str(30, radius=False)}, fh)
    with open(fo) as fh:
        d = json.load(fh)
    prims, x, _, _ = lk_he.load_psi(m)
    return prims, x, [lk_he.fq(v) for v in d["xp"]], None, _Mean(d["p_mean"])


def first_order_state(m, cache=None, state=None):
    """(state of phi1 in ops' format with phi's norm, <p1.p2> as a string, the cached energy string).
    cache = lkm.first_order's tuple and state = phi's ops state replace the solve and the cache file (for tests only)."""
    path = os.path.join(HERE, "cache", f"2S3_single_{m}.json")
    if state is None:
        state = ops.load_state(path)
    if cache is None:
        cache = cached_first_order(m)
    prims, x, xpq, E, p_mean = cache
    xp = np.array([float(v) for v in xpq])
    assert len(prims) == len(state["prims"]) and all((p.a, p.b, p.c, str(p.alpha), str(p.beta)) == tuple(q)
                                                      for p, q in zip(prims, state["prims"]))
    groups = {}
    omega = state["omega"]
    for (a, b, c, al, be), xv in zip(state["prims"], xp):
        key = (al, be)
        if key not in groups:
            groups[key] = np.zeros((omega + 1, omega + 1, omega + 1))
        groups[key][a, b, c] += xv
    s1 = dict(state)
    s1["groups"] = [(ops._frac(al), ops._frac(be), C) for (al, be), C in groups.items()]
    s1["x"] = xp
    if os.path.exists(path):
        with open(path) as fh:
            energy = json.load(fh)["energy"]
    else:
        energy = repr(state["E"])
    return s1, p_mean.mid().str(30, radius=False), energy


def store(m, which, n, qname, extra=None, outdir=os.path.join(HERE, "out", "b_vectors")):
    s1, p_mean, energy = first_order_state(m)
    sign = run_ebc.SIGN[which]
    basis = xbc_store.basis_for(n, sign, extra)
    b1 = run_ebc.b_vector(s1, basis, sign, ops.rule(**xbc_store.QUADS[qname]), which)
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    tag = f"single_{m}_P_{n}_deep" + "_".join(str(k) for k in DEEP) + f"_{qname}" + \
        ("" if extra is None else f"_extra_n{extra}")
    out = os.path.join(outdir, f"dx_{which}_{tag}_b1.npz")
    np.savez(out, b1=b1, prims=np.array(json.dumps(prims)), sign=sign, energy=np.array(energy),
             p_mean=np.array(p_mean))
    return out, len(basis)


def main():
    t0 = time.time()
    m, which, n, qname = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), sys.argv[4]
    extra = None
    for a in sys.argv:
        if a.startswith("--extra="):
            extra = int(a[8:])
    out, N = store(m, which, n, qname, extra)
    print(json.dumps({"term": which, "N": N, "seconds": round(time.time() - t0, 1),
                      "file": os.path.relpath(out, os.path.join(HERE, "..", "..", ".."))}))


if __name__ == "__main__":
    main()
