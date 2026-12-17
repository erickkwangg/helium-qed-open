"""R3c (blind checker), run 26: store, without solving, the elements of chi0 = chi_s'[psi] and chi1 = chi_s'[phi1] that a sharper
D_B needs (db_sing.two_state_elements, NOTES.md 8be), on the functions of rule EB-2's stores (same functions, same order),
phi1 = dx_store.first_order_state(m) (psi's normalization), k = <p1.p2> of the same solve. This script prints no value.

Run from the repository root (the state and its first-order cache must be in cache/):
    python helium/checks/r3c/db_store.py <m> <n> <ladder4q30|ladder4q40> [--extra=10] [--part=i/k | --merge=k]
Writes out/b_vectors/db_single_<m>_P_<n>_deep..._<quad>[_extra_n10].npz (with --part, a part file; --merge joins them).
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import db_sing  # noqa: E402
import dx_store  # noqa: E402
import eb_store  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402

DEEP = (10240, 40960, 163840, 655360)
DTAG = "_deep" + "_".join(str(v) for v in DEEP)


def basis_for(n, extra=None):
    basis = run_ebc.ladder_basis(n, +1, DEEP)
    if extra is not None:
        have = {(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in run_ebc.ladder_basis(extra, +1, DEEP)}
        basis = [f for f in basis if (f.a, f.b, f.c, str(f.alpha), str(f.beta)) not in have]
    return basis


def path(m, n, qname, extra=None, outdir=os.path.join(HERE, "out", "b_vectors")):
    return os.path.join(outdir, f"db_single_{m}_P_{n}{DTAG}_{qname}" + ("" if extra is None else f"_extra_n{extra}") + ".npz")


def store(m, n, qname, extra=None, chunk=10000, part=None):
    """part = (i, k): only the i-th of k contiguous blocks of the functions (run 26, to run one store on several cores;
    `merge` joins the blocks: each function's elements do not depend on the others, and the 2 x 2 blocks are the same)."""
    s0 = ops.load_state(os.path.join(HERE, "cache", f"2S3_single_{m}.json"))
    s1, k_str, energy = dx_store.first_order_state(m, state=s0)
    basis = basis_for(n, extra)
    out = path(m, n, qname, extra)
    if part is not None:
        i, k = part
        cuts = np.linspace(0, len(basis), k + 1).astype(int)
        basis = basis[cuts[i]:cuts[i + 1]]
        out = out.replace(".npz", f"_part{i}of{k}.npz")
    el = db_sing.two_state_elements(s0, s1, basis, ops.rule(**eb_store.QUADS[qname]), float(k_str), chunk=chunk)
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    np.savez(out, prims=np.array(json.dumps(prims)), energy=np.array(energy), p_mean=np.array(k_str), **el)
    return out, len(basis)


def merge(m, n, qname, k, extra=None):
    """Join the k part files into the store file; the 2 x 2 blocks, energy and k strings must be equal in every part."""
    full = path(m, n, qname, extra)
    zs = [np.load(full.replace(".npz", f"_part{i}of{k}.npz")) for i in range(k)]
    prims = sum((json.loads(str(z["prims"])) for z in zs), [])
    assert prims == [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis_for(n, extra)]
    for key in ("alpha", "mu", "sigma", "beta"):
        assert all(np.array_equal(z[key], zs[0][key]) for z in zs)
    assert len({str(z["energy"]) for z in zs}) == 1 and len({str(z["p_mean"]) for z in zs}) == 1
    el = {key: np.concatenate([z[key] for z in zs], axis=1) for key in ("a", "m", "mg", "s")}
    el.update({key: zs[0][key] for key in ("alpha", "mu", "sigma", "beta")})
    np.savez(full, prims=np.array(json.dumps(prims)), energy=zs[0]["energy"], p_mean=zs[0]["p_mean"], **el)
    return full


def main():
    t0 = time.time()
    m, n, qname = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    extra, part = None, None
    for a in sys.argv:
        if a.startswith("--extra="):
            extra = int(a[8:])
        if a.startswith("--part="):
            part = tuple(int(v) for v in a[7:].split("/"))
        if a.startswith("--merge="):
            print(merge(m, n, qname, int(a[8:]), extra))
            return
    out, N = store(m, n, qname, extra, part=part)
    print(json.dumps({"N": N, "seconds": round(time.time() - t0, 1),
                      "file": os.path.relpath(out, os.path.join(HERE, "..", "..", ".."))}))


if __name__ == "__main__":
    main()
