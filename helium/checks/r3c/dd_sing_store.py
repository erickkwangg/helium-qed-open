"""R3c (blind checker), run 28: stores for a sharper D_D (NOTES.md 8bk). Integrals only: no solve, no value.

For psi = S(m) (cache/2S3_single_<m>.json) and its first-order state phi1 (dx_store.first_order_state, psi's normalization),
the families K_j[psi] and K_j[phi1] (g_d chi_y, g_d chi_z, d = 1..jmax, ed_store.family) and a rule of eb_store.QUADS:
- 'cross': on the functions of de.de_set(omax) with lo <= a + b + c <= hi (de_set's order), optionally part i of n contiguous
  parts: dd_sing.cross_elements (a, m of both families against each function; b of both states);
- 'family': dd_sing.family_blocks (alpha, mu, sigma, beta of the 4 jmax family functions), optionally over part i of n
  contiguous parts of the rule's points (the parts add up to the whole);
- 'merge-cross', 'merge-family': the parts joined (functions in order, with checks) or summed.
Every file records the energy string of psi, the k string (<p1.p2>), the keys of its functions and its family.
    python helium/checks/r3c/dd_sing_store.py cross M QUAD OMAX LO HI JMAX [I N]
    python helium/checks/r3c/dd_sing_store.py family M QUAD JMAX [I N]
    python helium/checks/r3c/dd_sing_store.py merge-cross M QUAD OMAX LO HI JMAX N
    python helium/checks/r3c/dd_sing_store.py merge-family M QUAD JMAX N
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out", "b_vectors")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import dd_sing  # noqa: E402
import de  # noqa: E402
import eb_store  # noqa: E402
import ed_store  # noqa: E402
import ops  # noqa: E402

PAIR = ("5/2", "4/5")


def subset(omax, lo, hi, part=None, nparts=None):
    full = de.de_set(omax, *PAIR)
    sel = [(k, f) for k, f in full if lo <= f.a + f.b + f.c <= hi]
    if nparts is None:
        return sel
    return [sel[i] for i in np.array_split(np.arange(len(sel)), nparts)[part]]


def keys(basis):
    return [[k, f.a, f.b, f.c] for k, f in basis]


def path(m, quad, what, jmax, omax=None, lo=None, hi=None, i=None, n=None):
    name = f"ddf_single_{m}_{quad}_{what}"
    if omax is not None:
        name += f"_de{omax}_deg{lo}to{hi}"
    name += f"_j{jmax}"
    if n is not None:
        name += f"_part{i}of{n}"
    return os.path.join(OUT, name + ".npz")


def states(m):
    import dx_store
    st = ops.load_state(ed_store.state_path(m))
    s1, k_str, energy = dx_store.first_order_state(m)
    return [st, s1], k_str, energy


def _meta(energy, k_str, jmax, quad):
    return dict(energy=np.array(energy), k=np.array(k_str), family=np.array(json.dumps(ed_store.family(jmax))),
                quad=np.array(quad))


def store_cross(m, quad, omax, lo, hi, jmax, i=None, n=None):
    t0 = time.time()
    sts, k_str, energy = states(m)
    basis = subset(omax, lo, hi, i, n)
    el = dd_sing.cross_elements(sts, basis, ops.rule(**eb_store.QUADS[quad]), ed_store.family(jmax), float(k_str))
    p = path(m, quad, "cross", jmax, omax, lo, hi, i, n)
    np.savez(p, a=el["a"], m=el["m"], b=el["b"], keys=np.array(json.dumps(keys(basis))), **_meta(energy, k_str, jmax, quad))
    return p, round(time.time() - t0, 1)


def store_family(m, quad, jmax, i=None, n=None):
    t0 = time.time()
    sts, k_str, energy = states(m)
    q = ops.rule(**eb_store.QUADS[quad])
    if n is not None:
        cut = np.array_split(np.arange(len(q[3])), n)[i]
        q = tuple(np.asarray(v)[cut] for v in q)
    fb = dd_sing.family_blocks(sts, q, ed_store.family(jmax), float(k_str), chunk=10000)
    p = path(m, quad, "family", jmax, i=i, n=n)
    np.savez(p, **fb, **_meta(energy, k_str, jmax, quad))
    return p, round(time.time() - t0, 1)


def merge_cross(m, quad, omax, lo, hi, jmax, n):
    zs = [np.load(path(m, quad, "cross", jmax, omax, lo, hi, i, n)) for i in range(n)]
    ks = sum((json.loads(str(z["keys"])) for z in zs), [])
    assert ks == keys(subset(omax, lo, hi)), "the parts do not cover the subset in order"
    for z in zs:
        for key in ("energy", "k", "family", "quad"):
            assert str(z[key]) == str(zs[0][key])
    p = path(m, quad, "cross", jmax, omax, lo, hi)
    np.savez(p, a=np.concatenate([z["a"] for z in zs], axis=1), m=np.concatenate([z["m"] for z in zs], axis=1),
             b=np.concatenate([z["b"] for z in zs], axis=1), keys=np.array(json.dumps(ks)),
             **{key: zs[0][key] for key in ("energy", "k", "family", "quad")})
    return p


def merge_family(m, quad, jmax, n):
    zs = [np.load(path(m, quad, "family", jmax, i=i, n=n)) for i in range(n)]
    for z in zs:
        for key in ("energy", "k", "family", "quad"):
            assert str(z[key]) == str(zs[0][key])
    out = {key: sum(np.asarray(z[key]) for z in zs) for key in ("alpha", "mu", "sigma", "beta")}
    for key in ("alpha", "mu", "sigma"):
        out[key] = (out[key] + out[key].T) / 2
    p = path(m, quad, "family", jmax)
    np.savez(p, **out, **{key: zs[0][key] for key in ("energy", "k", "family", "quad")})
    return p


if __name__ == "__main__":
    cmd, args = sys.argv[1], sys.argv[2:]
    if cmd == "cross":
        m, quad, omax, lo, hi, jmax = int(args[0]), args[1], int(args[2]), int(args[3]), int(args[4]), int(args[5])
        i, n = (int(args[6]), int(args[7])) if len(args) > 7 else (None, None)
        print(json.dumps(dict(zip(("path", "seconds"), store_cross(m, quad, omax, lo, hi, jmax, i, n)))), flush=True)
    elif cmd == "family":
        m, quad, jmax = int(args[0]), args[1], int(args[2])
        i, n = (int(args[3]), int(args[4])) if len(args) > 4 else (None, None)
        print(json.dumps(dict(zip(("path", "seconds"), store_family(m, quad, jmax, i, n)))), flush=True)
    elif cmd == "merge-cross":
        print(merge_cross(int(args[0]), args[1], int(args[2]), int(args[3]), int(args[4]), int(args[5]), int(args[6])))
    elif cmd == "merge-family":
        print(merge_family(int(args[0]), args[1], int(args[2]), int(args[3])))
