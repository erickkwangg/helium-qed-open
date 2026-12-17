"""R3c (blind checker), run 25: store, without solving, what the p1.p2 part D_D of PYP16's E_iv needs (NOTES.md 8ba): on the
plain 3D-even basis de.de_set(Omega, 5/2, 4/5) (kinds 1 and 3, no coalescence functions),

    b_k  = Int F_k : Q_D psi dtau     (E_D's source, as run_ed.b_vector),
    b1_k = the same with psi replaced by phi1 = (E - H)'^-1 (p1.p2 - k) psi   (dx_store.first_order_state: x' of
           lkm.first_order, x^T S x' = 0, with psi's normalization, so b1 = d b / d lambda under H -> H + lambda p1.p2),

both in one pass over the rule's points (the basis functions are evaluated once). Also writes k = <p1.p2> of the state and its
energy string. This script prints no value of anything.

Run from the repository root (the state and its first-order cache must be in cache/: solve_states.py, dx_store):
    python helium/checks/r3c/dd_store.py <m> <Omega> <ladder4q30|ladder4q40>
Writes out/b_vectors/dd_single_<m>_de<Omega>_<quad>.npz.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import de  # noqa: E402
import eb_store  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402

PAIR = ("5/2", "4/5")
BV = os.path.join(HERE, "out", "b_vectors")


def b_vectors(states, basis, quad, chunk=20000):
    """b_k for each state (rows), as run_ed.b_vector computes it for one, by one pass over both orderings of the points."""
    kinds = np.array([k for k, _ in basis])
    a = np.array([f.a for _, f in basis], dtype=float)
    b = np.array([f.b for _, f in basis], dtype=float)
    c = np.array([f.c for _, f in basis], dtype=float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for _, f in basis])
    be = np.array([float(f.beta.p) / float(f.beta.q) for _, f in basis])
    one = (kinds == 1)[:, None]
    r1q, r2q, rq, wq = quad
    out = np.zeros((len(states), len(basis)))
    for A1, A2 in ((r1q, r2q), (r2q, r1q)):
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            x1, x2, x, w = A1[sl], A2[sl], rq[sl], wq[sl]
            G = np.stack([w * run_ed.source_values(st, x1, x2, x) for st in states], axis=1)
            w1, w2, w3 = run_ed.w_values(x1, x2, x)
            l1, l2, l3 = np.log(x1), np.log(x2), np.log(x)
            ph = np.exp(a[:, None] * l1 + b[:, None] * l2 + c[:, None] * l3 - al[:, None] * x1 - be[:, None] * x2)
            phs = np.exp(b[:, None] * l1 + a[:, None] * l2 + c[:, None] * l3 - be[:, None] * x1 - al[:, None] * x2)
            f = np.where(one, w1 * ph - w2 * phs, w3 * (ph - phs))
            out += (f @ G).T
    return out


def keys(basis):
    return [[k, f.a, f.b, f.c] for k, f in basis]


def path(m, omega, qname):
    return os.path.join(BV, f"dd_single_{m}_de{omega}_{qname}.npz")


def store(m, omega, qname):
    import dx_store
    state = ops.load_state(os.path.join(HERE, "cache", f"2S3_single_{m}.json"))
    s1, p_mean, energy = dx_store.first_order_state(m)
    basis = de.de_set(omega, *PAIR)
    bb = b_vectors([state, s1], basis, ops.rule(**eb_store.QUADS[qname]))
    out = path(m, omega, qname)
    np.savez(out, b=bb[0], b1=bb[1], keys=np.array(json.dumps(keys(basis))), energy=np.array(energy),
             p_mean=np.array(p_mean), quad=np.array(qname))
    return out, len(basis)


def main():
    t0 = time.time()
    m, omega, qname = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    out, n = store(m, omega, qname)
    print(json.dumps({"m": m, "Omega": omega, "quad": qname, "N": n, "seconds": round(time.time() - t0, 1),
                      "file": os.path.relpath(out, os.path.join(HERE, "..", "..", ".."))}))


if __name__ == "__main__":
    main()
