"""R3c (blind checker), run 7: the P06-form b_i = <phi_i|h psi> for extra response functions only, so that they can
be appended to a stored b vector (out/b_vectors/) without recomputing it (NOTES.md 4q, rule EA-5).

b_i depends only on phi_i, psi and the quadrature rule, so the b of extra functions, computed with the same psi
(a cache file of solve_states.py) and the same rule (ladder4 here, as for the stored vectors of run 6), extends the
stored b. This script prints no E'_A value: it only writes the vector and its primitives.

Extra sets (my choice, fixed in NOTES.md 4q):
  deep5   the pair (2621440, 4/5) with a + b + c <= 3 and a, c <= 1, the fifth step of the depth ladder D4
  deg10   the functions of response_primitives(S(m), 10, D4, deepcap=5) that response_primitives(S(m), 8, D4) lacks
          (every steep pair of P two more in its cap, every deep pair cap 5), the degree step of rule EA-3

Run from the repository root:  python helium/checks/r3c/ea_b_extra.py <m> deep5,deg10
Writes out/b_vectors/sep_single_<m>_R8_D4_ladder4_extra_<sets>_b.npz with the primitives and b.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ea_p06c  # noqa: E402
import ops  # noqa: E402
import run_ea_sep  # noqa: E402
from solver import hylleraas_set  # noqa: E402

D4 = (10240, 40960, 163840, 655360)
KAPPA5 = 2621440


def extra_prims(psi_prims, sets):
    base = run_ea_sep.response_primitives(psi_prims, 8, D4)
    seen = {tuple(p) for p in base}
    out = []
    for s in sets:
        if s == "deep5":
            new = []
            for f in hylleraas_set(3, str(KAPPA5), "4/5", triplet=True):
                if f.a <= 1 and f.c <= 1:
                    new.append([f.a, f.b, f.c, str(f.alpha), str(f.beta)])
        elif s == "deg10":
            new = run_ea_sep.response_primitives(psi_prims, 10, D4, 5)
        else:
            raise SystemExit(f"unknown set {s}")
        for p in new:
            if tuple(p) not in seen:
                seen.add(tuple(p))
                out.append(list(p))
    return out


def main():
    t0 = time.time()
    m, sets = int(sys.argv[1]), sys.argv[2].split(",")
    path = os.path.join(HERE, "cache", f"2S3_single_{m}.json")
    state = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    state["x_str"], state["E_str"] = dd["x"], dd["energy"]
    prims = extra_prims(dd["primitives"], sets)
    q = ops.rule(nR=10, nq=10, nr=20, graded0=24)      # 'ladder4', as for the stored vectors of run 6
    b, _, _ = ea_p06c.b_vectors(state, prims, q, gammas=())
    out = os.path.join(HERE, "out", "b_vectors",
                       f"sep_single_{m}_R8_deep10240_40960_163840_655360_ladder4_extra_{'_'.join(sets)}_b.npz")
    np.savez(out, b=b, prims=np.array(json.dumps(prims)), sets=np.array(",".join(sets)))
    print(json.dumps({"m": m, "sets": sets, "n_extra": len(prims), "seconds": round(time.time() - t0, 1),
                      "file": os.path.relpath(out, os.path.join(HERE, "..", "..", ".."))}))


if __name__ == "__main__":
    main()
