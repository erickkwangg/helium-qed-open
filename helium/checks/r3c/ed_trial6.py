"""R3c (blind checker), run 13: a sixth E_D trial, the family K_m of NOTES.md 5aa to m = 8 at psi = S(14) (NOTES.md 5ag; what it is
read for was fixed and pushed, in 1e6b583, before any solve; the stores, integrals only, were started first). A diagnostic: no
value of E_D is formed, and nothing is compared with any published or lead value.

Inputs: b and the j <= 6 columns from rule ED-1's S(14) store (ed1_single_14_ladder4q30_ab_deg0to8_j6.npz), the j = 7, 8 columns
from ed_store.py 'abj' (ed1_single_14_ladder4q30_ab_deg0to8_j7to8.npz), alpha_family for j <= 8 as the sum of two halves of the
rule's points. The solve is ed_rule1.solve_named (one factorization per Omega, the same two probes).
    python helium/checks/r3c/ed_trial6.py        # -> out/ed_trial6_run13.json
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ed_rule1  # noqa: E402
import ed_store  # noqa: E402

RULE = "ladder4q30"


def inputs():
    (b, cols, beta, alpha6), energy, ok = ed_rule1.new_inputs(14)
    z78 = np.load(ed_store.path(14, RULE, "ab", 0, 8, 8, j0=7))
    halves = [np.load(ed_store.path(14, RULE, "alpha", jmax=8, i=i, n=2)) for i in range(2)]
    alpha8 = halves[0]["alpha"] + halves[1]["alpha"]
    alpha8 = (alpha8 + alpha8.T) / 2
    c78, b78 = [], []
    for j in range(2):
        c78 += [z78["a_y"][j], z78["a_z"][j]]
        b78 += [z78["beta"][j][0], z78["beta"][j][1]]
    checks = {
        "ED-1 store consistent": bool(ok),
        "b equal to ED-1's (max abs difference)": float(np.max(np.abs(z78["b"] - b))),
        "keys and energy": bool(str(z78["keys"]) == json.dumps(ed_store.keys(ed_store.subset(0, 8)))
                                and str(z78["energy"]) == energy
                                and all(str(h["energy"]) == energy for h in halves)),
        "family j7..8": json.loads(str(z78["family"])),
        "alpha 12 x 12 block vs ED-1, max relative": float(np.max(np.abs(alpha8[:12, :12] - alpha6) / np.abs(alpha6))),
    }
    inp = (b, np.concatenate([cols, np.array(c78)]), np.concatenate([beta, np.array(b78)]), alpha8)
    return inp, energy, checks


def main():
    t0 = time.time()
    inp, energy, checks = inputs()
    basis = ed_store.subset(0, 8)
    A = ed_rule1.amatrix(basis, energy)
    want = {f"O{o}_m{m}": (o, m, None) for o in ed_rule1.OMEGAS for m in range(1, 9)}
    grid = ed_rule1.solve_named(A, basis, inp, want)
    res = {"trial": "E_D, K_m to m = 8 at psi S(14), NOTES.md 5ag (diagnostic, no value)", "checks": checks, "grid": grid,
           "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(HERE, "out", "ed_trial6_run13.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
