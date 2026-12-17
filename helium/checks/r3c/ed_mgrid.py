"""R3c (blind checker), run 13: a diagnostic after rule ED-1's m check point was seen (NOTES.md 5af; outside any rule, no value).
The full grid F(14; Omega; m), Omega = 4 to 8, m = 1 to 6, from rule ED-1's S(14) stores, to see how the steps in m depend on
Omega. Same solve as ed_rule1.points('14') (one factorization per Omega, the same probes); every K_m is kept.
    python helium/checks/r3c/ed_mgrid.py        # -> out/ed_mgrid_run13.json
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import ed_rule1  # noqa: E402
import ed_store  # noqa: E402


def main():
    t0 = time.time()
    inp, energy, ok = ed_rule1.new_inputs(14)
    basis = ed_store.subset(0, 8)
    A = ed_rule1.amatrix(basis, energy)
    want = {f"O{o}_m{m}": (o, m, None) for o in ed_rule1.OMEGAS for m in range(1, 7)}
    grid = ed_rule1.solve_named(A, basis, inp, want)
    res = {"diagnostic": "F(14; Omega; m), NOTES.md 5af (after rule ED-1's points; no value)", "consistent": ok,
           "grid": grid, "seconds": round(time.time() - t0, 1)}
    with open(os.path.join(HERE, "out", "ed_mgrid_run13.json"), "w") as fh:
        json.dump(res, fh, indent=1)


if __name__ == "__main__":
    main()
