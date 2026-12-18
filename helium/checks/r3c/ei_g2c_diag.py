"""R3c (blind checker), run 32: a diagnostic after rule EI-1's outcome (NOTES.md 8bx; outside any rule, no value of E_i).
Where does the union store's b (ei_store.py store 14 union, b_all's values-only pass) differ from rule EA-5's stored b (p06form's
b_vectors) by more than G2's 1e-12 relative? Prints the largest relative difference and where it is, the difference relative to
the largest |b|, and the count of components above 1e-12, 1e-11, 1e-10, on psi's own components and on the rest.

Run from the repository root:  python helium/checks/r3c/ei_g2c_diag.py
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
B = os.path.join(HERE, "out", "b_vectors")
TAG = "_R8_deep10240_40960_163840_655360_ladder4"


def main():
    z = np.load(os.path.join(B, "ei_store_14_union_ladder4.npz"))
    b = z["b"]
    old = np.concatenate([np.load(os.path.join(B, f"sep_single_14{TAG}_b.npz"))["b"],
                          np.load(os.path.join(B, f"sep_single_14{TAG}_extra_deep5_deg10_b.npz"))["b"]])
    with open(os.path.join(HERE, "cache", "2S3_single_14.json")) as fh:
        npsi = len(json.load(fh)["primitives"])
    prims = json.loads(str(z["prims"]))
    rel = np.abs((b - old) / old)
    i = int(np.argmax(rel))
    out = {"N": len(b), "N_psi": npsi, "max rel": float(rel.max()), "at": [i, prims[i]],
           "|old_i| / max|old|": float(abs(old[i]) / np.max(np.abs(old))),
           "max|b - old| / max|old|": float(np.max(np.abs(b - old)) / np.max(np.abs(old))),
           "count rel > 1e-12, 1e-11, 1e-10": [int(np.sum(rel > t)) for t in (1e-12, 1e-11, 1e-10)],
           "max rel on psi's components, on the rest": [float(rel[:npsi].max()), float(rel[npsi:].max())]}
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
