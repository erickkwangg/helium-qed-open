"""R3c (blind checker), run 6: split the psi steps of E'_A into "better psi" and "richer response" (a diagnostic
outside any rule; NOTES.md 4o).

In run_ea_sep.py the response basis R(m; n) contains psi's own basis S(m), so a step from S(12) to S(14) changes
both psi and the response. The response bases are nested as sets of functions (S(10) within S(12) within S(14),
the same steep and deep pairs), and b_i = <phi_i|h psi> does not depend on which other functions are in the
response. So the stored b of psi = S(m) gives, by subset solves (ea_cond.Bordered), E'_A for psi = S(m) on every
smaller response R(m'; n), m' <= m, with psi projected out through the border.

Run from the repository root:  python helium/checks/r3c/ea_split.py [--save]
Reads the states in helium/checks/r3c/cache/ and the b vectors in out/b_vectors/. Estimates only; nothing here is
compared with any published or lead value.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import ea_cond  # noqa: E402
import run_ea_sep  # noqa: E402
from solver import hylleraas_set  # noqa: E402

DEEP = (10240, 40960, 163840, 655360)
TAG = "_R8_deep10240_40960_163840_655360_ladder4"


def single_prims(m):
    return [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in hylleraas_set(m, "5/2", "4/5", triplet=True)]


def split(m_psi, m_resp):
    with open(os.path.join(HERE, "cache", f"2S3_single_{m_psi}.json")) as fh:
        dd = json.load(fh)
    prims = run_ea_sep.response_primitives(dd["primitives"], 8, DEEP)
    x_pad = list(dd["x"]) + ["0"] * (len(prims) - len(dd["primitives"]))
    b = np.load(os.path.join(HERE, "out", "b_vectors", f"sep_single_{m_psi}{TAG}_b.npz"))["b"]
    assert len(b) == len(prims)
    bs = ea_cond.noisy(b, np.random.default_rng(6))
    bo = ea_cond.Bordered(prims, x_pad, dd["energy"])
    where = {tuple(p): i for i, p in enumerate(prims)}
    rows = []
    for m in m_resp:
        sub = run_ea_sep.response_primitives(single_prims(m), 8, DEEP)
        idx = sorted(where[tuple(p)] for p in sub)
        v = bo.solve(idx, bs)
        rows.append({"psi": f"S({m_psi})", "response": f"R({m}; 8) + D4", "N": len(idx), "E'_A": v[0],
                     "noise": max(abs(w - v[0]) for w in v[1:])})
        print(json.dumps(rows[-1]), flush=True)
    return rows


def main():
    rows = split(12, (10,)) + split(14, (10, 12))
    if "--save" in sys.argv:
        with open(os.path.join(HERE, "out", "ea_split.json"), "w") as fh:
            json.dump({"note": "diagnostic outside any rule (NOTES.md 4o)", "rows": rows}, fh, indent=1)


if __name__ == "__main__":
    main()
