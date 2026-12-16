"""R3c (blind checker), run 6: split the psi steps of E'_A into "better psi" and "richer response" (a diagnostic
outside any rule; NOTES.md 4o).

In run_ea_sep.py the response basis R(m; n) contains psi's own basis S(m), so a step from S(12) to S(14) changes
both psi and the response. The response bases are nested as sets of functions (S(10) within S(12) within S(14),
the same steep and deep pairs), and b_i = <phi_i|h psi> does not depend on which other functions are in the
response. So the stored b of psi = S(m) gives, by subset solves (ea_cond.Bordered), E'_A for psi = S(m) on every
smaller response R(m'; n), m' <= m, with psi projected out through the border.

Run from the repository root:  python helium/checks/r3c/ea_split.py [--parts] [--save]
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


PARTS = {   # run 6, NOTES.md 4p: which of the functions of S(12) beyond S(10) the response uses (a pairs with 5/2,
    # b with 4/5, c is the power of r12)
    "c <= 1": lambda a, b, c: c <= 1,
    "c >= 2": lambda a, b, c: c >= 2,
    "a <= 2": lambda a, b, c: a <= 2,
    "a >= 3": lambda a, b, c: a >= 3,
    "b <= 2": lambda a, b, c: b <= 2,
    "b >= 3": lambda a, b, c: b >= 3,
}


def parts(m_psi=14):
    """psi = S(m_psi) on R(10; 8) + D4 plus one part of S(12) \\ S(10) (a diagnostic outside any rule)."""
    with open(os.path.join(HERE, "cache", f"2S3_single_{m_psi}.json")) as fh:
        dd = json.load(fh)
    prims = run_ea_sep.response_primitives(dd["primitives"], 8, DEEP)
    x_pad = list(dd["x"]) + ["0"] * (len(prims) - len(dd["primitives"]))
    b = np.load(os.path.join(HERE, "out", "b_vectors", f"sep_single_{m_psi}{TAG}_b.npz"))["b"]
    bs = ea_cond.noisy(b, np.random.default_rng(6))
    bo = ea_cond.Bordered(prims, x_pad, dd["energy"])
    where = {tuple(p): i for i, p in enumerate(prims)}
    base = run_ea_sep.response_primitives(single_prims(10), 8, DEEP)
    extra = [p for p in single_prims(12) if tuple(p) not in {tuple(q) for q in single_prims(10)}]
    rows = []
    for name, keep in PARTS.items():
        sub = base + [p for p in extra if keep(p[0], p[1], p[2])]
        idx = sorted(where[tuple(p)] for p in sub)
        v = bo.solve(idx, bs)
        rows.append({"psi": f"S({m_psi})", "response": f"R(10; 8) + D4 + part of S(12) beyond S(10): {name}",
                     "added": len(sub) - len(base), "N": len(idx), "E'_A": v[0],
                     "noise": max(abs(w - v[0]) for w in v[1:])})
        print(json.dumps(rows[-1]), flush=True)
    return rows


def main():
    if "--parts" in sys.argv:
        rows = parts()
        if "--save" in sys.argv:
            with open(os.path.join(HERE, "out", "ea_split_parts.json"), "w") as fh:
                json.dump({"note": "diagnostic outside any rule (NOTES.md 4p)", "rows": rows}, fh, indent=1)
        return
    rows = split(12, (10,)) + split(14, (10, 12))
    if "--save" in sys.argv:
        with open(os.path.join(HERE, "out", "ea_split.json"), "w") as fh:
            json.dump({"note": "diagnostic outside any rule (NOTES.md 4o)", "rows": rows}, fh, indent=1)


if __name__ == "__main__":
    main()
