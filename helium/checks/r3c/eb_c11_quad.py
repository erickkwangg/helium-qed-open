"""R3c (blind checker), run 9: how much a real change of quadrature rule moves E_B's n = 11 point, against the random probe of
rule EB-1 (NOTES.md 5p). A diagnostic outside any rule, written after EB-1's outcome; psi = S(10), so it is none of EB-1's
points and no E_B value is formed from it.

The n = 10 D4 stores of psi S(10) on EB-1's two rules (b ladder4 with chi_s' ladder4q30, and b ladder5 with chi_s' ladder4q40)
are joined with the stores of the 103 functions the n = 11 ladder adds, on the same two rules (`eb_store.py ... --extra=10`).
One matrix serves both (same basis, same E). Read for: |F(rule 2) - F(rule 1)| at n = 11 and at n = 10, against the shift
under EB-1's probes at each.
    python helium/checks/r3c/eb_c11_quad.py      # -> out/eb_c11_quad_run9.json
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import eb_rule1 as r  # noqa: E402
import run_ebc  # noqa: E402


def joined(qb, qs):
    p, b, a, al, be, e, _ = r.load_store(r.store_path(10, qb, qs))
    px, bx, ax, alx, bex, ex, _ = r.load_store(r.store_path(10, qb, qs, extra="_extra_n10", n=11))
    assert e == ex and abs(al - alx) <= 1e-14 * abs(al) and abs(be - bex) <= 1e-14 * abs(be)
    return p + px, np.concatenate([b, bx]), np.concatenate([a, ax]), al, be, e


def main():
    t0 = time.time()
    p1, b1, a1, al1, be1, e1 = joined("ladder4", "ladder4q30")
    p2, b2, a2, al2, be2, e2 = joined("ladder5", "ladder4q40")
    assert p1 == p2 and e1 == e2
    sets = r.probe_sets(b1, a1, al1, be1) + [(b2, a2, al2, be2)]
    bo = r.Bordered(p1, e1)
    wa = {tuple(q): i for i, q in enumerate(p1)}
    out = {}
    for n in (10, 11):
        idx = sorted(wa[k] for k in r.keyed(run_ebc.ladder_basis(n, +1, r.DEEP)))
        res = bo.solve(idx, sets)
        F = res[0][0]
        out[f"n{n}"] = {"N": len(idx) + 1, "probe shift": max(abs(x[0] - F) for x in res[1:3]),
                        "rule change": res[3][0] - F}
        print(json.dumps({"n": n}), flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(HERE, "out", "eb_c11_quad_run9.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
