"""R3c (blind checker), run 9: which input carries the noise of rule EB-1's n = 11 check point (NOTES.md 5p). A diagnostic
outside any rule; no E_B value is formed or used. On the S(14) stores of rule EB-1 (n = 10 D4 plus the n = 11 functions),
the probes of eb_rule1.probe_sets are applied to one input at a time: b only, a_k only, (alpha, beta) only; the shift of each
is printed for the n = 10 and the n = 11 response. Read for: which input's probe gives the largest shift at n = 11.
    python helium/checks/r3c/eb_noise_split.py      # -> out/eb_noise_split_run9.json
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


def main():
    t0 = time.time()
    prims, b, a_k, alpha, beta, energy, _ = r.load_store(r.store_path(14))
    px, bx, ax, _, _, _, _ = r.load_store(r.store_path(14, extra="_extra_n10", n=11))
    allp = prims + px
    B, A = np.concatenate([b, bx]), np.concatenate([a_k, ax])
    full = r.probe_sets(B, A, alpha, beta)
    sets = [full[0]]
    for k in (1, 2):
        sets.append((full[k][0], A, alpha, beta))                 # b only
    for k in (1, 2):
        sets.append((B, full[k][1], alpha, beta))                 # a_k only
    for k in (1, 2):
        sets.append((B, A, full[k][2], full[k][3]))               # alpha and beta only
    wa = {tuple(p): i for i, p in enumerate(allp)}
    bo = r.Bordered(allp, energy)
    out = {}
    for n in (10, 11):
        idx = sorted(wa[k] for k in r.keyed(run_ebc.ladder_basis(n, +1, r.DEEP)))
        res = bo.solve(idx, sets)
        F = res[0][0]
        sh = [abs(x[0] - F) for x in res[1:]]
        out[f"n{n}"] = {"N": len(idx) + 1, "b only": max(sh[0:2]), "a_k only": max(sh[2:4]), "alpha, beta only": max(sh[4:6]),
                        "all (eb_rule1's probes)": max(abs(x[0] - F) for x in bo.solve(idx, full)[1:])}
        print(json.dumps({"n": n}), flush=True)
    out["seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(HERE, "out", "eb_noise_split_run9.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
