"""R3c (blind checker), run 8: which quadrature parameter moves chi_s's alpha and beta (NOTES.md 5m, after the second trial).
A study of integration accuracy only: alpha = k(y_s, y_s) and beta = Int w G_B y_s for psi = S(10), kind 'sum', on rules that
refine one parameter of the trial's rule at a time. No E_B value is formed. Writes out/eb_quadstudy_run8.json.
The files eb_quadstudy_run8.json, _b and _c were made before eb_sing.weight existed (w in expanded form);
the _stable_* files with it (NOTES.md 5n).
    python helium/checks/r3c/eb_quadstudy.py helium/checks/r3c/cache/2S3_single_10.json <name> [<name> ...] [--out=<file>]
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import eb_sing  # noqa: E402
import ops  # noqa: E402

BASE = dict(nR=10, nq=10, nr=20, graded0=20, q_levels=30)
RULES = {"base": {}, "fine": dict(nR=12, nq=12, nr=28, graded0=24, q_levels=40), "nr40": dict(nr=40), "nq16": dict(nq=16),
         "nR14": dict(nR=14), "g28": dict(graded0=28), "q45": dict(q_levels=45), "nr60": dict(nr=60),
         "q40": dict(q_levels=40)}


def main():
    state = ops.load_state(sys.argv[1])
    names = [a for a in sys.argv[2:] if not a.startswith("--out=")]
    outs = [a[6:] for a in sys.argv[2:] if a.startswith("--out=")]
    path = os.path.join(HERE, "out", outs[0] if outs else "eb_quadstudy_run8.json")
    res = json.load(open(path)) if os.path.exists(path) else {}
    for name in names:
        t0 = time.time()
        q = ops.rule(**{**BASE, **RULES[name]})
        _, alpha, beta, _ = eb_sing.singular_elements(state, [], q, kind="sum")
        res[name] = {"rule": {**BASE, **RULES[name]}, "points": len(q[3]), "alpha": alpha, "beta": beta,
                     "seconds": round(time.time() - t0, 1)}
        with open(path, "w") as fh:
            json.dump(res, fh, indent=1)
        print(name, flush=True)


if __name__ == "__main__":
    main()
