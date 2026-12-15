#!/usr/bin/env python3
"""N6, helper: dump the radial delta^3(r1) weights of the project's 2^3S and 2^3P wave functions.

Exploratory (DEVIATIONS.md D-010).  The weight is the one N1 used (helium/derivation/n1/n1_averages.py):
  <4 pi delta^3(r1) h(r2)> = 8 Int r^2 D(r) h(r) dr / s,  D = g^2 (S) or r^2 g^2/3 (P),  g = Psi(0, r) as a RadialSum
(helium/wavefunctions/states.py, task H3).  The terms of g are written to n6_weights.json so that the other
N6 scripts do not have to solve the states again.

Run:  python3 helium/derivation/n6/n6_weights.py 8 10
"""
import json
import os
import sys
import time

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
from states import solve_state  # noqa: E402

mp.mp.dps = 30


def main():
    omegas = [int(a) for a in sys.argv[1:]] or [8]
    out = {}
    for name in ("2^3S", "2^3P"):
        for om in omegas:
            t0 = time.time()
            st = solve_state(name, om)
            g = st._delta_r1_function()
            terms = [[c.mid().str(30, radius=False), int(n), int(lam.p), int(lam.q)] for (n, lam), c in g.terms.items()]
            rec = {"sym": st.sym, "N": len(st.basis), "energy": st.energy.mid().str(30, radius=False),
                   "s": st.s.mid().str(30, radius=False), "Q3_exact": st.Q3().mid().str(30, radius=False), "g_terms": terms}
            out[f"{name}_omega{om}"] = rec
            print(f"{name} Omega={om}: N={rec['N']} E={rec['energy'][:16]} Q3={rec['Q3_exact'][:14]} ({time.time() - t0:.0f} s)", flush=True)
    json.dump(out, open(os.path.join(HERE, "n6_weights.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
