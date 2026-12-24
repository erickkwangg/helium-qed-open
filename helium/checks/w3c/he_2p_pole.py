"""W3c (blind checker), run 35: where the 2³S pole of 2³P lies, w = E(2³P) - E(2³S), from the shared states.

Orientation for the 2³P rules (NOTES.md section 48), not a value of any rule: the rules take w from their own bases
(the lowest state of the ³S intermediate basis against the 2³P state of the same run). Nonrelativistic energies only,
from the shared solver of task H3 (helium/wavefunctions/states.py, solve_state, its default exponent sets), at basis
sizes omega = 4 to 9; arb at 256 bits.

Run:  python helium/checks/w3c/he_2p_pole.py      (prints E(2³S), E(2³P), w and the steps in w; writes nothing)
"""
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

from states import solve_state  # noqa: E402


def main(omegas=range(4, 10), prec=256):
    rows = []
    for om in omegas:
        t = time.time()
        es = solve_state("2^3S", om, prec=prec).energy
        ep = solve_state("2^3P", om, prec=prec).energy
        rows.append((om, es, ep, ep - es))
        print(f"omega {om}: E(2³S) = {es.str(18)}  E(2³P) = {ep.str(18)}  w = {(ep - es).str(15)}"
              f"  ({time.time() - t:.1f} s)", flush=True)
    for (o1, _, _, w1), (o2, _, _, w2) in zip(rows[:-1], rows[1:]):
        print(f"step in w, omega {o1} -> {o2}: {(w2 - w1).str(3)}")
    return rows


if __name__ == "__main__":
    main()
