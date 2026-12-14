"""H2 run 3: first-order 1/Z coefficient of Q51 = 4 pi p1 delta^3(r1) p1 (exploratory, D-003).

c1^(7,1) needs Q51_1 with coefficient 11/(30 pi) (c1_first_order.py). Q51 is PYP21 Table 4's operator
(arXiv:2103.01037v2, line 818; printed values at Z = 2: 0.009 993 for 2^3S, 0.270 964 for 2^3P).

Definition (C4a [D5], helium/checks/c4a/c4a_definitions.py): the s-wave cusp's gradient does not count
("implicit projection into the L = 0 state between p1 operators", YPP18 lines 1119-1122; in d dimensions the
gradient of the s-wave cusp vanishes at the nucleus, PYP21r line 2786). So only the l1 = 1 part of psi near
r1 = 0 contributes: psi = psi_s(r2) (1 - Z r1 + ...) + r1 . c(r2) + ..., Q51 = 4 pi int d^3r2 |c(r2)|^2
(the cross term with the s-wave cusp averages to zero over directions).

Consequences (exact, by angular momentum):
  2^3S: psi_0 = 1s2s has no l1 = 1 part, so c = lambda c_1 + O(lambda^2) and Q51 = O(lambda^2):
        Q51_0 = 0 and Q51_1 = 0 exactly. (PYP21's small 0.009 993 at Z = 2 is consistent with this.)
  2^3P: c_0 comes from the 2p(1) 1s(2) part of psi_0 (channel (l1, l2) = (1, 0)). The cross term 2 c_0 . c_1
        needs psi_1's part with l1 = 1 and l2 = 0, because a part with l2 = 2 gives zero after the angular
        integral over r2 (c_0 does not depend on r2's direction, the l2 = 2 part integrates to zero). By the
        exchange antisymmetry that part is the state's own channel, which pair_function.py computes.
        One-electron radial form on p waves: 3 f'(0) g'(0) ('pdp' in pair_function._fac_int); Q51_0 = 1/16.
Values: Q51_1 for 2^3P is an ESTIMATE (finite basis; u = largest difference between the largest basis and the
two next-largest ones, a judgment). The point value f'(0) converges more slowly than integrals; the table shows it.
"""

import argparse
import pathlib
import sys
import time

from flint import fmpq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pair_function as pf  # noqa: E402

Q51 = [(fmpq(1), ("pdp",), pf.ONE)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="small bases only (for tests)")
    args = ap.parse_args()
    print("H2 run 3: Q51 = 4 pi p1 delta^3(r1) p1 (C4a's L = 0 rule) at leading and first order in 1/Z. Exploratory (D-003).")
    print("Z-scaled: <Q51>(Z) = Z^5 (Q51_0 + Q51_1/Z + ...), per electron.")
    for state in ("3S", "3P"):
        bases = [(4, 0), (6, 0), (8, 4)] if args.quick else pf.BASES[state]
        t0 = time.time()
        a0s, a1s, sizes = [], [], []
        for n, e in bases:
            sol = pf.solve_first_order(state, n, n, e)
            a0, a1 = pf.first_order_coefficient(sol, Q51)
            a0s.append(a0)
            a1s.append(a1)
            sizes.append(sol["size"])
        print(f"[{state}: {time.time() - t0:.0f} s]", file=sys.stderr)
        lo = pf.leading_order_sympy(state, Q51)
        print(f"== {state} (bases {', '.join(f'{b}:{s}' for b, s in zip(bases, sizes))} functions) ==")
        print(f"  Q51_0 = {a0s[-1]} (SymPy integration of the orbitals: {lo}; equal at every basis: "
              f"{all(a == a0s[-1] for a in a0s) and str(lo) == str(a0s[-1])})")
        print("  Q51_1 by basis: " + ", ".join(f"{float(v):.12f}" for v in a1s))
        if state == "3S":
            print(f"  all zero as rationals: {all(v == 0 for v in a1s)} (exact; see the docstring for why this is not"
                  " only the channel's doing)")
        else:
            best = float(a1s[-1])
            u = max(abs(float(v) - best) for v in a1s[-3:-1])
            print(f"  Q51_1 estimate {best:.10f} (u = {u:.1e})")


if __name__ == "__main__":
    main()
