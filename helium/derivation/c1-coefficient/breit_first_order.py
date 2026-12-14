"""H2 run 3: the 1/Z coefficient E4_1 of the Breit energy E^(4) for 1s2s 3S and 1s2p 3P (exploratory, D-003).

E^(4) = <H^(4)> enters YPP23 eq:3 through -8 E0 E4 (a Z^6 term), so c1^(7,1) needs E4_1 with coefficient
5/(3 pi) (c1_first_order.py). Here E^(4)(Z) = Z^4 (E4_0 + E4_1/Z + ...) in Z-scaled units.

Source of H^(4): PYP20 (arXiv:2004.12728v2, heliuma7v13.tex) eq. `breit`, lines 217-236, which PYP21
(arXiv:2103.01037v2, hea7lamb_v2.tex) line 157 cites as "Eq. (7) of Ref. patkos:20". In d = 3, m = 1, units
alpha^4 m, its spin-independent part is
    -pi delta^3(r) + sum_a [ -p_a^4/8 + (pi Z/2) delta^3(r_a) ] - (1/2) p1^i (delta^ij/r + r^i r^j/r^3) p2^j.
For triplets the spatial function vanishes at r = 0, so delta^3(r) (and the spin-spin contact term) give 0.
The spin-dependent terms vanish for 2^3S (L = 0) and average to zero over the 2^3P J-centroid (trace over
M_L, M_S), the quantity eq:3 is written for (NOTES.md section 3). So, per electron (<A(1)> in the
antisymmetric state) and Z-scaled:
    route A:  E4_1 = -P4_1/4 + Q1_1/4 + OO_0,
P4 = <p1^4> as the quadratic form <p1^2 psi|p1^2 psi>, Q1 = <4 pi delta^3(r1)>, OO_0 = the leading-order value
of the orbit-orbit term (it carries 1/r12, so it is one order down: Z^3). E4_0 = -P4_0/4 + Q1_0/4.

Route B (a check with other operators). PYP21 eq. (13), lines 278-285, gives H_R, "equivalent to H^(4) in
the sense that their expectation values on phi are the same" (phi the exact nonrelativistic eigenstate):
    H_R = -(1/2)(E0 - V)^2 - (Z/4) sum_a r_a.grad_a/r_a^3 + (1/4) lap_1 lap_2 + grad_1^i (1/(2r))(delta^ij + r^i r^j/r^2) grad_2^j
with V = -Z/r1 - Z/r2 + 1/r. Z-scaled, with lambda = 1/Z: E0 = eps0 + lambda E1 + ..., V = -1/r1 - 1/r2 + lambda/r,
and the last term is lambda times the orbit-orbit term (grad grad = -p p). The lambda^1 coefficient of <H_R> is
    E4_1 = [-2 eps0 Q53_1 - Q11_1 - Q12_1 - D_1/2 + PP_1/4] + [-(5/4) E1 + 2 Q13_0] + OO_0,
D = <r1^-2 d/dr1> (acting on the ket), PP = <p1^2 p2^2>; the first bracket is the first-order change of the
wave function (both bra and ket orders, since D is not symmetric), the second the explicit lambda dependence of
(E0 - V)^2 at leading order (-<(eps0 + 1/r1 + 1/r2)(E1 - 1/r)>_0, using eps0 + 2 Q53_0 = 5/8 and E1 = Q7_0).
Routes A and B use the same first-order pair function but different operators; they must agree in the
complete-basis limit. Their difference measures the basis error of the more singular route A (p^4, delta).

Method: pair_function.py (exact rational Galerkin solve per basis); the orbit-orbit term at leading order with
gradient_pair_lo.py (exact SymPy) and a floating-point quadrature by separate code. Exact: E4_0, OO_0, the
explicit bracket. Estimates: P4_1, D_1, PP_1 and E4_1, with u = largest difference between the largest basis and
the two next-largest ones (pair_function.estimate; a judgment).
"""

import argparse
import pathlib
import sys
import time

import sympy as sp
from flint import fmpq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import gradient_pair_lo as gp  # noqa: E402
import pair_function as pf  # noqa: E402

ONE = pf.ONE
OPS = {
    "P4 = <p1^2 psi|p1^2 psi>": [(fmpq(1), ("p4", 0), ONE)],
    "Q1 = 4 pi delta(r1)": [(fmpq(1), pf.DELTA, ONE)],
    "Q53 = 1/r1": [(fmpq(1), pf.P_(-1), ONE)],
    "Q11 = 1/r1^2": [(fmpq(1), pf.P_(-2), ONE)],
    "Q12 = 1/(r1 r2)": [(fmpq(1), pf.P_(-1), pf.P_(-1))],
    "D = r1^-2 d/dr1 (on the ket)": [(fmpq(1), ("rdr", -2), ONE)],
    "PP = p1^2 p2^2 (on the ket)": [(fmpq(1), ("p2", 0), ("p2", 0))],
}
EPS0 = fmpq(-5, 8)
E1 = {"3S": fmpq(137, 729), "3P": fmpq(1481, 6561)}
Q13_0 = {"3S": sp.Rational(721, 5832), "3P": sp.Rational(2675, 17496)}  # hydrogenic_lo.py (NOTES.md section 4)
E4_0_EXACT = {"3S": sp.Rational(-21, 128), "3P": sp.Rational(-55, 384)}  # sum of one-electron Dirac alpha^4 terms


def k_breit(rv, v1, v2):
    """Orbit-orbit kernel (delta^ij r^2 + r^i r^j)/r^3 (PYP20 eq. breit); <p1^i K p2^j> as in gradient_pair_lo."""
    rr2 = sum(t * t for t in rv)
    rn = sp.sqrt(rr2)
    return [[(rv[i] * rv[j] + (rr2 if i == j else 0)) / rn**3 for j in range(3)] for i in range(3)]


def orbit_orbit_lo(state, quad=True):
    """OO_0 = -(1/2) <p1^i K^ij p2^j>_0, exact; plus a floating-point quadrature (estimate) by separate code."""
    val = gp.expectation(state, k_breit)
    oo = sp.nsimplify(-val / 2)
    q = {n: -gp.quadrature_check(state, k_breit, n) / 2 for n in (32, 48)} if quad else {}
    return oo, q


def to_sym(x):
    return sp.Rational(int(x.p), int(x.q))


def run_state(state, bases):
    rows = []
    a0 = {}
    for n, e in bases:
        sol = pf.solve_first_order(state, n, n, e)
        assert sol["E1"] == E1[state]
        vals = {}
        for name, op in OPS.items():
            A0, A1 = pf.first_order_coefficient(sol, op)
            a0[name] = A0
            vals[name] = A1
        rows.append(((n, e), sol["size"], vals))
    return a0, rows


def combine(state, a0, vals, oo0):
    """E4_0 by both routes (exact) and E4_1 by both routes for one basis (OO_0 exact, sympy)."""
    A = {k: to_sym(v) for k, v in a0.items()}
    eps0, e1 = to_sym(EPS0), to_sym(E1[state])
    e40_a = -A["P4 = <p1^2 psi|p1^2 psi>"] / 4 + A["Q1 = 4 pi delta(r1)"] / 4
    sq = eps0**2 + 4 * eps0 * A["Q53 = 1/r1"] + 2 * A["Q11 = 1/r1^2"] + 2 * A["Q12 = 1/(r1 r2)"]
    e40_b = -sq / 2 - A["D = r1^-2 d/dr1 (on the ket)"] / 2 + A["PP = p1^2 p2^2 (on the ket)"] / 4
    V = {k: to_sym(v) for k, v in vals.items()}
    e41_a = -V["P4 = <p1^2 psi|p1^2 psi>"] / 4 + V["Q1 = 4 pi delta(r1)"] / 4 + oo0
    explicit = -sp.Rational(5, 4) * e1 + 2 * Q13_0[state]
    wf = (-2 * eps0 * V["Q53 = 1/r1"] - V["Q11 = 1/r1^2"] - V["Q12 = 1/(r1 r2)"]
          - V["D = r1^-2 d/dr1 (on the ket)"] / 2 + V["PP = p1^2 p2^2 (on the ket)"] / 4)
    e41_b = wf + explicit + oo0
    return e40_a, e40_b, e41_a, e41_b, explicit


def estimate(values):
    best = values[-1]
    return best, max(abs(v - best) for v in values[-3:-1])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="small bases only (for tests)")
    args = ap.parse_args()
    print("H2 run 3: 1/Z coefficient E4_1 of the Breit energy E^(4) = <H^(4)> (spin-independent part; 2^3P J-centroid).")
    print("Exploratory (D-003). Z-scaled: E^(4)(Z) = Z^4 (E4_0 + E4_1/Z + ...); per-electron operators as in pair_function.py.")
    print("Route A: H^(4) of PYP20 eq. breit. Route B: H_R of PYP21 eq. (13). Same first-order pair function.")
    out = {}
    for state in ("3S", "3P"):
        t0 = time.time()
        oo0, q = orbit_orbit_lo(state, quad=not args.quick)
        bases = [(4, 0), (6, 0), (8, 4)] if args.quick else pf.BASES[state]
        a0, rows = run_state(state, bases)
        print(f"[{state}: {time.time() - t0:.0f} s]", file=sys.stderr)
        print()
        print(f"== {state} (bases {', '.join(f'{b}:{s}' for b, s, _ in rows)} functions) ==")
        print(f"  orbit-orbit at leading order: OO_0 = -(1/2)<p1^i (delta^ij r^2 + r^i r^j)/r^3 p2^j>_0 = {sp.sstr(oo0)}"
              f" = {float(oo0):.15f}")
        for n, v in q.items():
            print(f"    floating-point quadrature, {n} nodes per panel (estimate): {v:.12f}")
        for name in OPS:
            lo = pf.leading_order_sympy(state, OPS[name])
            ok = "equal" if to_sym(a0[name]) == sp.nsimplify(lo) else "DIFFERENT"
            print(f"  {name}: A_0 = {a0[name]} (SymPy integration of the orbitals: {lo}, {ok});")
            print("    A_1 by basis: " + ", ".join(f"{float(r[2][name]):.12f}" for r in rows))
        res = [combine(state, a0, r[2], oo0) for r in rows]
        e40_a, e40_b, _, _, explicit = res[-1]
        print(f"  E4_0: route A {e40_a}, route B {e40_b}, one-electron Dirac sum {E4_0_EXACT[state]};"
              f" all equal: {e40_a == e40_b == E4_0_EXACT[state]}")
        print(f"  route B explicit-lambda bracket -(5/4) E1 + 2 Q13_0 = {explicit} (exact)")
        ea = [float(r[2]) for r in res]
        eb = [float(r[3]) for r in res]
        print("  E4_1 route A by basis: " + ", ".join(f"{v:.12f}" for v in ea))
        print("  E4_1 route B by basis: " + ", ".join(f"{v:.12f}" for v in eb))
        (ba, ua), (bb, ub) = estimate(ea), estimate(eb)
        print(f"  E4_1 route A estimate {ba:.10f} (u = {ua:.1e}); route B estimate {bb:.10f} (u = {ub:.1e});"
              f" A - B = {ba - bb:.1e}")
        out[state] = (ba, ua, bb, ub, oo0)
    print()
    print("Use: route B (less singular operators) as the value, u = max(u_B, |A - B|) (a judgment); c1_first_order.py.")
    for state, (ba, ua, bb, ub, oo0) in out.items():
        print(f"  {state}: E4_1 = {bb:.10f} (u = {max(ub, abs(ba - bb)):.1e})")


if __name__ == "__main__":
    main()
