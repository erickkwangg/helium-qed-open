"""H2 run 3: leading and first-order 1/Z coefficients of Q~57, the ln Z-free regularized <1/r1^4> (exploratory, D-003).

c1^(7,1) needs Qt57_1 with coefficient 1/pi (c1_first_order.py; the term 3 Z^2 Q~57 of YPP23 eq:3).

Definitions.
  Q57 = <1/r1^4> (PYP21 Table 4 line 824, arXiv:2103.01037v2), regularized by the cutoff rule of PYP21r appendix E
  (line 2760; checked against the d-dimensional definition in C4a [D4], helium/checks/c4a/c4a_definitions.py):
      <1/r1^4> = lim_{a->0} [ int_a^inf f(r)/r^2 dr - f(0)/a + f'(0) (gamma_E + ln a) ],
  f(r) = 4 pi times the spherically averaged density of electron 1 (so that <1/r1^4> = int f/r^2 dr).
  YPP23 (arXiv:2211.17062v1, helike_ma7_4.tex, lines 302-303): Q57 = Q~57 - Z ln Z^-2 Q1.
Scaling (computed here, not assumed): with r = rho/Z and f(r) = Z^3 f_s(Z r), the cutoff functional gives
  <1/r1^4>(Z) = Z^4 { R[f_s] - f_s'(0) ln Z },  R = the same functional in Z-scaled units.
  The cusp condition f_s'(0) = -2 f_s(0) = -2 Q1_s makes the second part + Z ln Z^2 * Z^3 Q1_s = -Z ln Z^-2 Q1,
  exactly YPP23's subtraction, so Q~57 = Z^4 R[f_s]: Qt57_k is R applied to the k-th 1/Z coefficient of f_s.
  The script checks this scaling numerically on the hydrogenic 1s density.
Method. R is linear in f; for a product term F = r^n e^(-gam r) of the pair-function basis (pair_function.py,
'r4reg'): gam (ln gam - 1) (n = 0), -ln gam (n = 1), (n-2)!/gam^(n-1) (n >= 2); these closed forms are checked
here against direct mpmath quadrature with a small cutoff. The first-order density in the state's channel
gives Qt57_1 (other partial waves of psi_1 do not change the spherically averaged density at first order).
Each basis value is exact (rationals times 1, ln 2, ln 3); the limit is an ESTIMATE, with u = the largest
difference between the largest basis and the two next-largest ones (a judgment).
"""

import argparse
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp
from flint import fmpq

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pair_function as pf  # noqa: E402

PARTS = ("rat", "ln2", "ln3")
OPS = {part: [(fmpq(1), ("r4reg", part), pf.ONE)] for part in PARTS}


def to_sym(x):
    return sp.Rational(int(x.p), int(x.q))


def combine(parts):
    """rational + c2 ln 2 + c3 ln 3 as a SymPy number."""
    return to_sym(parts["rat"]) + to_sym(parts["ln2"]) * sp.log(2) + to_sym(parts["ln3"]) * sp.log(3)


def cutoff_functional_numeric(F, dF0, a=mp.mpf("1e-12")):
    """int_a^inf F/r^2 dr - F(0)/a + F'(0)(gamma_E + ln a), by mpmath quadrature (separate check)."""
    val = mp.quad(lambda r: F(r) / r**2, [a, a * 1e3, a * 1e6, 1e-3, 1, 10, mp.inf])
    return val - F(0) / a + dF0 * (mp.euler + mp.log(a))


def check_closed_forms():
    rows = []
    for n in (0, 1, 2, 3):
        for gam in (mp.mpf(1), mp.mpf(3) / 2, mp.mpf(2)):
            num = cutoff_functional_numeric(lambda r: r**n * mp.e ** (-gam * r),
                                            (1 if n == 1 else (-gam if n == 0 else 0)))
            closed = gam * (mp.log(gam) - 1) if n == 0 else (-mp.log(gam) if n == 1 else mp.factorial(n - 2) / gam ** (n - 1))
            rows.append((n, gam, num, closed))
    return rows


def check_scaling():
    """Hydrogenic 1s at charge Z: <1/r^4>_cutoff(Z) vs Z^4 (R[f_s] - f_s'(0) ln Z); f = 4 Z^3 e^(-2 Z r)."""
    out = []
    Rs = 4 * 2 * (mp.log(2) - 1)  # R[4 e^(-2 r)] from the n = 0 closed form
    for Z in (mp.mpf(2), mp.mpf(5)):
        direct = cutoff_functional_numeric(lambda r: 4 * Z**3 * mp.e ** (-2 * Z * r), -8 * Z**4)
        out.append((Z, direct, Z**4 * (Rs - (-8) * mp.log(Z))))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true", help="small bases only (for tests)")
    args = ap.parse_args()
    mp.mp.dps = 30
    print("H2 run 3: Q~57 (ln Z-free regularized <1/r1^4>, YPP23 lines 302-303) at leading and first order in 1/Z.")
    print("Exploratory (D-003). Z-scaled: Q~57(Z) = Z^4 (Qt57_0 + Qt57_1/Z + ...), per electron.")
    print("Check of the closed forms of the cutoff functional on r^n e^(-gam r) (mpmath quadrature, cutoff 1e-12):")
    worst = max(abs(num - closed) for _, _, num, closed in check_closed_forms())
    print(f"  n = 0..3, gam = 1, 3/2, 2: largest |quadrature - closed form| = {mp.nstr(worst, 3)}")
    print("Check of the scaling (hydrogenic 1s at charge Z; cutoff functional directly vs Z^4 (R - f_s'(0) ln Z)):")
    for Z, direct, pred in check_scaling():
        print(f"  Z = {int(Z)}: direct {mp.nstr(direct, 15)}, scaling formula {mp.nstr(pred, 15)}")
    for state in ("3S", "3P"):
        bases = [(4, 0), (6, 0), (8, 4)] if args.quick else pf.BASES[state]
        t0 = time.time()
        a0s, a1s, sizes = [], [], []
        for n, e in bases:
            sol = pf.solve_first_order(state, n, n, e)
            p0, p1 = {}, {}
            for part, op in OPS.items():
                p0[part], p1[part] = pf.first_order_coefficient(sol, op)
            a0s.append(combine(p0))
            a1s.append(combine(p1))
            sizes.append(sol["size"])
        print(f"[{state}: {time.time() - t0:.0f} s]", file=sys.stderr)
        print(f"== {state} (bases {', '.join(f'{b}:{s}' for b, s in zip(bases, sizes))} functions) ==")
        a0 = sp.nsimplify(a0s[-1])
        same = all(sp.simplify(a - a0s[-1]) == 0 for a in a0s)
        # separate check of Qt57_0: the cutoff functional by quadrature on the explicit orbital densities
        import hydrogenic_lo as h
        x = sp.symbols("x", positive=True)
        orbs = [h.R10(x), h.R20(x)] if state == "3S" else [h.R10(x), h.R21(x)]
        vals = []
        for R in orbs:
            F = sp.lambdify(x, R**2, "mpmath")
            dF0 = sp.diff(R**2, x).subs(x, 0)
            vals.append(cutoff_functional_numeric(F, mp.mpf(sp.N(dF0, 40))))
        quad0 = (vals[0] + vals[1]) / 2
        print(f"  Qt57_0 = {sp.sstr(a0)} = {sp.N(a0, 15)} (same at every basis: {same});"
              f" quadrature on the orbital densities: {mp.nstr(quad0, 15)}")
        print("  Qt57_1 by basis: " + ", ".join(f"{float(v):.12f}" for v in a1s))
        best = float(a1s[-1])
        u = max(abs(float(v) - best) for v in a1s[-3:-1])
        print(f"  Qt57_1 estimate {best:.10f} (u = {u:.1e})")


if __name__ == "__main__":
    main()
