"""RV1 area E (reviewer's own code): leading-order (hydrogenic 1s2s 3S, Z = 1) expectation values that enter
c1^(7,1) directly (the p = 5 terms of YPP23 eq:3), by the reviewer's own route.

Route (the project's hydrogenic_lo.py is not imported and was not read):
  <O> = 8 pi^2 Int r1 dr1 r2 dr2 r dr rho(r1, r2) [O(r1, r2, r) + O(r2, r1, r)]  over r1 > r2, |r1-r2| < r < r1+r2,
  rho = psi^2, psi = [a(r1) b(r2) - b(r1) a(r2)]/sqrt(2), a = 1s, b = 2s (rho is symmetric, so the region
  r2 > r1 is folded in by swapping the operator's arguments).
  Step 1 (SymPy, exact): K(r1, r2) = Int r [O(r1, r2, r) + O(r2, r1, r)] dr over r, with r2 = t r1.
  Step 2 (numpy, an ESTIMATE): Gauss-Legendre quadrature over t in (0, 1) and r1 in (0, 80), composite panels.
  Numerical error is shown by repeating with a coarser grid.
Operators: YPP23 Table oprsQ (arXiv:2211.17062v1, lines 376-420), r = r1 - r2, per-electron convention.
Project values (to compare): helium/derivation/c1-coefficient/c1_parts_output.txt, 'Leading-order inputs (exact)'.
"""
import numpy as np
import sympy as sp
from sympy import Rational as R

r1, r2, r, t = sp.symbols("r1 r2 r t", positive=True)


def dot_r1_r(x1, x2):      # r1 . r with r = r1 - r2, for |r1| = x1, |r2| = x2
    return (x1**2 + r**2 - x2**2) / 2


OPS = {
    "Q7  = 1/r": lambda x1, x2: 1 / r,
    "Q11 = 1/r1^2": lambda x1, x2: 1 / x1**2,
    "Q12 = 1/(r1 r2)": lambda x1, x2: 1 / (x1 * x2),
    "Q13 = 1/(r1 r)": lambda x1, x2: 1 / (x1 * r),
    "Q14 = 1/(r1 r2 r)": lambda x1, x2: 1 / (x1 * x2 * r),
    "Q15 = 1/(r1^2 r2)": lambda x1, x2: 1 / (x1**2 * x2),
    "Q16 = 1/(r1^2 r)": lambda x1, x2: 1 / (x1**2 * r),
    "Q18 = (r1.r)/(r1^3 r^3)": lambda x1, x2: dot_r1_r(x1, x2) / (x1**3 * r**3),
    "Q53 = 1/r1": lambda x1, x2: 1 / x1,
    "Q62 = (r^2 r1^2 - 3 (r.r1)^2)/(r1^5 r^3)": lambda x1, x2: (r**2 * x1**2 - 3 * dot_r1_r(x1, x2)**2) / (x1**5 * r**3),
}
PROJECT = {  # c1_parts_output.txt
    "Q7": R(137, 729), "Q11": R(9, 8), "Q12": R(601, 2916), "Q13": R(721, 5832), "Q14": R(23, 486),
    "Q15": R(473, 1944), "Q16": R(-1673, 1944) + sp.log(9 * 3**R(1, 4) / 4),
    "Q18": sp.log(16 * sp.sqrt(3) / 243) + R(176, 81), "Q53": R(5, 8),
    "Q62": -1731 * sp.log(3) / 8 + R(15319, 162) + 5576 * sp.log(2) / 27,
}


def a_(x):
    return 2 * np.exp(-x) / np.sqrt(4 * np.pi)


def b_(x):
    return (1 - x / 2) * np.exp(-x / 2) / np.sqrt(2) / np.sqrt(4 * np.pi)


def rho_(x1, x2):
    return 0.5 * (a_(x1) * b_(x2) - b_(x1) * a_(x2))**2


def grid(edges, n):
    xg, wg = np.polynomial.legendre.leggauss(n)
    xs, ws = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        xs.append(0.5 * (hi - lo) * xg + 0.5 * (hi + lo))
        ws.append(0.5 * (hi - lo) * wg)
    return np.concatenate(xs), np.concatenate(ws)


def quad2(kern, n):
    R1, W1 = grid(np.array([0, 0.05, 0.2, 0.5, 1, 2, 3, 4, 6, 8, 11, 15, 20, 27, 36, 48, 64, 80.0]), n)
    T, WT = grid(np.array([0, 0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.98, 1.0]), n)
    X1, TT = np.meshgrid(R1, T, indexing="ij")
    val = 8 * np.pi**2 * rho_(X1, TT * X1) * kern(X1, TT)
    return float(W1 @ val @ WT)


print("Reviewer's leading-order values for 1s2s 3S (Z = 1), own route (ESTIMATES, double-precision quadrature)")
print(f"  {'operator':42s} {'reviewer':>20s} {'project (exact)':>20s} {'difference':>11s} {'grid change':>12s}")
mine = {}
for name, op in OPS.items():
    key = name.split()[0]
    K = sp.integrate(sp.expand(r * (op(r1, r2) + op(r2, r1))), (r, r1 - r2, r1 + r2))
    # measure r1 dr1 r2 dr2 with r2 = t r1: r1 * (t r1) * r1 dt dr1
    kern = sp.simplify(K.subs(r2, t * r1) * t * r1**3)
    f = sp.lambdify((r1, t), kern, "numpy")
    g = lambda X1, TT, f=f: f(X1, TT) * np.ones_like(X1)
    v, vc = quad2(g, 24), quad2(g, 16)
    mine[key] = v
    pv = float(sp.N(PROJECT[key], 20))
    print(f"  {name:42s} {v:20.14f} {pv:20.14f} {v - pv:11.1e} {abs(v - vc):12.1e}    kernel: {kern}")

# contact terms, 1D integrals, exact in SymPy
x = sp.symbols("x", positive=True)
Ra, Rb = 2 * sp.exp(-x), (1 - x / 2) * sp.exp(-x / 2) / sp.sqrt(2)
# density with electron 1 at the nucleus, integrated over electron 2: (1/2) Int x^2 [Ra(0) Rb(x) - Rb(0) Ra(x)]^2 / (4 pi)
d0 = (Ra.subs(x, 0) * Rb - Rb.subs(x, 0) * Ra)**2 / 2
Q1 = sp.nsimplify(sp.integrate(sp.expand(x**2 * d0), (x, 0, sp.oo)))
Q3 = sp.nsimplify(sp.integrate(sp.expand(x * d0), (x, 0, sp.oo)))
# Q6T = 4 pi p delta^3(r) p, p = (p1 - p2)/2: the gradient of psi in r at r = 0 is R_hat (a'b - a b')/sqrt(2)
Q6T = sp.nsimplify(sp.integrate(sp.expand(x**2 * (sp.diff(Ra, x) * Rb - Ra * sp.diff(Rb, x))**2), (x, 0, sp.oo)) / 2)
print(f"  Q1  = 4 pi delta(r1)     exact (SymPy, 1D): {Q1}    project 9/4")
print(f"  Q3  = 4 pi delta(r1)/r2  exact (SymPy, 1D): {Q3}    project 49/108")
print(f"  Q6T = 4 pi p delta(r) p  exact (SymPy, 1D): {Q6T}    project 1/162")

E0, E4 = -5 / 8, -21 / 128
p5 = (-8 * mine["Q14"] - 4 * mine["Q16"] - 8 * E0 * mine["Q13"] + float(Q1) * mine["Q7"] - 19 / 15 * float(Q3)
      - 38 / 5 * mine["Q18"] + 4 * 0 - mine["Q62"] / 5 + 4 * E4 * mine["Q7"] - 39 / 10 * float(Q6T)) / (3 * np.pi)
print()
print(f"p = 5 part of c1^(7,1)(2^3S) from the reviewer's values (Q24_0 = 0 taken from the project): {p5:.12f}")
print("project (c1_parts_output.txt 3b, sum of the computed p = 5 terms):                      -0.103113186796")
