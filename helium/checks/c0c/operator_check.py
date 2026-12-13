"""Task C0c, side check: the spin-dependent alpha^5 operator of the derivation paper equals the
kappa-linear part of PYP21's fine-structure Hamiltonian.

    python helium/checks/c0c/operator_check.py

PYP21r (arXiv:2012.00503v2), lines 486-490:
    H''(5)_SE = alpha kappa/2 { [ s2 . (grad_1 1/r) x p1 + s1 . (grad_1 V) x p1 + (1<->2) ]
                                - s1^i s2^j (d_i d_j - delta_ij lap/3) 1/r }
PYP21 (arXiv:2103.01037v2), lines 341-353: H_fs = H_B + H_C + H_D with
    H_B = [Z/4 (r1/r1^3 x p1 + r2/r2^3 x p2)(1 + 2k) - 3/4 r/r^3 x (p1 - p2)(1 + 4k/3)] . (s1 + s2)/2
    H_C = [Z/4 (r1/r1^3 x p1 - r2/r2^3 x p2)(1 + 2k) + 1/4 r/r^3 x (p1 + p2)] . (s1 - s2)/2
    H_D = 1/4 (s1.s2/r^3 - 3 s1.r s2.r/r^5)(1 + k)^2
(s = Pauli vectors, atomic units, alpha set to 1, r away from 0 so lap 1/r = 0).

Each term is "function of positions, then one momentum on the right" or a pure function, so
positions, momenta and Pauli components can be treated as commuting symbols when the two
expressions are compared term by term. The check: (kappa-linear part of H_fs) - H''(5)_SE = 0.
"""
from __future__ import annotations

import sympy as sp

x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
Z, k = sp.symbols("Z kappa")
R1 = sp.Matrix([x1, y1, z1])
R2 = sp.Matrix([x2, y2, z2])
R = R1 - R2
P1 = sp.Matrix(sp.symbols("p1x p1y p1z"))
P2 = sp.Matrix(sp.symbols("p2x p2y p2z"))
S1 = sp.Matrix(sp.symbols("s1x s1y s1z"))
S2 = sp.Matrix(sp.symbols("s2x s2y s2z"))
r1 = sp.sqrt(R1.dot(R1))
r2 = sp.sqrt(R2.dot(R2))
r = sp.sqrt(R.dot(R))


def grad(f, X):
    return sp.Matrix([sp.diff(f, v) for v in X])


def swap(expr):
    """Exchange electrons 1 and 2 in an expression."""
    sw = {}
    for a, b in zip(list(R1) + list(P1) + list(S1), list(R2) + list(P2) + list(S2)):
        sw[a], sw[b] = b, a
    return expr.xreplace(sw)


def h5_pyp21r():
    V = -Z / r1 - Z / r2 + 1 / r
    g1_inv_r = grad(1 / r, list(R1))
    g1_V = grad(V, list(R1))
    so = S2.dot(g1_inv_r.cross(P1)) + S1.dot(g1_V.cross(P1))
    so = so + swap(so)
    hess = sp.Matrix(3, 3, lambda i, j: sp.diff(1 / r, list(R1)[i], list(R1)[j]))
    lap = sum(hess[i, i] for i in range(3))
    ss = sum(S1[i] * S2[j] * (hess[i, j] - (1 if i == j else 0) * lap / 3) for i in range(3) for j in range(3))
    return k / 2 * (so - ss)


def hfs_pyp21():
    a1 = R1 / r1 ** 3
    a2 = R2 / r2 ** 3
    a = R / r ** 3
    Sp = (S1 + S2) / 2
    Sm = (S1 - S2) / 2
    HB = (Z / 4 * (a1.cross(P1) + a2.cross(P2)) * (1 + 2 * k)
          - sp.Rational(3, 4) * a.cross(P1 - P2) * (1 + sp.Rational(4, 3) * k)).dot(Sp)
    HC = (Z / 4 * (a1.cross(P1) - a2.cross(P2)) * (1 + 2 * k) + sp.Rational(1, 4) * a.cross(P1 + P2)).dot(Sm)
    HD = sp.Rational(1, 4) * (S1.dot(S2) / r ** 3 - 3 * S1.dot(R) * S2.dot(R) / r ** 5) * (1 + k) ** 2
    return HB + HC + HD


def spot_check(n: int = 4, seed: int = 7) -> float:
    """Fast numerical version for the tests: largest |difference| at n random points (50 digits)."""
    import random
    rnd = random.Random(seed)
    expr = hfs_pyp21().diff(k).subs(k, 0) - h5_pyp21r().diff(k)
    syms = sorted(expr.free_symbols, key=str)
    worst = 0.0
    for _ in range(n):
        vals = {v: sp.Rational(rnd.randint(-900, 900), 97) for v in syms}
        worst = max(worst, abs(float(expr.evalf(50, subs=vals))))
    return worst


def main() -> int:
    h_fs = sp.expand(hfs_pyp21())
    kappa_part = h_fs.coeff(k, 1)
    diff = sp.simplify(sp.expand(kappa_part - h5_pyp21r().coeff(k, 1)))
    print("kappa-linear part of PYP21 H_fs (lines 341-353) minus PYP21r H''(5)_SE (lines 486-490):", diff)
    print("check passes" if diff == 0 else "CHECK FAILS")
    return 0 if diff == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
