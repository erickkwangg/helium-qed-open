"""R3c: SymPy check that P06's H'_A (arXiv:physics/0610122v3, eq. label `11`) is H_A - (H - E) Q
with Q = -(Z/4)(1/r1 + 1/r2) + 1/(2 r), away from the points r1 = 0, r2 = 0, r = 0.

For any smooth psi, with chi = (T + V - E) psi (zero for an eigenfunction), the identity checked is

  -(1/8)(lap1^2 + lap2^2) psi - [T, Q] psi
      = -(1/2)(E - V)^2 psi - (Z/4) sum_a (r_a/r_a^3).grad_a psi + (1/4) lap1 lap2 psi
        - (1/2)(T + E - V) chi,

where T = -(1/2)(lap1 + lap2), V = -Z/r1 - Z/r2 + 1/r. The Breit term -(1/2) p1 O p2 is the same
on both sides and is left out. The delta-function terms (at r_a = 0 from lap(1/r_a) = -4 pi delta,
and pi delta(r), which vanishes for triplets) are not seen by a pointwise identity; my matrix
elements (run_ea.py) never use eq. label `11` itself, only H_A and Q in hermitian form, so the only
use of this check is to fix which Q gives P06's split between E_Q and E'_A.

The test uses a generic function psi = f(x1, y1, z1, x2, y2, z2) (SymPy Function), so it is not
tied to any basis. Run: python helium/checks/r3c/derive_ha.py   (prints 'identity holds: True').
"""
import sympy as sp


def main():
    x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    Z, E = sp.symbols("Z E", real=True)
    X1, X2 = (x1, y1, z1), (x2, y2, z2)
    f = sp.Function("f")(x1, y1, z1, x2, y2, z2)
    r1 = sp.sqrt(x1 ** 2 + y1 ** 2 + z1 ** 2)
    r2 = sp.sqrt(x2 ** 2 + y2 ** 2 + z2 ** 2)
    r = sp.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)

    def lap(g, X):
        return sum(sp.diff(g, v, 2) for v in X)

    def T(g):
        return -sp.Rational(1, 2) * (lap(g, X1) + lap(g, X2))

    V = -Z / r1 - Z / r2 + 1 / r
    Q = -Z / 4 * (1 / r1 + 1 / r2) + 1 / (2 * r)
    chi = T(f) + V * f - E * f
    lhs = -sp.Rational(1, 8) * (lap(lap(f, X1), X1) + lap(lap(f, X2), X2)) - (T(Q * f) - Q * T(f))
    grad_term = sum(v / r1 ** 3 * sp.diff(f, v) for v in X1) + sum(v / r2 ** 3 * sp.diff(f, v) for v in X2)
    rhs = (-sp.Rational(1, 2) * (E - V) ** 2 * f - Z / 4 * grad_term
           + sp.Rational(1, 4) * lap(lap(f, X2), X1)
           - sp.Rational(1, 2) * (T(chi) + (E - V) * chi))
    diff = sp.expand(lhs - rhs)
    ok = sp.simplify(diff) == 0
    print("identity holds:", ok)
    # the same with the sign of the 1/(2r) part of Q flipped must fail (the check can fail)
    Qbad = -Z / 4 * (1 / r1 + 1 / r2) - 1 / (2 * r)
    lhs_bad = -sp.Rational(1, 8) * (lap(lap(f, X1), X1) + lap(lap(f, X2), X2)) - (T(Qbad * f) - Qbad * T(f))
    bad = sp.simplify(sp.expand(lhs_bad - rhs)) == 0
    print("identity with the wrong sign holds (must be False):", bad)
    return ok and not bad


if __name__ == "__main__":
    raise SystemExit(0 if main() else 1)
