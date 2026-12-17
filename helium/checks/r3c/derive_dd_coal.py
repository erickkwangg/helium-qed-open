"""R3c (blind checker), run 25: the coalescence part of the p1.p2 derivatives D_B and D_D (NOTES.md 8ba, 8bd), in SymPy.

(1) With R = (r1 + r2)/2 and r = r1 - r2 (Cartesian), grad1.grad2 = (1/4) lap_R - lap_r and lap1 + lap2 = (1/2) lap_R + 2 lap_r.
    Both sides are constant-coefficient second-order operators, so they are equal if and only if they agree on every plane wave
    exp(a.R + b.r) with symbolic vectors a, b (their symbols agree); that is what is checked.
(2) So the kinetic part of H(lambda) = H + lambda p1.p2 (p1.p2 = -grad1.grad2) is -(1/4)(1 + lambda) lap_R - (1 - lambda) lap_r:
    the relative motion of the electrons carries the factor (1 - lambda). Near the coalescence, the singular part of the response
    answers the 1/r^2 part s[psi] of the source with the relative kinetic term alone (derive_eb_coal.py, derive_ed_coal.py:
    -lap_r chi[psi] = s[psi] at leading order, chi linear in psi). Under H(lambda) with psi(lambda) = psi + lambda phi1:
    chi_lambda = chi[psi(lambda)] / (1 - lambda), whose lambda-derivative at 0 is chi[phi1] + chi[psi].
    So a basis that holds chi[psi] (as E_B's and E_D's rules do) also needs chi[phi1] for the derivative.
Controls: the opposite sign of p1.p2 gives the factor (1 + lambda) and the derivative chi[phi1] - chi[psi]; a wrong R (r1 + r2)
breaks (1).
"""
import sympy as sp


def _vec(name):
    return sp.Matrix(sp.symbols(f"{name}x {name}y {name}z", real=True))


def plane_wave_check(R_scale=sp.Rational(1, 2)):
    """(grad1.grad2 - [(1/4) lap_R - lap_r], lap1 + lap2 - [(1/2) lap_R + 2 lap_r]) applied to exp(a.R + b.r), divided by it."""
    r1, r2, a, b = _vec("p"), _vec("q"), _vec("a"), _vec("b")
    R = R_scale * (r1 + r2)
    r = r1 - r2
    f = sp.exp(a.dot(R) + b.dot(r))
    g1 = [sp.diff(f, v) for v in r1]
    g2 = [sp.diff(f, v) for v in r2]
    grad12 = sum(sp.diff(g1[i], r2[i]) for i in range(3))
    lap1 = sum(sp.diff(g1[i], r1[i]) for i in range(3))
    lap2 = sum(sp.diff(g2[i], r2[i]) for i in range(3))
    lapR = a.dot(a) * f            # lap_R and lap_r of exp(a.R + b.r), R and r taken as independent variables
    lapr = b.dot(b) * f
    d1 = sp.simplify((grad12 - (lapR / 4 - lapr)) / f)
    d2 = sp.simplify((lap1 + lap2 - (lapR / 2 + 2 * lapr)) / f)
    return d1, d2


def relative_factor(sign=1):
    """Coefficient of -lap_r in the kinetic part of H + lambda * sign * p1.p2, from (1): -(1/2)(lap1 + lap2) + lambda sign
    (-(grad1.grad2))."""
    lam, LR, Lr = sp.symbols("lambda L_R L_r")
    kin = -sp.Rational(1, 2) * (LR / 2 + 2 * Lr) - lam * sign * (LR / 4 - Lr)
    return sp.expand(-sp.expand(kin).coeff(Lr))


def derivative_of_singular_part(sign=1):
    """d/dlambda at 0 of chi[psi + lambda phi1] / c(lambda), c the relative factor, chi linear (chi[x] = k x, k a symbol)."""
    lam, k, psi, phi1 = sp.symbols("lambda k psi phi1")
    c = relative_factor(sign)
    chi = k * (psi + lam * phi1) / c
    return sp.expand(sp.diff(chi, lam).subs(lam, 0)), k


if __name__ == "__main__":
    print("plane-wave check (both 0):", plane_wave_check())
    print("relative factor:", relative_factor(), "; opposite sign:", relative_factor(-1))
    print("d chi_lambda / d lambda at 0:", derivative_of_singular_part()[0])
