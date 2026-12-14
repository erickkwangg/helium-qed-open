"""H2: exact leading-order (hydrogenic) expectation values for 1s2s 3S and 1s2p 3P.

Task H2 (helium/TASKS.md), exploratory (DEVIATIONS.md D-003). Notes: NOTES.md in this directory.

At zeroth order in 1/Z the helium-like triplet states are antisymmetrized products of hydrogenic
orbitals (a = 1s, b = 2s or 2p). In Z-scaled atomic units (Z = 1) the spatial wave function is

    psi = [phi_a(r1) phi_b(r2) - phi_b(r1) phi_a(r2)] / sqrt(2).

An operator Q of scaling dimension k (lengths r -> r/Z) then has <Q>(Z) = Z^k <Q>_0 + O(Z^(k-1)),
and this module returns <Q>_0 exactly (SymPy). Operators are those of PYP21 Table 4 (label oprsQ1,
arXiv:2103.01037v2, hea7lamb_v2.tex), with p = (p1 - p2)/2 and r = r1 - r2 as in that table.

For 2^3P only scalar operators are evaluated, so every M state gives the same value
(Wigner-Eckart). The module uses the M-averaged density (1/3) sum_M |psi_M|^2, which depends on
r1, r2 and r = |r1 - r2| only:

    32 pi^2 rho_S = [R10(r1) R20(r2) - R20(r1) R10(r2)]^2
    32 pi^2 rho_P = R10(r1)^2 R21(r2)^2 + R21(r1)^2 R10(r2)^2 - 2 R10(r1) R21(r1) R10(r2) R21(r2) cos(theta12)

with cos(theta12) = (r1^2 + r2^2 - r^2)/(2 r1 r2) (addition theorem: sum_m Y1m(1) Y1m*(2) = 3 P1/(4 pi)).

Route 1 (`expect`): Hylleraas coordinates. d^3r1 d^3r2 = 8 pi^2 r1 r2 r dr1 dr2 dr over the triangle
|r1 - r2| <= r <= r1 + r2. The r integral is done first (that is, the angle between r1 and r2 is
integrated first, the spherical prescription C4a needs for the Q62 kernel), then each half plane
(r2 < r1, r1 < r2) is mapped to s in (0, inf), t in (0, 1) with the smaller radius = t * s. The
s integral is Gamma(n+1)/c^(n+1) term by term (the code refuses a term with n <= -1), and the
t integral is a rational-function integral, done by SymPy. Everything is exact.

Route 2 (`expect_slater`, used as an independent check): Laplace expansion of 1/r12 and radial
Slater integrals with r_< and r_>, for operators of the form g(r1) h(r2) / r12. It shares nothing
with route 1 beyond the radial functions.

Contact operators (delta^3(r1) g(r2)) use rho(0, r2) directly (`expect_delta_r1`). Q6T uses the
gradient of psi at r1 = r2 (`q6t`).
"""

import sympy as sp
from sympy import Rational as R, exp, sqrt, pi

r1, r2, r, s, t = sp.symbols("r1 r2 r s t", positive=True)
x, y, z = sp.symbols("x y z", real=True)


def R10(v):
    v = sp.sympify(v)
    return 2 * exp(-v)


def R20(v):
    v = sp.sympify(v)
    return (1 - v / 2) * exp(-v / 2) / sqrt(2)


def R21(v):
    v = sp.sympify(v)
    return v * exp(-v / 2) / (2 * sqrt(6))


COS12 = (r1**2 + r2**2 - r**2) / (2 * r1 * r2)


def bracket(state):
    """32 pi^2 times the (M-averaged) density, as a function of r1, r2, r."""
    if state == "S":
        return (R10(r1) * R20(r2) - R20(r1) * R10(r2)) ** 2
    if state == "P":
        return (R10(r1) ** 2 * R21(r2) ** 2 + R21(r1) ** 2 * R10(r2) ** 2
                - 2 * R10(r1) * R21(r1) * R10(r2) * R21(r2) * COS12)
    raise ValueError(state)


def _split_exp(term):
    """term = c * r1^a r2^b r^k * exp(-al r1 - be r2) -> (coefficient part, al, be)."""
    term = sp.powsimp(term, combine="exp")
    expo = [f for f in sp.Mul.make_args(term) if isinstance(f, sp.exp)]
    rest = sp.Mul(*[f for f in sp.Mul.make_args(term) if not isinstance(f, sp.exp)])
    arg = sp.expand(sum(f.args[0] for f in expo)) if expo else sp.Integer(0)
    al = -arg.coeff(r1)
    be = -arg.coeff(r2)
    if sp.expand(arg + al * r1 + be * r2) != 0:
        raise ValueError(f"unexpected exponent {arg}")
    return rest, al, be


def _r_integral(poly_r, lo, hi):
    """Exact integral of a Laurent polynomial in r from lo to hi (no 1/r term allowed)."""
    out = 0
    for mono in sp.Add.make_args(sp.expand(poly_r)):
        c, k = mono.as_coeff_exponent(r)
        if c.has(r):
            raise ValueError(f"not a monomial in r: {mono}")
        if k == -1:
            raise ValueError("1/r term: logarithm, not handled by this route")
        out += c * (hi ** (k + 1) - lo ** (k + 1)) / (k + 1)
    return out


def _half_plane(expr_r1r2, al, be, smaller):
    """Integral over the half plane where `smaller` (r1 or r2) is the smaller radius.

    expr_r1r2 has no exponential; the exponential is exp(-al r1 - be r2).
    """
    if smaller == r2:
        sub = {r1: s, r2: t * s}
        c = al + be * t
    else:
        sub = {r1: t * s, r2: s}
        c = al * t + be
    body = sp.expand(expr_r1r2.subs(sub) * s)  # Jacobian s
    total = 0
    for mono in sp.Add.make_args(body):
        coef, n = mono.as_coeff_exponent(s)
        if coef.has(s):
            raise ValueError(f"not a monomial in s: {mono}")
        if n <= -1:
            raise ValueError(f"divergent s power {n} in a single term")
        total += coef * sp.gamma(n + 1) / c ** (n + 1)
    total = sp.cancel(sp.together(total))
    return sp.integrate(total, (t, 0, 1))


def triangle_integral(f):
    """Exact (1/4) * int dr1 dr2 dr r1 r2 r * f over the triangle; f may contain exp factors."""
    total = 0
    groups = {}
    for term in sp.Add.make_args(sp.expand(f * r1 * r2 * r)):
        rest, al, be = _split_exp(term)
        groups.setdefault((al, be), []).append(rest)
    for (al, be), parts in groups.items():
        poly = sp.Add(*parts)
        # half plane r2 < r1: r from r1 - r2 to r1 + r2; half plane r1 < r2: from r2 - r1
        ia = sp.expand(_r_integral(poly, r1 - r2, r1 + r2))
        ib = sp.expand(_r_integral(poly, r2 - r1, r1 + r2))
        total += _half_plane(ia, al, be, r2) + _half_plane(ib, al, be, r1)
    return sp.simplify(total / 4)


def expect(state, op):
    """<op> at leading order, op a function of r1, r2, r (multiplicative)."""
    return sp.simplify(triangle_integral(bracket(state) * op))


def expect_delta_r1(state, g):
    """<4 pi delta^3(r1) g(r2)>: 4 pi int d^3r2 rho(0, r2) g(r2) = (1/2) int r2^2 [..](0, r2) g dr2."""
    if state == "S":
        b0 = (R10(0) * R20(r2) - R20(0) * R10(r2)) ** 2
    else:
        b0 = R10(0) ** 2 * R21(r2) ** 2  # the cross term has R21(0) = 0
    return sp.simplify(sp.integrate(sp.expand(R(1, 2) * r2**2 * b0 * g), (r2, 0, sp.oo)))


def q6t(state):
    """Q6T = 4 pi <p delta^3(r) p>, p = (p1 - p2)/2, at leading order.

    psi vanishes at r1 = r2 = X, and there grad_r psi = grad_1 psi = (phi_b grad phi_a - phi_a grad phi_b)/sqrt(2)
    (because grad_2 psi = -grad_1 psi at coincidence). So Q6T = 2 pi int d^3X |phi_b grad phi_a - phi_a grad phi_b|^2,
    averaged over the M states of 2p. Done in Cartesian coordinates.
    """
    rr = sqrt(x**2 + y**2 + z**2)
    phi_a = R10(rr) / sqrt(4 * pi)
    if state == "S":
        bs = [R20(rr) / sqrt(4 * pi)]
    else:
        # real 2p orbitals: R21(r) * sqrt(3/(4 pi)) * x_i / r
        bs = [R21(rr) * sqrt(R(3, 4) / pi) * c / rr for c in (x, y, z)]
    dens = 0
    for phi_b in bs:
        w = [phi_b * sp.diff(phi_a, c) - phi_a * sp.diff(phi_b, c) for c in (x, y, z)]
        dens += sum(wi**2 for wi in w)
    dens = dens / len(bs)
    # the M-averaged density is spherically symmetric: evaluate on the z axis
    radial = sp.simplify(dens.subs({x: 0, y: 0}).subs(z, s))
    return sp.simplify(2 * pi * sp.integrate(4 * pi * s**2 * radial, (s, 0, sp.oo)))


# ---------------------------------------------------------------------------------------------
# Route 2: Laplace expansion and Slater integrals (independent check for g(r1) h(r2) / r12)

def _slater_radial(fa, fb, l):
    """int int fa(r1) fb(r2) r_<^l / r_>^(l+1) r1^2 r2^2 dr1 dr2, fa, fb functions of r1, r2."""
    inner_lo = sp.integrate(fb * r2**2 * r2**l, (r2, 0, r1)) / r1 ** (l + 1)
    inner_hi = sp.integrate(fb * r2**2 / r2 ** (l + 1), (r2, r1, sp.oo)) * r1**l
    return sp.simplify(sp.integrate(sp.expand(fa * r1**2 * (inner_lo + inner_hi)), (r1, 0, sp.oo)))


def expect_slater(state, g1, g2):
    """<g(r1) h(r2) / r12> symmetrized over 1 <-> 2 is not assumed: returns <g1(r1) g2(r2) / r12>.

    Direct terms use l = 0 only for S densities; for 1s2p the direct l = 2 term vanishes after the
    M average and the exchange term has l = 1 with angular factor 1/3 (Gaunt coefficient for s-p).
    """
    a = R10
    b = R20 if state == "S" else R21
    lx = 0 if state == "S" else 1
    ang = 1 if state == "S" else R(1, 3)
    # |psi|^2 = (1/2)[a(1)^2 b(2)^2 + b(1)^2 a(2)^2 - 2 a(1)b(1)a(2)b(2) P_lx]/(4 pi)^2 (radial parts)
    direct = (_slater_radial(a(r1) ** 2 * g1, b(r2) ** 2 * g2, 0)
              + _slater_radial(b(r1) ** 2 * g1, a(r2) ** 2 * g2, 0))
    exch = _slater_radial(a(r1) * b(r1) * g1, a(r2) * b(r2) * g2, lx) * ang
    return sp.simplify(R(1, 2) * (direct - 2 * exch))


# Multiplicative operators of PYP21 Table 4 (lines of hea7lamb_v2.tex given in NOTES.md)
# Q18 = (r1 . r)/(r1^3 r^3) with r1 . r = (r1^2 + r^2 - r2^2)/2;
# Q62 = r^i r^j (delta^ij r1^2 - 3 r1^i r1^j)/(r1^5 r^3) = [r^2 r1^2 - 3 (r1 . r)^2]/(r1^5 r^3).
R1DOTR = (r1**2 + r**2 - r2**2) / 2
MULTIPLICATIVE = {
    "norm": (sp.Integer(1), 0),
    "Q7": (1 / r, 1),
    "Q11": (1 / r1**2, 2),
    "Q12": (1 / (r1 * r2), 2),
    "Q13": (1 / (r1 * r), 2),
    "Q14": (1 / (r1 * r2 * r), 3),
    "Q15": (1 / (r1**2 * r2), 3),
    "Q16": (1 / (r1**2 * r), 3),
    "Q18": (R1DOTR / (r1**3 * r**3), 4),
    "Q53": (1 / r1, 1),
    "Q62": ((r**2 * r1**2 - 3 * R1DOTR**2) / (r1**5 * r**3), 4),
}
CONTACT = {  # 4 pi delta^3(r1) g(r2)
    "Q1": (sp.Integer(1), 3),
    "Q3": (1 / r2, 4),
}


def all_values():
    out = {}
    for state in ("S", "P"):
        for name, (op, k) in MULTIPLICATIVE.items():
            out[(state, name)] = (expect(state, op), k)
        for name, (g, k) in CONTACT.items():
            out[(state, name)] = (expect_delta_r1(state, g), k)
        out[(state, "Q6T")] = (q6t(state), 5)
    return out


if __name__ == "__main__":
    vals = all_values()
    print("H2: leading-order (Z-scaled, Z = 1) expectation values, exact. <Q>(Z) = Z^k <Q>_0 + ...")
    print(f"{'state':6s} {'Q':6s} {'k':>2s}  exact value  =  numerical")
    for (state, name), (v, k) in vals.items():
        label = "2^3S" if state == "S" else "2^3P"
        print(f"{label:6s} {name:6s} {k:2d}  {sp.sstr(v)}  =  {sp.N(v, 20)}")
