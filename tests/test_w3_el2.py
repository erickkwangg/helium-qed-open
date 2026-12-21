"""W3 step 3, E_L2 of helium (helium/w3/el2_helium.py): the operator, the pointwise integrands, the
normalization of the quadrature vectors and the integration by parts. Small functions only. Nothing here uses
a published value.
"""
import math
import pathlib
import sys
from fractions import Fraction

import flint
import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2", "helium/checks/h5"):
    sys.path.insert(0, str(ROOT / sub))
import el2_helium as el2  # noqa: E402
import quadrature as qd  # noqa: E402
from bethe_log import gradient_vector  # noqa: E402
from hessian import Evaluator2  # noqa: E402
from pstate import build_components_p  # noqa: E402
from second_order import basis_fields  # noqa: E402
from solver import Primitive  # noqa: E402
from states import solve_state  # noqa: E402

pytestmark = pytest.mark.slow          # about a minute in all (the SymPy commutator and three small quadratures)


def test_operator_is_the_commutator():
    """i[H4, r1 + r2] = -i D for a generic function; with the other sign of the K term it is not."""
    assert el2.check_operator() == [0, 0, 0]
    assert el2.check_operator(components=(2,), k_coefficient=sp.Rational(1, 2)) != [0]


def _prim(a, b, c, al, be):
    return Primitive(a, b, c, flint.fmpq(*Fraction(al).as_integer_ratio()), flint.fmpq(*Fraction(be).as_integer_ratio()))


class _Toy:
    """An S 'state' with given primitives and coefficients (no eigenproblem): psi = sum x (phi - phi swapped)."""
    sym = "S"

    def __init__(self, prims, xs):
        self.basis, self.xs = prims, xs

    def float_coefficients(self):
        out = {}
        for f, x in zip(self.basis, self.xs):
            out.setdefault((f.alpha, f.beta), {})[(f.a, f.b, f.c)] = x
        return out


def _cartesian(prims, xs, sym):
    """SymPy: the S function (sym 'S') or the three components of a P function, in Cartesian coordinates."""
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    c1, c2 = X[:3], X[3:]
    r1 = sp.sqrt(sum(u**2 for u in c1))
    r2 = sp.sqrt(sum(u**2 for u in c2))
    r12 = sp.sqrt(sum((u - v) ** 2 for u, v in zip(c1, c2)))

    def phi(f, s1, s2):
        al, be = sp.Rational(int(f.alpha.p), int(f.alpha.q)), sp.Rational(int(f.beta.p), int(f.beta.q))
        return s1**f.a * s2**f.b * r12**f.c * sp.exp(-al * s1 - be * s2)

    if sym == "S":
        return X, sum(x * (phi(f, r1, r2) - phi(f, r2, r1)) for f, x in zip(prims, xs))
    return X, [sum(x * (c1[m] * phi(f, r1, r2) - c2[m] * phi(f, r2, r1)) for f, x in zip(prims, xs)) for m in range(3)]


def test_pointwise_integrands_against_sympy():
    """lap_a psi, d_1.d_2 psi, (d_1 + d_2) psi, div_a Phi and Phi.K.(d psi) at random points, against
    SymPy derivatives in Cartesian coordinates (functions with powers of r12, so every chain-rule term enters)."""
    s_prims = [_prim(1, 0, 1, "5/2", "4/5"), _prim(0, 2, 2, "3/2", "1")]
    xs = [0.7, -0.3]
    p_prims = [_prim(1, 0, 2, "2", "3/4")]
    rng = np.random.default_rng(3)
    r1 = rng.uniform(0.3, 2.0, 6)
    r2 = rng.uniform(0.3, 2.0, 6)
    r12 = np.abs(r1 - r2) + rng.uniform(0.1, 0.9, 6) * (r1 + r2 - np.abs(r1 - r2))
    v1, v2, vr = qd.frame(r1, r2, r12)
    pts = np.concatenate([v1, v2], axis=1)

    X, psi = _cartesian(s_prims, xs, "S")
    c1, c2 = X[:3], X[3:]
    lap1 = sum(sp.diff(psi, u, 2) for u in c1)
    lap2 = sum(sp.diff(psi, u, 2) for u in c2)
    mixed = sum(sp.diff(psi, u, v) for u, v in zip(c1, c2))
    d = [sp.diff(psi, u) + sp.diff(psi, v) for u, v in zip(c1, c2)]
    _, Phi = _cartesian(p_prims, [1.0], "P")
    div1 = sum(sp.diff(Phi[m], c1[m]) for m in range(3))
    div2 = sum(sp.diff(Phi[m], c2[m]) for m in range(3))
    rv = [u - v for u, v in zip(c1, c2)]
    rr = sp.sqrt(sum(t**2 for t in rv))
    PhiKd = sum(Phi[i] * ((1 if i == j else 0) / rr + rv[i] * rv[j] / rr**3) * d[j] for i in range(3) for j in range(3))
    want = sp.lambdify(X, [psi, lap1, lap2, mixed, div1, div2, PhiKd] + d, "mpmath")

    ev = Evaluator2(_Toy(s_prims, xs).float_coefficients())
    f_psi, g, f_lap1, f_lap2, f_mixed = el2.psi_fields(ev, r1, r2, r12)
    val, g1, g2, _, _ = basis_fields(p_prims, "P", r1, r2, r12)
    got_div1 = np.einsum("nNmm->nN", g1)[:, 0]
    got_div2 = np.einsum("nNmm->nN", g2)[:, 0]
    got_PhiKd = np.einsum("nm,nm->n", val[:, 0, :], el2._k_apply(g, r1, r2, r12))
    for n in range(6):
        ref = [float(t) for t in want(*pts[n])]
        got = [f_psi[n], f_lap1[n], f_lap2[n], f_mixed[n], got_div1[n], got_div2[n], got_PhiKd[n], *g[n]]
        for a, b in zip(got, ref):
            assert a == pytest.approx(b, rel=1e-9, abs=1e-11)


@pytest.fixture(scope="module")
def small():
    st = solve_state("2^3S", 3)
    p_basis = [_prim(a, b, c, al, be) for al, be in (("5/2", "4/5"), ("4/5", "5/2"))
               for a in range(2) for b in range(2) for c in range(2)]
    vec = el2.source_vectors(st, p_basis, n=6, overlap=True)
    return st, p_basis, vec


def test_quadrature_vectors_against_exact_matrices(small):
    """b_N against the exact rational gradient vector of R3 (bethe_log.py) and the quadrature overlap against
    pstate.py's exact S: this fixes the frame, the factor 1/3 over components and the dropped 2 pi^2."""
    st, p_basis, vec = small
    exact_b = gradient_vector(p_basis, st.basis, st.x)
    exact_b = np.array([float(exact_b[i, 0].mid()) for i in range(len(p_basis))])
    # order 6 integrates these to about 1e-5 (order 8: 1e-8; the rows of rule A2 use 8 and 10)
    assert np.max(np.abs(vec["b"] - exact_b)) < 2e-5 * np.max(np.abs(exact_b))
    S = build_components_p(p_basis)[0]
    S = np.array([[float(S[i, j].p) / float(S[i, j].q) for j in range(len(p_basis))] for i in range(len(p_basis))])
    assert np.max(np.abs(vec["S"] - S) / np.sqrt(np.outer(np.diag(S), np.diag(S)))) < 2e-5


def test_p3_part_against_exact_radial_integrals():
    """The integration by parts in a_N: for functions without r12 the p^3 part separates,
    <Phi_i|(1/2) d_1^i lap_1 + (1/2) d_2^i lap_2|psi> = 2 [<r f|R_u><g|v> - <r f|R_v><g|u>] with
    psi = u(r1) v(r2) - v(r1) u(r2), Phi_i = r1_i f(r1) g(r2) - r2_i f(r2) g(r1) and
    R_w = (1/2) d/dr (w'' + 2 w'/r); radial integrals exact in SymPy, no integration by parts."""
    r = sp.symbols("r", positive=True)
    al, be, ga, de = sp.Rational(5, 2), sp.Rational(4, 5), sp.Rational(2), sp.Rational(3, 4)
    u, v = sp.exp(-al * r), r * sp.exp(-be * r)              # psi: primitive (0, 1, 0; al, be)
    f, g = r * sp.exp(-ga * r), sp.exp(-de * r)              # Phi: primitive (1, 0, 0; ga, de)

    def R(w):
        return sp.Rational(1, 2) * sp.diff(sp.diff(w, r, 2) + 2 * sp.diff(w, r) / r, r)

    def radial(expr):                                        # int d^3r (...) = 4 pi int r^2 dr
        return 4 * sp.pi * sp.integrate(sp.expand(expr * r**2), (r, 0, sp.oo))

    exact = 2 * (radial(r * f * R(u)) * radial(g * v) - radial(r * f * R(v)) * radial(g * u))
    exact = float(exact / 3 / (2 * sp.pi**2))                # per component, 2 pi^2 dropped
    toy = _Toy([_prim(0, 1, 0, "5/2", "4/5")], [1.0])
    vec = el2.source_vectors(toy, [_prim(1, 0, 0, "2", "3/4")], n=8)
    assert vec["a_p3"][0] == pytest.approx(exact, rel=2e-7)


def test_a2_one_electron_like_pieces(small):
    """A_2's guards on a small state: the quadrature norm and kinetic energy equal the exact ones, and the
    parts add up."""
    st = small[0]
    row = el2.a2_row(st, n=6)
    assert abs(row["norm_rel"]) < 1e-5 and abs(row["T_minus_exact"]) < 1e-4
    assert row["A2"] == pytest.approx(0.5 * (row["p4"] + row["cross"] + row["K"]), rel=1e-14)
    assert 40 < row["A2"] < 45                               # near <p^4>/2 of a 1s electron with Z = 2, 5 Z^4/2 = 40


def test_d2_one_electron_limit():
    """The reading of YPP18's printed D_2 in el2_d2.py: with the exact values of a hydrogen-like 1s state
    (SymPy; the two-electron operators set to zero) the per-electron bracket is run 1's exact D_2 of
    hydrogen_el.py, Z^6 (9 - ln(1024 Z^4)). <1/r^3> by its definition, gamma f(0) - int f' ln r dr."""
    import el2_d2
    import hydrogen_el as hel

    r = sp.symbols("r", positive=True)
    for Z in (1, 2, 3):
        Zs = sp.Integer(Z)
        dens = Zs**3 * sp.exp(-2 * Zs * r) / sp.pi                     # psi^2
        f = 4 * sp.pi * dens                                           # <g> = int f g r^2 dr
        q = dict.fromkeys(el2_d2.INPUTS, sp.Integer(0))
        q["Q1"] = 4 * sp.pi * dens.subs(r, 0)
        q["Q11"] = sp.integrate(f, (r, 0, sp.oo))
        q["Q56"] = sp.EulerGamma * f.subs(r, 0) - sp.integrate(sp.diff(f, r) * sp.log(r), (r, 0, sp.oo))
        dpsi2 = Zs**2 * dens                                           # |grad psi|^2
        q["Q22"] = sp.integrate(4 * sp.pi * dpsi2, (r, 0, sp.oo))      # <p (1/r^2) p>
        got = el2_d2.d2_per_electron(-Zs**2 / 2, Zs, q, sp.log(2))
        want = hel.constants(Z)[2]["D"]
        assert sp.simplify(sp.expand_log(got - want, force=True)) == 0
        assert abs(float(got - Zs**6 * (9 - sp.log(1024 * Zs**4)))) < 1e-12


def test_d2_budget_is_linear():
    """The coefficients of rule D2 reproduce the value: D_2 = sum coefficient * input (the formula is linear)."""
    import el2_d2

    out = el2_d2.helium_constants("2^3S")
    total = sum(v["coefficient"] * v["value"] for v in out["inputs"].values())
    assert total == pytest.approx(out["D2"]["value"], rel=1e-12)
    assert out["D2"]["u"] == pytest.approx(sum(out["D2"]["budget"].values()), rel=1e-12)


def test_p4_global_one_electron():
    """el2_a2_global.p4_global in the one-electron limit: 4 <(E + Z/r)^2> = 5 Z^4 = <p^4> of a 1s state (SymPy)."""
    import el2_a2_global as g

    Zs = sp.symbols("Z", positive=True)
    q = dict.fromkeys(g.INPUTS, sp.Integer(0))
    q["Q53"] = Zs / 2                 # the formula counts <1/r1> twice (two electrons): one electron has <1/r> = Z
    q["Q11"] = 2 * Zs**2 / 2          # likewise <1/r1^2> twice: one electron has 2 Z^2
    assert sp.simplify(g.p4_global(-Zs**2 / 2, Zs, q) - 5 * Zs**4) == 0


def test_steep_rule():
    """el2_helium.steep_rule: without extra radii it is quadrature.symmetric_rule, point for point; with them
    it integrates a steep exponential that the plain rule does not resolve.
    int exp(-2 kappa r1 - 2 r2) d^3r1 d^3r2 = pi^2 / kappa^3."""
    plain = qd.symmetric_rule(4)
    assert all(np.array_equal(x, y) for x, y in zip(el2.steep_rule(4), plain[:4]))
    kappa = 2000.0
    exact = math.pi**2 / kappa**3
    extra = [2.0**j / (2 * kappa) for j in range(12)]

    def integral(rule):
        r1, r2, _, w = rule[:4]
        return float(np.sum(w * (np.exp(-2 * kappa * r1 - 2 * r2) + np.exp(-2 * kappa * r2 - 2 * r1)))) / 2

    err_plain = abs(integral(qd.symmetric_rule(6)) / exact - 1)
    err_steep = abs(integral(el2.steep_rule(6, extra)) / exact - 1)
    assert err_steep < 1e-7
    assert err_plain > 100 * err_steep


def test_f3_one_electron_limit():
    """el3_f3.f3 in the one-electron limit is run 1's exact F_3 = Z^2/2 (hydrogen_el.constants)."""
    import el3_f3
    import hydrogen_el as hel

    for Z in (1, 2, 3):
        Zs = sp.Integer(Z)
        got = el3_f3.f3(-Zs**2 / 2, Zs, Zs / 2, sp.Integer(0))     # 2 Q53 stands for <1/r> = Z; no second electron
        assert sp.simplify(got - hel.constants(Z)[3]["F"]) == 0


def test_g3_integrand_against_sympy():
    """el3_g3.g3_integrand at random points against (1/5) d_1^i psi (2 delta^ij r^2 - r^i r^j) d_2^j psi from
    SymPy derivatives in Cartesian coordinates; and it vanishes when psi does not depend on electron 2."""
    import el3_g3
    from hessian import cartesian_derivatives

    s_prims = [_prim(1, 0, 1, "5/2", "4/5"), _prim(0, 2, 2, "3/2", "1")]
    xs = [0.7, -0.3]
    rng = np.random.default_rng(5)
    r1 = rng.uniform(0.3, 2.0, 6)
    r2 = rng.uniform(0.3, 2.0, 6)
    r12 = np.abs(r1 - r2) + rng.uniform(0.1, 0.9, 6) * (r1 + r2 - np.abs(r1 - r2))
    v1, v2, _ = qd.frame(r1, r2, r12)
    pts = np.concatenate([v1, v2], axis=1)
    X, psi = _cartesian(s_prims, xs, "S")
    c1, c2 = X[:3], X[3:]
    rv = [u - v for u, v in zip(c1, c2)]
    rr2 = sum(t**2 for t in rv)
    expr = sum(sp.diff(psi, c1[i]) * (2 * (1 if i == j else 0) * rr2 - rv[i] * rv[j]) * sp.diff(psi, c2[j])
               for i in range(3) for j in range(3)) / 5
    want = sp.lambdify(X, expr, "mpmath")
    ev = Evaluator2(_Toy(s_prims, xs).float_coefficients())
    _, grad, _ = cartesian_derivatives(ev, "S", r1, r2, r12)
    got = el3_g3.g3_integrand(grad[:, 0], r1, r2, r12)
    for n in range(6):
        assert got[n] == pytest.approx(float(want(*pts[n])), rel=1e-9, abs=1e-12)
    one = np.zeros((6, 6))
    one[:, :3] = rng.normal(size=(6, 3))                       # a gradient with no electron-2 part
    assert np.all(el3_g3.g3_integrand(one, r1, r2, r12) == 0)
