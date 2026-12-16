"""Task R3 (W2), run 18: checks of the new pieces of recoil_e6_ii_iii.py (E_ii and E_iii of the
alpha^6 m^2/M correction of helium 2^3S), each with a known answer or by an independent route.
No published number is used here. Estimates where quadrature is used."""
import pathlib
import sys

import flint
import numpy as np
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import ed_second_order as ed  # noqa: E402
import pe_states as pe  # noqa: E402
import recoil_e6_ii_iii as r23  # noqa: E402
import spin_second_order as sso  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pstate import _r1, _r2, _r12  # noqa: E402
from solver import Primitive as _Primitive  # noqa: E402
from states import solve_state  # noqa: E402

_A, _B, _C, _AL, _BE, _Q = ed._A, ed._B, ed._C, ed._AL, ed._BE, ed._Q


def Primitive(a, b, c, alpha, beta):
    return _Primitive(a, b, c, to_fmpq(alpha), to_fmpq(beta))


def _expr(terms):
    """The expression of a tuple of terms (coefficient, p, q, s, m)."""
    return sum(c * _r1**p * _r2**q * _r12**s * _Q**m for c, p, q, s, m in terms)


def _same(x, y):
    return sp.simplify((x - y).subs(_Q, 1 / (_r1**2 + _r2**2))) == 0


def test_operators_on_n_s_are_parallel_to_n():
    """(operator)(n s) x n = 0 for an unspecified s: so the scalar of generic_reduced is the whole result."""
    s = sp.Function("s")(_r1, _r2, _r12)
    _, _, n = pe._vectors()
    for which in ("kinetic", "mixed"):
        vec = sp.Matrix([r23._operator_on_component(n[j] * s, which) for j in range(3)])
        cross = vec.cross(n)
        atoms = sorted(cross.atoms(sp.Derivative), key=str) + [s]
        dummies = {atom: sp.Dummy() for atom in atoms}
        cross = cross.xreplace(dummies)
        for comp in cross:
            # in the frame the components need not vanish identically in sin12; expand and substitute
            value = sp.expand(comp.subs(pe._FRAME))
            value = value.subs(pe._SIN**2, 1 - pe._COS**2)
            poly = sp.Poly(value, pe._SIN)
            for (power,), coeff in poly.terms():
                reduced = sp.simplify(coeff * (1 - pe._COS**2) ** (power // 2)) if power % 2 == 0 else sp.simplify(coeff)
                assert reduced == 0, (which, power)


def test_terms_reproduce_run_6():
    """The split terms add up to run 6's stored F, u and g0 = (K + V) u, for both operators."""
    for name in r23.NAMES:
        new, old = r23.derive_terms(name), sso.scalar_terms(name)
        parts = r23.parts_of(name)
        assert _same(_expr(new["F"]), _expr(old["F"]))
        assert _same(sum(_expr(new[f"u_{p}"]) for p in parts), _expr(old["u"]))
        assert _same(sum(_expr(new[f"g_{p}"]) for p in parts), _expr(old["g0"]))
        for p in parts:
            u = _expr(new[f"u_{p}"])
            assert _same(_expr(new[f"g_{p}"]) - _expr(new[f"k_{p}"]), r23.POTENTIAL * u)


def test_stored_terms_are_the_derived_ones():
    for name in r23.NAMES:
        stored, fresh = r23.scalar_terms(name), r23.derive_terms(name)
        assert set(stored) == set(fresh)
        for key in fresh:
            assert sp.expand(_expr(stored[key]) - _expr(fresh[key])) == 0, (name, key)


def test_delta_F_by_direct_cartesian_derivatives():
    """dQ_X phi = (Z/2)(r1/r1^3 + sign2 r2/r2^3) x (-i)(grad1 + grad2) phi, with the gradients taken by
    the Cartesian chain rule of spin_second_order._d on an explicit function, equals i n F_d phi."""
    v1, v2, n = pe._vectors()
    values = {_A: 1, _B: 2, _C: 1, _AL: sp.Rational(3, 2), _BE: sp.Rational(4, 5)}
    phi = (_r1**_A * _r2**_B * _r12**_C * sp.exp(-_AL * _r1 - _BE * _r2)).subs(values)
    grad = sp.Matrix([sso._d(phi, 1, k) + sso._d(phi, 2, k) for k in range(3)])
    for name in r23.NAMES:
        sign2 = sso.OPERATORS[name]["sign2"]
        vec = (v1 / _r1**3 + sign2 * v2 / _r2**3).cross(grad)          # dQ phi = -i vec
        F = r23.delta_F(name).subs(values)
        # -i vec = i n F phi  <=>  vec + n F phi = 0
        for j in range(3):
            diff = sp.simplify(((vec[j] + n[j] * F * phi) / phi).subs(pe._FRAME))
            assert sp.simplify(diff.subs(pe._SIN, sp.sqrt(1 - pe._COS**2))) == 0
        # and the closed form of the module docstring
        d1, d2 = (_A / _r1 - _AL).subs(values), (_B / _r2 - _BE).subs(values)
        assert sp.simplify(F + (d2 / (_r1**3 * _r2) - sign2 * d1 / (_r1 * _r2**3))) == 0


def test_F_and_F_d_against_the_printed_operators_by_finite_differences():
    """Q_X psi and dQ_X psi for the 2^3S function itself, from the operators as printed (P06 after its
    eq. (11); PYP16 eq. labels `49`, `50`) with Cartesian gradients taken by central differences, against
    i n F psi and i n F_d psi of the code. This fixes the sign of each, and so the sign of the cross sum.
    No SymPy and no chain rule on this side."""
    state = solve_state("2^3S", 4)
    psi = r23.state_primitives(state)
    energy = float(state.energy.mid())
    rng = np.random.default_rng(7)
    pts = rng.normal(size=(6, 6)) * np.array([0.6, 0.6, 0.6, 1.5, 1.5, 1.5])

    def value(x):
        x = np.atleast_2d(x)
        r1, r2 = np.linalg.norm(x[:, :3], axis=1), np.linalg.norm(x[:, 3:], axis=1)
        r12 = np.linalg.norm(x[:, :3] - x[:, 3:], axis=1)
        return psi.values(r1, r2, r12) @ psi.x

    step = 1e-5
    grad = np.zeros((len(pts), 6))
    for k in range(6):
        e = np.zeros(6)
        e[k] = step
        grad[:, k] = (value(pts + e) - value(pts - e)) / (2 * step)
    x1, x2, g1, g2 = pts[:, :3], pts[:, 3:], grad[:, :3], grad[:, 3:]
    r1, r2 = np.linalg.norm(x1, axis=1), np.linalg.norm(x2, axis=1)
    rel = x1 - x2
    r12 = np.linalg.norm(rel, axis=1)
    n = np.cross(x1, x2)
    vals = psi.values(r1, r2, r12)
    for name in r23.NAMES:
        spec = sso.OPERATORS[name]
        nuclear, sign2, ee = float(spec["nuclear"]), spec["sign2"], float(spec["ee"])
        weights = {k: psi.weights(v) for k, v in r23.scalar_terms(name).items()}
        fn = r23.functions_at(psi, vals, weights, energy, name, 0.0, 0.0, r1, r2, r12, delta=True)
        # (operator) psi = -i V, with p = -i grad
        v_q = (nuclear * (np.cross(x1, g1) / r1[:, None] ** 3 + sign2 * np.cross(x2, g2) / r2[:, None] ** 3)
               + ee * np.cross(rel, g1 - sign2 * g2) / r12[:, None] ** 3)
        v_d = np.cross(x1 / r1[:, None] ** 3 + sign2 * x2 / r2[:, None] ** 3, g1 + g2)       # Z/2 = 1 for helium
        # -i V = i n F  <=>  V = -n F
        for vec, key in ((v_q, "F"), (v_d, "Fd")):
            target = -n * fn[key][:, None]
            scale = np.abs(target).max(axis=1)
            assert np.all(np.abs(vec - target).max(axis=1) < 1e-6 * scale), (name, key)
            assert np.all(scale > 0)


def test_recoil_terms_follow_from_the_general_hamiltonian_and_sit_at_each_spins_own_electron():
    """The sign of the recoil terms, as code. PYP16's general Breit-Pauli Hamiltonian (its eq. label `07`)
    holds  -(Z/(2 m M)) sum_a (r_a/r_a^3 x P_I) . sigma_a  with the momentum P_I of the nucleus; in the
    centre-of-mass frame P_I = -(p1 + p2). Split by sigma_a = (sigma1 + sigma2)/2 +- (sigma1 - sigma2)/2,
    this is exactly the recoil term of H_B and of H_C as the paper's eqs. `49` and `50` print them and as
    delta_vector builds them (the same sign for both). And the two together couple the spin of electron 2
    at r2 and the spin of electron 1 at r1; with the other sign in H_C the two positions would be swapped."""
    v1, v2, _ = pe._vectors()
    g1, g2 = pe._log_gradients(_A, _B, _C, _AL, _BE)
    total = g1 + g2                                   # (p1 + p2) phi = -i (g1 + g2) phi
    s1 = sp.Matrix(sp.symbols("s1x s1y s1z"))         # sigma1, sigma2 as symbols (the expression is linear in them)
    s2 = sp.Matrix(sp.symbols("s2x s2y s2z"))
    Z = r23.Z
    # eq. `07` with P_I = -(p1 + p2), per unit of m/M, acting on phi and without the common factor -i
    general = (Z / 2) * ((v1 / _r1**3).cross(total).dot(s1) + (v2 / _r2**3).cross(total).dot(s2))
    split = r23.delta_vector("B").dot((s1 + s2) / 2) + r23.delta_vector("C").dot((s1 - s2) / 2)
    assert sp.simplify(general - split) == 0
    own_2 = (r23.delta_vector("B") - r23.delta_vector("C")) / 2          # the coefficient of sigma2
    assert all(sp.simplify(c) == 0 for c in own_2 - (Z / 2) * (v2 / _r2**3).cross(total))
    wrong = (r23.delta_vector("B") + r23.delta_vector("C")) / 2          # what the other sign of H_C would give
    assert all(sp.simplify(c) == 0 for c in wrong - (Z / 2) * (v1 / _r1**3).cross(total))


def test_one_two_body_law_gives_the_nuclear_the_electron_electron_and_the_recoil_term():
    """The paper's eq. `07` against itself, as code. Its spin-orbit terms all have one form: a particle
    with spin sigma, at the vector r from a partner, charge product q, carries
        q [ -(1/4) sigma . (r x p_own) + (1/2) sigma . (r x p_partner) ] / r^3
    (own-orbit with 1/m^2, other-orbit with 1/(m m_partner)). With the other electron as partner (q = 1)
    and with the nucleus at rest as partner (q = -Z) this is the whole of run 6's H_B and H_C, whose sums
    E_B and E_C agree with the published ones. With the nucleus as a moving partner, p_partner = P_I =
    -(p1 + p2), the same law gives the recoil terms exactly as delta_vector builds them. So the recoil
    term of H_C has the sign of the other terms of H_C. This does not derive the Breit interaction."""
    v1, v2, _ = pe._vectors()
    g1, g2 = pe._log_gradients(_A, _B, _C, _AL, _BE)
    s1 = sp.Matrix(sp.symbols("s1x s1y s1z"))
    s2 = sp.Matrix(sp.symbols("s2x s2y s2z"))
    Z = r23.Z
    none = sp.zeros(3, 1)

    def law(sigma, r_vec, r_len, p_own, p_partner, q):
        return q * (-sigma.dot(r_vec.cross(p_own)) / 4 + sigma.dot(r_vec.cross(p_partner)) / 2) / r_len**3

    def vanishes(expr):
        return sp.simplify(sp.expand(expr)) == 0

    rel = v1 - v2
    spins = {"B": (s1 + s2) / 2, "C": (s1 - s2) / 2}
    run6 = sum(sso._vector_on_primitive(sso.OPERATORS[name], 3, 3, sso.OPERATORS[name]["ee"]).dot(spins[name])
               for name in r23.NAMES)
    pair = law(s1, rel, _r12, g1, g2, 1) + law(s2, -rel, _r12, g2, g1, 1)
    nucleus_at_rest = law(s1, v1, _r1, g1, none, -Z) + law(s2, v2, _r2, g2, none, -Z)
    assert vanishes(run6 - pair - nucleus_at_rest)
    p_nucleus = -(g1 + g2)
    recoil = law(s1, v1, _r1, none, p_nucleus, -Z) + law(s2, v2, _r2, none, p_nucleus, -Z)
    split = sum(r23.delta_vector(name).dot(spins[name]) for name in r23.NAMES)
    assert vanishes(recoil - split)
    # and the law is not blind to the sign in question: with the recoil term of H_C reversed it fails
    reversed_c = r23.delta_vector("B").dot(spins["B"]) - r23.delta_vector("C").dot(spins["C"])
    assert not vanishes(recoil - reversed_c)


def _functions():
    return [Primitive(0, 0, 0, "5/2", "4/5"), Primitive(1, 0, 0, "5/2", "4/5"), Primitive(0, 2, 0, "4", "4"),
            Primitive(0, 1, 1, "5/2", "4/5"), Primitive(1, 0, 2, "5/2", "4/5"), Primitive(0, 1, 3, "4", "4")]


def test_no_p1p2_between_functions_without_r12():
    """n f(r1) g(r2) is a p.p product; a momentum connects l to l +- 1; so the element is zero."""
    elements = pe._PeElements(6)
    mixed = r23.MixedElements(elements)
    functions = [Primitive(a, b, 0, al, be) for a in range(3) for b in range(3)
                 for al, be in (("5/2", "4/5"), ("4", "4"), ("4/5", "5/2"))]
    count = 0
    for f in functions[::2]:
        for g in functions[1::3]:
            assert mixed.pair(f, g) == 0
            count += 1
    assert count >= 80
    with_r12 = Primitive(0, 1, 1, "5/2", "4/5")
    assert mixed.pair(with_r12, functions[0]) != 0


def test_two_gradient_forms_give_the_same_matrix():
    basis = _functions()
    for sigma in (1, -1):
        m12 = r23.build_components_pe_mp(basis, sigma, "12")
        m21 = r23.build_components_pe_mp(basis, sigma, "21")
        sym = r23.build_components_pe_mp(basis, sigma, "sym")
        old = pe.build_components_pe(basis, sigma)
        n = len(basis)
        for i in range(n):
            for j in range(n):
                assert m12[4][i, j] == m21[4][i, j] == sym[4][i, j]
                for k in range(4):
                    assert sym[k][i, j] == old[k][i, j]
        assert any(sym[4][i, j] != 0 for i in range(n) for j in range(n))


def _basis_values(functions, sigma, terms, r1, r2, r12):
    """Matrix (points, N): the scalar of [terms](n Phi_f) for each f (terms None: Phi_f itself)."""
    cols = []
    for f in functions:
        prim = sso.Primitives.of_state([f], [1.0], sigma)
        vals = prim.values(r1, r2, r12)
        if terms is None:
            cols.append(vals[:, 0] + sigma * vals[:, 1])
        else:
            cols.append(sso.Primitives.combine(vals, *prim.weights(terms), r1, r2, r12))
    return np.array(cols).T


def test_exact_matrices_against_quadrature():
    """<Phi_m|p1.p2|Phi_n> and <Phi_m|T|Phi_n> from the exact kernels against the quadrature of
    Phi_m . (operator Phi_n) with the operator of generic_reduced: two derivations that share only n."""
    basis = _functions()
    terms = r23.basis_function_terms()
    r1, r2, r12, w = sso.quadrature_rule("log", 8)
    wn = w * sso.n_squared(r1, r2, r12)
    for sigma in (1, -1):
        S, T, V, W, M = r23.build_components_pe_mp(basis, sigma)
        phi = _basis_values(basis, sigma, None, r1, r2, r12)
        for key, exact in (("m", M), ("k", T)):
            op = _basis_values(basis, sigma, terms[key], r1, r2, r12)
            quad = (phi * wn[:, None]).T @ op / (2 * np.pi**2)
            ex = np.array([[float(exact[i, j].p) / float(exact[i, j].q) for j in range(len(basis))] for i in range(len(basis))])
            scale = np.abs(ex).max()
            assert np.abs(quad - ex).max() < 2e-7 * scale, (sigma, key, np.abs(quad - ex).max() / scale)


@pytest.fixture(scope="module")
def perturbed():
    """The state of H + t T + kappa p1.p2 at t = 0.03, kappa = 0.05 in a small S basis."""
    ws = r23.Workspace.__new__(r23.Workspace)
    ws.basis_s, ws.comp, P2 = r23.re5.matrices(4)
    p1p2 = P2 / 2 - ws.comp.T
    t, kappa = 0.03, 0.05
    pert = flint.fmpq(3, 100) * ws.comp.T + flint.fmpq(5, 100) * p1p2
    state = r23.re5.solve_at(ws.basis_s, ws.comp, pert, 1, r23.SLOPES["t"] * 3 / 100 + r23.SLOPES["k"] * 5 / 100)
    return state, t, kappa


def test_g_is_the_hamiltonian_on_U(perturbed):
    """<Phi_n|g> = <(H(t, kappa) - E) Phi_n|U>: on the left the operators act on the singular U (the
    terms of this run), on the right on the regular basis function."""
    state, t, kappa = perturbed
    energy = float(state.energy.mid())
    psi = r23.state_primitives(state)
    r1, r2, r12, w = sso.quadrature_rule("log", 8)
    wn = w * sso.n_squared(r1, r2, r12)
    vals = psi.values(r1, r2, r12)
    bt = r23.basis_function_terms()
    basis = _functions()[:5]
    for name in r23.NAMES:
        sigma = sso.OPERATORS[name]["sigma"]
        terms = r23.scalar_terms(name)
        weights = {k: psi.weights(v) for k, v in terms.items()}
        fn = r23.functions_at(psi, vals, weights, energy, name, t, kappa, r1, r2, r12)
        phi = _basis_values(basis, sigma, None, r1, r2, r12)
        hphi = (_basis_values(basis, sigma, bt["g"], r1, r2, r12) + t * _basis_values(basis, sigma, bt["k"], r1, r2, r12)
                + kappa * _basis_values(basis, sigma, bt["m"], r1, r2, r12) - energy * phi)
        left = phi.T @ (wn * fn["g"])
        right = hphi.T @ (wn * fn["u"])
        scale = np.abs(left).max()
        assert np.abs(left - right).max() < 5e-6 * scale, (name, np.abs(left - right).max() / scale)
        # the cross sum's g_d at t = kappa = 0 is tested the same way in the unperturbed state below


def test_g_d_is_the_hamiltonian_on_U_d():
    state = solve_state("2^3S", 4)
    energy = float(state.energy.mid())
    psi = r23.state_primitives(state)
    r1, r2, r12, w = sso.quadrature_rule("log", 8)
    wn = w * sso.n_squared(r1, r2, r12)
    vals = psi.values(r1, r2, r12)
    bt = r23.basis_function_terms()
    basis = _functions()[:5]
    for name in r23.NAMES:
        sigma = sso.OPERATORS[name]["sigma"]
        weights = {k: psi.weights(v) for k, v in r23.scalar_terms(name).items()}
        fn = r23.functions_at(psi, vals, weights, energy, name, 0.0, 0.0, r1, r2, r12, delta=True)
        phi = _basis_values(basis, sigma, None, r1, r2, r12)
        hphi = _basis_values(basis, sigma, bt["g"], r1, r2, r12) - energy * phi
        left = phi.T @ (wn * fn["gd"])
        right = hphi.T @ (wn * fn["ud"])
        scale = np.abs(left).max()
        assert np.abs(left - right).max() < 5e-6 * scale, (name, np.abs(left - right).max() / scale)


def _ratio(state, name, t, kappa, points, factors=None, keys=("F", "g")):
    psi = r23.state_primitives(state)
    energy = float(state.energy.mid())
    r1, r2, r12 = (np.array(v, float) for v in zip(*points))
    vals = psi.values(r1, r2, r12)
    weights = {k: psi.weights(v) for k, v in r23.scalar_terms(name).items()}
    fn = r23.functions_at(psi, vals, weights, energy, name, t, kappa, r1, r2, r12, factors=factors, delta=True)
    return np.abs(fn[keys[0]] - fn[keys[1]]) / np.abs(fn[keys[0]])


def _near_nucleus(eps):
    out = []
    for r2, cos in ((1.3, 0.3), (0.7, -0.5), (2.1, 0.8)):
        out.append((eps, r2, float(np.sqrt(eps**2 + r2**2 - 2 * eps * r2 * cos))))
    return out


def _near_coalescence(eps):
    return [(r1, r1 + c * eps, eps) for r1, c in ((1.1, 0.3), (0.6, -0.5), (2.0, 0.7))]


def test_cancellation_decides_the_factors_of_U(perturbed):
    """With U_nuc/(1 + t) the 1/r1^3 term of the scalar of f - g cancels at a nucleus; with
    1/(1 + t - kappa) it does not. With U_ee/(1 + t - kappa) the 1/r^3 term cancels where the electrons
    meet (E_B); with 1/(1 + t) it does not."""
    state, t, kappa = perturbed
    right = r23.part_factors(t, kappa)
    for name in r23.NAMES:
        a, b = _ratio(state, name, t, kappa, _near_nucleus(1e-3)), _ratio(state, name, t, kappa, _near_nucleus(1e-4))
        assert np.all(b < 0.2 * a) and np.all(b < 2e-3), (name, a, b)
        wrong = dict(right, nuc=1.0 / (1.0 + t - kappa))
        c = _ratio(state, name, t, kappa, _near_nucleus(1e-4), factors=wrong)
        expected = abs(1 - (1 + t) / (1 + t - kappa))
        assert np.all(c > 0.5 * expected) and np.all(c < 2 * expected), (name, c, expected)
    a, b = _ratio(state, "B", t, kappa, _near_coalescence(1e-3)), _ratio(state, "B", t, kappa, _near_coalescence(1e-4))
    assert np.all(b < 0.2 * a) and np.all(b < 2e-3), (a, b)
    wrong = dict(right, ee=1.0 / (1.0 + t))
    c = _ratio(state, "B", t, kappa, _near_coalescence(1e-4), factors=wrong)
    expected = abs(1 - (1 + t - kappa) / (1 + t))
    assert np.all(c > 0.5 * expected) and np.all(c < 2 * expected), (c, expected)


def test_cancellation_of_the_cross_function():
    """The scalar of f_d - g_d has no 1/r1^3 term at a nucleus: |F_d - g_d|/|F_d| falls with r1."""
    state = solve_state("2^3S", 4)
    for name in r23.NAMES:
        a = _ratio(state, name, 0.0, 0.0, _near_nucleus(1e-3), keys=("Fd", "gd"))
        b = _ratio(state, name, 0.0, 0.0, _near_nucleus(1e-4), keys=("Fd", "gd"))
        assert np.all(b < 0.2 * a) and np.all(b < 2e-3), (name, a, b)
        # and at the other nucleus (electrons exchanged)
        swap = lambda pts: [(q, p, r) for p, q, r in pts]  # noqa: E731
        a = _ratio(state, name, 0.0, 0.0, swap(_near_nucleus(1e-3)), keys=("Fd", "gd"))
        b = _ratio(state, name, 0.0, 0.0, swap(_near_nucleus(1e-4)), keys=("Fd", "gd"))
        assert np.all(b < 0.2 * a) and np.all(b < 2e-3), (name, a, b)


def test_one_tiny_row_from_start_to_end():
    """Omega_S = 4, Omega_P = 2, order 6: at kappa = 0 the production code returns run 6's transformed
    sum for the same state and bases; the four forms of the cross sum are near each other."""
    ws = r23.Workspace(4, (2,), log=lambda text: None)
    k0 = ws.point("k0", n=6, noise=1)
    state = solve_state("2^3S", 4)
    old = sso.second_order(state, 2, n=6, log=lambda *a: None)
    for name in r23.NAMES:
        row = k0["rows"][name]["by_omega_P"]["2"]
        assert abs(float(row["transformed"]) - float(old[name]["transformed"])) < 2e-11
        assert abs(float(row["plain"]) - float(old[name]["plain"])) < 2e-11
        gud, ugd = float(k0["rows"][name]["gud"]), float(k0["rows"][name]["ugd"])
        assert abs(gud - ugd) < 1e-5 * abs(gud)          # a quadrature error at order 6
        x = float(row["cross_transformed"])
        for key in ("cross_half_left", "cross_half_right"):
            assert abs(float(row[key]) - x) < 0.05 * abs(x), (name, key, row[key], x)
        assert len(row["noise_second_order"]) == 1
