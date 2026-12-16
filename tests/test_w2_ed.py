"""Task R3 (W2), run 7: tests of the D^e-state matrices and of the E_D code (helium/w2/de_states.py,
ed_second_order.py, ed_23S.py). The SymPy derivations take about 20 s each, so the file is slow."""

import json
import math
import pathlib
import sys
from decimal import Decimal

import flint
import numpy as np
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))

import de_states as de  # noqa: E402
import ed_23S  # noqa: E402
import ed_second_order as ed  # noqa: E402
import pe_states as pe  # noqa: E402
import spin_second_order as sso  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from pstate import _r1, _r2, _r12  # noqa: E402
from solver import Primitive  # noqa: E402

Z = 2


def _prim(a, b, c, alpha, beta):
    return Primitive(a, b, c, to_fmpq(alpha), to_fmpq(beta))


def test_1s3d_state_without_repulsion_is_exact():
    """T(r1, r1) exp(-(Z/3) r1 - Z r2) - (1 <-> 2) is the 1s3d 3D^e state: energy -Z^2/2 - Z^2/18."""
    S, T, V, W = de.build_components_de([("11", _prim(0, 0, 0, "2/3", 2))])
    assert (T[0, 0] - Z * V[0, 0]) / S[0, 0] == flint.fmpq(-5 * Z * Z, 9)


def test_2p3p_state_without_repulsion_is_exact():
    """T(r1, r2) [exp(-Z r1/2) (1 - Z r2/6) exp(-Z r2/3) - (1 <-> 2)] is the 2p3p 3D^e state:
    energy -Z^2/8 - Z^2/18, an exact eigenvector of the two-function problem."""
    basis = [("12", _prim(0, 0, 0, 1, "2/3")), ("12", _prim(0, 1, 0, 1, "2/3"))]
    S, T, V, W = de.build_components_de(basis)
    H = T - Z * V
    x = flint.fmpq_mat([[1], [flint.fmpq(-Z, 6)]])
    energy = (x.transpose() * H * x)[0, 0] / (x.transpose() * S * x)[0, 0]
    assert energy == flint.fmpq(-13 * Z * Z, 72)
    residual = H * x - energy * (S * x)
    assert residual[0, 0] == 0 and residual[1, 0] == 0


def test_sd_and_pp_functions_are_orthogonal_without_r12():
    """Without powers of r12 the kinds '11' (s d) and '12' (p p) do not mix in S, T and V; the
    repulsion couples them."""
    S, T, V, W = de.build_components_de([("11", _prim(1, 0, 0, 1, 2)), ("12", _prim(0, 1, 0, 1, "2/3"))])
    assert S[0, 1] == 0 and T[0, 1] == 0 and V[0, 1] == 0
    assert W[0, 1] != 0


def test_basis_sizes():
    assert [len(de.de_basis(k)) for k in (2, 4, 6, 8)] == [43, 153, 370, 730]


def test_adapted_tensors_and_their_contractions():
    """T_11, T_22, T_12 in the tensors rr, r1, 11, and the contractions written in x = r . r1."""
    for kind, coefficients in ed.TO_ADAPTED.items():
        combination = sum((c * de.tensor(k) for c, k in zip(coefficients, ed.ADAPTED)), sp.zeros(3, 3))
        assert sp.expand(de.tensor(kind) - combination) == sp.zeros(3, 3)
    back = ed.gram_in_x().subs(ed._X, (_r1**2 - _r2**2 + _r12**2) / 2)
    assert sp.expand(back - ed.gram()) == sp.zeros(3, 3)
    assert sp.expand(ed.gram_in_x()[0, 0] - sp.Rational(2, 3) * _r12**4) == 0       # T(r, r):T(r, r) = (2/3) r^4


def test_operator_of_p06_is_one_tensor():
    """Q_D^ij = (delta^ij/r^3 - 3 r^i r^j/r^5)/2 = -(3/2) T^ij(r, r)/r^5."""
    v1, v2, _ = pe._vectors()
    rel = v1 - v2
    q_d = (sp.eye(3) / _r12**3 - 3 * rel * rel.T / _r12**5) / 2
    assert ed.components(q_d) == [-sp.Rational(3, 2) / _r12**5, 0, 0]
    assert ed.scalar_terms()["F"][0] == ((-sp.Rational(3, 2), 0, 0, -5, 0),)
    assert ed.WEIGHT == sp.Rational(1, 3)


def _terms_of_hamiltonian_on(kind):
    u = [sp.Integer(c) for c in ed.TO_ADAPTED[kind]]
    return [tuple(ed._pad(t) for t in de.laurent_terms(v, extra=(ed._Q,))) for v in ed.hamiltonian_on(u)]


def test_tensor_kinetic_energy_against_the_exact_matrices():
    """<Phi_m|H|Phi_n> two ways: the exact matrices of de_states.py (gradient form, rational
    integrals) and a quadrature of Phi_m : (H Phi_n) with the Laplacian of a tensor function
    derived in ed_second_order.generic_kinetic. The difference is quadrature error: at most 1.6e-6
    (relative) at order 6 and 1.7e-8 at order 8 for these sixteen elements (run 7)."""
    basis = [("11", _prim(0, 1, 1, "13/10", "9/10")), ("12", _prim(1, 0, 2, "11/10", "7/5")),
             ("11", _prim(1, 1, 0, "6/5", "6/5")), ("12", _prim(0, 2, 1, "3/2", "1"))]
    sigma = -1
    S, T, V, W = de.build_components_de(basis, sigma)
    H = T - Z * V + W
    r1, r2, r12, w = sso.quadrature_rule("log", 8)
    gv = ed.gram_values(r1, r2, r12)
    terms = {kind: _terms_of_hamiltonian_on(kind) for kind in de.KINDS}

    def params(f, swap):
        return (f.b, f.a, f.c, float(f.beta), float(f.alpha)) if swap else (f.a, f.b, f.c, float(f.alpha), float(f.beta))

    def h_phi(kind, f):
        """Components (rr, r1, 11) of H Phi for Phi = T_kind phi_f + sigma T_swapped(kind) phi_f(swapped)."""
        total = [np.zeros(r1.size) for _ in range(3)]
        for swap, sign, k in ((False, 1.0, kind), (True, float(sigma), de.SWAPPED[kind])):
            prim = sso.Primitives([params(f, swap)], [sign])
            vals = prim.values(r1, r2, r12)
            for i in range(3):
                if terms[k][i]:
                    total[i] += sso.Primitives.combine(vals, *prim.weights(terms[k][i]), r1, r2, r12)
        return total

    def phi_lowered(kind, f):
        """Covariant components of Phi itself."""
        comps = [np.zeros(r1.size) for _ in range(3)]
        for swap, sign, k in ((False, 1.0, kind), (True, float(sigma), de.SWAPPED[kind])):
            value = sso.Primitives([params(f, swap)], [sign]).values(r1, r2, r12)[:, 0] * sign
            for i in range(3):
                comps[i] += ed.TO_ADAPTED[k][i] * value
        return ed.lower(gv, comps)

    for m, (kind_m, f) in enumerate(basis):
        low = phi_lowered(kind_m, f)
        for n, (kind_n, g) in enumerate(basis):
            h = h_phi(kind_n, g)
            numeric = float(np.sum(w * sum(low[i] * h[i] for i in range(3)))) / (2 * math.pi**2)
            exact = float(H[m, n].p) / float(H[m, n].q)
            assert abs(numeric - exact) < 5e-8 * max(1.0, abs(exact)), (m, n, numeric, exact)


def test_singular_terms_cancel():
    """Where the electrons meet, f ~ 1/r^2 and f - g ~ 1/r: the norm of f - g over the norm of f falls
    in proportion to r, for an antisymmetric function and along several directions."""
    basis = [_prim(0, 1, 1, "5/2", "4/5"), _prim(1, 0, 0, "5/2", "4/5"), _prim(0, 1, 0, 4, 4)]
    psi = sso.Primitives.of_state(basis, [1.0, -0.7, 0.4], -1)
    terms = ed.scalar_terms()
    weights = {key: [psi.weights(rows) if rows else None for rows in terms[key]] for key in ("F", "u", "g0")}
    energy = -2.175

    def ratio(R, t, eps):
        a1, a2, a12 = np.array([R + t * eps]), np.array([R - t * eps]), np.array([eps])
        vals = psi.values(a1, a2, a12)
        F, u, g0 = ([sso.Primitives.combine(vals, *wt, a1, a2, a12) if wt is not None else np.zeros(1) for wt in weights[key]]
                    for key in ("F", "u", "g0"))
        d = [F[k] - g0[k] + energy * u[k] for k in range(3)]
        gv = ed.gram_values(a1, a2, a12)

        def norm(h):
            return float(sum(h[i] * gv[i][j] * h[j] for i in range(3) for j in range(3))[0]) ** 0.5

        return norm(d) / norm(F)

    for R in (0.7, 1.9):
        for t in (0.45, 0.2, -0.3):
            coarse, fine = ratio(R, t, 1e-3), ratio(R, t, 1e-4)
            assert fine < 0.01 and 9 < coarse / fine < 11, (R, t, coarse, fine)


def test_g_is_the_hamiltonian_acting_on_u():
    """<Phi_n|g> = <(H - E) Phi_n|U> for basis functions of both kinds: the left side uses g as derived
    (the Hamiltonian acting on the singular U), the right side the Hamiltonian acting on the regular
    Phi_n. They agree only if g is right and no term is lost where the electrons meet. Quadrature
    error at order 8: up to 4e-7 relative (run 7)."""
    from states import solve_state
    state = solve_state("2^3S", 4)
    basis = [("11", _prim(0, 0, 0, "5/2", "4/5")), ("11", _prim(1, 0, 1, "4/5", "5/2")),
             ("12", _prim(0, 1, 0, "5/2", "4/5")), ("12", _prim(0, 1, 1, 4, 4)), ("11", _prim(0, 2, 0, 4, 4))]
    sigma = -1
    left = ed.integrals(state, basis, n=8, rule="log")["bg"]
    psi = sso.Primitives.of_state(state.basis, [float(v.mid()) for v in state.x], -1)
    energy = float(state.energy.mid())
    r1, r2, r12, w = sso.quadrature_rule("log", 8)
    vals = psi.values(r1, r2, r12)
    u = [sso.Primitives.combine(vals, *psi.weights(rows), r1, r2, r12) if rows else np.zeros(r1.size)
         for rows in ed.scalar_terms()["u"]]
    lowered_u = ed.lower(ed.gram_values(r1, r2, r12), u)
    terms = {kind: _terms_of_hamiltonian_on(kind) for kind in de.KINDS}
    for n, (kind, f) in enumerate(basis):
        total = [np.zeros(r1.size) for _ in range(3)]
        for swap, sign, k in ((False, 1.0, kind), (True, float(sigma), de.SWAPPED[kind])):
            row = (f.b, f.a, f.c, float(f.beta), float(f.alpha)) if swap else (f.a, f.b, f.c, float(f.alpha), float(f.beta))
            prim = sso.Primitives([row], [sign])
            pv = prim.values(r1, r2, r12)
            for i in range(3):
                if terms[k][i]:
                    total[i] += sso.Primitives.combine(pv, *prim.weights(terms[k][i]), r1, r2, r12)
                total[i] -= energy * ed.TO_ADAPTED[k][i] * sign * pv[:, 0]
        right = float(np.sum(w * sum(lowered_u[i] * total[i] for i in range(3)))) / (2 * math.pi**2)
        assert abs(left[n] - right) < 2e-6 * abs(right), (n, left[n], right)


def test_stored_terms_equal_a_fresh_derivation():
    stored = ed.scalar_terms()
    fresh = {key: [tuple(ed._pad(t) for t in rows) for rows in comps] for key, comps in ed.derive_terms().items()}
    assert set(stored) == set(fresh) == {"F", "u", "g0"}
    for key in fresh:
        for a, b in zip(stored[key], fresh[key]):
            assert len(a) == len(b)
            for (ca, *pa), (cb, *pb) in zip(a, b):
                assert list(pa) == list(pb) and sp.expand(ca - cb) == 0


def test_rule_on_the_stored_rows():
    """The committed rows give the committed value and u by the rule of ed_23S.py, and its checks hold."""
    data = json.loads((ROOT / "helium" / "w2" / "ed_23S.json").read_text())
    rows = data["rows"]
    assert ed_23S.checks(rows) == []
    value, u, parts = ed_23S.apply_rule(rows)
    assert (parts["omega_S"], parts["omega_D"], parts["n"]) == (12, 8, 10)
    assert f"{value:.12f}" == data["values"]["E_D"] and f"{u:.2e}" == data["u"]["E_D"]
    rebuilt = (2 * abs(parts["step_D"]) + 2 * abs(parts["step_S"]) + 2 * abs(parts["step_quadrature"])
               + parts["noise"] + parts["summation"])
    assert rebuilt == u and u > 0
    assert Decimal("-0.0040") < value < Decimal("-0.0037")
    assert (ROOT / "helium" / "w2" / "ed_23S.txt").read_text() == ed_23S.table(data)


def test_one_stored_row_is_reproduced():
    """Omega_S = 8, Omega_D = 4 at order 8, computed again (about a minute)."""
    from states import solve_state
    stored = [r for r in json.loads((ROOT / "helium" / "w2" / "ed_23S.json").read_text())["rows"]
              if (r["omega_S"], r["omega_D"], r["quadrature_n"], r["rule"]) == (8, 4, 8, "log")]
    assert len(stored) == 1
    row = ed.second_order(solve_state("2^3S", 8), 4, n=8, rule="log", log=lambda *_: None)
    for key in ("plain", "transformed", "smooth_second_order", "X_f", "X_g"):
        assert abs(float(row[key]) - float(stored[0][key])) < 2e-11, key
