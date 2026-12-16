"""Task R3 (W2), run 19: the operators and the split of E_i (helium/w2/recoil_e6_i.py). Every test
has a known answer; no published number of E_i is used. The matrix model is double precision,
the rest exact (SymPy)."""
import pathlib
import sys

import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w2"))
import recoil_e6_i as ri  # noqa: E402


@pytest.mark.parametrize("seed, level", [(20261216, 1), (7, 0), (11, 2)])
def test_matrix_model_confirms_the_split_of_Ei(seed, level):
    """d/dx (H_R^M phi_M) = D_R dphi + D_d phi, and the three printed terms add up to dF/dx when
    H_R is read as the expression D_R in the second term; not when it is read as the operator."""
    out = ri.matrix_model(seed=seed, level=level)
    assert out["a0"] < 1e-12
    assert out["dphi"] < 1e-8
    assert out["da"] < 1e-8
    assert out["dF"] < 1e-8
    assert out["dF_operator_reading"] > 1e-3


def test_commutators_give_the_printed_terms_of_labels_61_and_62():
    d61, d62 = ri.commutator_forms()
    assert d61 == {}                 # -(Z/4) sum_a r_a.grad_a/r_a^3
    assert d62 == {}                 # +(3Z/4)(r1.grad2/r1^3 + r2.grad1/r2^3)


def test_delta_functions_cancel_in_label_62():
    parts = ri.delta_coefficients()
    Z = ri._Z
    assert parts["-[P^2/2, V]/2"] == Z
    assert parts["-[P^2/2, Q]"] == Z / 2
    assert parts["-[T, dQ]"] == -3 * Z / 2
    assert parts["sum"] == 0


def test_bracket_of_the_stretching_law():
    parts, D_R, bracket = ri.stretch_generator()
    E, V, rad, oo, l12 = sp.symbols("E V rad oo lap1lap2")
    assert sp.expand(bracket - (E**2 / 2 - V**2 / 2 - ri._Z * rad / 2 - 2 * oo + sp.Rational(3, 4) * l12)) == 0
    # the same thing as D' - D_R with D' = sum_k k D_k
    assert sp.expand(sum(k * p for k, p in parts.items()) - D_R - bracket) == 0


@pytest.fixture(scope="module")
def hydrogen():
    return ri.hydrogen_1s()


def test_hydrogen_checks_vanish(hydrogen):
    for key, value in hydrogen["checks"].items():
        assert value == 0, key


def test_hydrogen_closed_forms(hydrogen):
    Z = hydrogen["Z"]
    r = sp.Symbol("r", positive=True)
    assert sp.simplify(hydrogen["E_A_prime"] + Z**6 / 4) == 0
    assert sp.simplify(hydrogen["dN_dx"] - Z**6 / 4) == 0
    assert sp.simplify(hydrogen["X3"] + Z**6 / 4) == 0
    assert sp.simplify(hydrogen["X_Y"] + Z**6 / 4) == 0
    assert hydrogen["E_i"] == 0
    assert sp.simplify(hydrogen["dE"] - Z**2 / 2) == 0
    # D_d phi has no 1/r^2 term for a 1s state; D_R phi has -Z^2/(4 r^2)
    assert sp.simplify(hydrogen["D_d"] - (Z**4 / 2 - Z**3 / (2 * r))) == 0
    assert sp.simplify(hydrogen["D_R"] - (-Z**4 / 8 + Z**3 / (2 * r) - Z**2 / (4 * r**2))) == 0
    assert sp.simplify(hydrogen["Y"] - (3 * Z**4 / 8 - Z**3 / (2 * r))) == 0


def test_two_body_formula_has_no_recoil_term_for_1s_at_orders_4_and_6():
    assert ri.two_body_formula_1s(4) == 0
    assert ri.two_body_formula_1s(6) == 0
    assert ri.two_body_formula_1s(2) == sp.Rational(1, 2)      # the reduced mass in the Bohr energy: -(-1/2)


def test_stored_report_is_the_current_one():
    stored = (ROOT / "helium" / "w2" / "recoil_e6_i_checks.txt").read_text()
    assert "E_i = 0 = 0 Z^6" in stored
    assert "E_A_prime = -Z**6/4" in stored
    assert "label 62, middle terms: non-zero coefficients of the difference {}" in stored
    assert "order 4: 0; order 6: 0" in stored
