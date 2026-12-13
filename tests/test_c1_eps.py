"""Tests for check C1, part 2 (helium/checks/c1/c1_eps.py): poles hidden in d-dimensional operators,
the second-order prefactor and the vacuum-polarization poles."""
import importlib.util
import os

import pytest
import sympy as sp

HERE = os.path.dirname(__file__)
PATH = os.path.join(HERE, "..", "helium", "checks", "c1", "c1_eps.py")
spec = importlib.util.spec_from_file_location("c1_eps", PATH)
c1e = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c1e)
R = sp.Rational


def test_I_eps_pole_and_logs():
    target = c1e.lnLambda_eps_target()
    for flag in (True, False):
        assert c1e.I_eps_expansion(divide_loop_factor=flag) == target
    (ca, cl), printed, rest = c1e.second_order_prefactor_logs()
    assert (ca, cl) == printed
    assert rest == 0


def test_coulomb_and_cusp_in_d_dimensions():
    d, c_d, c3 = c1e.coulomb_d()
    assert c3 == 1
    _, a, a3 = c1e.cusp_d()
    assert sp.simplify(a3 + c1e.Z) == 0                       # Kato: psi'(0) = -Z psi(0)
    assert sp.simplify(a + c1e.Z * c_d / (4 - d)) == 0


def test_hidden_poles():
    p3, e3 = c1e.hidden_pole(power_of_coulomb=3)
    p4, e4 = c1e.hidden_pole(grad_squared=True)
    assert p3 == 1 and p4 == -2
    assert p3 == c1e.c1.ZETA                                  # the value part 1 took from YPP18 line 759
    for n in (1, 2):
        assert c1e.hidden_pole(power_of_coulomb=n)[0] == 0
    for exps in c1e.pole_free_terms().values():
        assert all(e != 0 for e in exps)
    lhs, rhs, eY = c1e.identity_poles()
    assert lhs == rhs == -2 and eY != 0


def test_pole_needs_the_d_dimensional_potential():
    """With a plain 1/r^3 in d dimensions (no r^(2-d) potential) the pole would be -2, not +1:
    so +1 (YPP18 line 759) singles out the d-dimensional Coulomb potential."""
    eps = c1e.eps
    d = 3 - 2 * eps
    omega = 2 * sp.pi ** (d / 2) / sp.gamma(d / 2)
    e = d - 3
    res = sp.limit(eps * omega * c1e.Rcut ** e / e, eps, 0) / sp.pi
    assert res == -2


def test_second_order_coefficient_and_double_poles():
    c4, c3 = c1e.second_order_Z2r14_coefficient()
    assert c4 == R(-1, 4) and c3 == 0
    coefs, dbl = c1e.se_double_poles()
    assert coefs[0] == -coefs[2] != 0 and coefs[1] == 0
    assert dbl == 0


def test_vacuum_polarization_poles():
    parts, s = c1e.vp_poles()
    assert s == 0 and parts["E_H2 (2175)"] == R(1, 15)
    printed, derived = c1e.vp_pole_is_hidden_pole()
    assert printed == derived == R(1, 2)
    gen, printed_ln, ratio = c1e.vp_ln_alpha_partner()
    assert gen == printed_ln == -2 and ratio == -4


@pytest.mark.skipif(not os.path.isdir(os.environ.get("C1_SOURCES", "/nonexistent")),
                    reason="arXiv LaTeX sources not on disk (set C1_SOURCES)")
def test_provenance_and_inventory():
    src = os.environ["C1_SOURCES"]
    found, total, missing = c1e.check_provenance(src)
    assert found == total and not missing
    assert c1e.vp_no_eps_outside(src) == [2122, 2175]
    inv = c1e.inventory(src, "PYP21r", 353, 2340)
    assert sum(len(v) for v in inv.values()) == 63
