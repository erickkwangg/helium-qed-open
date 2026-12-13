"""Tests for check C4a (helium/checks/c4a/c4a_definitions.py): definitions of the regularized
operators of PYP21 Table 4, re-derived from the d-dimensional expressions."""
import importlib.util
import os

import pytest
import sympy as sp

HERE = os.path.dirname(__file__)
PATH = os.path.join(HERE, "..", "helium", "checks", "c4a", "c4a_definitions.py")
spec = importlib.util.spec_from_file_location("c4a_definitions", PATH)
c4a = importlib.util.module_from_spec(spec)
spec.loader.exec_module(c4a)
R = sp.Rational
L4 = sp.log(4 * sp.pi) - sp.EulerGamma          # ln(4 pi) - gamma


def test_d1_master_formula_transforms():
    rows = c4a.d1_transforms()
    assert len(rows) == 15
    assert all(ok for _, ok, _ in rows), [label for label, ok, _ in rows if not ok]


def test_point_check_is_sensitive():
    x, y, z = c4a.X
    rr = c4a.rr
    assert c4a.zero_at_points(x / rr ** 3 - x / rr ** 3)
    assert not c4a.zero_at_points(x / rr ** 3 * (1 - sp.EulerGamma - sp.log(rr)) - x / rr ** 3 * (1 - sp.log(rr)))


def test_tensor_has_no_delta_with_spherical_cutoff():
    ang, gauss = c4a.tensor_delta_term()
    assert all(v == 0 for row in ang for v in row)
    assert all(sp.simplify(gauss[i][j] + (4 * sp.pi / 3 if i == j else 0)) == 0 for i in range(3) for j in range(3))


def test_d2_regularized_fourier_transforms():
    res = c4a.d2_regularized()
    assert set(res) == {"(1/r^3)_eps", "(1/r^4)_eps", "(ln r/r^4)_eps", "(1/r^5)_eps"}
    assert all(ok for _, _, ok in res.values())


def test_d2_wrong_counterterm_is_caught():
    # (1/r^5)_eps without the gamma in its grad^2 delta counterterm: the transform changes
    F = sp.expand(sp.expand_log(c4a.cutoff_ft(5, 0) - 2 * sp.pi / c4a.ve ** 2
                                + R(2, 3) * sp.pi * sp.log(c4a.ve) * (-c4a.q ** 2), force=True))
    printed = sp.pi * (-R(11, 9) + R(2, 3) * sp.log(c4a.q)) * c4a.q ** 2
    assert sp.simplify(F - printed - R(2, 3) * sp.pi * sp.EulerGamma * c4a.q ** 2) == 0


def test_appendix_e_definitions():
    res = c4a.appendix_e_finite()
    assert all(fin_e for fin_e, _, _ in res.values())
    assert res["1/r^3"][1] is True                 # PYP20's (1/r^3)_eps = appendix E's 1/r^3
    assert res["1/r^4"][1] is False                # PYP20's counterterms need f'(0) = 0
    assert res["ln r/r^4"][1] is False


def test_triplet_forms():
    assert c4a.sphere_average_quadratic() == 0
    assert all(c4a.triplet_forms().values())


def test_d4_electron_nucleus_relations():
    assert c4a.check_cusp() == 0
    P3, C3 = c4a.d_minus_cutoff(3)
    P4, C4 = c4a.d_minus_cutoff(4)
    assert P3 == 1 and P4 == -2                    # C1's hidden poles
    assert sp.simplify(C3 - (2 + 2 * L4)) == 0
    assert sp.simplify(C4 - (8 - 4 * L4)) == 0
    assert c4a.loop_factor_constant(P3, C3, 2) == 2          # YPP18 line 759
    assert sp.simplify(c4a.loop_factor_constant(P3, C3, 1) - (2 + L4)) == 0
    assert c4a.loop_factor_constant(P4, C4, 2) == 8


def test_d4_identity_constant_and_gamma_sensitivity():
    P3, P4, K = c4a.identity_3d_constant()
    assert (P3, P4, K) == (1, -2, -12)             # PYP21r line 2697
    assert sp.simplify(c4a.gamma_sensitivity_of_identity() - 8 * sp.EulerGamma) == 0


def test_d5_q51_cusp_gradient():
    lim0, at3 = c4a.q51_cusp_gradient()
    assert lim0 == 0
    assert sp.simplify(at3 - c4a.Z ** 2) == 0


def test_d6_bookkeeping():
    rows = c4a.d6_bookkeeping()
    assert len(rows) == 8
    assert all(ok for *_, ok in rows)


@pytest.mark.skipif(not os.environ.get("C4A_SOURCES"), reason="needs the arXiv LaTeX sources (C4A_SOURCES=DIR)")
def test_provenance():
    found, total, missing = c4a.check_provenance(os.environ["C4A_SOURCES"])
    assert not missing and found == total
