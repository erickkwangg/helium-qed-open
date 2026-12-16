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


@pytest.mark.slow                                     # the fixture takes 10 to 15 s (exact integrals in SymPy)
def test_hydrogen_checks_vanish(hydrogen):
    for key, value in hydrogen["checks"].items():
        assert value == 0, key


@pytest.mark.slow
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


def test_recoil_operators_against_direct_cartesian_differentiation():
    """The operators that D_d needs (mix, cross1, cross2, v11, v12, v22, v21), reduced to r1, r2, r12
    by the chain rule, against direct differentiation of an explicit function of the six Cartesian
    coordinates, at one rational point, to 25 digits."""
    sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
    ops = ri.recoil_operators_on_primitive()
    import spin_second_order as sso
    from pstate import _r1, _r2, _r12

    X1 = sp.symbols("x1 y1 z1", real=True)
    X2 = sp.symbols("x2 y2 z2", real=True)
    r1 = sp.sqrt(sum(c**2 for c in X1))
    r2 = sp.sqrt(sum(c**2 for c in X2))
    r12 = sp.sqrt(sum((a - b) ** 2 for a, b in zip(X1, X2)))
    par = {sso._A: 1, sso._B: 2, sso._C: 1, sso._AL: sp.Rational(13, 10), sso._BE: sp.Rational(7, 10)}
    phi = r1 * r2**2 * r12 * sp.exp(-par[sso._AL] * r1 - par[sso._BE] * r2)

    def vij(X, rr, i, j):
        return ((1 if i == j else 0) + X[i] * X[j] / rr**2) / (2 * rr)

    def vab(a, b):
        Xa, ra = (X1, r1) if a == 1 else (X2, r2)
        Xb = X1 if b == 1 else X2
        return sum(sp.diff(vij(Xa, ra, i, j) * sp.diff(phi, Xb[j]), Xa[i]) for i in range(3) for j in range(3))

    direct = {"mix": sum(sp.diff(phi, a, b) for a, b in zip(X1, X2)),
              "cross1": sum(a * sp.diff(phi, b) for a, b in zip(X1, X2)) / r1**3,
              "cross2": sum(b * sp.diff(phi, a) for a, b in zip(X1, X2)) / r2**3,
              "v11": vab(1, 1), "v12": vab(1, 2), "v22": vab(2, 2), "v21": vab(2, 1)}
    assert set(direct) == set(ops)
    pt = dict(zip(X1 + X2, [sp.Rational(3, 10), sp.Rational(-2, 5), sp.Rational(1, 2),
                            sp.Rational(-7, 10), sp.Rational(1, 5), sp.Rational(9, 10)]))
    rr = {_r1: r1.subs(pt), _r2: r2.subs(pt), _r12: r12.subs(pt)}
    for name, expr in direct.items():
        a = sp.N((expr / phi).subs(pt), 30)
        b = sp.N(ops[name].subs(par).subs(rr), 30)
        assert abs(a - b) < sp.Float("1e-25") * abs(a), name


def test_stored_trial_shows_sign_and_size_only():
    """Plain sums for helium 2^3S (a trial, not a value): the cross sum 2 <Y G' D_R> lies near the
    ion's exact -Z^6/4 = -16, and the plain E'_A rows are those run 5 saw (-14.807, -15.541, -15.944)."""
    import json

    rows = {r["omega"]: r for r in json.loads((ROOT / "helium" / "w2" / "recoil_e6_i_trial.json").read_text())["rows"]}
    for omega, plain in ((4, -14.807), (6, -15.541), (8, -15.944)):
        assert abs(rows[omega]["E_A_prime_plain"] - plain) < 2e-3
        assert abs(rows[omega]["X_Y_plain"] + 16) < 0.2
        assert abs(rows[omega]["mean_D_R"] + 2.1645) < 2e-4            # <H'_A> = E^(4) of run 2


def _check_singular_points(out, radius, bounded=5.0):
    nucleus = [r for r in out["nucleus"] if r["r1"] == radius]
    assert len(nucleus) == 3
    for r in nucleus:
        # D_d psi: its only 1/r1^2 term is (3Z/4) r1 . grad_2 psi / r1^3
        assert abs(r["r1 (D_d - lead)/psi"]) < bounded
        # Y psi: bounded only after the pair of the bracket is taken off as well
        assert abs(r["r1 (Y - lead - pair)/psi"]) < bounded
    meet = [r for r in out["coalescence"] if r["r12"] == radius]
    assert len(meet) == 2
    for r in meet:
        assert abs(r["r12^3 D_R/psi"] + 0.5) < 0.05                      # run 8: -1/2 in a triplet state
        assert abs(r["r12^3 D_d/psi"]) < 5 * radius**2                   # D_d psi: a 1/r12 term at most
        assert abs(r["r12^3 Y/psi"] + 3 * r["r12^3 D_R/psi"]) < 5 * radius   # Y psi: -3 times that of D_R psi, in the limit


def test_stored_singular_points_of_Y_and_D_delta():
    """Measured at points for helium 2^3S at Omega = 6 (estimates): at a nucleus D_d psi goes as
    (3Z/4) r1 . grad_2 psi / r1^3 with a remainder of order 1/r1; Y psi does not (its remainder grows
    like 1/r1^2, with opposite signs on the two sides of the nucleus) until the pair that the bracket
    brings is taken off too. Where the electrons meet, Y psi has -3 times the 1/r12^3 term of D_R psi."""
    import json

    out = json.loads((ROOT / "helium" / "w2" / "recoil_e6_i_singular.json").read_text())
    assert out["omega"] == 6
    for radius in (1e-2, 1e-3, 1e-4):
        _check_singular_points(out, radius)
    rows = {(r["cos"], r["r1"]): r for r in out["nucleus"]}
    for c in (1.0, -1.0):
        far, near = rows[(c, 1e-3)], rows[(c, 1e-4)]
        assert abs(near["r1 (Y - lead)/psi"]) > 400 and abs(near["r1 (Y - lead)/psi"] / far["r1 (Y - lead)/psi"]) > 8
        ratio = near["r1^2 Y/psi"] / near["r1^2 (3Z/4) cross1/psi"]
        assert 0.45 < ratio < 0.6                                        # about half, not one
        assert abs(near["r1^2 D_d/psi"] - near["r1^2 (3Z/4) cross1/psi"]) < 1e-3
    assert rows[(1.0, 1e-4)]["r1 (Y - lead)/psi"] < 0 < rows[(-1.0, 1e-4)]["r1 (Y - lead)/psi"]
    assert abs(rows[(0.0, 1e-4)]["r1^2 Y/psi"]) < 1e-3                   # no S-wave 1/r1^2 term to this level


def test_singular_points_from_start_to_end_in_a_small_basis():
    out = ri.singular_points(4, radii=(1e-3,))
    _check_singular_points(out, 1e-3, bounded=10.0)


@pytest.fixture(scope="module")
def leading():
    return ri.nuclear_leading_terms()


def test_leading_terms_at_a_nucleus_for_an_unspecified_function(leading):
    """The coefficients of 1/r1^2 (exact). c00 = s, c10 = ds/dr1, c01 = ds/dr12 on the line r1 = 0;
    c00_d1 = the derivative of s along that line; c = cos(r1, r2). `cusp` vanishes for a state with
    the right cusp at the nucleus."""
    Z = ri._Z
    c, c00, c01, c10, c00_d1 = sp.symbols("c c00 c01 c10 c00_d1")
    cusp = c10 + Z * c00
    assert sp.expand(leading["D_R"][-2] - (-Z**2 * c00 / 4 - Z * cusp / 4 + Z * c * c01 / 4)) == 0
    assert sp.expand(leading["D_d"][-2] - 3 * Z * c * c00_d1 / 4) == 0          # no S-wave term, for any s
    assert sp.expand(leading["Y"][-2] - (Z * cusp / 2 + Z * c * (3 * c00_d1 / 4 - c01 / 2))) == 0


@pytest.mark.slow
def test_leading_terms_do_not_depend_on_where_the_local_form_is_cut(leading):
    higher = ri.nuclear_leading_terms(order=3)
    for name, terms in leading.items():
        for power, value in terms.items():
            assert sp.expand(value - higher[name][power]) == 0, (name, power)


def test_derived_leading_terms_tie_the_measured_columns_together():
    """By the derived coefficients, the two sides of the nucleus (c = +1, -1) differ in D_R psi by
    (Z/2) c01 and in Y psi by twice [lead - (Z/2) c01]. So D_R's measured difference predicts Y's."""
    import json

    out = json.loads((ROOT / "helium" / "w2" / "recoil_e6_i_singular.json").read_text())
    rows = {r["cos"]: r for r in out["nucleus"] if r["r1"] == 1e-4}
    half_z_c01 = rows[1.0]["r1^2 D_R/psi"] - rows[-1.0]["r1^2 D_R/psi"]          # (Z/2) c01 / psi
    lead = (rows[1.0]["r1^2 (3Z/4) cross1/psi"] - rows[-1.0]["r1^2 (3Z/4) cross1/psi"]) / 2
    measured = (rows[1.0]["r1^2 Y/psi"] - rows[-1.0]["r1^2 Y/psi"]) / 2
    assert abs(measured - (lead - half_z_c01)) < 1e-4
    assert abs(half_z_c01 - 0.0448) < 5e-4 and abs(measured - 0.0474) < 5e-4


def test_stored_report_is_the_current_one():
    stored = (ROOT / "helium" / "w2" / "recoil_e6_i_checks.txt").read_text()
    assert "E_i = 0 = 0 Z^6" in stored
    assert "E_A_prime = -Z**6/4" in stored
    assert "label 62, middle terms: non-zero coefficients of the difference {}" in stored
    assert "order 4: 0; order 6: 0" in stored
