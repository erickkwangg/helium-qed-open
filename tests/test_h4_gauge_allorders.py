"""Tests for task H4, item (iv), step 2 (helium/derivation/a7-nonradiative/x1/h4_gauge_allorders.py).

They check the operator identity U+ H_F U = H_C + H_null (Feynman gauge, minimal coupling, one
pair of gauge modes +k, -k and one transverse mode) on a generic test function: piece by piece for
two electrons (route A: kinetic momenta, free fields, V and A0) and on the whole H_F for one
electron (route B), with the series ending (ad_Chi^2(Pi) = 0, ad_Chi^3 = 0); that b = a_L - a_S is
a null mode and H_null is block-triangular in the (beta, delta) variables; that each control fails
(half the seagull, positive metric, omega != |k|, a single mode without its partner, which leaves
an e^2 one-body plus two-body term); the Coulomb term of the mode pair; and that the committed output is what the
script prints.
"""

import importlib.util
import pathlib

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


g = load("h4_gauge_allorders")


def test_route_a_one_row_two_electrons():
    # one kinetic momentum with the two-electron Chi (all six rows, the free fields and route B
    # are in the committed output, which test_committed_output reproduces)
    phys = g.Model()
    lhs, terms = g.bch(phys, g.kinetic_momentum(phys, 1, 2), order=2)
    target = -g.I * sp.diff(phys.F, g.R[1][2]) - g.e * phys.A_T(1, 2, phys.F)
    assert g.canon(lhs - target) == 0
    assert terms[2] == 0 and terms[3] == 0
    pot, a0 = g.check_commuting(phys)
    assert pot == 0 and all(x == 0 for x in a0)


def test_single_mode_leaves_an_e2_term():
    # without the partner -k, ad_Chi^2(Pi_a^z) = (c^2/kappa)(2 + 2 cos kappa(z1 - z2)) for both
    # electrons: a constant one-body part (b = a) plus a two-body part (b != a)
    single = g.Model(modes=(+1,))
    rows = g.check_kinetic_momenta(single)
    z1, z2 = g.R[0][2], g.R[1][2]
    expected = (g.c**2 / g.kap * (2 + 2 * sp.cos(g.kap * (z1 - z2)))).rewrite(sp.exp)
    z_rows = [r for r in rows if r[1] == 2]
    assert len(z_rows) == 2
    for a, j, res, ad2, ad3 in z_rows:
        assert ad3 == 0
        assert sp.simplify(g.canon(ad2 / single.F) - expected) == 0
        # U+ Pi U - (p - e A_T) = -ie[Chi, Pi] - (e^2/2) ad^2(Pi) - e A_L ... = +(e^2/2) g, because
        # ad(Pi) also holds -e[Chi, grad Chi] = -i e g (it is zero for the pair)
        assert sp.simplify(g.canon(res / single.F) - g.e**2 / 2 * expected) == 0
    assert all(r[2] == 0 for r in rows if r[1] != 2)


def test_identity_needs_the_seagull_factor():
    res, _ = g.identity_residual(g.Model(electrons=(0,), seagull=sp.Rational(1, 2)), False)
    assert res != 0


def test_identity_needs_omega_equal_to_k():
    res, _ = g.check_free_fields(g.Model(electrons=(0,), omega=g.om))
    assert res != 0
    assert g.canon(res.subs(g.om, g.kap)) == 0


def test_null_mode_and_triangular_form():
    assert g.commutator_b_bdag(-1) == 0
    assert g.commutator_b_bdag(+1) == 2
    rows = g.null_mode_check(-1)
    assert len(rows) == 16 and all(ok for _, ok in rows.values())
    assert not all(ok for _, ok in g.null_mode_check(+1).values())


def test_coulomb_term_is_the_mode_pairs_potential():
    # two electrons: V_C = (e^2 c^2/kappa) sum_q rho_q rhobar_q = (e^2 c^2/kappa)(4 + 4 cos(kappa (z1 - z2)))
    vc = g.canon(g.Model().V_C())
    z1, z2 = g.R[0][2], g.R[1][2]
    expected = g.e**2 * g.c**2 / g.kap * (4 + 4 * sp.cos(g.kap * (z1 - z2)))
    assert sp.simplify(vc - g.canon(expected.rewrite(sp.exp))) == 0


def test_committed_output():
    text = g.main(path="/tmp/h4_gauge_allorders_output_test.txt")
    committed = (X1 / "h4_gauge_allorders_output.txt").read_text()
    # the timing lines differ from run to run
    strip = lambda t: "\n".join(l for l in t.splitlines() if not l.strip().startswith("("))
    assert strip(text) == strip(committed)
