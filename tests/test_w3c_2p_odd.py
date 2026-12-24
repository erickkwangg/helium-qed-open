"""W3c run 46: the odd-parity channels ³Dᵒ and ³Fᵒ of 2³P (helium/checks/w3c/derive_odd_channels.py, he_2p_odd.py), for
P_L3 of 2³P. SymPy identities for the tensors, couplings and contractions; exact checks of the matrices on model bases
(no helium state, no QED number); and the sources of P_L3's T+ in these channels and in ³Pᵒ (R3c's po basis), checked by an
exact identity on the non-interacting 1s2p state. The fast tests take under 10 s; the full identity checks of every tensor
component and the comparison on bases with steep exponents (about 12 s together) are marked slow."""
import os
import sys
from fractions import Fraction

import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import flint  # noqa: E402
import derive_odd_channels as dc  # noqa: E402
import he_2p_odd as ho  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq


def test_tensors_symmetric_traceless_and_exchange():
    dc.check_traceless()
    dc.check_exchange()


def test_contractions_fit_and_general_position():
    dc.check_contractions()
    # the fitted contractions are symmetric in the pair of kinds, and C_aa >= 0 where the vectors are real
    for channel in dc.CHANNELS:
        f = dc.contraction_formulas(channel)
        for (a, b), poly in f.items():
            assert sp.expand(poly - f[(b, a)]) == 0
    # rank 2 analogue of the l!/(2l - 1)!! norm: |r1 x r2|^2 r1^2 (2) for t_A, from c . c and r1 . c = 0
    u, v, w = dc.U, dc.V, dc.Wd
    assert sp.expand(dc.contraction_formulas("Do")[(1, 1)] - 2 * u * (u * v - w ** 2)) == 0


def test_laplacian_identities_one_component_per_kind():
    dc.check_laplacian("Fo", comps=[(0, 1, 2)])
    dc.check_laplacian("Do", comps=[(0, 1)])


@pytest.mark.slow
@pytest.mark.parametrize("channel", dc.CHANNELS)
def test_laplacian_identities(channel):
    dc.check_laplacian(channel)


def test_contraction_monomials_match_formulas():
    x1, x2, xr = sp.symbols("x1 x2 xr", positive=True)
    for channel in dc.CHANNELS:
        for key, formula in dc.contraction_formulas(channel).items():
            mon = dc.contraction_monomials(channel)[key]
            poly = sum(sp.Rational(v.numerator, v.denominator) * x1 ** i * x2 ** j * xr ** k for (i, j, k), v in mon.items())
            want = formula.subs({dc.U: x1 ** 2, dc.V: x2 ** 2, dc.Wd: (x1 ** 2 + x2 ** 2 - xr ** 2) / 2})
            assert sp.expand(poly - want) == 0


@pytest.mark.parametrize("channel", dc.CHANNELS)
@pytest.mark.parametrize("build", ["slow", "fast"])
def test_exact_checks_on_model_basis(channel, build):
    r = ho.checks(channel, 2, ho.build_matrices if build == "slow" else ho.fast_matrices)
    assert r["H symmetric"] and r["H0 symmetric"] and r["S symmetric"] and r["S0 == S"]
    assert r["S positive definite"]
    assert r["eigen residuals zero"] and set(r["residuals"]) == ({"1s4f", "2p3d"} if channel == "Fo" else {"2p3d"})


@pytest.mark.slow
@pytest.mark.parametrize("channel", dc.CHANNELS)
def test_fast_equals_slow_with_steep_exponents(channel):
    basis = ho.timing_basis(channel, 2, ("10", "40"))
    assert ho.build_matrices(channel, basis, 2) == ho.fast_matrices(channel, basis, 2)
    assert ho.build_matrices(channel, basis, 2, lam=0) == ho.fast_matrices(channel, basis, 2, lam=0)


def test_closed_form_overlap():
    for al, be in ((Q(3, 5), Q(2)), (Q(1, 2), Q(7, 3))):
        H, S = ho.build_matrices("Fo", [(1, Primitive(0, 0, 0, al, be))], 2)
        assert str(S[0, 0]) == str(ho.closed_form_overlap(al, be))


def test_repulsion_enters_once():
    # H(lam = 1) - H(lam = 0) is the 1/r matrix: symmetric, and positive on the diagonal
    basis = ho.model_basis("Do", 2, omega=1)
    H1, S = ho.fast_matrices("Do", basis, 2)
    H0, _ = ho.fast_matrices("Do", basis, 2, lam=0)
    W = H1 - H0
    assert ho.is_symmetric(W)
    assert all(W[i, i] > 0 for i in range(W.nrows()))


def test_sabotage_is_caught():
    results = ho.sabotage(2)
    assert len(results) == 7
    assert all(caught for _, caught in results), results


def test_tplus_source_forms_and_weights():
    dc.check_tplus()
    assert dc.weights() == (1, sp.Rational(2, 3), sp.Rational(3, 5))


@pytest.mark.parametrize("channel", dc.CHANNELS)
def test_tplus_identity_on_1s2p(channel):
    res, n, bmax = ho.tplus_identity(channel, 2, 1)
    assert res == 0 and bmax > 0


@pytest.mark.parametrize("channel,kind,name", [("Fo", 1, "U"), ("Fo", 4, "W"), ("Do", 2, "W")])
def test_tplus_identity_catches_a_broken_source(channel, kind, name):
    # a coefficient of the table changed on purpose (only terms that do not vanish on 1s2p: its phi has no r dependence,
    # so the q terms are checked by derive_odd_channels.check_tplus alone)
    table = {c: [(n, cf * Fraction(11, 10) if (c, n) == (kind, name) else cf) for n, cf in items]
             for c, items in dc.TPLUS[channel]["vel"].items()}
    good = ho.tplus_source

    def broken(ch, f, form):
        return good(ch, f, form, table if form == "vel" and ch == channel else None)
    ho_tplus = ho.tplus_source
    ho.tplus_source = broken
    try:
        res, n, bmax = ho.tplus_identity(channel, 2, 1)
    finally:
        ho.tplus_source = ho_tplus
    assert res != 0


def test_tplus_po_identity_on_1s2p():
    res, n, bmax = ho.tplus_po_identity(2, 2)
    assert res == 0 and bmax > 0


@pytest.mark.parametrize("v,name", [(1, "phi"), (1, "U"), (1, "W"), (2, "W")])
def test_tplus_po_identity_catches_a_broken_source(v, name):
    table = {vv: [(n, {m: c * Fraction(11, 10) for m, c in poly.items()} if (vv, n) == (v, name) else poly)
                  for n, poly in items] for vv, items in dc.TPLUS_PO["vel"].items()}
    res, n, bmax = ho.tplus_po_identity(2, 2, table=table)
    assert res != 0
