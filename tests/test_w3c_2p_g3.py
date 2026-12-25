"""W3c run 51: YPP18 appendix C's G3 = (1/5) <p1^i (2 delta^ij r^2 - r^i r^j) p2^j> on 2³P states (helium/checks/w3c/
he_2p_g3.py): the nine scalar terms against SymPy pointwise, exact symmetry and normalization on a model basis, the exact
identity with G3's definition (GD), planted errors caught, and G3 on the shared state at omega 2. About 15 s."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import flint  # noqa: E402
import he_2p_channels as hc  # noqa: E402
import he_2p_g3 as g3  # noqa: E402
import he_2p_t0 as t0  # noqa: E402

TWO = ((1, 0, 1, "3/5", "2"), (0, 2, 1, "5/2", "5/2"))


def test_nine_terms_match_sympy_pointwise():
    assert g3.check_pointwise(cases=TWO) < 1e-30


@pytest.mark.parametrize("idx", [1, 5, 8])
def test_pointwise_check_catches_a_changed_term(idx):
    assert g3.check_pointwise(cases=TWO, scale={idx: 2}) > 1e-3


def test_exact_symmetry_and_normalization_on_a_model_basis():
    pb = g3.model_basis()
    gs, gn, gmax, _ = g3.exact_checks(pb)
    assert gs == 0 and gn == 0 and gmax > 0
    bad, _, _, _ = g3.exact_checks(pb, {0: 2})
    assert bad != 0


def test_g3_on_the_shared_state_omega_2():
    o = g3.shared_state_g3(2)
    assert o["GS"] == 0 and o["GN"] == 0
    v = float(o["G3"].mid())
    assert -0.2 < v < 0.2


@pytest.fixture(scope="module")
def gd():
    gb = g3.gd_basis()
    return gb, g3.matrix(gb)


def test_definition_equals_appendix_c_exactly(gd):
    gb, G = gd
    worst, scale, _, QW = g3.identity_gd(gb, G)
    assert worst == 0 and scale > 0


@pytest.mark.parametrize("case", ["tw", "ww", "l2", "g1"])
def test_definition_identity_catches_planted_errors(gd, case):
    gb, G = gd
    kw = {"tw": dict(tw={**t0.TWEIGHTS, "Do": t0.TWEIGHTS["Do"] * flint.fmpq(11, 10)}),
          "ww": dict(ww={**hc.WEIGHTS, "Pe": hc.WEIGHTS["Pe"] * flint.fmpq(11, 10)}),
          "l2": dict(l2=flint.fmpq(11, 5)),
          "g1": dict(G=g3.matrix(gb, scale={1: 2}))}[case]
    kw.setdefault("G", G)
    bad, _, _, _ = g3.identity_gd(gb, **kw)
    assert bad != 0
