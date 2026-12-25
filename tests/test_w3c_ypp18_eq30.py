"""W3c run 50: YPP18 equation 30 and P_L3's 2³P weights (helium/checks/w3c/ypp18_eq30.py), the W source of P_L3 in the
even channels of 2³P with its exact by-parts identity (helium/checks/w3c/he_2p_w.py), and the T+ weights end to end
(helium/checks/w3c/he_2p_t0.py). Model states, and three tests on the shared 2³P state at omega 3 (marked slow, about 12 s
together); about 25 s in all, the fast ones about 13 s."""
import os
import sys
from fractions import Fraction

import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import he_2p_channels as hc  # noqa: E402
import he_2p_w as hw  # noqa: E402
import ypp18_eq30 as yq  # noqa: E402


def test_equation_30_and_tensor_symmetries():
    yq.check_eq30()


def test_ypp18_tensors_are_run46_parts_up_to_constants():
    yq.check_relation()


def test_weights_match_ypp18_printed_and_run46():
    yq.check_weights()
    ypp, r46 = yq.weights()
    assert ypp == (sp.Rational(20, 3), 6, 1)
    assert r46 == (sp.Rational(3, 5), sp.Rational(2, 3), 1)
    py, pr = yq.pl3_sym_weights()
    assert py == (2, sp.Rational(9, 5), sp.Rational(3, 10)) == yq.YPP18_PRINTED
    assert pr == (sp.Rational(9, 50), sp.Rational(1, 5), sp.Rational(3, 10))


def test_equation_30_catches_a_changed_coefficient(monkeypatch):
    orig = yq.ypp_tensors

    def bad(A):
        T3, T2, T1, Tp = orig(A)
        return T3, T2, [t * sp.Rational(21, 20) for t in T1], Tp
    monkeypatch.setattr(yq, "ypp_tensors", bad)
    with pytest.raises(AssertionError):
        yq.check_eq30()


def test_l2_of_a_p_state_is_2():
    yq.check_l2()


def test_w_operator_and_its_even_channel_parts():
    yq.check_w()
    yq.check_by_parts()


def test_w_table_change_is_caught_symbolically(monkeypatch):
    tab = {k: list(v) for k, v in yq.W_TERMS.items()}
    tab["beta"][3] = (-1, "r1sq", "q")
    monkeypatch.setattr(yq, "W_TERMS", tab)
    with pytest.raises(AssertionError):
        yq.check_w()


def test_iw_exact_on_two_model_bases():
    for om, sets in ((1, hw.SETS), (2, [(Fraction(1), Fraction(2))])):
        worst, scale, _ = hw.identity_iw(hc.p_basis_of(om, sets), hc.chan_for(om, sets))
        assert worst == 0 and scale > 0


@pytest.mark.parametrize("k", range(9))
def test_iw_catches_each_changed_w_coefficient(k):
    label, tab = hw.sabotage_tables()[k]
    worst, _, _ = hw.identity_iw(hc.p_basis_of(1, hw.SETS), hc.chan_for(1, hw.SETS), tab)
    assert worst != 0, label


def test_iw_catches_a_wrong_weight_and_a_wrong_half(monkeypatch):
    pb, chan = hc.p_basis_of(1, hw.SETS), hc.chan_for(1, hw.SETS)
    monkeypatch.setitem(hw.WEIGHTS, "De", hc.Q(1, 3))
    assert hw.identity_iw(pb, chan)[0] != 0
    monkeypatch.setitem(hw.WEIGHTS, "De", hc.Q(1, 4))
    orig = hw.w_sources

    def bad(f, table=None):
        src = orig(f, table)
        (b1, f1), (b2, f2) = src["Pe"]
        src["Pe"] = [(b1, f1), (hw.lin((-1, b2)), f2)]          # second half of ³Pᵉ with the wrong sign
        return src
    monkeypatch.setattr(hw, "w_sources", bad)
    assert hw.identity_iw(pb, chan)[0] != 0


@pytest.mark.slow
def test_w0_identity_on_the_shared_omega3_state():
    """(W0): on the shared 2³P state at omega 3 the mixed forms sum to -(5/2)<r1^2 + r2^2> exactly (arb), and the solve
    forms differ from the mixed ones per channel by the state's own error only (run 50: 0.032, -0.0023, -0.045)."""
    import flint
    st, rows, msum, target = hw.shared_state_w0(3)
    assert abs(msum - target) < flint.arb("1e-80")
    for L, bound in (("S", 0.05), ("Pe", 0.005), ("De", 0.06)):
        assert abs(rows[L]["solve0"] - rows[L]["mixed"]) < bound
    assert abs(float(target.mid()) + 66.062) < 0.001


def test_builder_pointwise_against_sympy():
    """(WP): the builder's ³S, ³Pᵉ and ³Dᵉ source functions equal w applied by SymPy to explicit primitives."""
    assert hw.check_builder_pointwise() < 1e-30


def test_builder_pointwise_catches_a_swapped_de_kind(monkeypatch):
    orig = hw.w_sources

    def bad(f, table=None):
        src = orig(f, table)
        src["De"][1], src["De"][2] = src["De"][2], src["De"][1]
        return src
    monkeypatch.setattr(hw, "w_sources", bad)
    assert hw.check_builder_pointwise(cases=((1, 0, 1, "3/5", "2"),)) > 1e-3


@pytest.mark.slow
def test_w_term_pointwise_with_the_pole_deflated_omega3():
    """(WK) on the shared state at omega 3: deflated = plain solve, the residue A_w from plain solves at k0 -+ 1e-12, the
    k = 0 value equal to (W0)'s solve form, and -k <W G P> near its large-k limit at k = 1e4."""
    import flint
    o = hw.w_pointwise(3, ks=("0", "1", "10000"))
    tiny = flint.arb("1e-60")
    for r in o["rows"]:
        assert abs(r["total"] - r["plain"]) < tiny
    assert abs(o["Aw"] - o["Aw_plain"]) < flint.arb("1e-10") and o["Aw"] > 0
    assert abs(o["rows"][0]["total"] - o["w0_solve"]) < tiny
    assert abs(-10000 * o["rows"][2]["total"] - o["limit"]) < flint.arb("0.01")


def test_tplus_by_parts_identity_pointwise():
    yq.check_tplus_by_parts()


def test_t0_exact_on_two_model_bases_and_each_weight_matters():
    import he_2p_t0 as t0
    for om, sets in ((1, hw.SETS), (2, [(Fraction(1), Fraction(2))])):
        worst, m = t0.identity_t0(hc.p_basis_of(om, sets), t0.t_chan(om, sets))
        assert worst == 0 and m > 0
    pb, ch = hc.p_basis_of(1, hw.SETS), t0.t_chan(1, hw.SETS)
    terms = t0.channel_terms(pb, ch)
    for L in ("Po", "Do", "Fo"):
        bad = dict(t0.TWEIGHTS)
        bad[L] = t0.TWEIGHTS[L] * hc.Q(11, 10)
        assert t0.identity_t0(pb, ch, bad, terms)[0] != 0


@pytest.mark.slow
def test_po_own_state_overlap_vanishes_and_its_pole_is_tiny_omega3():
    """(T0p) on the shared state at omega 3: <Phi|Y_vel(Phi)> = 0, and the ³Pᵒ channel's lowest level gives a pole at
    k_p ~ 6e-6 with residue ~ 5e-9 (run 50)."""
    import flint
    import he_2p_t0 as t0
    r = t0.po_self_pole(3)
    assert abs(r["c_self"]) < flint.arb("1e-90")
    assert 0 < float(r["kp"].mid()) < 1e-5 and 0 < float(r["residue"].mid()) < 1e-8
