"""Tests for task H4, item (ii) (helium/derivation/a7-nonradiative/x1/h4_other_diagrams.py).

They check that the Z-linear kernels of E_1's spin parts, E_2's nuclear one-body H^(4) terms, E_3,
E_4 with the nucleus on the seagull electron (term by term), E_4's sigma.B-sigma.B part, E_7, E_8
and E_9 vanish identically; that E_4's sigma.B-p.A part is at most linear in s; that E_10 and
E_11 have a Z-linear kernel only linear in s (no b1/b2 part); that the two controls do show a
P-independent s^2 part, so the check can fail; that a vertex with a second derivative of V_N would
be caught; that E_11's P-independent part vanishes for transverse polarizations; and that the
check behind the lead for item (iv) holds; and that the committed output is what the script
prints (a few seconds).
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


h = load("h4_other_diagrams")

ZERO_CLASSES = {"E1ss", "E1ns", "E1sn", "E2", "E3", "E4N1", "E4s2", "E7", "E8", "E9"}


def test_classes_have_no_b1_b2_part():
    seen = set()
    for name, desc, o in h.classes():
        seen.add(name)
        nwords, allzero, degs, s2zero, groups = h.summarize(o)
        assert nwords > 0, desc  # the class does contain Z-linear words before cancellation
        assert s2zero, desc
        if name in ZERO_CLASSES:
            assert allzero and degs == [], desc
        elif name == "E4s1":  # one sigma.B and one p.A vertex: linear in sigma_2 and in s, or zero
            assert degs in ([], [1]), desc
        else:
            assert name in ("E10", "E11"), desc
            assert not allzero and degs == [1], desc
    assert seen == ZERO_CLASSES | {"E4s1", "E10", "E11"}


def test_controls_find_s2_part():
    for name, desc, o in h.controls():
        nwords, allzero, degs, s2zero, groups = h.summarize(o)
        assert not allzero and not s2zero and 2 in degs, desc


def test_second_derivative_vertex_would_be_caught():
    """A (hypothetical, not PYP20's) vertex [p2.w, E_par,N . u] e^{-ik.r2} contains a second
    derivative of V_N; with p.A on electron 1 at n = 0 the check must report a P-free s^2 part."""
    B = h.mul(h.comm(h.word(h.P(2, h.w)), h.epar_N2(h.u)), h.word(h.X(2, -h.k)))
    nwords, allzero, degs, s2zero, groups = h.summarize(h.mul(h.v_pA(1), B))
    assert not s2zero and 2 in degs
    # while the anticommutator {p2.w, E_par,N . u} (a Weyl-symmetric product) stays linear in s
    B2 = h.mul(h.anti(h.word(h.P(2, h.w)), h.epar_N2(h.u)), h.word(h.X(2, -h.k)))
    assert h.summarize(h.mul(h.v_pA(1), B2))[3]


def test_e11_kernel_and_transversality(tmp_path):
    results, ctrl, e11_trans, _, maxdeg = h.main(tmp_path / "out.txt")
    assert maxdeg == {"E4s1": 0, "E10": 0, "E11": 1}  # no Z-linear term with two P's
    (desc, nwords, allzero, degs, s2zero, groups), _ = results["E11"]
    assert len(groups) == 1
    kn = h.kn
    P1e1, k1e1, se2 = kn.dot_symbol("P1", "e1"), kn.dot_symbol("k1", "e1"), kn.dot_symbol("s", "e2")
    assert sp.expand(groups[0][1] - (-sp.I * se2 * (2 * P1e1 + k1e1) / 2)) == 0
    assert e11_trans[0] == 0  # p.A on electron 1: zero once k1.e1 = 0
    assert e11_trans[1] != 0  # sigma.B on electron 1: linear in sigma_1, fine structure only


def test_rewrite_lead_for_item_iv():
    """O without V_N: the Z-linear part of [H, O] is odd in s and [T, O] has no P-free part; for an
    O that contains V_N, [V_ee, O] has a P-free s^2 part (the limit of the first statement)."""
    odd, tfree, s2 = h.rewrite_checks()
    assert len(odd) == 6 and all(odd) and all(tfree)
    kn = h.kn
    e1t, su, sw = kn.dot_symbol("e1", "t"), kn.dot_symbol("s", "u"), kn.dot_symbol("s", "w")
    assert len(s2) == 1 and sp.expand(s2[0] - e1t * su * sw / 4) == 0


def test_committed_output(tmp_path):
    h.main(tmp_path / "out.txt")
    committed = (X1 / "h4_other_diagrams_output.txt").read_text()
    assert (tmp_path / "out.txt").read_text() == committed
