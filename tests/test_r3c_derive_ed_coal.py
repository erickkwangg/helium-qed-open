"""R3c (blind checker), run 11: tests of helium/checks/r3c/derive_ed_coal.py (E_D's coalescence function, NOTES.md 5v):
chi_D = (1/8)[P[r r] psi/r^3 + P[t_1 - t_2](psi_1 - psi_2)/((r1 + r2) r)] leaves a source that grows only like 1/r where
the electrons meet, and wrong factors (5u's lead among them) are rejected."""
import os
import sys

import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_ed_coal as dc  # noqa: E402


def test_claim_removes_the_1_over_r2_part():
    orders = dc.check_claim()
    assert min(orders.values()) == 1          # the residual is O(1/r), not smaller: the rest is of E_C's kind
    assert len(orders) == 4 * 19


@pytest.mark.parametrize("cy,cz", [(sp.Rational(1, 4), 0), (sp.Rational(1, 8), 0), (sp.Rational(1, 8), sp.Rational(1, 4)),
                                   (sp.Rational(1, 7), sp.Rational(1, 8)), (0, 0)])
def test_wrong_factors_are_rejected(cy, cz):
    with pytest.raises(AssertionError):
        dc.check_claim(cy, cz)


def test_frame_tensors_are_traceless():
    _, comps = dc.frame()
    for c in (1, 2, 3):
        assert sp.simplify(comps["00"][c] + comps["11"][c] + comps["22"][c]) == 0


def test_hd_chain_rule():
    f = dc.S1 ** 2 * dc.p(0, 0, 0)
    assert sp.simplify(dc.hd(f, 0) - (2 * dc.S1 * dc.p(0, 0, 0) + dc.S1 ** 2 * dc.p(1, 0, 0))) == 0
    assert dc.hd(f, 2) == dc.S1 ** 2 * dc.p(0, 0, 1)
