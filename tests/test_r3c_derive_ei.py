"""R3c (blind checker), run 29: derive_ei.py (NOTES.md 8bo step (1)): the S forms of the pieces of PYP16's d_M H_R (eq. label `62`)
on an S state equal their Cartesian forms, and each control fails."""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_ei  # noqa: E402
import derive_pe as dp  # noqa: E402


@pytest.mark.parametrize("k", range(5))
def test_identity(k):
    name, lhs, rhs = derive_ei.identities()[k]
    dp.check(name, lhs, rhs)


@pytest.mark.parametrize("control, k", [("factor", 0), ("sign", 1), ("dropV", 3)])
def test_control_fails(control, k):
    name, lhs, rhs = derive_ei.identities(control)[k]
    with pytest.raises(AssertionError):
        dp.check(name, lhs, rhs)
