"""R3c (blind checker), run 30: derive_ei_7c.py (NOTES.md 8bp): PYP16's d_M H_R (eq. label `62`) is the derivative of the
expression `61`, not of the operator `59`: identities (I) and (II) hold for an arbitrary function, and each control fails."""
import os
import sys

import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_ei_7c as m  # noqa: E402


@pytest.mark.parametrize("k", range(2))
def test_identity(k):
    name, fn = m.identities()[k]
    assert m.vanishes(fn()), name


@pytest.mark.parametrize("k", range(3))
def test_control_fails(k):
    name, fn, control = m.CONTROLS[k]
    assert not m.vanishes(fn(control)), name


def test_reduction_is_needed_and_exact():
    """lap1(1/r1) = 0 away from the nucleus: true only after R1^2 = x1^2 + y1^2 + z1^2; a wrong power is caught."""
    g = 1 / m.R1
    lapg = sum(m.D(m.D(g, j), j) for j in range(3))
    assert sp.expand(sp.together(lapg)) != 0
    assert m.vanishes(lapg * m.f)
    g2 = 1 / m.R1 ** 2
    assert not m.vanishes(sum(m.D(m.D(g2, j), j) for j in range(3)) * m.f)


def test_pieces_are_not_trivial():
    """The operators carry fourth derivatives, and (I) without its L0 term does not vanish."""
    e = sp.expand(m.O(m.f))
    assert max(len(a.variables) for a in e.atoms(sp.Derivative)) == 4
    assert not m.vanishes(m.O(m.f) - m.Rexpr(m.f))
