"""R3c (blind checker), run 6: the SymPy checks of helium/checks/r3c/derive_eb_coal.py (NOTES.md 5e): near the
electron-electron coalescence the triplet psi gives psi_1/r1 - psi_2/r2 -> 2 Phi/R (finite) and
psi_1/r1 + psi_2/r2 -> 0; and a constant times r-hat answers a 1/r^2 source of the relative Laplacian."""
import os
import sys

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_eb_coal  # noqa: E402


def test_coalescence_limits():
    lead_minus, lead_plus = derive_eb_coal.check_A()
    assert lead_minus != 0
    assert lead_plus == 0


def test_p_wave_answer():
    assert derive_eb_coal.check_B()


def test_a_wrong_sign_is_rejected():
    """Control: with a symmetric (singlet-like) psi the minus combination vanishes at r1 = r2 instead."""
    R, r = sp.symbols("R r", positive=True)
    s1, s2 = sp.symbols("s1 s2", positive=True)
    Phi = sp.Function("Phi")
    psi = Phi(s1 + s2, s1 * s2, r)
    p1, p2 = sp.diff(psi, s1), sp.diff(psi, s2)
    minus = sp.simplify((p1 / s1 - p2 / s2).subs({s1: R, s2: R}).doit())
    assert minus == 0
