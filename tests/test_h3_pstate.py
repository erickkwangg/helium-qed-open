"""Checks of the ³P Hylleraas solver (task H3, helium/wavefunctions/pstate.py)."""

import pathlib
import sys
from fractions import Fraction

import flint
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "helium" / "wavefunctions"))
from pstate import _PElements, build_components_p, pstate_set, solve_p  # noqa: E402
from solver import Primitive, lowest_eigenvalue  # noqa: E402
from states import STATE_SETUPS  # noqa: E402

# Aznabaev, Bekbaev and Korobov, Phys. Rev. A 98, 012510 (2018), arXiv:1810.11288, table
# 'energies' (p.tex line 265), 2³P, N = 18000.
E_2P_REF = Fraction("-2.13316419077928320514699276380")


def test_hydrogenic_1s2p_is_exact():
    """Without electron repulsion, z1 e^(−r1 − 2 r2) − (1↔2) is the exact 1s2p ³P state: E = −5/2 (Z = 2)."""
    S, T, V, W = build_components_p([Primitive(0, 0, 0, flint.fmpq(1), flint.fmpq(2))])
    assert (T - 2 * V)[0, 0] / S[0, 0] == flint.fmpq(-5, 2)


def test_hydrogenic_limit_in_a_correlated_basis():
    """With r12 terms in the basis, the lowest eigenvalue of T − Z V must still be exactly −5/2."""
    basis = pstate_set(3, 1, 2)
    S, T, V, W = build_components_p(basis)
    energy, _ = lowest_eigenvalue(T - 2 * V, S, Fraction(-26, 10), prec=256)
    assert abs(energy - flint.arb(-2.5)) < 1e-30


@pytest.mark.parametrize("fa,ga", [((0, 0, 0), (1, 0, 1)), ((2, 1, 0), (0, 1, 2)), ((1, 1, 1), (3, 0, 2)),
                                   ((0, 2, 1), (0, 0, 0)), ((1, 0, 2), (2, 2, 0))])
def test_matrix_elements_are_symmetric(fa, ga):
    """⟨Φ_f|O|Φ_g⟩ = ⟨Φ_g|O|Φ_f⟩ exactly, computed from both sides (different kernel terms)."""
    f = Primitive(*fa, flint.fmpq(3, 5), flint.fmpq(2))
    g = Primitive(*ga, flint.fmpq(5, 2), flint.fmpq(7, 3))
    el = _PElements(8)
    fg = [d - e for d, e in zip(el.pair(f, g, "direct"), el.pair(f, g.swapped(), "exchange"))]
    gf = [d - e for d, e in zip(el.pair(g, f, "direct"), el.pair(g, f.swapped(), "exchange"))]
    assert fg == gf


def test_2p_energy_small_basis():
    """The production double basis at Ω = 6 is a variational upper bound within 1e-8 of the reference."""
    E, n = solve_p(STATE_SETUPS["2^3P"]["sets"], 6, 2, Fraction(-2133, 1000), prec=256)
    ref = flint.arb(flint.fmpq(E_2P_REF.numerator, E_2P_REF.denominator))
    assert n == 168
    assert E > ref
    assert E - ref < 1e-8
