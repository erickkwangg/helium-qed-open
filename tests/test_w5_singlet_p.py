"""Tests for task W5, run 4: the singlet 1P^o matrices (helium/w5/singlet_p.py), a tool for the 2^3P
spin rows of PYP21 Table 3. Exact matrices; eigenvalues are arb balls; nothing is compared with a
published number."""
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import singlet_p as spp  # noqa: E402  (it puts helium/wavefunctions on the path)
import pstate  # noqa: E402
from states import STATE_SETUPS, build_basis  # noqa: E402


def test_triplet_sign_is_pstate():
    """sigma = -1 gives pstate.build_components_p exactly (Omega = 3)."""
    basis = build_basis("P", STATE_SETUPS["2^3P"]["sets"], 3)
    ours = spp.build_components_p_sigma(basis, -1)
    ref = pstate.build_components_p(basis)
    assert all(a == b for a, b in zip(ours, ref))


def test_singlet_is_a_variational_bound_between_2p_triplet_and_threshold():
    """The lowest 1P^o eigenvalue falls with Omega (2, 3, 4) and lies above the lowest 3P^o eigenvalue
    of the same basis and below the He+ threshold -2."""
    prev = None
    for omega in (2, 3, 4):
        es, _ = spp.lowest(omega, 1, -2.1238)
        et, _ = spp.lowest(omega, -1, -2.1331)
        e_s, e_t = float(es.mid()), float(et.mid())
        assert e_t < e_s < -2.0
        if prev is not None:
            assert e_s < prev
        prev = e_s
