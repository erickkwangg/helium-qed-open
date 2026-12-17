"""R3c (blind checker), run 16: the recoil terms of PYP16's H_A, H_B, H_C (eq. labels 48 to 50) from its eq. label 07
(helium/checks/r3c/derive_recoil_bc.py, NOTES.md 7b)."""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import derive_recoil_bc as d  # noqa: E402


def test_recoil_terms_follow_from_eq07_and_controls_fail():
    assert d.check_ordering()
    assert d.check_spin(-1)
    assert not d.check_spin(+1)
    assert d.check_spinless(-1)
    assert not d.check_spinless(+1)
    assert d.hydrogen_limit()
