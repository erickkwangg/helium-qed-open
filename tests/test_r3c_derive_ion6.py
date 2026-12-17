"""R3c run 23: derive_ion6.py, PYP16's hydrogen limit of E_i + ... + E_vi (eq. labels `D31`, `D32`) in SymPy (NOTES.md 8aq)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "r3c"))

import derive_ion6  # noqa: E402


def test_hydrogen_limit():
    c = derive_ion6.checks()
    assert c["a"] and c["b"] and c["c"], c        # D31 = (Z alpha)^6 part of D32 for n = 1..6; zero at n = 1; D32 = BG's first order
    assert c["control_coeff"] and c["control_j"], c  # a changed coefficient, or j = 3/2, fails
