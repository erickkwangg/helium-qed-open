"""R3c: the SymPy identity behind the choice of Q in run_ea.py (helium/checks/r3c/derive_ha.py)."""
import os
import sys

import pytest

pytestmark = pytest.mark.slow

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))


def test_transformation_identity():
    import derive_ha
    assert derive_ha.main()
