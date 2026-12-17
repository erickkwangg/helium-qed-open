"""R3c (blind checker), run 24: tests of derive_eiv.py, identity (8): grad1.grad2 on the three 3D-even channels t_c f of E_D's
response space (derive_de.py), the operator the p1.p2 part D_D of PYP16's E_iv needs. The identities hold for every component,
and each control (a wrong coupling of t_1 to t_3, at a component where t_3 is not 0 in the frame r1 = (0, 0, a); t_3's
delta term dropped) fails.
"""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_eiv  # noqa: E402
import derive_pe  # noqa: E402


def test_identities_hold():
    rows = derive_eiv.identities()
    assert len(rows) == 18
    for name, lhs, rhs in rows:
        derive_pe.check(name, lhs, rhs)


@pytest.mark.parametrize("control,channel,comp", [("t1", 1, (0, 2)), ("delta", 3, (0, 0))])
def test_controls_fail(control, channel, comp):
    rows = derive_eiv.identities(control, components=(comp,), channels=(channel,))
    with pytest.raises(AssertionError):
        for name, lhs, rhs in rows:
            derive_pe.check(name, lhs, rhs)
