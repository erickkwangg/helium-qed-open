"""R3c (blind checker), run 18: the bookkeeping check of NOTES.md 8k (helium/checks/r3c/derive_m5_recoil.py).

YP10's mα⁵ recoil terms and PPY17's δ_M H⁽⁵⁾ give the same E^(5,1) for a triplet state under the two inputs stated in the
module (dilation by the T part of P²/2; δ_M ln k0 = -1 + ln(k0)_M per unit m/M); three wrong variants must differ.
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_m5_recoil  # noqa: E402


def test_two_forms_agree_and_controls_fail():
    ok, controls = derive_m5_recoil.check()
    assert ok
    assert all(controls.values())
