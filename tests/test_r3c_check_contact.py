"""R3c (blind checker), run 16: PYP16's contact operators H_8 to H_11 on hydrogen-like 1s against CODATA 2006's hydrogen
results (helium/checks/r3c/check_contact.py, NOTES.md 7a)."""
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import check_contact as cc  # noqa: E402


def test_ratios_printed_over_hydrogen():
    r = cc.ratios()
    assert sp.simplify(r["H10"] - 1) == 0
    assert sp.simplify(r["H11"] - 1) == 0
    # as printed in PYP16 v1, H_8 and H_9 give the hydrogen result divided by pi
    assert sp.simplify(r["H8"] - 1 / sp.pi) == 0
    assert sp.simplify(r["H9"] - 1 / sp.pi) == 0


def test_check_can_fail_and_known_numbers():
    # control: H_10 without its factor pi would fail the same way
    wrong = cc.printed()["H10"] / sp.pi
    assert sp.simplify(wrong * cc.DELTA_1S / cc.hydrogen()["H10"] - 1) != 0
    # the hydrogen values at Z = 1 (H_11: B_40 itself), as numbers, so a changed formula shows
    h = cc.hydrogen()
    assert abs(float(h["H9"].subs({cc.Z: 1, cc.mM: 1})) + 1.36449029) < 1e-8
    assert abs(float(h["H11"].subs({cc.Z: 1, cc.mM: 1}) * sp.pi ** 2) - 0.538941305248) < 1e-11
    assert abs(float(h["H8"].subs({cc.Z: 1, cc.mM: 1})) + 0.72741128) < 1e-8
