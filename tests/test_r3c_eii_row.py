"""R3c (blind checker), run 24: eii_row.form (helium/checks/r3c/eii_row.py) on made-up rule outputs: E_ii = -5 E_B + D_B + X_B with
u added linearly; D_X is taken from rule DX-1 when DX-1 gives it and from DX-2 otherwise (run 26: D_B from DX-3 when DX-3 gives
it); without a D_X there is no value.
"""
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import eii_row  # noqa: E402


def outputs(d1b=None, d2b=0.3):
    eb2, ec2 = {"V": -0.02, "u": 1e-6}, {"V": -0.001, "u": 2e-6}
    x2 = {"X_B": {"value": -0.05, "u": 3e-6}, "X_C": {"value": -0.01, "u": 4e-7}}
    dx1 = {"D_B": {"value": d1b, "u": None if d1b is None else 5e-6}, "D_C": {"value": 0.006, "u": 1e-7}}
    dx2 = {"D_B": {"value": d2b, "u": 7e-6}, "D_C": {"value": 0.0061, "u": 2e-7}}
    return eb2, ec2, x2, dx1, dx2


def test_form_takes_dx1_then_dx2():
    r = eii_row.form(*outputs())
    assert r["E_ii"]["value"] == pytest.approx(0.1 + 0.3 - 0.05)
    assert r["E_ii"]["u"] == pytest.approx(5e-6 + 7e-6 + 3e-6)
    assert "D_B (DX-2)" in r["E_ii"]["parts"]
    assert r["E_iii"]["value"] == pytest.approx(0.005 + 0.006 - 0.01)          # DX-1's D_C, not DX-2's
    assert r["E_iii"]["u"] == pytest.approx(1e-5 + 1e-7 + 4e-7)
    r = eii_row.form(*outputs(d1b=0.2))
    assert r["E_ii"]["value"] == pytest.approx(0.1 + 0.2 - 0.05) and "D_B (DX-1)" in r["E_ii"]["parts"]


def test_no_d_no_value():
    r = eii_row.form(*outputs(d2b=None))
    assert r["E_ii"]["value"] is None


def test_form_takes_dx3_for_d_b_when_it_has_a_value():
    """Run 26: D_B from rule DX-3 (NOTES.md 8be) when DX-3 gives a value; D_C and a DX-3 without a value are unaffected."""
    dx3 = {"D_B": {"value": 0.25, "u": 2e-6}}
    r = eii_row.form(*outputs(), dx3)
    assert r["E_ii"]["value"] == pytest.approx(0.1 + 0.25 - 0.05) and "D_B (DX-3)" in r["E_ii"]["parts"]
    assert r["E_ii"]["u"] == pytest.approx(5e-6 + 2e-6 + 3e-6)
    assert r["E_iii"]["value"] == pytest.approx(0.005 + 0.006 - 0.01)
    r = eii_row.form(*outputs(), {"D_B": {"value": None, "u": None}})
    assert "D_B (DX-2)" in r["E_ii"]["parts"]


def test_form_takes_dx4_for_d_b_when_it_has_a_value():
    """Run 27: D_B from rule DX-4 (NOTES.md 8bg) when DX-4 gives a value, before DX-3's; a DX-4 without one falls back."""
    dx3 = {"D_B": {"value": 0.25, "u": 2e-6}}
    dx4 = {"D_B": {"value": 0.24, "u": 4e-6}}
    r = eii_row.form(*outputs(), dx3, dx4)
    assert r["E_ii"]["value"] == pytest.approx(0.1 + 0.24 - 0.05) and "D_B (DX-4)" in r["E_ii"]["parts"]
    assert r["E_ii"]["u"] == pytest.approx(5e-6 + 4e-6 + 3e-6)
    assert r["E_iii"]["value"] == pytest.approx(0.005 + 0.006 - 0.01)
    r = eii_row.form(*outputs(), dx3, {"D_B": {"value": None, "u": None}})
    assert "D_B (DX-3)" in r["E_ii"]["parts"]
    r = eii_row.form(*outputs(), None, {"D_B": {"value": None, "u": None}})
    assert "D_B (DX-2)" in r["E_ii"]["parts"]


def test_form_takes_xbc3_for_x_b_when_it_has_a_value():
    """Run 27: X_B from rule XBC-3 (NOTES.md 8bh) when XBC-3 gives a value; X_C and an XBC-3 without a value are unaffected."""
    x3 = {"X_B": {"value": -0.06, "u": 1e-6}}
    r = eii_row.form(*outputs(), None, None, x3)
    assert r["E_ii"]["value"] == pytest.approx(0.1 + 0.3 - 0.06)
    assert r["E_ii"]["u"] == pytest.approx(5e-6 + 7e-6 + 1e-6)
    assert r["E_ii"]["parts"]["X_B (XBC-3)"] == [-0.06, 1e-6]
    assert "X_C (XBC-2)" in r["E_iii"]["parts"]
    r = eii_row.form(*outputs(), None, None, {"X_B": {"value": None, "u": None}})
    assert "X_B (XBC-2)" in r["E_ii"]["parts"]
