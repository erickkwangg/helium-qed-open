"""W3c run 113: the draft estimator of rule HE2P-E1 (E_L1 of helium 2³P), helium/checks/w3c/he_el1p.py.

The pole parts' closed forms (P1) and (P2) by SymPy and by quadrature, the estimator on pure pole rows against their
exact I1, its calibration on He⁺'s exact rows (U_CAL) and its linear answer to the constants (NOTES.md section 129).
No helium row is used. A few seconds.
"""
import os
import sys

import mpmath as mp
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_el1p  # noqa: E402


def test_sympy_residuals_are_zero():
    res = he_el1p.sympy_checks()
    assert len(res) == 9
    for name, r in res:
        assert r == 0, name


@pytest.mark.parametrize("k0", ["0.0420652", "0.5", "-0.3", "-1e-3"])
def test_closed_forms_meet_quadrature(k0):
    with mp.workdps(40):
        q1, q2 = he_el1p.pole_quad(k0)
        assert abs(he_el1p.p1_num(k0) - q1) < mp.mpf("1e-30")
        assert abs(he_el1p.p2_num(k0) - q2) < mp.mpf("1e-30")


def test_pure_pole_rows():
    out = he_el1p.pole_test(show=False)
    assert len(out) == len(he_el1p.POLE_CASES) + 1
    for name, r, ex in out:
        # the grid part with the exact tail beyond K tests (P1), (P2) and the constants' quadrature alone
        assert abs(r["grid_exact_tail"] - ex) < mp.mpf("1e-17"), name
    by_name = {name: (r, ex) for name, r, ex in out}
    r, ex = by_name["alpha' 0.0446, beta' -2.24e-3, k0 0.0420652"]
    assert abs(r["I1"] - ex) < mp.mpf("1e-10")         # helium's k0 and P_ver's sizes: the fit's shape error only
    for name in ("alpha' 1, beta' 0, k0 0.0420652", "alpha' 0, beta' 1, k0 0.0420652"):
        r, ex = by_name[name]
        assert abs(r["I1"] - ex) < mp.mpf("1e-8"), name
    # the rest is the tail form's truncation, growing like beta' k0^2 (and alpha' k0^3): larger at |k0| 0.3 and 0.5
    r, ex = by_name["alpha' -0.5, beta' 2, k0 0.5"]
    assert mp.mpf("1e-7") < abs(r["I1"] - ex) < mp.mpf("1e-5")


def test_parts_add_linearly():
    """One pole per part, each at its own k0: the estimate of the sum is the sum of the estimates."""
    out = he_el1p.pole_test(show=False)
    singles = sum(r["I1"] for name, r, ex in out[:-1])
    assert abs(out[-1][1]["I1"] - singles) < mp.mpf("1e-25")


def test_calibration_on_hep():
    res = he_el1p.calib(show=False)
    assert res["n"] == 8
    assert abs(res["same_as_hep_el1_tail"]) < mp.mpf("1e-25")
    assert abs(res["error"] - mp.mpf("-0.175123")) < mp.mpf("1e-6")       # section 118's -0.175
    assert mp.mpf(he_el1p.U_CAL_DRAFT) < res["U_CAL"] < mp.mpf("0.351")     # the draft's 0.35 is rounded down
    s = res["slopes"]
    assert abs(s["A1"] + 1) < mp.mpf("1e-15")       # an error in A1 is taken up by the offset d0 above k = 1
    assert abs(s["B1"] - mp.mpf("-607.41095")) < mp.mpf("1e-4")
    assert abs(s["C1"] - mp.mpf("-85.084002")) < mp.mpf("1e-5")
    assert abs(s["D1"] - mp.mpf("-13.469506")) < mp.mpf("1e-5")


def test_missing_rows_are_refused():
    rows, c = he_el1p.pole_rows("1", "0", "0.0420652")
    rows.pop(next(iter(rows)))
    with pytest.raises(AssertionError):
        he_el1p.estimate(rows, c, poles=[("1", "0", "0.0420652")])
