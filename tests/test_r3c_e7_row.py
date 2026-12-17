"""R3c (blind checker), run 22: tests of E_vii's assembly (helium/checks/r3c/e7_row.py, NOTES.md 8ag).

Made-up inputs only; no helium value is used or seen here.
- The He⁺(1s) part equals the m/M-linear part of CODATA 2006's hydrogen terms (SymPy, exact); three controls differ.
- parts() is (c8 + c9) D + (c10 + c11)(dD - 3 D), term by term, against SymPy at made-up D, dD.
- One-electron inputs (D = Z^3/pi, dD = 0) make the row He minus He⁺ vanish.
- c8 and c9 in the 'printed' form are those of the 'hydrogen' form over pi; c10 and c11 are the same in both.
- u is linear in u_D and u_dD with the partial derivatives.
"""
import os
import sys

import mpmath as mp
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import check_contact as cc  # noqa: E402
import e7_row  # noqa: E402


def test_ion_part_equals_hydrogen_and_controls_fail():
    chk = e7_row.ion_check()
    assert chk["value_form"] == 0
    for k in ("control_printed", "control_no_dilation", "control_plus3"):
        assert chk[k] != 0, k


def test_coefficients_agree_with_check_contact():
    # the printed forms are the ones checked in run 16 (check_contact.printed, NOTES.md 7a)
    p = e7_row.coeffs("printed")
    q = cc.printed()
    for k, kk in (("c8", "H8"), ("c9", "H9"), ("c10", "H10"), ("c11", "H11")):
        expr = q[kk].subs(cc.mM, 1).subs(cc.Z, e7_row.ZS)
        assert sp.simplify(p[k] - expr) == 0, k
    h = e7_row.coeffs("hydrogen")
    assert sp.simplify(h["c8"] - sp.pi * p["c8"]) == 0
    assert sp.simplify(h["c9"] - sp.pi * p["c9"]) == 0
    assert sp.simplify(h["c10"] - p["c10"]) == 0 and sp.simplify(h["c11"] - p["c11"]) == 0


def test_parts_formula_at_made_up_inputs():
    D, dD = mp.mpf("2.31"), mp.mpf("0.0173")
    for form in ("hydrogen", "printed"):
        p = e7_row.parts(D, dD, form)
        c = e7_row.coeffs(form)
        Ds, dDs = sp.Float("2.31", 40), sp.Float("0.0173", 40)
        ref = ((c["c8"] + c["c9"]) * Ds + (c["c10"] + c["c11"]) * (dDs - 3 * Ds)).subs(e7_row.ZS, 2)
        assert abs(p["E_vii"] - mp.mpf(str(sp.N(ref, 35)))) < mp.mpf("1e-25")
        assert abs(p["<dM H8>"] + p["<dM H9>"] + p["dM<H10>"] + p["dM<H11>"] - p["E_vii"]) < mp.mpf("1e-25")


def test_one_electron_inputs_give_zero_row():
    r = e7_row.row(mp.mpf(8) / mp.pi, 0, 0, 0)
    assert abs(r["row"]) < mp.mpf("1e-25")
    # and the ion part is the SymPy expression at Z = 2
    ion = mp.mpf(str(sp.N(e7_row.ion_sym().subs(e7_row.ZS, 2), 35)))
    assert abs(r["HeII"]["E_vii"] - ion) < mp.mpf("1e-25")


def test_u_is_linear_in_the_input_u():
    r1 = e7_row.row(mp.mpf("2.3"), mp.mpf("0.02"), mp.mpf("1e-8"), mp.mpf("0"))
    r2 = e7_row.row(mp.mpf("2.3"), mp.mpf("0.02"), mp.mpf("0"), mp.mpf("1e-8"))
    r3 = e7_row.row(mp.mpf("2.3"), mp.mpf("0.02"), mp.mpf("1e-8"), mp.mpf("1e-8"))
    assert abs(r3["u"] - r1["u"] - r2["u"]) < mp.mpf("1e-30")
    h = mp.mpf("1e-12")
    dE = (e7_row.parts(mp.mpf("2.3") + h, mp.mpf("0.02"))["E_vii"]
          - e7_row.parts(mp.mpf("2.3") - h, mp.mpf("0.02"))["E_vii"]) / (2 * h)
    assert abs(abs(dE) * mp.mpf("1e-8") - r1["u"]) < mp.mpf("1e-15")
