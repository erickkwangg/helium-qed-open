"""Task RV3 (review, exploratory): fast checks of the review's scripts against their committed outputs.

The scripts under reviews/RV3/ compute at import and write their outputs only when run as programs,
so importing them here recomputes everything without touching the committed files.
"""

import importlib.util
import json
import pathlib
import subprocess
import sys
from fractions import Fraction

import mpmath as mp
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
DIR = ROOT / "reviews" / "RV3"


_LOADED = {}


def _load(name):
    if name in _LOADED:                  # each script computes at import; run it once per session
        return _LOADED[name]
    old = mp.mp.dps                      # rv3_spin_structure sets 40 digits; restore the caller's precision
    try:
        spec = importlib.util.spec_from_file_location(name, DIR / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    finally:
        mp.mp.dps = old
    _LOADED[name] = mod
    return mod


@pytest.fixture(scope="module")
def spin():
    return _load("rv3_spin_structure")


def test_blind_inputs_agree_with_rv2():
    """Item 1: the blind transcription and RV2's script inputs are the same 19 numbers."""
    res = subprocess.run([sys.executable, str(DIR / "rv3_compare_inputs.py")], capture_output=True, text=True,
                         cwd=ROOT, check=True)
    assert "Agree: 19.  Differ or unmatched: 0." in res.stdout
    assert "table rows compared: 13; same: 13; different: 0" in res.stdout


def test_exact_radial_sums(spin):
    """The closed-form second-order sums: exact values and the two known cases."""
    assert spin.second_order(3, 2, 2, -1) == Fraction(-1, 18)
    assert spin.second_order(3, 2, 2, -2) == Fraction(-14, 3375)
    assert spin.RAD2[3] == (Fraction(-13, 40500), Fraction(1, 3645), Fraction(-17, 229635))
    # the state degenerate with nd does not couple through r^-3 (so no projection is needed)
    assert spin.bracket(spin.u_poly(5, 2), spin.u_poly(5, 4), 5, -3) == 0


def test_dirac_magnetic_factors(spin):
    """Known relativistic factors of the magnetic-dipole radial integral: 2p1/2 47/24, 2p3/2 7/24."""
    for n, k, known in [(2, 1, mp.mpf(47) / 24), (2, -2, mp.mpf(7) / 24)]:
        c = spin.a2_coefficient(lambda a: spin.hfs_ratio(n, k, k, a))
        assert abs(c - known) < 1e-6


def test_model_reproduces_published_J_dependence(spin):
    """Item 3: the model's J dependence of the nonradiative m alpha^6 term against Y20, and the committed JSON."""
    committed = json.loads((DIR / "rv3_spin_structure.json").read_text())["results"]
    bounds = {3: 3.0, 4: 2.5, 5: 1.5, 6: 1.0}                     # kHz
    for n, b in bounds.items():
        res = spin.RES[n]["model_minus_published_kHz"]
        assert max(abs(x) for x in res[1:]) < b, (n, res)
        for x, y in zip(res, committed[str(n)]["model_minus_published_kHz"]):
            assert abs(x - y) < 1e-6
    # the singlet is not reproduced: a short-range term of about 18 kHz remains at 3D
    assert 17.0 < spin.RES[3]["model_minus_published_kHz"][0] < 19.0
    assert spin.RES["summary_3D"]["short_range_scaling_spread"] < 0.06


def test_interval_and_shifts():
    """Items 2, 4, 5: the anchor-free interval and the shift each measurement asks for."""
    anch = _load("rv3_anchors")
    assert abs(float(anch.IV[0] - anch.iv_exp) - 0.14173) < 1e-9
    assert abs(float(anch.same) - 0.06245) < 1e-9
    m = anch.meas
    assert abs(m["LU16+H24"][0] + 0.04725) < 1e-4 and abs(m["HU18+RE18"][0] - 0.09548) < 1e-4
    xb, ub, chi2, dof = anch.fit(["LU16+H24", "DO97", "HU18+RE18"])
    assert dof == 2 and 22.0 < chi2 < 22.6


def test_recoil_frequency_and_dip_centre():
    """Item 2: the recoil frequency of the 588 nm line and the rate-equation centre of the dip."""
    rec = _load("rv3_recoil")
    assert abs(rec.delta - 144.29) < 0.02 and abs(rec.delta_a - rec.delta_b) < 0.05
    assert rec.branch[0] == Fraction(5, 9)
    assert abs(rec.centre(0.0) - 209.8) < 0.2 and abs(rec.centre(3e7) - 85.9) < 0.2
    for gc, num in rec.NUM.items():
        assert abs(num - rec.centre(float(gc))) < 0.5


def test_recoil_what_if_cuts_both_ways():
    """If LU16 already subtracted one recoil, the model's residual error can have either sign."""
    rec = _load("rv3_recoil")
    assert rec.CONS["delta already taken off, 3e7"]["b_kHz"] < -50 < 50 < rec.CONS["delta already taken off, 0"]["b_kHz"]
    assert abs(rec.CONS["delta"]["interval_th_minus_exp"]) < 0.01


def test_recoil_model_for_lu16_procedure():
    """Owner's reading of LU16: cells at 100, 150, 200 mTorr, straight line to zero pressure, no recoil correction.

    The model then puts the printed frequency 0.12 to 0.21 MHz too high, which removes the 3D conflict."""
    rec = _load("rv3_recoil")
    mid = rec.LU16_PROC["all of the broadening"]["b_kHz"]
    assert 150 < mid < 162
    # equal split at a common rate is the same function as the one-rate model
    assert abs(rec.centre2(3e7, 3e7) - rec.centre(3e7)) < 1e-9
    # within the bound set by the measured broadening the displacement stays positive and of the order of delta
    inside = [v["b_kHz"] for k, v in rec.SPLIT.items() if sum(float(t) for t in k.split(",")) <= 2.0]
    assert 0.8 * rec.delta < min(inside) and max(inside) < 1.5 * rec.delta
    # no loss at all is the collisionless centre, whatever the pressures
    assert abs(rec.SPLIT["0,0"]["b_kHz"] - rec.centre(0.0)) < 1e-6
    row = rec.CONS["LU16's procedure (owner's reading)"]
    assert abs(row["interval_th_minus_exp"]) < 0.031           # conflict gone within its uncertainty
    assert row["chi2"] < 3 and 0.08 < row["x_common"] < 0.11
    assert rec.SIG["LU16's procedure (owner's reading)"]["published, x = 0"]["sigma_with_theory"] > 3
    # LU16's 26 kHz statistical line is the intercept uncertainty of the three-point pressure fit
    assert abs(rec.u_int_lu16 - 26.0) < 1.5


def test_hu18_extrapolations_refit():
    """Item 2: HU18's extrapolations fitted again from the points of its figures (the read-out checks are
    assertions inside the script)."""
    hu = _load("rv3_hu18_refit")
    pub = hu.RESULT["published_minus_f0_before_SOD"]
    assert abs(pub - 15.8) < 1e-9
    assert abs(hu.c_a - pub) < 2.5 and abs(hu.c_b - pub) < 2.5 and abs(hu.GLOBAL["C"]["F"] - pub) < 2.5
    assert abs(hu.s_a - 0.927) < 0.002 and abs(hu.us_a - 0.092) < 0.002          # the paper's 927(92) kHz/Torr
    assert 15.0 < hu.GLOBAL["C"]["u_F"] < 16.5 and 9.5 < hu.birge * hu.GLOBAL["C"]["u_F"] < 11.0
    assert abs(hu.c_b - hu.GLOBAL["C"]["F"]) < 0.05                              # two steps = one fit
    assert 1.4 < min(hu.ratio) and max(hu.ratio) < 1.8                           # the bars of its Fig. 4 are too short
    assert hu.GLOBAL["A"]["chi2"] > 60 and hu.GLOBAL["C"]["chi2"] < 8
    assert 0.3 < hu.broad < 0.6                                                  # MHz: the line at 15 W is hardly wider
    sat = hu.SAT
    assert abs(sat["closed_error_at_allowed_broadening_kHz"]) < 6 and abs(sat["open_error_at_allowed_broadening_kHz"]) < 6
    assert sat["open_broadening_for_conflict_MHz"] > 10


def test_report_numbers_match_outputs():
    """Every number of REPORT.md that the check knows about is the number the scripts produced."""
    chk = _load("rv3_check_report")
    failed = [c for c in chk.checks if not c[2]]
    assert not failed, failed
