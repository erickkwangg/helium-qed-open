"""Task RV4 (review, exploratory): fast checks of the review's scripts and committed outputs.

The heavy scripts (rv4_saturation.py, rv4_lu16.py, the full rv4_recheck.py) are not re-run here;
tests/test_rv4_review_slow.py re-runs what can be re-run in a few minutes.  This file recomputes the
decisive small pieces from scratch and checks that the committed JSON files agree with each other.
"""

import importlib.util
import json
import math
import pathlib
import re
from decimal import Decimal

import numpy as np
import pytest
import sympy as sp
from sympy.physics.wigner import wigner_6j

ROOT = pathlib.Path(__file__).resolve().parents[1]
DIR = ROOT / "reviews" / "RV4"

_LOADED = {}


def _load(name):
    if name not in _LOADED:
        spec = importlib.util.spec_from_file_location(name, DIR / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _LOADED[name] = mod
    return _LOADED[name]


def _json(name):
    return json.loads((DIR / name).read_text())


@pytest.fixture(scope="module")
def rc():
    return _load("rv4_recheck")


def test_branching_of_3_3D1_exact():
    """LS coupling: 3 3D1 -> 2 3P0,1,2 = 5/9, 5/12, 1/36 (exact), and 3 3D2,3 never reach 2 3P0."""
    def strength(Ju, Jl, L=2, Lp=1, S=1):
        return (2 * Ju + 1) * (2 * Jl + 1) * wigner_6j(L, Ju, S, Jl, Lp, 1) ** 2

    def branching(Ju):
        s = [strength(Ju, Jl) if abs(Ju - Jl) <= 1 else sp.Integer(0) for Jl in (0, 1, 2)]
        return [sp.nsimplify(x / sum(s)) for x in s]

    assert branching(1) == [sp.Rational(5, 9), sp.Rational(5, 12), sp.Rational(1, 36)]
    assert branching(2) == [0, sp.Rational(3, 4), sp.Rational(1, 4)]
    assert branching(3) == [0, 0, 1]


def test_recoil_frequency(rc):
    """delta = h nu^2 / (2 M c^2) = 144.29 kHz for the 588 nm line."""
    assert abs(1e3 * rc.DELTA - 144.29) < 0.005
    assert abs(_json("rv4_lu16.json")["delta_kHz"] - 1e3 * rc.DELTA) < 1e-6


def test_transit_through_the_beam_is_slow(rc):
    """REPORT section 2.4: at the most probable speed (300 K) an atom crosses the 3.5 mm beam in about 3 microseconds,
    some 30 lifetimes of 2 3P0 (98 ns), so the steady-state treatment at the local intensity holds."""
    v = math.sqrt(2 * 1.380649e-23 * 300.0 / rc.M_HE4)
    t = 3.5e-3 / v
    assert 1100 < v < 1130 and 3.0e-6 < t < 3.3e-6 and 30 < t / 98e-9 < 34


def test_three_components_on_the_grid(rc):
    """Rate equations with the recoil put in by hand: hole at +delta (weight 1/Ga), peak at -delta (1/Gb),
    returned atoms centred at 0 (weight -beta gb/(Ga Gb)).  Nothing is taken from the first run's formula."""
    d, gab = 2.0, 0.2                                   # a resolved line; the grid step is a third of the half-width
    g = rc.Grid(d, n=1 << 15, per_delta=32)
    Ga, Gb, bg = 0.7, 2.9, 1.305
    D = np.linspace(-d - 12.0, d + 12.0, 1201)
    P3 = np.array([g.signal(float(x), Ga, Gb, gab, bg, parts=True) for x in D])
    area = [np.trapezoid(P3[:, i], D) for i in range(3)]
    mean = [np.trapezoid(D * P3[:, i], D) / area[i] for i in range(3)]
    assert abs(area[1] / area[0] - Ga / Gb) < 3e-3
    assert abs(area[2] / area[0] + bg / Gb) < 3e-3
    assert abs(mean[0] / d - 1) < 0.03 and abs(mean[1] / d + 1) < 0.03 and abs(mean[2] / d) < 1e-6
    assert area[0] > 0 and area[1] > 0 and area[2] < 0          # hole and peak deepen the dip, the return fills it


def test_radiative_centre_and_limits(rc):
    """Helium's radiative rates: one fitted Lorentzian sits 1.453 delta above nu0; the task's three limits."""
    g = rc.Grid(rc.DELTA, n=1 << 14, per_delta=4)
    gab = 0.5 * (rc.GA_RAD + rc.GB_RAD)
    b, w = rc.fitted_b(g, Ga=rc.GA_RAD, Gb=rc.GB_RAD, gab=gab, beta_gb=rc.BETA * rc.GB_RAD)
    form = (rc.GB_RAD - rc.GA_RAD) / (rc.GA_RAD + rc.GB_RAD - rc.BETA * rc.GB_RAD)
    assert abs(form - 1.4537) < 1e-4
    assert abs(b - form) < 3e-3
    assert abs(w - 2 * gab) < 0.02
    b_sym, _ = rc.fitted_b(g, Ga=3.0, Gb=3.0, gab=gab, beta_gb=0.0)
    assert abs(b_sym) < 1e-6                                    # symmetric doublet
    b_hole, _ = rc.fitted_b(g, Ga=rc.GA_RAD, Gb=400.0, gab=gab, beta_gb=0.0)
    assert abs(b_hole - (400 - rc.GA_RAD) / (400 + rc.GA_RAD)) < 3e-3 and b_hole > 0.99       # lower-level hole alone -> +delta


def test_loss_model_and_lu16_line_against_first_run(rc):
    """LU16's procedure on the loss model, recomputed on the grid, against the first run's formula values."""
    first = _json("rv4_lu16.json")
    g = rc.Grid(rc.DELTA, n=1 << 14, per_delta=4)
    for eta, ref in ((0.5, first["strong_grid"]["0.50,0.00"]["b0"]), (1.0, first["strong_grid"]["1.00,0.00"]["b0"])):
        bs = []
        for P in rc.PRESS:
            Ga = rc.GA_RAD + eta * rc.BROAD * P
            Gb = rc.GB_RAD + (1 - eta) * rc.BROAD * P
            bs.append(rc.fitted_b(g, Ga=Ga, Gb=Gb, gab=0.5 * (rc.W0 + rc.BROAD * P), beta_gb=rc.BETA * rc.GB_RAD)[0])
        assert abs(rc.line3(bs)[0] - ref) < 1e-3
    # any split of the broadening taken as loss keeps b between 119 and 211 kHz
    vals = [1e3 * rc.DELTA * v["b0"] for v in first["strong_grid"].values()]
    assert 119 < min(vals) < 121 and 209 < max(vals) < 211


def test_committed_recheck_agrees_with_first_run():
    """rv4_recheck.json (grid, this run) against rv4_lu16.json (formulas, first run)."""
    r = _json("rv4_recheck.json")
    for row in r["loss"].values():
        assert abs(row["b0"] - row["first_run_b0"]) < 3e-4
    assert r["kernel"]["worst_lorentz_kHz"] < 0.3
    assert abs(r["resolved"]["peak_over_hole"] - r["resolved"]["Ga_over_Gb"]) < 1e-3
    assert abs(r["resolved"]["back_over_hole"] - r["resolved"]["minus_beta_gb_over_Gb"]) < 1e-3
    assert abs(r["inhomogeneous"]["b0_inhom"] - r["inhomogeneous"]["b0_hom"]) < 0.01      # under 1.5 kHz
    assert r["table3d_vs_first_run"] < 1e-6
    assert abs(r["shares"]["eta"][0] - 0.39) < 0.005 and abs(r["shares"]["eta"][1] - 0.021) < 0.003
    # rates of the two levels given separately (the non-additive choices), grid against formula
    sep = r["loss_separate_rates"]
    with_ref = [row for row in sep.values() if row["first_run_b0"] is not None]
    assert len(with_ref) == 3
    for row in with_ref:
        assert abs(row["b0"] - row["first_run_b0"]) < 5e-4
        assert 149 < 144.29 * row["b0"] < 154
    other = [row for row in sep.values() if row["first_run_b0"] is None]
    assert len(other) == 1 and 6 < 144.29 * (other[0]["b0"] - r["loss"]["0.3900"]["b0"]) < 8      # 13.15 ns: +7 kHz


def test_3d_arithmetic_from_rv3_inputs():
    """x per route and the interval, in exact decimals from RV3's blind inputs; the table's rows."""
    inp = json.loads((ROOT / "reviews" / "RV3" / "rv3_inputs_blind.json").read_text())["inputs"]
    v = {k: Decimal(e["value"]) for k, e in inp.items() if e.get("value")}
    x_lu = v["C25_EI_2_3S1_exp"] - v["H24_nu_2_3S1_2_3P0"] - v["LU16_nu_2_3P0_3_3D1"] - v["Y20_EI_3_3D1_theory"]
    x_do = v["C25_EI_2_3S1_exp"] - v["DO97_nu_2_3S1_3_3D1"] - v["Y20_EI_3_3D1_theory"]
    x_hu = v["C25_EI_2_3S1_exp"] - v["RE18_nu_2_3S1_2_1S0"] - v["HU18_nu_2_1S0_3_1D2"] - v["Y20_EI_3_1D2_theory"]
    assert (x_lu, x_do, x_hu) == (Decimal("-0.04725"), Decimal("0.0152"), Decimal("0.09548"))
    conflict = v["Y20_interval_3_1D2_3_3D1_theory"] - (v["HU18_nu_2_1S0_3_1D2"] + v["RE18_nu_2_3S1_2_1S0"]
                                                       - v["H24_nu_2_3S1_2_3P0"] - v["LU16_nu_2_3P0_3_3D1"])
    assert conflict == Decimal("0.14173")
    t = _json("rv4_3d_table.json")
    r0 = t["rows"]["none (as published)"]
    assert abs(r0["x_LU16"] - float(x_lu)) < 1e-6 and abs(r0["x_HU18"] - float(x_hu)) < 1e-6
    assert abs(r0["interval_th_minus_exp"] - float(conflict)) < 1e-6
    assert abs(r0["chi2"] - 22.28) < 0.01
    # the corrected row, recomputed here
    b = _json("rv4_lu16.json")["b_kHz"]
    head = t["rows"]["this review, middle +- u"]
    u_lu = math.sqrt(0.028**2 + 0.00086**2 + (b["u"] / 1e3) ** 2)
    xs = [float(x_lu) + b["mid"] / 1e3, float(x_do), float(x_hu)]
    us = [u_lu, 0.056, math.hypot(0.013, 0.0002)]
    w = [1 / s**2 for s in us]
    m = sum(wi * xi for wi, xi in zip(w, xs)) / sum(w)
    chi2 = sum(wi * (xi - m) ** 2 for wi, xi in zip(w, xs))
    assert abs(head["x_common"] - m) < 1e-6 and abs(head["chi2"] - chi2) < 1e-4
    assert abs(head["interval_th_minus_exp"] - (float(conflict) - b["mid"] / 1e3)) < 1e-6     # the table works in doubles (MHz)


def test_final_b_is_what_the_outputs_say():
    """b and u are the middle and half-width of the stated range; the range sits inside the loss-model bounds."""
    j = _json("rv4_lu16.json")
    b = j["b_kHz"]
    assert abs(b["mid"] - 0.5 * (b["low"] + b["high"])) < 1e-9 and abs(b["u"] - 0.5 * (b["high"] - b["low"])) < 1e-9
    assert b["set_low"] >= b["low"] and b["set_high"] <= b["high"]
    assert 119 < b["low"] < b["central_model"] < b["high"] < 211
    lo, hi = j["saturation_ratio_range"]
    assert 0.99 < lo < hi < 1.08
    assert j["b_perpendicular_kHz"] > 250                       # crossed polarizations would be a different answer


def test_rate_equations_show_no_power_dependence():
    """Second run: with populations only, the fitted centre does not move with the light power."""
    r = _json("rv4_recheck_power.json")
    assert abs(r["weak"]["b"] - r["weak"]["formula"]) < 1e-3
    lo, hi = r["factor_range"]
    assert 0.997 < lo <= hi < 1.003
    for rows in r["local"].values():
        b = [row["b"] for row in rows]
        assert max(b) - min(b) < 3e-3


def test_master_equation_on_a_small_ladder():
    """Second run, third code path: the whole density matrix on a momentum ladder (generic master equation, dense
    algebra) gives the closed form's two resolved peaks; the stronger one is at +delta (lower, longer-lived level)."""
    dm = _load("rv4_recheck_dm")
    delta, Ga, Gb, gphi, bg = 1.5, 0.6, 1.1, 0.15, 0.5
    lad = dm.Ladder(7, Ga, Gb, gphi, bg)
    gab = 0.5 * (Ga + Gb) + gphi
    vals = {}
    for D in (-delta, +delta):
        x = dm.cross_term(lad, D, delta, 16, 0.004)
        ref = dm.formula(D, delta, Ga, Gb, gab, bg)
        assert abs(x / ref - 1) < 3e-3, (D, x, ref)
        vals[D] = x
    assert vals[+delta] < vals[-delta] < 0               # both are dips; the one at +delta is deeper


def test_first_solver_against_dense_master_equation_at_strong_fields():
    """The first run's element-wise solver and the second run's dense master equation, written independently,
    give the same upper-level population to all orders in both fields (one ladder, same rates)."""
    dm = _load("rv4_recheck_dm")
    gobe = _load("rv4_gobe")
    N, delta, Ga, Gb, gab, bg = 6, 0.4, 0.5, 1.4, 1.1, 0.6
    lad = dm.Ladder(N, Ga, Gb, gab - 0.5 * (Ga + Gb), bg)
    G = gobe.Gobe(N, 2 * N, delta, Ga, Gb, gab, bg)
    for D, g1, g2 in ((0.25, 0.3, 0.3), (-0.6, 1.1, 0.8), (0.0, 1.7, 1.7)):
        a = G.fluorescence(D, g1, g2)
        b = lad.upper_population(D, delta, 0.0, g1, g2)
        assert abs(a / b - 1) < 1e-10, (D, g1, g2, a, b)


def test_committed_master_equation_and_solver_checks():
    """Committed outputs of rv4_recheck_dm.py, rv4_recheck_sampling.py and rv4_recheck_convergence.py."""
    d = _json("rv4_recheck_dm.json")
    assert d["resolved"]["worst"] < 5e-4 and d["helium_ratios"]["worst"] < 3e-3 and d["symmetric"]["worst"] < 5e-4
    assert d["symmetric_asymmetry"] < 1e-9 and abs(d["symmetric"]["cog_over_delta"]) < 1e-9
    conv = d["convergence_in_offsets"]
    assert abs(conv["6"]) > 0.05 and abs(conv["24"]) < 1e-3        # a coarse velocity sum leaves a spurious term
    s = _json("rv4_recheck_sampling.json")
    assert -0.025 < s["1.000|4.0"]["centre_ratio_minus_1"] < -0.012     # the first run's check B2 at recoil x 4
    assert abs(s["1.000|2.0"]["centre_ratio_minus_1"]) < 1e-3
    assert s["worst_in_tables"] < 2e-3
    assert s["strong_field_worst"] < 1e-9                            # the two solvers agree at any light power
    c = _json("rv4_recheck_convergence.json")
    assert c["worst_change"] < 1e-3


def test_crossed_polarizations_on_a_small_ladder():
    """Beams polarized at right angles (three-level master equation, second run): the lower level's hole and the
    returned atoms only; the upper level's peak at -delta, present for parallel beams, is absent."""
    cr = _load("rv4_recheck_crossed")
    delta, Ga, Gb, gphi, bg = 1.5, 0.6, 1.1, 0.15, 0.5
    gab = 0.5 * (Ga + Gb) + gphi
    lad = cr.VLadder(4, Ga, Gb, gphi, bg)
    peak = abs(cr.formula(delta, delta, Ga, Gb, gab, bg))
    for D in (-delta, +delta):
        x = cr.cross_term(lad, D, delta, 12, 0.004)
        assert abs(x - cr.formula(D, delta, Ga, Gb, gab, bg)) < 2e-3 * peak, (D, x)
        if D < 0:
            assert x > 0 > cr.formula(D, delta, Ga, Gb, gab, bg, peak=1.0)      # no dip at -delta
    c = _json("rv4_recheck_crossed.json")
    assert c["resolved"]["worst"] < 5e-4 and c["with_zx_decay"]["worst"] < 5e-4
    assert c["resolved"]["worst_against_parallel_form"] > 0.3
    assert c["agrees_with_hole_and_return"] is True
    # the centre of gravity of hole and return, and the number the LU16 model quotes for this case
    assert abs(c["b_perp_over_delta_radiative"] - 2.25) < 2e-3
    assert abs(_json("rv4_lu16.json")["b_perpendicular_kHz"] - 288) < 1.0


def test_recoil_of_the_2013_singlet_lines(rc):
    """Item 5: h nu^2/(2 M c^2) for 2 1S0 - 2 1P1 (145 622 892.886 MHz) and 2 1P1 - 3 1D2 (448 791 399.113 MHz)."""
    k = rc.H_PLANCK / (2 * rc.M_HE4 * rc.C_LIGHT**2)
    d1 = k * (145622892.886e6) ** 2 / 1e3
    d2 = k * (448791399.113e6) ** 2 / 1e3
    assert abs(d1 - 11.76) < 0.01 and abs(d2 - 111.71) < 0.01


def test_report_quotes_the_outputs():
    """The headline numbers of REPORT.md are the ones in the JSON outputs."""
    rep = (DIR / "REPORT.md").read_text()
    j = _json("rv4_lu16.json")
    t = _json("rv4_3d_table.json")
    b = j["b_kHz"]
    head = t["rows"]["this review, middle +- u"]
    r0 = t["rows"]["none (as published)"]
    wanted = [
        f"{b['mid']:.0f} ± {b['u']:.0f} kHz",
        f"{b['low']:.0f} to {b['high']:.0f} kHz",
        f"{b['central_model']:.0f} kHz",
        f"{head['x_common']:+.3f}({1e3 * head['u_x_common']:.0f})".replace("+", "+"),
        f"{head['chi2']:.1f}",
        f"{r0['chi2']:.1f}",
        f"{head['interval_th_minus_exp']:+.3f}".replace("-", "−"),
        f"{head['x_LU16']:+.3f}",
        f"{510059755.352 - b['mid'] / 1e3:,.3f}".replace(",", " ") + f"({math.hypot(28.0, b['u']):.0f}) MHz",
    ]
    for s in wanted:
        assert s in rep, s
    assert re.search(r"exploratory", rep, re.I)
