"""Tests for N6 step 2, low-excitation part (helium/derivation/n6/n6_lowenergy.py).

Exploratory (DEVIATIONS.md D-010).  They check the exact ingredients again, the committed numbers for
consistency, and recompute one helium case (2^3S, Omega = 6) from the wave function.
"""
import json
import math
import os
import sys

import mpmath as mp
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
N6 = os.path.join(ROOT, "helium", "derivation", "n6")
sys.path.insert(0, N6)
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

ALPHA = 1 / 137.035999084


@pytest.fixture(scope="module")
def data():
    return json.load(open(os.path.join(N6, "n6_lowenergy.json")))


@pytest.fixture(scope="module")
def low():
    old = mp.mp.dps
    import n6_lowenergy
    yield n6_lowenergy
    mp.mp.dps = old


def test_exact_ingredients(low):
    old = mp.mp.dps
    try:
        res = low.part_A()
    finally:
        mp.mp.dps = old
    assert res["R_independent_coefficient"] == "-2/3"
    assert res["CT_share_of_R_independent_term"] == "1/32"
    assert abs(res["D3_2s_times_8"] - (8 / 3) * (5 / 4 - 2 * math.log(2))) < 1e-14


def test_validation_on_2s(data):
    B = data["B"]
    # the difference of the divergent third moments, from the exact oscillator strengths, equals the density integral
    assert abs(float(B["extrapolated"]) - float(B["exact"])) < 1e-9
    assert abs(float(B["exact"]) - (8 / 3) * (5 / 4 - 2 * math.log(2))) < 1e-12
    # partial sums approach it from above like W^(-1/2)
    vals = [float(v) for _, v in B["moment_rows"]]
    assert vals == sorted(vals, reverse=True) and vals[-1] > float(B["exact"])
    # the leading-order form overestimates the full fold, more so at larger s
    ratios = [c["ratio"] for c in B["calibration"]]
    assert all(0.2 < r < 1 for r in ratios) and ratios == sorted(ratios, reverse=True)
    assert abs(ratios[0] - 0.876) < 2e-3


def test_committed_helium_numbers(data):
    for name, sign in (("2^3S", +1), ("2^3P", -1)):
        recs = data["C"]["states"][name]
        last, prev = recs[-1], recs[-2]
        assert last["omega"] == 10 and prev["omega"] == 8
        assert abs(last["norm_rel_err"]) < 1e-11 and abs(last["inv_r_rel_err"]) < 1e-11
        assert abs(last["cusp_eps"]) < 1e-4
        d3 = 2 / 3 * (last["A_core"] + 2 * last["Q10"] - 8 * last["Q18"])
        assert abs(d3 - last["D3"]) < 1e-12
        assert abs(last["dE_leading"] + 2 / 3 * ALPHA * d3) < 1e-14
        # T-class terms plus cross terms give the total-momentum form, where the e-e force cancels
        assert abs(last["D3"] + last["cross"] - 2 / 3 * (last["A_core"] + 8 * last["C12"])) < 1e-12
        assert sign * last["dE_leading"] > 0 and abs(last["dE_leading"]) < 0.005
        assert abs(last["dE_leading"] - prev["dE_leading"]) < 2e-4
        assert abs(sum(last["A_core_split_r_lt_0.1_0.5_1.5_4_inf"]) - last["A_core"]) < 1e-10
    s = data["C"]["summary"]
    assert abs(s["2^3S"]["dE_leading"] - 0.0034) < 2e-4
    assert abs(s["2^3P"]["dE_leading"] + 0.0016) < 2e-4


def test_recompute_23S_omega6(low, data):
    h3 = low.load_h3()["2^3S"]
    rec = low.helium_state("2^3S", 6, h3)
    ref = [r for r in data["C"]["states"]["2^3S"] if r["omega"] == 6][0]
    assert abs(rec["norm_rel_err"]) < 1e-11
    assert abs(rec["A_core"] - ref["A_core"]) < 1e-8
    assert abs(rec["C12"] - ref["C12"]) < 1e-10
    # sanity of the size: a He+-like 2s outer orbital with the same density at the nucleus would give
    # (Z^6/2)(5/4 - 2 ln 2) n_out(0)/(Z^3/(8 pi)), n_out(0) = n(0) - 2 Z^3/pi/2 ... same sign and order of magnitude
    n_out0 = rec["n0"] - 8 / math.pi
    model = 4 * 4 * math.pi * n_out0 * 2 * (5 / 4 - 2 * math.log(2))
    assert model < 0 and 0.5 < rec["A_core"] / model < 1.5


def test_leading_term_bounds_the_full_function():
    """rho(x)/(-(2 pi/3) x) falls monotonically from 1 to 0: the leading order overestimates every excitation."""
    import n6_spectral as spec
    old = mp.mp.dps
    try:
        mp.mp.dps = 30
        ratios = []
        for k in range(-16, 17):
            x = mp.mpf(10)**(mp.mpf(k) / 4)
            ratios.append(float(spec.rho(x) / (-(2 * mp.pi / 3) * x)))
    finally:
        mp.mp.dps = old
    assert all(0 < r < 1 for r in ratios)
    assert all(a > b for a, b in zip(ratios[:-1], ratios[1:]))
    assert abs(ratios[0] - 1) < 1e-3 and ratios[-1] < 1e-3
    assert abs(ratios[12] - 0.8773) < 1e-3 and abs(ratios[16] - 0.5519) < 1e-3
