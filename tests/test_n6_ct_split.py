"""Tests for N6, class CT's part of the remainder by core excitation energy (helium/derivation/n6/n6_ct_split.py).

Exploratory (DEVIATIONS.md D-010).  They run the exact part again (kernel split, closed form against quadrature,
series), recompute the fold, and check the committed numbers against N1's and run 1's.
"""
import json
import os
import sys

import mpmath as mp
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
N6 = os.path.join(ROOT, "helium", "derivation", "n6")
sys.path.insert(0, N6)


@pytest.fixture(scope="module")
def data():
    return json.load(open(os.path.join(N6, "n6_ct_split.json")))


@pytest.fixture(autouse=True)
def _restore_precision():
    old = mp.mp.dps          # the script sets mpmath's global precision; leave it as it was
    yield
    mp.mp.dps = old


def test_exact_part():
    import n6_ct_split
    res = n6_ct_split.part_a()
    assert res["ct_share_of_u2_u4_u5_u6"] == ["1", "1/4", "1/11", "1/32"]
    assert res["closed_form_vs_quadrature"] < 1e-18
    assert res["series"].startswith("pi/(2x^3) - 2/(3x^2) + pi/(8x)")
    # the far zone of the total to two more orders; 23/4 is the coefficient printed in arXiv:1007.1440v1 (ion-asymp)
    assert res["far_zone_total"] == "(11/4)/x^4 - (3 pi/2)/x^5 + (23/4)/x^6"
    assert abs(res["far_zone_x6_numeric_at_400"] - 23 / 4) < 1e-3


def test_per_excitation_function():
    """rho_CT is the closed form minus its alpha^4 ... alpha^7 terms: -(pi/48) x at small x, minus those terms at large x."""
    import n6_ct_split as c
    import n6_spectral as ns
    mp.mp.dps = 30
    for x in ("1e-5", "1e-3"):
        x = mp.mpf(x)
        assert abs(c.rho_ct(x) / x + mp.pi / 48) < 20 * x * abs(mp.log(x))
    x = mp.mpf(10)**6
    assert abs(c.rho_ct(x) + c.sub_ct(x)) < mp.mpf(10)**-20          # g_CT ~ 4/x^4
    # class CT is a small, same-sign part of the total at every x
    for x in ("0.01", "0.3", "1", "10", "1000"):
        x = mp.mpf(x)
        ratio = c.rho_ct(x) / ns.rho(x)
        assert 0 < ratio < mp.mpf("0.12"), (x, ratio)


def test_committed_numbers_and_recomputation(data):
    import n6_ct_split
    new = n6_ct_split.part_b()
    for st, total, ct in (("2^3S", -3.646486, -0.220625), ("2^3P", -3.402550, -0.205982)):
        rec = data["B"][st + "_omega10"]
        assert abs(rec["total"]["remainder_alpha7m"] - total) < 2e-6          # run 1's value (P-058), N1 and N1c
        assert abs(rec["CT"]["remainder_alpha7m"] - ct) < 2e-6
        assert abs(new[st + "_omega10"]["CT"]["remainder_alpha7m"] - rec["CT"]["remainder_alpha7m"]) < 1e-9
        share = rec["CT"]["remainder_alpha7m"] / rec["total"]["remainder_alpha7m"]
        assert abs(share - 0.0605) < 0.0005
        # the low excitations carry less of class CT's part than of the total
        low_ct = rec["CT"]["cumulative_share_below_w"]["10"]
        low_all = rec["total"]["cumulative_share_below_w"]["10"]
        assert 0.075 < low_ct < 0.09 and 0.125 < low_all < 0.135
        assert abs(rec["CT"]["below_10_alpha7m"] - low_ct * rec["CT"]["remainder_alpha7m"]) < 1e-9
        assert abs(rec["CT"]["below_10_alpha7m"]) < 0.02
        assert abs(sum(rec["CT"]["by_region_r2_lt2_2to4_gt4"]) - rec["CT"]["remainder_alpha7m"]) < 1e-9
    # N1's value for classes T and SS with the 2^3S weight (RV1's model): -3.426
    s = data["B"]["2^3S_omega10"]
    assert abs(s["total"]["remainder_alpha7m"] - s["CT"]["remainder_alpha7m"] - (-3.426)) < 5e-4
    assert abs(data["B"]["2^3S_ct_change_omega_8_to_10"]) < 1e-6
