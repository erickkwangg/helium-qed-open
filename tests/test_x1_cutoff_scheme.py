"""Tests for task X1, step 5 (helium/derivation/a7-nonradiative/x1/cutoff_scheme.py).

The quadrature machinery (exact K2 integral, exact Laurent coefficients at K1 -> 0, the finite
constant by mpmath) is checked on two integrals with known exact values, one log-divergent with
the H_1 region and one finite with the H_4 half-region; then the scheme-2 result itself (cutoff
independence, agreement with scheme 1 and with PYP20's eq:H7exch, the per-part conversion) and
the committed output.
"""

import importlib.util
import pathlib
import sys

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
X1 = ROOT / "helium" / "derivation" / "a7-nonradiative" / "x1"


def load(name):
    sys.path.insert(0, str(X1))
    spec = importlib.util.spec_from_file_location(name, X1 / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cs = load("cutoff_scheme")
sgi = load("seagull_integrals")
K1, K2 = cs.K1, cs.K2


def test_log_divergent_toy_with_h1_region():
    # int_{|k|>mu} d^3k / (K^3 |k - q|^2), |q| = 1, in units of 4 pi^2 (2pi)^-3 ... i.e. int h dK1:
    # h = ln((1+K)/|1-K|)/K^2 = 2/K + O(K), and int_mu^oo h dK = -2 ln mu + 2 + O(mu) (by parts)
    mult, sing, vals = cs.cut_part(1 / (K1**3 * K2**2), "H_1", dps_list=(30,))
    assert mult == 1 and sing[-1] == 2 and sing[-2] == 0 and sing[-3] == 0
    mp.mp.dps = 30
    assert abs(vals[0] - 2) < mp.mpf(10) ** -25


def test_finite_seagull_remainder_with_h4_half_region():
    # seagull_integrals.finite_remainder: int d^3k1/(2pi)^3 [-1/(K1^2 K2^2 (K1+K2))] trace
    #   = (1 - 22 ln 2)/(15 pi^2), checked there against quadrature in spherical coordinates
    tr, _ = sgi._contractions_d3(K1, K2)
    F = sp.cancel(-tr / (K1**2 * K2**2 * (K1 + K2)))
    mult, sing, vals = cs.cut_part(F, "H_4", dps_list=(30,))
    assert mult == 2 and all(sing[n] == 0 for n in (-3, -2, -1))
    exact = 4 * sp.pi**2 * (1 - 22 * sp.log(2)) / (15 * sp.pi**2)  # int h dK1 = 4 pi^2 int d^3k/(2pi)^3
    mp.mp.dps = 30
    assert abs(mult * vals[0] - mp.mpf(sp.N(exact, 40))) < mp.mpf(10) ** -25


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    path = tmp_path_factory.mktemp("x1cut") / "cutoff_scheme_output.txt"
    return cs.run(path), path


def test_cutoff_drops_out_and_scheme1_is_reproduced(result):
    res, _ = result
    for key in ("b1", "b2", "b3"):
        t = res["totals"][key]
        assert t["mu"] == 0
        assert t["beta"] == cs.SCHEME1[key][1]
        assert sp.simplify(t["sumB_closed"] - t["want_B"]) == 0
        mp.mp.dps = 60
        assert abs(t["diff_num"]) < mp.mpf(10) ** -30
    assert res["contact_mu"] == 0
    assert res["contact_beta"] == -sp.Rational(88, 45)
    assert sp.simplify(res["contact_const"] + sp.Rational(1544, 675)) == 0
    assert res["coefficient"] == sp.Rational(88, 45)
    assert res["K"] == -sp.Rational(193, 165)
    assert res["remainder"] == 0


def test_each_part_converts_as_predicted(result):
    res, _ = result
    for part in ("H_1", "H_4"):
        for key in ("b1", "b2", "b3"):
            assert res["conv"][part][key]["diff"] == 0, (part, key)
            assert res["res"][part][key]["err"] < mp.mpf(10) ** -30


def test_committed_output_matches_a_fresh_run(result):
    _, path = result
    assert path.read_text() == (X1 / "cutoff_scheme_output.txt").read_text()
