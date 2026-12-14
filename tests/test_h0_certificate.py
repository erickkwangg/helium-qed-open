"""Checks of the H-0 critical-charge certificate (task R1).

The stored certificate (helium/h0/certificate.json) must hold in exact rational
arithmetic; altered versions of it must fail; and the search pipeline must
produce a valid certificate on a small basis from scratch.
"""

import copy
import pathlib
import sys
from fractions import Fraction

import pytest

ROOT = pathlib.Path(__file__).resolve().parent.parent
H0 = ROOT / "helium" / "h0"
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(H0))

import certify  # noqa: E402
import check_certificate as cc  # noqa: E402
from integrals import to_fmpq  # noqa: E402

CONTRACT = Fraction(9111, 10000)


@pytest.fixture(scope="module")
def stored():
    data, margin_text = cc.load(H0 / "certificate.json")
    result = cc.check(data, margin_text)
    return data, margin_text, result


def margin_at(result, z):
    zq = to_fmpq(z)
    return -zq * zq / 2 - result["components"].at(zq)


def test_stored_certificate_holds(stored):
    data, margin_text, result = stored
    assert result["passed"]
    assert result["norm_positive"] and result["charge_below_contract"] and result["margin_positive"]
    assert result["margin_matches_file"]
    assert result["Z_star"] == Fraction(455514113, 500000000)  # 0.911028226
    assert result["Z_star"] < CONTRACT
    assert result["n_functions"] == 355
    assert data["Z_star_decimal"] == "0.911028226"


def test_contract_value_is_fixed_in_code_not_read_from_file(stored):
    assert cc.CONTRACT == certify.CONTRACT == CONTRACT
    data, _, result = stored
    lying = copy.deepcopy(data)
    lying["contract"] = "1/1"
    lying["Z_star"] = "9111/10000"  # not below the contract, whatever the file says
    altered = cc.check(lying, comps=result["matrices"])
    assert altered["margin_positive"]  # the trial function binds at 0.9111 too
    assert not altered["charge_below_contract"] and not altered["passed"]


def test_stored_summaries_match_exact_values(stored):
    data, _, result = stored
    summary = data["summary_decimal"]
    R = result["components"]
    assert summary["margin"] == certify.decimal_str(result["margin"], 20)
    assert summary["rayleigh_quotient_at_Z_star"] == certify.decimal_str(result["quotient"], 30)
    assert summary["threshold_at_Z_star"] == certify.decimal_str(result["threshold"], 30)
    assert summary["t_over_s"] == certify.decimal_str(R.t / R.s, 30)
    assert summary["v_over_s"] == certify.decimal_str(R.v / R.s, 30)
    assert summary["w_over_s"] == certify.decimal_str(R.w / R.s, 30)
    # the margin is about 1.8e-10 hartree
    assert Fraction(1, 10**10) < Fraction(int(result["margin"].p), int(result["margin"].q)) < Fraction(1, 10**9)


def test_trial_function_basics(stored):
    """Electron repulsion is a positive operator (used in the monotonicity step), and the
    trial function binds on an interval of charges that contains [Z*, 0.9111]."""
    _, _, result = stored
    R = result["components"]
    assert R.s > 0 and R.w > 0 and R.v > 0
    for z in (result["Z_star"], Fraction(91103, 100000), Fraction(9111, 10000), Fraction(1)):
        assert margin_at(result, z) > 0


def test_altered_certificates_fail(stored):
    data, margin_text, result = stored
    comps = result["matrices"]
    # 1. Z* lowered by 2e-9, below the trial function's own threshold charge (0.91102822526...).
    lowered = copy.deepcopy(data)
    lowered["Z_star"] = "911028224/1000000000"
    out = cc.check(lowered, comps=comps)
    assert not out["margin_positive"] and not out["passed"]
    # 2. Sign of the largest coefficient flipped.
    flipped = copy.deepcopy(data)
    k = max(range(len(data["coefficients"])), key=lambda i: abs(Fraction(data["coefficients"][i])))
    flipped["coefficients"][k] = str(-Fraction(flipped["coefficients"][k]))
    out = cc.check(flipped, comps=comps)
    assert not out["margin_positive"] and not out["passed"]
    # 3. A small coefficient perturbed by 1e-6 relative to the largest one.
    nudged = copy.deepcopy(data)
    nudged["coefficients"][0] = str(Fraction(nudged["coefficients"][0]) + Fraction(1, 10**6))
    out = cc.check(nudged, comps=comps)
    assert not out["passed"]
    # 4. Stored exact margin altered.
    wrong = str(Fraction(margin_text) + Fraction(1, 10**40))
    out = cc.check(data, wrong, comps=comps)
    assert out["margin_positive"] and not out["margin_matches_file"] and not out["passed"]


@pytest.mark.parametrize(
    "field, index, value",
    [("functions", 3, [0, 0, 1, "-19/20", "1/2"]),  # negative exponent
     ("functions", 3, [0, 0, -1, "19/20", "1/2"]),  # negative power
     ("functions", 3, [0, 0, 1.0, "19/20", "1/2"]),  # non-integer power
     ("coefficients", 3, 0.5)],  # float instead of an exact rational string
)
def test_malformed_input_is_rejected(stored, field, index, value):
    data, _, _ = stored
    bad = copy.deepcopy(data)
    bad[field][index] = value
    with pytest.raises(ValueError):
        cc.check(bad)


def test_coefficient_count_must_match(stored):
    data, _, _ = stored
    bad = copy.deepcopy(data)
    bad["coefficients"] = bad["coefficients"][:-1]
    with pytest.raises(ValueError):
        cc.check(bad)


def test_pipeline_on_small_basis():
    """The whole search runs from scratch on a 165-function basis and certifies a charge below 0.9111."""
    result = certify.certify(certify.SMALL_BASIS, log=lambda *args: None)
    assert result["passed"]
    assert result["Z_star"] == Fraction(455518929, 500000000)  # 0.911037858
    assert result["Z_star"] < CONTRACT
    assert result["margin"] > 0


def test_coefficients_are_stored_exactly(stored):
    """Each stored coefficient is a terminating decimal with at most 40 significant digits,
    and the largest one is exactly 1 (the normalization used by certify.py)."""
    data, _, _ = stored
    values = [Fraction(c) for c in data["coefficients"]]
    assert max(abs(v) for v in values) == 1
    for text in data["coefficients"]:
        digits = text.lstrip("-").replace(".", "").lstrip("0")
        assert "/" not in text and len(digits) <= 40


def test_decimal_helpers():
    assert certify.decimal_str(Fraction(1, 3), 5) == "3.3333e-1"
    assert certify.decimal_str(Fraction(-2, 3), 3) == "-6.67e-1"
    assert certify.decimal_str(Fraction(999995, 10**7), 5) == "1.0000e-1"
    assert certify._coefficient_str(Fraction(-1234, 10**6)) == "-0.001234"
    assert certify._coefficient_str(Fraction(5, 2)) == "2.5"
    assert certify._coefficient_str(Fraction(1, 3)) == "1/3"
    assert certify._round_decimals(Fraction(9110282252, 10**10), 9, up=True) == Fraction(911028226, 10**9)
