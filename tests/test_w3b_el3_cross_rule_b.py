"""W3b item 1 (run 5): rule FK4 (helium/w3/el3_cross_rule_b.py): rule FK3 with a fitted linear term, on rows
without the (4, 4) set. Exploratory (D-007). No published number is read."""
import json
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "tests"):
    if str(ROOT / sub) not in sys.path:
        sys.path.insert(0, str(ROOT / sub))
import el3_cross_rule as fk3  # noqa: E402
import el3_cross_rule_b as fk4  # noqa: E402
from test_w3b_el3_cross_rule import _synthetic  # noqa: E402

CUTS = {"E2": 29.0, "E1E3": 25.0, "M1": 300.0}


def test_form_qw_on_the_synthetic_case_is_the_number_the_rule_scales():
    """Budget line (h): |form QW on GK - exact| and its p on the synthetic case with a known answer."""
    cut, c, exact = _synthetic(CUTS)
    value, coef, resid = fk4.fit(cut, c)
    assert abs(value - exact) == pytest.approx(fk4.SYNTHETIC["QW on GK minus exact"], abs=2e-4)
    assert abs(coef[1]) == pytest.approx(fk4.SYNTHETIC["p"], abs=0.05)
    assert max(abs(r) for r in resid) < 0.01
    assert abs(coef[3]) < 0.1                       # nothing constant is left in the completed response


def test_a_constant_left_in_the_response_moves_form_q_and_not_form_qw():
    """What rule FK3 lacked: a constant e left in the response adds e K to F. Form Q follows it; form QW takes it
    as its m and gives the same I."""
    cut, c, _ = _synthetic(CUTS)
    shifted = dict(c, A_cross=c["A_cross"] - 1e-4)  # F gains +1e-4 K
    q0, q1 = fk3.est(cut, c)[0], fk3.est(cut, shifted)[0]
    w0, w1 = fk4.fit(cut, c), fk4.fit(cut, shifted)
    assert abs(q1 - q0) > 0.1
    assert abs(w1[0] - w0[0]) < 1e-9
    assert w1[1][3] - w0[1][3] == pytest.approx(0.1, abs=1e-9)


def test_guard_g5_has_a_free_constant_and_its_bias_on_the_synthetic_case():
    """G5's fit with five free numbers returns the synthetic case's known D with a bias of about -0.13 (at
    p = -56); the first version of G5 returned the D put in, by construction."""
    cut, c, _ = _synthetic(CUTS)
    d = fk4.d_check(cut, c)
    assert -0.2 < d - c["D"] < -0.05
    assert fk4.d_check(cut, dict(c, D=c["D"] + 5.0)) == pytest.approx(d, abs=1e-9)   # it does not read c["D"]


def test_the_seen_triples_as_the_docstring_says():
    c = fk3.constants(10)
    est, dchk = {}, {}
    for name in ("T1", "U"):
        _, ch = fk3.load_triple(fk4.TRIPLES[name])
        est[name] = [fk4.fit(ch, c, top=t)[0] for t in (1e4, 3e5, 1e6, 1e7, 1e8, 1e12)]
        dchk[name] = fk4.d_check(ch, c)
    assert 4.45 < min(est["T1"]) and max(est["T1"]) < 4.462
    assert 4.45 < min(est["U"]) and max(est["U"]) < 4.462
    assert dchk["T1"] == pytest.approx(-1.222, abs=2e-3) and dchk["U"] == pytest.approx(-1.221, abs=2e-3)
    _, ch = fk3.load_triple(fk4.REPORTED["V"])
    v = [fk3.est(ch, c, top=t)[0] for t in (1e6, 1e7)]
    assert abs(v[1] - v[0]) > 0.3                   # form Q on the rows with the (4, 4) set follows the closure cut
    w = [fk4.fit(ch, c, top=t)[0] for t in (1e6, 1e7)]
    assert abs(w[1] - w[0]) < 0.1


RESULT = W3 / "el3_cross_23S_b.json"


@pytest.mark.skipif(not RESULT.is_file(), reason="rule FK4 not applied yet")
def test_the_stored_result_is_the_rule_on_the_stored_rows():
    stored = json.loads(RESULT.read_text())["rule"]
    again = fk4.apply_rule()
    assert (stored["value"] is None) == (again["value"] is None)
    assert again["est_X"] == pytest.approx(stored["est_X"], rel=1e-9)
    assert again["sum_of_budget_I"] == pytest.approx(stored["sum_of_budget_I"], rel=1e-6)
    assert again["sum_of_budget_I"] == pytest.approx(sum(again["budget_I"].values()), rel=1e-12)
    if stored["value"] is not None:
        assert stored["value"] == pytest.approx(fk3.PREF * stored["I"], rel=1e-12)
        assert stored["u"] == pytest.approx(fk3.PREF * stored["sum_of_budget_I"], rel=1e-12)
        assert not stored.get("why")
