"""W3 run 7: tests of rule E3b's estimator and logic (helium/w3/el3_rule_b.py). The helium rows used are stored
rows; no value is formed here that the rule has not already stored, and nothing is compared with a published
number."""
import json
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow          # the He+ tail integrals behind E0(K) take a minute or two

ROOT = pathlib.Path(__file__).resolve().parents[1]
W3 = ROOT / "helium" / "w3"
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))


def _rows():
    return {p.stem: json.loads(p.read_text()) for p in sorted((W3 / "el3_pl3_rows").glob("*.json"))}


def test_fit_w_recovers_its_own_forms():
    """Data made from each form are fitted exactly, the linear term included."""
    import el3_rule_b as rb
    Ks = np.array(rb.G9, float)
    x = Ks ** -0.5
    E, p, q, s, m = -1095.05, 9.0, 40.0, -20.0, 0.03
    y = E - p * x - x**2 * (q + s * np.log(Ks)) + m * Ks / 1000
    got, coef, res = rb.fit_w(Ks, y)
    assert got == pytest.approx(E, abs=1e-8) and coef[4] == pytest.approx(m, abs=1e-9) and max(abs(v) for v in res) < 1e-9
    y = E - p * x - q * x**2 - 300.0 * x**3 + m * Ks / 1000
    got, coef, res = rb.fit_w(Ks, y, "QW")
    assert got == pytest.approx(E, abs=1e-8) and coef[4] == pytest.approx(m, abs=1e-9)


def test_linear_term_takes_up_missing_weight():
    """The point of rule E3b's estimator. Take the weights of a stored pair and add one more state of weight -dm
    at omega = 20, far below the grid (a stand-in for a part of the source that a smaller basis lacks). Rule E3a's
    estimate moves by about -1800 dm; rule E3b's by a hundred times less."""
    import el3_pl3
    import el3_rule
    import el3_rule_b as rb
    rows = _rows()
    c, _ = el3_rule.load_constants()
    om, W = el3_pl3.weights(rows["S8_P5_pb5"], rows["S8_D7_r5_b6"])
    dm = 1e-4
    more = (np.concatenate([om, [20.0]]), np.concatenate([W, [-dm]]))
    old = el3_rule.est(more, c) - el3_rule.est((om, W), c)
    new = rb.est(more, c) - rb.est((om, W), c)
    assert -0.25 < old < -0.10                     # rule E3a's form: a large shift
    assert abs(new) < 0.003 and abs(new) < abs(old) / 50
    # and E0(K) itself moves by (2/3 pi) dm [K - omega ln(1 + K/omega)], the linear term of the notes
    K = 1000.0
    shift = el3_rule.e0(more, K, c) - el3_rule.e0((om, W), K, c)
    assert shift == pytest.approx(-el3_rule.PREF * dm * (K - 20.0 * np.log1p(K / 20.0)), rel=1e-9)


def test_rule_gives_no_value_without_its_rows():
    import el3_rule
    import el3_rule_b as rb
    rows = _rows()
    c, cu = el3_rule.load_constants()
    rows.pop("S10_D7_r5_b6", None)
    res = rb.apply_rule(rows, c, cu)
    assert res["value"] is None and "S10_D7_r5_b6" in res["why"]["missing rows"]


def test_stored_result_is_the_rule_on_the_stored_rows():
    """el3_23S_b.json is what the rule gives on the stored rows (a regression test of the stored file)."""
    import el3_rule
    import el3_rule_b as rb
    stored = json.loads((W3 / "el3_23S_b.json").read_text())["rule"]
    c, cu = el3_rule.load_constants()
    res = rb.apply_rule(_rows(), c, cu)
    if stored["value"] is None:
        assert res["value"] is None
        return
    assert res["value"] == pytest.approx(stored["value"], abs=1e-9) and res["u"] == pytest.approx(stored["u"], abs=1e-9)
    assert sum(res["budget"].values()) == pytest.approx(res["u"], rel=1e-12)
    assert all(v["reproduced"] for k, v in res["check_C5_joint"].items() if k != "A")
