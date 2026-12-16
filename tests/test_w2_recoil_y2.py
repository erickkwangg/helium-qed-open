"""Task R3 (W2), run 14: the rule of recoil_y2.py (y in a family with r12 on the rungs).

Everything here is an estimate; preregistered work; not blind. The tests of the rule use made-up
pairs; the tests of the stored files check that they follow from the stored runs by the rule.
"""

import json
import pathlib
import sys

import mpmath
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W2 = ROOT / "helium" / "w2"
sys.path.insert(0, str(W2))
import recoil_y  # noqa: E402
import recoil_y2  # noqa: E402

REFERENCES = {235: mpmath.mpf("0.0545478"), 411: mpmath.mpf("0.0546203")}


def _pair(y, d_D="0.0545478", n_s=235, check=1e-32, error=None):
    out = {"d_lnk0": y, "d_D": d_D, "n_s": n_s, "n_p": 900, "solver_checks_max": check}
    if error is not None:
        out["d_lnk0_error"] = error
    return out


def _made_up(**changes):
    pairs = {"c32": _pair("0.004788"), "c128": _pair("0.004789"), "c32x": _pair("0.004786"),
             "c32s": _pair("0.0047885", d_D="0.0546203", n_s=411), "q32": None,
             "r14": _pair("0.004788"), "r22": _pair("0.0047872"), "k14": _pair("0.0047891"),
             "t22": _pair("-1.00008", error="8.0e-5")}
    pairs.update(changes)
    return pairs


def test_the_rule_on_made_up_pairs():
    outcome, value, details = recoil_y2.apply_rule(_made_up(), REFERENCES, "3.76e-4")
    assert outcome == "the value of c128" and value["y"] == mpmath.mpf("0.004789")
    expected_u = 2 * 1e-6 + 2 * 2e-6 + 2 * 5e-7 + 2 * 8e-7 + 1.1e-6 + 8.0e-5
    assert abs(float(value["u_y"]) - expected_u) < 1e-12
    assert value["replaces_run13"] is True and details["second_power_in_u"] is False
    assert details["project_row"].startswith("run 14")
    # the optional pair adds twice its step, and nothing else changes
    _, with_q, details = recoil_y2.apply_rule(_made_up(q32=_pair("0.0047883")), REFERENCES, "3.76e-4")
    assert abs(float(with_q["u_y"]) - (expected_u + 2 * 3e-7)) < 1e-12 and details["second_power_in_u"] is True
    assert with_q["y"] == value["y"]
    # a u that is not smaller than run 13's leaves run 13's row in place
    _, large, details = recoil_y2.apply_rule(_made_up(c32x=_pair("0.0050")), REFERENCES, "3.76e-4")
    assert large["replaces_run13"] is False and details["project_row"].startswith("run 13")
    assert float(large["u_y"]) > 3.76e-4


def test_the_rule_gives_no_value_when_a_guard_fails():
    for changes, word in (({"c32s": None}, "missing"), ({"t22": None}, "missing"), ({"c32": None}, "missing"),
                          ({"c128": _pair("0.004789", d_D="0.05464")}, "sum rule"),
                          ({"c128": _pair("0.004789", d_D="0.05446")}, "sum rule"),
                          ({"c128": _pair("0.004789", check=1e-20)}, "solver check")):
        outcome, value, _ = recoil_y2.apply_rule(_made_up(**changes), REFERENCES, "3.76e-4")
        assert value is None and outcome.startswith("no value") and word in outcome
    # 0.15 % is the guard: 0.14 % passes
    outcome, value, _ = recoil_y2.apply_rule(_made_up(c128=_pair("0.004789", d_D="0.05462417")), REFERENCES, "3.76e-4")
    assert value is not None


def test_the_queue_holds_the_runs_the_rule_names():
    assert set(recoil_y2.REQUIRED_NEW) | set(recoil_y2.OPTIONAL_NEW) == set(recoil_y2.NEW)
    base = recoil_y2.command("c32", "p")
    for name in recoil_y2.NEW:
        plus, minus = recoil_y2.command(name, "p"), recoil_y2.command(name, "m")
        assert plus[:-3] == minus[:-3] and plus[-3] == "--mass-polarization=1/100"
        assert minus[-3] == "--mass-polarization=-1/100"
        differ = {base[i]: (base[i + 1], plus[i + 1]) for i in range(2, len(base) - 3, 2) if base[i + 1] != plus[i + 1]}
        assert differ == {"c128": {"--low-below": ("32", "128")}, "q32": {"--cmax-low": ("1", "2")},
                          "c32x": {"--omega-bulk": ("4", "5")}, "c32s": {"--omega-s": ("8", "10")}}[name]
    # the family without r12 on the rungs is run 13's r14 plus the two options of the cut
    r14 = recoil_y.command("r14", "p")
    assert base[:-7] == r14[:-3] and base[-7:-3] == ["--cmax-low", "1", "--low-below", "32"]


def test_the_stored_pair_of_run_13_is_the_family_c32_of_the_rule():
    """pair() refuses stored runs whose options are not those the rule names."""
    c32 = recoil_y2.pair("c32")
    assert c32["n_p"] == 870 and c32["n_s"] == 235
    assert abs(mpmath.mpf(c32["d_lnk0"]) - mpmath.mpf("0.0047880137")) < 1e-10
    references = recoil_y2.own_references()
    assert abs(references[235] - mpmath.mpf("0.0545478122")) < 1e-9
    assert abs(float(mpmath.mpf(c32["d_D"]) / references[235] - 1) + 0.000315) < 1e-5


def test_stored_output_follows_from_the_stored_runs():
    path = W2 / recoil_y2.OUT
    if not path.exists():
        assert recoil_y2.e5_recoil_source() == recoil_y2.RUN13_OUT
        pytest.skip("the rule of run 14 has not been applied yet")
    stored = json.loads(path.read_text())
    pairs = {name: recoil_y2.pair(name) for name in recoil_y2.STEMS}
    pairs.update({name: recoil_y.pair(name) for name in recoil_y2.FROM_RUN13})
    run13 = json.loads((W2 / recoil_y2.RUN13_OUT).read_text())
    outcome, value, details = recoil_y2.apply_rule(pairs, recoil_y2.own_references(),
                                                   run13["rule_details"]["u_y_by_the_formula"])
    assert outcome == stored["rule_outcome"] and details == stored["rule_details"]
    assert (value is None) == ("values" not in stored)
    if value is not None:
        assert mpmath.nstr(value["y"], 12) == stored["values"]["y"]
        assert mpmath.nstr(value["u_y"], 3) == stored["u"]["y"]
        e5 = json.loads((W2 / "recoil_e5_23S.json").read_text())["e5_recoil"]
        row = mpmath.mpf(e5["c0_MHz"]) + mpmath.mpf(e5["c1_MHz"]) * value["y"]
        u_row = mpmath.mpf(e5["u_c0_MHz"]) + abs(mpmath.mpf(e5["c1_MHz"])) * value["u_y"]
        assert abs(row - mpmath.mpf(stored["values"]["E51_MHz"])) < 1e-11
        assert abs(u_row / mpmath.mpf(stored["u"]["E51_MHz"]) - 1) < 5e-3
        expected = recoil_y2.OUT if stored["replaces_run13"] else recoil_y2.RUN13_OUT
        assert recoil_y2.e5_recoil_source() == expected


def test_diagnostic_pair_with_r12_on_ten_rungs():
    """A diagnostic OUTSIDE the rule (NOTES.md 20d), started before the rule was applied and read
    after the comparison: the family c128 with r12 on the rungs with alpha < 512 (ten rungs; 1030
    functions).  Its y is 9e-8 from c128 and its sum-rule derivative is the same, so the step of the
    cut from six to eight rungs (-1.33e-5) is real and that direction is converged at eight rungs.
    The rule does not read these files, and the stored value does not depend on them."""
    runs = {tag: json.loads((W2 / "recoil_y_runs" / f"diagnostic_run14_c512_{tag}.json").read_text()) for tag in "pm"}
    assert all(r["n_p"] == 1030 and r["n_s"] == 235 and r["low_below"] == "512" and r["cmax_low"] == 1
               and r["steps"] == 14 for r in runs.values())
    assert (runs["p"]["mass_polarization"], runs["m"]["mass_polarization"]) == ("1/100", "-1/100")
    y = (mpmath.mpf(runs["p"]["lnk0"]) - mpmath.mpf(runs["m"]["lnk0"])) * 50
    c128 = mpmath.mpf(recoil_y2.pair("c128")["d_lnk0"])
    c32 = mpmath.mpf(recoil_y2.pair("c32")["d_lnk0"])
    assert abs(y - c128) < 1e-7 and abs((y - c32) + mpmath.mpf("1.335e-5")) < 1e-8
    derivative = (mpmath.mpf(runs["p"]["D"]) - mpmath.mpf(runs["m"]["D"])) * 50
    own = recoil_y2.own_references()[235]
    assert abs(float(derivative / own - 1) + 0.000805) < 2e-6
    assert "diagnostic_run14_c512" not in recoil_y2.STEMS.values()
    stored = json.loads((W2 / recoil_y2.OUT).read_text())
    assert "c512" not in stored["pairs"] and stored["rule_outcome"] == "the value of c128"
