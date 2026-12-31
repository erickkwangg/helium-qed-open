"""Tests of rule PS6 (helium/w5/ps6_fo_omega11_p.py, W5 run 66): rule PS3's plain 3F^o row of Q_D x Q_D for 2^3P at
Omega_F = 11 (one row at the state's Omega = 10), after rule PS5's Omega_F = 10.

Written after the rule's push and before its row finished. The rule's value, u and checks are tested on made-up rows
(a copy of PS5's committed row (10, 10, 8) with a made-up Omega_F = 11 step; the numbers mean nothing). The row code
is PS3's, imported unchanged. PS6's row, once committed, is checked for being the named row; the value, once
committed, is reproduced."""

import copy
import json
import math
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import ps3_fo_rows_p as p3  # noqa: E402
import ps4_fo_omega9_p as p4  # noqa: E402
import ps5_fo_omega10_p as p5  # noqa: E402
import ps6_fo_omega11_p as p6  # noqa: E402

HAVE_ROWS = all(p6.row_file(k).exists() for k in p6.PRODUCTION)
HAVE_VALUE = HAVE_ROWS and p6.VALUE_FILE.exists()
PS5_VALUE, PREV = p6.load_inputs()


def made_up(step=-3.36e-6):
    """PS6's row: V(10, 11, 8) = PS5's V(10, 10, 8) + step, with PS5's (10, 10, 8) state."""
    r = copy.deepcopy(PREV[(10, 10, 8)])
    v = r["row"] + step
    r.update({"omega_f": 11, "N_f": 2184, "row": v, "row_noise": v * (1 + 1e-9), "T": v * 3 * math.pi,
              "T_noise": v * (1 + 1e-9) * 3 * math.pi, "rule": "PS6"})
    return {p6.VALUE_ROW: r}


def test_rule_constants():
    assert p6.PRODUCTION == [(10, 11, 8)] and p6.VALUE_ROW == (10, 11, 8) and p6.PREV == ((10, 9, 8), (10, 10, 8))
    assert p6.P_LIMIT == pytest.approx(math.log(11 / 10) / math.log(10 / 9), rel=1e-15) and round(p6.P_LIMIT, 4) == 0.9046
    assert p6.RADIUS_TOL == 1e-20 and p6.ps3 is p3 and p6.ps4 is p4 and p6.ps5 is p5
    # the docstring's threshold, information only: a power law with p = 0.61 through 9, 10, 11 has the step ratio
    # 0.8509, which the pushed docstring gives as 0.850 (0.851 to three digits; NOTES 75); the code compares the
    # exponents themselves (test_local_power_rose_is_information_only)
    q = 0.61
    assert round((11**-q - 10**-q) / (10**-q - 9**-q), 4) == 0.8509


def test_inputs_are_the_committed_ones():
    assert PS5_VALUE["rule"] == "PS5" and PS5_VALUE["has_value"] is True and all(PS5_VALUE["checks"].values())
    assert [PREV[k]["row"] for k in p6.PREV] == PS5_VALUE["sequence"][-2:] and len(PS5_VALUE["sequence"]) == 7
    assert PREV[(10, 10, 8)]["rule"] == "PS5" and PREV[(10, 9, 8)]["rule"] == "PS4"


def test_value_on_made_up_rows():
    rows = made_up()
    res, lines = p6.apply_rule(rows, PS5_VALUE, PREV)
    assert all(res["checks"].values()) and res["has_value"] is True
    v10 = PREV[(10, 10, 8)]["row"]
    assert res["value"] == rows[p6.VALUE_ROW]["row"] and res["steps"]["D11"] == res["value"] - v10
    tail, p = p3.power_tail((9, 10, 11), (PREV[(10, 9, 8)]["row"], v10, res["value"]))
    pp = res["parts"]
    assert pp["power_tail"] == tail and pp["power_p"] == p
    assert pp["basis"] == max(2 * abs(res["steps"]["D11"]), 10 * abs(res["steps"]["D11"]), tail)
    assert pp["state"] == PS5_VALUE["parts"]["state"] and pp["order"] == PS5_VALUE["parts"]["order"]
    assert res["u"] == pp["basis"] + pp["state"] + pp["order"] + pp["noise"]
    assert res["sequence"] == PS5_VALUE["sequence"] + [res["value"]] and len(res["sequence"]) == 8
    assert sorted(res["local_power"]) == ["4-5-6", "5-6-7", "6-7-8", "7-8-9", "8-9-10", "9-10-11"]
    assert res["local_power_rose"] is (p > PS5_VALUE["local_power"]["8-9-10"]["p"])
    assert any(x.startswith("=> 3F^o (Q_D): value") for x in lines)


@pytest.mark.parametrize("ratio,rose", [(0.84, True), (0.86, False)])
def test_local_power_rose_is_information_only(ratio, rose):
    d10 = PREV[(10, 10, 8)]["row"] - PREV[(10, 9, 8)]["row"]
    res, _ = p6.apply_rule(made_up(step=ratio * d10), PS5_VALUE, PREV)
    assert res["local_power_rose"] is rose and res["has_value"] is True


@pytest.mark.parametrize("check", ["1_quadrature_norm", "2_split", "3_negative", "4_noise_small", "5_inputs",
                                   "6_radius", "7_power_law"])
def test_each_check_can_fail(check):
    rows = made_up()
    ps5v = copy.deepcopy(PS5_VALUE)
    r = rows[p6.VALUE_ROW]
    if check == "1_quadrature_norm":
        r["norm_ratio"] = 1 + 2e-6
    elif check == "2_split":
        r["split_error"] = 2e-12
    elif check == "3_negative":
        r["T"] = 1e-6
    elif check == "4_noise_small":
        r["row_noise"] = r["row"] * 1.02
    elif check == "5_inputs":
        ps5v["checks"]["5_inputs"] = False
    elif check == "6_radius":
        r["radius_rel"] = [1e-19, 1e-100]
    else:
        r["row"] = PREV[(10, 10, 8)]["row"] + 1e-6  # D11 of the wrong sign
        r["row_noise"] = r["row"] * (1 + 1e-9)
    res, lines = p6.apply_rule(rows, ps5v, PREV)
    assert res["checks"][check] is False and res["has_value"] is False and res["value"] is None and res["u"] is None
    assert [k for k, ok in res["checks"].items() if not ok] == [check]
    assert any(x.startswith("=> no value") for x in lines)


@pytest.mark.parametrize("field,value", [("N", 330), ("E", "-2.13"), ("omega", 8), ("chunk", 1000),
                                         ("noise_seed", 1), ("prec", 256)])
def test_inputs_check_needs_the_same_state_and_code(field, value):
    rows = made_up()
    rows[p6.VALUE_ROW][field] = value
    res, _ = p6.apply_rule(rows, PS5_VALUE, PREV)
    assert res["checks"]["5_inputs"] is False and res["has_value"] is False


@pytest.mark.parametrize("ratio,ok", [(0.9045, True), (0.9047, False), (0.5, True), (-0.1, False)])
def test_power_law_check_boundary(ratio, ok):
    d10 = PREV[(10, 10, 8)]["row"] - PREV[(10, 9, 8)]["row"]
    res, _ = p6.apply_rule(made_up(step=ratio * d10), PS5_VALUE, PREV)
    assert res["checks"]["7_power_law"] is ok


def test_load_rows_and_run_row_refusals(tmp_path):
    with pytest.raises(SystemExit, match="missing production row"):
        p6.load_rows(tmp_path)
    r = made_up()[p6.VALUE_ROW]
    p6.row_file(p6.VALUE_ROW, tmp_path).write_text(json.dumps(dict(r, rule="PS5")))
    with pytest.raises(SystemExit, match="is not the production row"):
        p6.load_rows(tmp_path)
    for key in ((10, 12, 8), (10, 10, 8), (8, 11, 8)):
        with pytest.raises(SystemExit, match="not a production row"):
            p6.run_row(*key, directory=tmp_path)
    with pytest.raises(SystemExit, match="never rerun"):
        p6.run_row(*p6.VALUE_ROW, directory=tmp_path)


def test_value_is_applied_once(monkeypatch, tmp_path):
    f = tmp_path / "ps6_value.json"
    f.write_text("{}")
    monkeypatch.setattr(p6, "VALUE_FILE", f)
    with pytest.raises(SystemExit, match="applied once"):
        p6.main(["value"])


@pytest.mark.skipif(not HAVE_ROWS, reason="PS6's row is not committed yet")
def test_committed_row_is_the_named_row():
    r = p6.load_rows()[p6.VALUE_ROW]
    assert (r["omega"], r["omega_f"], r["quadrature_n"]) == (10, 11, 8) and r["rule"] == "PS6" and r["N_f"] == 2184
    assert r["host"]["cpu_count"] >= 1 and r["peak_rss_kB"] > 0


@pytest.mark.skipif(not HAVE_VALUE, reason="PS6's value is not committed yet")
def test_committed_value_reproduced():
    res, lines = p6.apply_rule(p6.load_rows(), PS5_VALUE, PREV)
    assert json.loads(json.dumps(res)) == json.loads(p6.VALUE_FILE.read_text())
    assert p6.OUTPUT_FILE.read_text() == "\n".join(lines) + "\n"
