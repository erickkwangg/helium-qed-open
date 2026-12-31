"""Tests of rule PS5 (helium/w5/ps5_fo_omega10_p.py, W5 run 65): rule PS3's plain 3F^o row of Q_D x Q_D for 2^3P at
Omega_F = 10 (one row at the state's Omega = 10), after rule PS4's Omega_F = 9.

Written after the rule's push and before its row finished. The rule's value, u and checks are tested on made-up rows
(a copy of PS4's committed row (10, 9, 8) with a made-up Omega_F = 10 step; the numbers mean nothing). The row code
is PS3's, imported unchanged. PS5's row, once committed, is checked for being the named row; the value, once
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

HAVE_ROWS = all(p5.row_file(k).exists() for k in p5.PRODUCTION)
HAVE_VALUE = HAVE_ROWS and p5.VALUE_FILE.exists()
PS4_VALUE, PREV = p5.load_inputs()


def made_up(step=-3.96e-6):
    """PS5's row: V(10, 10, 8) = PS4's V(10, 9, 8) + step, with PS4's (10, 9, 8) state."""
    r = copy.deepcopy(PREV[(10, 9, 8)])
    v = r["row"] + step
    r.update({"omega_f": 10, "N_f": 1716, "row": v, "row_noise": v * (1 + 1e-9), "T": v * 3 * math.pi,
              "T_noise": v * (1 + 1e-9) * 3 * math.pi, "rule": "PS5"})
    return {p5.VALUE_ROW: r}


def test_rule_constants():
    assert p5.PRODUCTION == [(10, 10, 8)] and p5.VALUE_ROW == (10, 10, 8) and p5.PREV == ((10, 8, 8), (10, 9, 8))
    assert p5.P_LIMIT == pytest.approx(math.log(10 / 9) / math.log(9 / 8), rel=1e-15) and round(p5.P_LIMIT, 4) == 0.8945
    assert p5.RADIUS_TOL == 1e-20 and p5.ps3 is p3 and p5.ps4 is p4


def test_inputs_are_the_committed_ones():
    assert PS4_VALUE["rule"] == "PS4" and PS4_VALUE["has_value"] is True and all(PS4_VALUE["checks"].values())
    assert [PREV[k]["row"] for k in p5.PREV] == PS4_VALUE["sequence"][-2:] and len(PS4_VALUE["sequence"]) == 6
    assert PREV[(10, 9, 8)]["rule"] == "PS4" and PREV[(10, 8, 8)]["rule"] == "PS3"


def test_value_on_made_up_rows():
    rows = made_up()
    res, lines = p5.apply_rule(rows, PS4_VALUE, PREV)
    assert all(res["checks"].values()) and res["has_value"] is True
    v9 = PREV[(10, 9, 8)]["row"]
    assert res["value"] == rows[p5.VALUE_ROW]["row"] and res["steps"]["D10"] == res["value"] - v9
    tail, p = p3.power_tail((8, 9, 10), (PREV[(10, 8, 8)]["row"], v9, res["value"]))
    pp = res["parts"]
    assert pp["power_tail"] == tail and pp["power_p"] == p
    assert pp["basis"] == max(2 * abs(res["steps"]["D10"]), 9 * abs(res["steps"]["D10"]), tail)
    assert pp["state"] == PS4_VALUE["parts"]["state"] and pp["order"] == PS4_VALUE["parts"]["order"]
    assert res["u"] == pp["basis"] + pp["state"] + pp["order"] + pp["noise"]
    assert res["sequence"] == PS4_VALUE["sequence"] + [res["value"]] and len(res["sequence"]) == 7
    assert sorted(res["local_power"]) == ["4-5-6", "5-6-7", "6-7-8", "7-8-9", "8-9-10"]
    assert any(x.startswith("=> 3F^o (Q_D): value") for x in lines)


@pytest.mark.parametrize("check", ["1_quadrature_norm", "2_split", "3_negative", "4_noise_small", "5_inputs",
                                   "6_radius", "7_power_law"])
def test_each_check_can_fail(check):
    rows = made_up()
    ps4v = copy.deepcopy(PS4_VALUE)
    r = rows[p5.VALUE_ROW]
    if check == "1_quadrature_norm":
        r["norm_ratio"] = 1 + 2e-6
    elif check == "2_split":
        r["split_error"] = 2e-12
    elif check == "3_negative":
        r["T"] = 1e-6
    elif check == "4_noise_small":
        r["row_noise"] = r["row"] * 1.02
    elif check == "5_inputs":
        ps4v["checks"]["5_ps3_inputs"] = False
    elif check == "6_radius":
        r["radius_rel"] = [1e-19, 1e-100]
    else:
        r["row"] = PREV[(10, 9, 8)]["row"] + 1e-6  # D10 of the wrong sign
        r["row_noise"] = r["row"] * (1 + 1e-9)
    res, lines = p5.apply_rule(rows, ps4v, PREV)
    assert res["checks"][check] is False and res["has_value"] is False and res["value"] is None and res["u"] is None
    assert [k for k, ok in res["checks"].items() if not ok] == [check]
    assert any(x.startswith("=> no value") for x in lines)


@pytest.mark.parametrize("field,value", [("N", 330), ("E", "-2.13"), ("omega", 8), ("chunk", 1000),
                                         ("noise_seed", 1), ("prec", 256)])
def test_inputs_check_needs_the_same_state_and_code(field, value):
    rows = made_up()
    rows[p5.VALUE_ROW][field] = value
    res, _ = p5.apply_rule(rows, PS4_VALUE, PREV)
    assert res["checks"]["5_inputs"] is False and res["has_value"] is False


@pytest.mark.parametrize("ratio,ok", [(0.894, True), (0.8946, False), (0.5, True), (-0.1, False)])
def test_power_law_check_boundary(ratio, ok):
    d9 = PREV[(10, 9, 8)]["row"] - PREV[(10, 8, 8)]["row"]
    res, _ = p5.apply_rule(made_up(step=ratio * d9), PS4_VALUE, PREV)
    assert res["checks"]["7_power_law"] is ok


def test_load_rows_and_run_row_refusals(tmp_path):
    with pytest.raises(SystemExit, match="missing production row"):
        p5.load_rows(tmp_path)
    r = made_up()[p5.VALUE_ROW]
    p5.row_file(p5.VALUE_ROW, tmp_path).write_text(json.dumps(dict(r, rule="PS4")))
    with pytest.raises(SystemExit, match="is not the production row"):
        p5.load_rows(tmp_path)
    for key in ((10, 11, 8), (10, 9, 8), (8, 10, 8)):
        with pytest.raises(SystemExit, match="not a production row"):
            p5.run_row(*key, directory=tmp_path)
    with pytest.raises(SystemExit, match="never rerun"):
        p5.run_row(*p5.VALUE_ROW, directory=tmp_path)


def test_value_is_applied_once(monkeypatch, tmp_path):
    f = tmp_path / "ps5_value.json"
    f.write_text("{}")
    monkeypatch.setattr(p5, "VALUE_FILE", f)
    with pytest.raises(SystemExit, match="applied once"):
        p5.main(["value"])


@pytest.mark.skipif(not HAVE_ROWS, reason="PS5's row is not committed yet")
def test_committed_row_is_the_named_row():
    r = p5.load_rows()[p5.VALUE_ROW]
    assert (r["omega"], r["omega_f"], r["quadrature_n"]) == (10, 10, 8) and r["rule"] == "PS5" and r["N_f"] == 1716
    assert r["host"]["cpu_count"] >= 1 and r["peak_rss_kB"] > 0


@pytest.mark.skipif(not HAVE_VALUE, reason="PS5's value is not committed yet")
def test_committed_value_reproduced():
    res, lines = p5.apply_rule(p5.load_rows(), PS4_VALUE, PREV)
    assert json.loads(json.dumps(res)) == json.loads(p5.VALUE_FILE.read_text())
    assert p5.OUTPUT_FILE.read_text() == "\n".join(lines) + "\n"
