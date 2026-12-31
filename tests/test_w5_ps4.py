"""Tests of rule PS4 (helium/w5/ps4_fo_omega9_p.py, W5 run 65): rule PS3's plain 3F^o row of Q_D x Q_D for 2^3P one
3F^o basis further (Omega_F = 9 at the state's Omega = 10), with a state step at Omega_F = 9.

Written after the rule's push and before either row finished. The rule's value, u and checks are tested on made-up
rows (copies of PS3's committed rows with a made-up Omega_F = 9 step; the numbers mean nothing). The row code is
PS3's, imported unchanged. PS4's own rows, once committed, are checked for being the named rows; the value, once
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

HAVE_ROWS = all(p4.row_file(k).exists() for k in p4.PRODUCTION)
HAVE_VALUE = HAVE_ROWS and p4.VALUE_FILE.exists()
PS3_VALUE, PS3_ROWS = p4.load_ps3()


def made_up(step=-4.7e-6, state_step=1e-9):
    """Two PS4-like rows: V(10, 9, 8) = PS3's V(10, 8, 8) + step, with PS3's (10, 8, 8) state; V(8, 9, 8) =
    V(10, 9, 8) + state_step, with PS3's (8, 6, 8) state."""
    rows = {}
    for key, ref, v in ((p4.VALUE_ROW, (10, 8, 8), PS3_ROWS[(10, 8, 8)]["row"] + step),
                        (p4.STATE_ROW, (8, 6, 8), PS3_ROWS[(10, 8, 8)]["row"] + step + state_step)):
        r = copy.deepcopy(PS3_ROWS[ref])
        r.update({"omega_f": 9, "N_f": 1320, "row": v, "row_noise": v * (1 + 1e-9), "T": v * 3 * math.pi,
                  "T_noise": v * (1 + 1e-9) * 3 * math.pi, "rule": "PS4"})
        rows[key] = r
    return rows


def test_rule_constants():
    assert p4.PRODUCTION == [(10, 9, 8), (8, 9, 8)] and p4.VALUE_ROW == (10, 9, 8) and p4.STATE_ROW == (8, 9, 8)
    assert p4.PS3_PREV == ((10, 7, 8), (10, 8, 8))
    assert p4.PS3_SAME_STATE == {(10, 9, 8): (10, 8, 8), (8, 9, 8): (8, 6, 8)}
    assert p4.P_LIMIT == pytest.approx(math.log(9 / 8) / math.log(8 / 7), rel=1e-15) and round(p4.P_LIMIT, 4) == 0.8821
    assert p4.RADIUS_TOL == p3.RADIUS_TOL == 1e-20
    # PS3's code, constants and power tail, imported unchanged
    assert p4.ps3 is p3 and p3.CHUNK == 1500 and p3.PREC == 512 and p3.NOISE_EPS == 1e-13 and p3.NOISE_SEED == 20261232


def test_ps3_inputs_are_the_committed_ones():
    assert PS3_VALUE["rule"] == "PS3" and PS3_VALUE["has_value"] is True and all(PS3_VALUE["checks"].values())
    assert [PS3_ROWS[k]["row"] for k in p4.PS3_PREV] == PS3_VALUE["sequence"][-2:]
    assert PS3_ROWS[(10, 8, 8)]["N"] == 572 and PS3_ROWS[(8, 6, 8)]["N"] == 330


def test_value_on_made_up_rows():
    rows = made_up()
    res, lines = p4.apply_rule(rows, PS3_VALUE, PS3_ROWS)
    assert all(res["checks"].values()) and res["has_value"] is True
    v8 = PS3_ROWS[(10, 8, 8)]["row"]
    assert res["value"] == rows[p4.VALUE_ROW]["row"] and res["steps"]["D9"] == rows[p4.VALUE_ROW]["row"] - v8
    tail, p = p3.power_tail((7, 8, 9), (PS3_ROWS[(10, 7, 8)]["row"], v8, res["value"]))
    pp = res["parts"]
    assert pp["power_tail"] == tail and pp["power_p"] == p and pp["basis"] == max(2 * 4.7e-6, 8 * abs(res["steps"]["D9"]), tail)
    assert pp["state"] == pytest.approx(4e-9, rel=1e-6) and pp["order"] == PS3_VALUE["parts"]["order"]
    assert res["u"] == pp["basis"] + pp["state"] + pp["order"] + pp["noise"]
    assert res["sequence"] == PS3_VALUE["sequence"] + [res["value"]] and len(res["sequence"]) == 6
    assert sorted(res["local_power"]) == ["4-5-6", "5-6-7", "6-7-8", "7-8-9"]
    assert res["change_from_ps3"]["value"] == res["value"] - PS3_VALUE["value"]
    assert any(x.startswith("=> 3F^o (Q_D): value") for x in lines)


def test_power_tail_recovers_a_power_law_on_7_8_9():
    v_inf, c, p = -4.6e-4, 3e-4, 0.6
    vs = [v_inf + c * x**-p for x in (7, 8, 9)]
    tail, pp = p3.power_tail((7, 8, 9), vs)
    assert pp == pytest.approx(p, rel=1e-8) and tail == pytest.approx(c * 9**-p, rel=1e-7)


@pytest.mark.parametrize("check", ["1_quadrature_norm", "2_split", "3_negative", "4_noise_small", "5_ps3_inputs",
                                   "6_radius", "7_power_law"])
def test_each_check_can_fail(check):
    rows = made_up()
    ps3v, ps3r = copy.deepcopy(PS3_VALUE), copy.deepcopy(PS3_ROWS)
    r = rows[p4.STATE_ROW] if check in ("1_quadrature_norm", "2_split", "6_radius") else rows[p4.VALUE_ROW]
    if check == "1_quadrature_norm":
        r["norm_ratio"] = 1 + 2e-6
    elif check == "2_split":
        r["split_error"] = 2e-12
    elif check == "3_negative":
        r["T"] = 1e-6
    elif check == "4_noise_small":
        r["row_noise"] = r["row"] * 1.02
    elif check == "5_ps3_inputs":
        ps3v["checks"]["7_power_law"] = False
    elif check == "6_radius":
        r["radius_rel"] = [1e-19, 1e-100]
    else:
        r["row"] = PS3_ROWS[(10, 8, 8)]["row"] + 1e-6  # D9 of the wrong sign
        r["row_noise"] = r["row"] * (1 + 1e-9)
        rows[p4.STATE_ROW]["row"] = r["row"] + 1e-9
    res, lines = p4.apply_rule(rows, ps3v, ps3r)
    assert res["checks"][check] is False and res["has_value"] is False and res["value"] is None and res["u"] is None
    assert [k for k, ok in res["checks"].items() if not ok] == [check]
    assert any(x.startswith("=> no value") for x in lines)


@pytest.mark.parametrize("field,value", [("N", 571), ("E", "-2.13"), ("omega", 9), ("chunk", 1000),
                                         ("noise_seed", 1), ("prec", 256)])
def test_ps3_inputs_check_needs_the_same_state_and_code(field, value):
    rows = made_up()
    rows[p4.VALUE_ROW][field] = value
    res, _ = p4.apply_rule(rows, PS3_VALUE, PS3_ROWS)
    assert res["checks"]["5_ps3_inputs"] is False and res["has_value"] is False


def test_ps3_inputs_check_needs_ps3s_last_two_rows():
    ps3r = copy.deepcopy(PS3_ROWS)
    ps3r[(10, 7, 8)]["row"] += 1e-12
    res, _ = p4.apply_rule(made_up(), PS3_VALUE, ps3r)
    assert res["checks"]["5_ps3_inputs"] is False


@pytest.mark.parametrize("ratio,ok", [(0.88, True), (0.8822, False), (0.5, True), (-0.1, False)])
def test_power_law_check_boundary(ratio, ok):
    d8 = PS3_ROWS[(10, 8, 8)]["row"] - PS3_ROWS[(10, 7, 8)]["row"]
    res, _ = p4.apply_rule(made_up(step=ratio * d8), PS3_VALUE, PS3_ROWS)
    assert res["checks"]["7_power_law"] is ok
    if ok:
        assert res["parts"]["power_p"] is not None and res["parts"]["power_p"] > 0


def test_load_rows_rejects_wrong_or_missing_rows(tmp_path):
    with pytest.raises(SystemExit, match="missing production row"):
        p4.load_rows(tmp_path)
    rows = made_up()
    for key, r in rows.items():
        p4.row_file(key, tmp_path).write_text(json.dumps(r))
    assert sorted(p4.load_rows(tmp_path)) == sorted(p4.PRODUCTION)
    bad = dict(rows[p4.STATE_ROW], rule="PS3")
    p4.row_file(p4.STATE_ROW, tmp_path).write_text(json.dumps(bad))
    with pytest.raises(SystemExit, match="is not the production row"):
        p4.load_rows(tmp_path)


def test_run_row_refuses_other_rows_and_reruns(tmp_path):
    for key in ((10, 10, 8), (10, 8, 8), (10, 9, 10)):
        with pytest.raises(SystemExit, match="not a production row"):
            p4.run_row(*key, directory=tmp_path)
    p4.row_file(p4.VALUE_ROW, tmp_path).write_text("{}")
    with pytest.raises(SystemExit, match="never rerun"):
        p4.run_row(*p4.VALUE_ROW, directory=tmp_path)


def test_value_is_applied_once(monkeypatch, tmp_path):
    f = tmp_path / "ps4_value.json"
    f.write_text("{}")
    monkeypatch.setattr(p4, "VALUE_FILE", f)
    with pytest.raises(SystemExit, match="applied once"):
        p4.main(["value"])


@pytest.mark.skipif(not HAVE_ROWS, reason="PS4's rows are not committed yet")
def test_committed_rows_are_the_named_rows():
    rows = p4.load_rows()
    for key, r in rows.items():
        assert (r["omega"], r["omega_f"], r["quadrature_n"]) == key and r["rule"] == "PS4" and r["N_f"] == 1320
        assert r["host"]["cpu_count"] >= 1 and r["peak_rss_kB"] > 0


@pytest.mark.skipif(not HAVE_VALUE, reason="PS4's value is not committed yet")
def test_committed_value_reproduced():
    res, lines = p4.apply_rule(p4.load_rows(), PS3_VALUE, PS3_ROWS)
    assert json.loads(json.dumps(res)) == json.loads(p4.VALUE_FILE.read_text())
    assert (p4.OUTPUT_FILE.read_text()) == "\n".join(lines) + "\n"
