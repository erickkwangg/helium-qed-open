"""Tests of rule PS3 (helium/w5/ps3_fo_rows_p.py, W5 run 64): rule PS2's plain 3F^o row of Q_D x Q_D for 2^3P on
larger 3F^o bases (Omega_F 4 to 8 at the state's Omega = 10), a state step and a quadrature order.

The rule's value, u and checks are tested on made-up rows (a power law through PS2's committed 3F^o row; the numbers
mean nothing). The row code is compared with PS2's own code (ps_sources.qd_row) on a tiny basis. PS3's own rows,
once committed, are checked for being the named rows; the value, once committed, is reproduced."""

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
import ps1_spin_rows_p as ps1  # noqa: E402
import ps_sources as ps  # noqa: E402

PS2_ROW = json.loads(p3.PS2_ROW_FILE.read_text())
HAVE_ROWS = all(p3.row_file(k).exists() for k in p3.PRODUCTION)
HAVE_VALUE = HAVE_ROWS and p3.VALUE_FILE.exists()
V_INF, POWER = -4.5e-4, 2.0


def made_up(v_inf=V_INF, power=POWER, state_step=1e-8, order_step=1e-11):
    """Seven PS3-like rows: V(10, F, 8) = v_inf + c F^-power through PS2's committed 3F^o row at F = 4 (which the
    row (10, 4, 8) carries exactly, with PS2's N, N_f, energy and noise row); the state row (8, 6, 8) is V(10, 6, 8)
    - state_step, the order row (10, 6, 10) is V(10, 6, 8) + order_step."""
    p2 = PS2_ROW["rows"]["3Fo"]
    c = (p2["row"] - v_inf) * 4.0**power
    rows = {}
    for key in p3.PRODUCTION:
        om, f, n = key
        v = v_inf + c * f**-power
        if key == (8, 6, 8):
            v = v_inf + c * 6.0**-power - state_step
        if key == (10, 6, 10):
            v = v_inf + c * 6.0**-power + order_step
        r = {"state": "2^3P", "omega": om, "N": {8: 330, 10: 572}[om], "omega_f": f, "N_f": len(ps.f_basis(f)),
             "E": "made-up", "quadrature_n": n, "chunk": p3.CHUNK, "rule": "PS3", "prec": p3.PREC,
             "noise_eps": p3.NOISE_EPS, "noise_seed": p3.NOISE_SEED, "norm_ratio": 1 + 1e-9, "split_error": 5e-16,
             "row": v, "row_noise": v * (1 + 1e-12), "T": v * 3 * math.pi, "T_noise": v * (1 + 1e-12) * 3 * math.pi,
             "radius_rel": [1e-100, 1e-100], "seconds": 1, "peak_rss_kB": 1}
        if key == p3.REPRO_ROW:
            r.update({"row": p2["row"], "row_noise": p2["row_noise"], "T": p2["T"], "N": PS2_ROW["N"],
                      "N_f": PS2_ROW["N_f"], "E": PS2_ROW["E"]})
        rows[key] = r
    return rows, c


def test_rule_constants():
    assert p3.F_SEQUENCE == [(10, f, 8) for f in range(4, 9)]
    assert p3.PRODUCTION == p3.F_SEQUENCE + [(8, 6, 8), (10, 6, 10)] and len(set(p3.PRODUCTION)) == 7
    assert p3.VALUE_ROW == (10, 8, 8) and p3.REPRO_ROW == (10, 4, 8)
    assert p3.STATE_STEP == ((8, 6, 8), (10, 6, 8)) and p3.ORDER_STEP == ((10, 6, 8), (10, 6, 10))
    assert (p3.CHUNK, p3.PREC, p3.NOISE_EPS) == (1500, 512, 1e-13)
    assert p3.NOISE_SEED == 20261230 + 1 + 1             # PS2's seed for 3F^o (ps_sources.qd_forms, k = 1)
    assert abs(p3.P_LIMIT - 0.8662) < 1e-4
    assert (p3.REPRO_TOL, p3.RADIUS_TOL) == (1e-10, 1e-20)
    assert p3.row_file((10, 8, 8)).name == "ps3_O10_F8_n8.json" and p3.row_file((10, 8, 8)).parent.name == "ps3_rows"
    assert [len(ps.f_basis(f)) for f in range(4, 9)] == [210, 336, 504, 720, 990]


def test_ps2_reference_row_is_the_committed_one():
    assert (PS2_ROW["omega"], PS2_ROW["omega_f"], PS2_ROW["quadrature_n"], PS2_ROW["chunk"]) == (10, 4, 8, 1500)
    assert PS2_ROW["noise_eps"] == 1e-13 and PS2_ROW["N"] == 572 and PS2_ROW["N_f"] == 210
    assert abs(PS2_ROW["rows"]["3Fo"]["row"] - (-0.000411191)) < 5e-10


def test_power_tail_matches_ps1_on_its_points():
    for seq in ([-1.0, -1.3, -1.45], [2.0, 2.5, 2.8], [0.1, 0.0995, 0.09925]):
        assert p3.power_tail((6, 8, 10), seq) == pytest.approx(ps1.power_tail(*seq), rel=1e-12)
    assert p3.power_tail((6, 8, 10), [1.0, 2.0, 1.5]) == (None, None)       # steps change sign
    assert p3.power_tail((6, 7, 8), [1.0, 2.0, 2.0 + 1.0001 * p3.P_LIMIT]) == (None, None)  # at the p -> 0 limit


def test_power_tail_recovers_a_power_law():
    for p in (0.4, 1.0, 2.5):
        c = 3e-4
        vs = [-1e-3 + c * x**-p for x in (6, 7, 8)]
        tail, pp = p3.power_tail((6, 7, 8), vs)
        assert pp == pytest.approx(p, rel=1e-9) and tail == pytest.approx(c * 8**-p, rel=1e-8)


def test_value_on_made_up_rows():
    rows, c = made_up()
    res, lines = p3.apply_rule(rows, PS2_ROW)
    assert all(res["checks"].values()) and res["has_value"]
    v8 = V_INF + c * 8**-POWER
    assert res["value"] == pytest.approx(v8, rel=1e-12)
    d8 = c * (8**-POWER - 7**-POWER)
    assert res["steps"]["D8"] == pytest.approx(d8, rel=1e-9)
    parts = res["parts"]
    assert parts["power_p"] == pytest.approx(POWER, rel=1e-8)
    assert parts["power_tail"] == pytest.approx(c * 8**-POWER, rel=1e-7)
    assert parts["basis"] == pytest.approx(max(7 * abs(d8), c * 8**-POWER), rel=1e-9)
    assert parts["state"] == pytest.approx(4e-8, rel=1e-5) and parts["order"] == pytest.approx(2e-11, rel=1e-3)
    assert parts["noise"] == pytest.approx(abs(v8) * 1e-12, rel=1e-3)
    assert res["u"] == pytest.approx(parts["basis"] + parts["state"] + parts["order"] + parts["noise"], rel=1e-12)
    assert res["reproduction"]["row_rel"] == 0.0 and res["reproduction"]["same_basis_and_state"]
    assert any(line.startswith("=> 3F^o (Q_D): value") for line in lines)
    assert len(res["step_ratios"]) == 3 and set(res["local_power"]) == {"4-5-6", "5-6-7", "6-7-8"}
    assert res["local_power"]["6-7-8"]["p"] == pytest.approx(POWER, rel=1e-8)


def test_slow_tail_sets_the_basis_term():
    rows, c = made_up(power=0.3)
    res, _ = p3.apply_rule(rows, PS2_ROW)
    assert res["has_value"] and res["parts"]["basis"] == pytest.approx(res["parts"]["power_tail"], rel=1e-12)
    assert res["parts"]["power_tail"] > 7 * abs(res["steps"]["D8"])


BREAKERS = {
    "1_quadrature_norm": lambda r: r[(8, 6, 8)].update(norm_ratio=1 + 2e-6),
    "2_split": lambda r: r[(10, 7, 8)].update(split_error=2e-12),
    "3_negative": lambda r: r[(10, 6, 10)].update(T=1e-6),
    "4_noise_small": lambda r: r[(10, 8, 8)].update(row_noise=r[(10, 8, 8)]["row"] * 1.02),
    "5_reproduces_ps2": lambda r: r[(10, 4, 8)].update(row=r[(10, 4, 8)]["row"] * (1 + 1e-9)),
    "6_radius": lambda r: r[(10, 5, 8)].update(radius_rel=[1e-100, 1e-19]),
}


@pytest.mark.parametrize("check", sorted(BREAKERS))
def test_each_check_can_fail(check):
    rows, _ = made_up()
    BREAKERS[check](rows)
    res, lines = p3.apply_rule(rows, PS2_ROW)
    assert not res["checks"][check] and not res["has_value"] and res["value"] is None and res["u"] is None
    assert all(ok for k, ok in res["checks"].items() if k != check)
    assert any(line.startswith("=> no value") for line in lines)


@pytest.mark.parametrize("field,value", [("N", 571), ("N_f", 209), ("E", "-2.1")])
def test_reproduction_needs_the_same_state_and_basis(field, value):
    rows, _ = made_up()
    rows[(10, 4, 8)][field] = value
    res, _ = p3.apply_rule(rows, PS2_ROW)
    assert not res["checks"]["5_reproduces_ps2"] and not res["has_value"]


def test_reproduction_noise_row():
    rows, _ = made_up()
    rows[(10, 4, 8)]["row_noise"] *= 1 + 1e-9
    res, _ = p3.apply_rule(rows, PS2_ROW)
    assert not res["checks"]["5_reproduces_ps2"]
    rows, _ = made_up()
    rows[(10, 4, 8)]["row_noise"] *= 1 + 1e-11                 # within 1e-10
    assert p3.apply_rule(rows, PS2_ROW)[0]["checks"]["5_reproduces_ps2"]


def _set_last_two_steps(rows, d7, d8):
    v6 = rows[(10, 6, 8)]["row"]
    rows[(10, 7, 8)]["row"] = v6 + d7
    rows[(10, 8, 8)]["row"] = v6 + d7 + d8
    for k in ((10, 7, 8), (10, 8, 8)):
        rows[k]["row_noise"] = rows[k]["row"] * (1 + 1e-12)
        rows[k]["T"] = rows[k]["row"] * 3 * math.pi


@pytest.mark.parametrize("d8,ok", [(-1e-6 * 0.866, True), (-1e-6 * 0.8663, False), (+1e-7, False), (0.0, False)])
def test_power_law_check_boundary(d8, ok):
    rows, _ = made_up()
    _set_last_two_steps(rows, -1e-6, d8)
    res, _ = p3.apply_rule(rows, PS2_ROW)
    assert res["checks"]["7_power_law"] is ok and res["has_value"] is ok
    if ok:
        assert res["parts"]["power_tail"] is not None


def test_load_rows_rejects_wrong_or_missing_rows(tmp_path):
    rows, _ = made_up()
    with pytest.raises(SystemExit, match="missing production row"):
        p3.load_rows(tmp_path)
    for key, r in rows.items():
        p3.row_file(key, tmp_path).write_text(json.dumps(r))
    assert set(p3.load_rows(tmp_path)) == set(p3.PRODUCTION)
    for field, bad in (("chunk", 1000), ("noise_seed", 1), ("prec", 256), ("rule", "PS2"), ("omega_f", 9)):
        r = copy.deepcopy(rows[(10, 5, 8)])
        r[field] = bad
        p3.row_file((10, 5, 8), tmp_path).write_text(json.dumps(r))
        with pytest.raises(SystemExit, match="is not the production row"):
            p3.load_rows(tmp_path)
    p3.row_file((10, 5, 8), tmp_path).write_text(json.dumps(rows[(10, 5, 8)]))


def test_run_row_refuses_other_rows_and_reruns(tmp_path):
    with pytest.raises(SystemExit, match="not a production row"):
        p3.run_row(10, 9, 8, directory=tmp_path)
    with pytest.raises(SystemExit, match="not a production row"):
        p3.run_row(12, 8, 8, directory=tmp_path)
    p3.row_file((10, 8, 8), tmp_path).write_text("{}")
    with pytest.raises(SystemExit, match="never rerun"):
        p3.run_row(10, 8, 8, directory=tmp_path)


def test_value_is_applied_once(monkeypatch, tmp_path):
    f = tmp_path / "ps3_value.json"
    f.write_text("{}")
    monkeypatch.setattr(p3, "VALUE_FILE", f)
    with pytest.raises(SystemExit, match="applied once"):
        p3.main(["value"])


@pytest.mark.slow
def test_row_code_equals_ps2_code_on_a_tiny_basis():
    """fo_row is PS2's 3F^o code path: on a tiny basis it equals ps_sources.qd_row's 3F^o row bit for bit."""
    a = p3.fo_row(2, 1, n=4, log=lambda *x: None)
    b = ps.qd_row(2, 1, 1, n=4, log=lambda *x: None)
    assert a["row"] == b["rows"]["3Fo"]["row"] and a["row_noise"] == b["rows"]["3Fo"]["row_noise"]
    assert a["T"] == b["rows"]["3Fo"]["T"] and a["norm_ratio"] == b["norm_ratio"]
    assert a["split_error"] == b["split_error"] and a["N_f"] == b["N_f"] and a["E"] == b["E"]
    assert a["T"] < 0 and max(a["radius_rel"]) < 1e-100


@pytest.mark.skipif(not HAVE_ROWS, reason="PS3's rows are not committed yet")
def test_committed_rows_are_the_named_rows():
    rows = p3.load_rows()
    for key, r in rows.items():
        assert r["N_f"] == len(ps.f_basis(key[1])) and r["N"] == {8: 330, 10: 572}[key[0]]
        assert r["host"]["omp_num_threads"] == "1" and r["peak_rss_kB"] > 0
    assert len({r["E"] for k, r in rows.items() if k[0] == 10}) == 1


@pytest.mark.skipif(not HAVE_VALUE, reason="PS3's value is not committed yet")
def test_committed_value_reproduced():
    res, lines = p3.apply_rule(p3.load_rows(), PS2_ROW)
    assert json.loads(json.dumps(res)) == json.loads(p3.VALUE_FILE.read_text())
    assert p3.OUTPUT_FILE.read_text() == "\n".join(lines) + "\n"
