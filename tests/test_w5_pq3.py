"""Tests of rule PQ3 (helium/w5/pq3_fo_tail_p.py, W5 run 91): a test of rule PQ2's tail of the 3F^o (Q_D) spin row
of 2^3P by rows at Omega_F = 7 and 8, and a value at Omega_F = 8. Fast: the rule on made-up rows (the verdicts, the
value and u by hand, each check failing), the power law, the refusals and the pinned known files. Once the rule's
rows are committed, the committed value is the rule applied to them."""

import copy
import hashlib
import json
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pq3_fo_tail_p as R  # noqa: E402

V6, U6 = -0.0004919336958246243, 3.930763336085802e-06    # PQ2's committed value and u
SHA_OK = {k: True for k in R.KNOWN_SHA256}


def fake_row(value, plain, noise=1e-13, omega_f=None):
    return {"norm_ratio": 1 + 1e-9, "checkA_split_X": 1e-16, "checkA_split_u": 1e-16,
            "form": {"checkB_dev": 1e-16, "checkB_scale": 1.0, "checkC_rel": 1e-6, "checkD_sg_dev": 1e-6,
                     "checkD_T_rel": 1e-5, "T": -1.0, "T_plain": -1.0, "correction": 4e-3},
            "reference_plain_dev": 1e-18, "reference_file": f"ps3_rows/ps3_O10_F{omega_f}_n8.json",
            "row": {"row": value, "row_plain": plain, "row_noise": value + noise}}


def known_rows(v4, v5, v6=V6, v86=None, v628=-0.000476957392, v6210=-0.000476957405):
    v86 = v6 + 4.4e-9 if v86 is None else v86
    return {(10, 4, 8): fake_row(v4, -0.000411), (10, 5, 8): fake_row(v5, -0.000423),
            (10, 6, 8): fake_row(v6, -0.000432), (8, 6, 8): fake_row(v86, -0.000432),
            (6, 2, 8): fake_row(v628, -0.000372), (6, 2, 10): fake_row(v6210, -0.000372)}


def power_rows(p=1.4, c=4e-5, vinf=-0.0004958):
    v = {f: vinf + c * f**-p for f in (4, 5, 6, 7, 8)}
    return v


def case(v, plain7=-0.000439144895, plain8=-0.000444908521):
    known = known_rows(v[4], v[5], v[6])
    new = {(10, 7, 8): fake_row(v[7], plain7, omega_f=7), (10, 8, 8): fake_row(v[8], plain8, omega_f=8)}
    pq2_value = {"value": v[6], "u": U6}
    return known, new, pq2_value


def test_power_law_recovers_an_exact_law():
    v = power_rows(p=1.4, c=5e-5, vinf=-0.0004958)
    law = R.power_law(v[6], v[7], v[8], 8)
    assert math.isclose(law["p"], 1.4, rel_tol=1e-9) and math.isclose(law["c"], 5e-5, rel_tol=1e-8)
    assert math.isclose(law["limit"], -0.0004958, rel_tol=1e-12)
    assert math.isclose(law["tail"], 5e-5 * 8**-1.4, rel_tol=1e-8)
    # rho at or above ln(8/7)/ln(7/6): no law; steps of different signs: no law
    assert R.power_law(0.0, 1.0, 1.0 + R.P_LIMIT_8, 8)["p"] is None
    assert R.power_law(0.0, 1.0, 1.0 + 0.999 * R.P_LIMIT_8, 8)["p"] is not None
    assert R.power_law(0.0, 1.0, 0.5, 8)["p"] is None
    assert math.isclose(R.P_LIMIT_8, 0.8662394014360377, rel_tol=1e-12)


def test_rows_on_a_law_inside_pq2s_interval_hold_and_give_a_value_by_hand():
    v = power_rows(p=1.4, c=4e-5, vinf=-0.0004958)       # tail at F = 6: 3.3e-6, inside PQ2's u
    v6_shift = V6 - v[6]
    v = {f: x + v6_shift for f, x in v.items()}         # V6 exactly PQ2's value
    known, new, pq2v = case(v)
    data, text = R.apply_rule(known, new, pq2v, SHA_OK)
    r = data["result"]
    assert all(p for p, _ in data["checks"].values()), data["checks"]
    assert r["test"] == "holds" and r["T1"] and r["T2"]
    d7, d8 = v[7] - v[6], v[8] - v[7]
    rho = abs(d8 / d7)
    tail = 4e-5 * 8**-1.4
    basis = max(2 * abs(d8), abs(d8) * rho / (1 - rho), tail)
    assert math.isclose(r["u_parts"]["basis"], basis, rel_tol=1e-7)
    assert math.isclose(r["u_parts"]["state"], 4 * 4.4e-9, rel_tol=1e-6)
    assert math.isclose(r["u_parts"]["quadrature"], 2 * 1.3e-11, rel_tol=1e-3)
    assert math.isclose(r["u_parts"]["noise"], 1e-13, rel_tol=1e-3)
    assert r["value"] == v[8] and math.isclose(r["u"], basis + 4 * 4.4e-9 + 2.6e-11 + 1e-13, rel_tol=1e-6)
    assert r["RA"] == "consistent" and r["u_below_pq2"] and r["use_allowed"]
    assert math.isclose(r["law_456"]["p"], 1.4, rel_tol=1e-8)
    assert math.isclose(r["pq2_law_forecast"]["D8"], d8, rel_tol=1e-6)
    assert "=> test: holds" in text and "Use clause: met" in text


def test_a_slower_tail_fails_the_test_and_allows_use():
    """Rows on a law with p = 0.6 from F = 6 on: the limit through 6, 7, 8 lies outside PQ2's interval."""
    v = {4: V6 + 3.0e-6, 5: V6 + 1.14e-6, 6: V6}
    c = 3e-5                                            # D7 -9.0e-7, D8 -7.3e-7; limit 1.0e-5 below V6
    for f in (7, 8):
        v[f] = V6 + c * (f**-0.6 - 6**-0.6)
    known, new, pq2v = case(v)
    data, _ = R.apply_rule(known, new, pq2v, SHA_OK)
    r = data["result"]
    assert r["T1"] and not r["T2"] and r["test"] == "fails"
    assert abs(r["law_678"]["limit"] - V6) > U6
    assert r["value"] is not None and r["use_allowed"]          # u may exceed PQ2's: use is allowed by 'fails'
    assert r["u"] > U6 and not r["u_below_pq2"]


def test_steps_that_stop_falling_fail_t1():
    v = {4: V6 + 3.0e-6, 5: V6 + 1.14e-6, 6: V6, 7: V6 - 1.2e-6, 8: V6 - 1.2e-6 - 1.0e-6}   # |D7| > |D6|
    known, new, pq2v = case(v)
    r = R.apply_rule(known, new, pq2v, SHA_OK)[0]["result"]
    assert not r["T1"] and r["test"] == "fails"


def test_no_law_through_678_gives_no_value_and_fails():
    v = {4: V6 + 3.0e-6, 5: V6 + 1.14e-6, 6: V6, 7: V6 - 7e-7, 8: V6 - 7e-7 - 0.9 * 7e-7}   # rho 0.9 >= 0.866
    known, new, pq2v = case(v)
    r = R.apply_rule(known, new, pq2v, SHA_OK)[0]["result"]
    assert r["law_678"]["p"] is None and r["test"] == "fails"
    assert r["value"] is None and r["u"] is None and r["u_parts"]["basis"] is None and not r["use_allowed"]


@pytest.mark.parametrize("where, key, bad", [
    ("row", "norm_ratio", 1 + 2e-6), ("row", "checkA_split_X", 1e-11), ("form", "checkB_dev", 1e-9),
    ("form", "checkC_rel", 2e-3), ("form", "checkD_sg_dev", 2e-4), ("form", "checkD_T_rel", 2e-3),
    ("row", "reference_plain_dev", 2e-12), ("row", "reference_plain_dev", None),
    ("row", "reference_file", "ps2_rows/x.json")])
@pytest.mark.parametrize("which", [(10, 7, 8), (10, 8, 8)])
def test_a_failing_check_in_either_new_row_gives_no_value_and_no_verdict(where, key, bad, which):
    v = power_rows()
    v = {f: x + (V6 - v[6]) for f, x in v.items()}
    known, new, pq2v = case(v)
    new = copy.deepcopy(new)
    (new[which] if where == "row" else new[which]["form"])[key] = bad
    data, text = R.apply_rule(known, new, pq2v, SHA_OK)
    r = data["result"]
    assert r["test"] == "not formed" and r["value"] is None and r["RA"] is None and not r["use_allowed"]
    assert "=> test: not formed" in text


def test_checks_7_to_9_give_no_value_but_leave_the_verdict():
    v = power_rows()
    v = {f: x + (V6 - v[6]) for f, x in v.items()}
    for mutate in ("positive", "noise", "plain_step", "bound"):
        known, new, pq2v = case(v)
        new = copy.deepcopy(new)
        if mutate == "positive":
            new[(10, 8, 8)]["form"]["T"] = 1.0
        elif mutate == "noise":
            new[(10, 8, 8)]["row"]["row_noise"] = v[8] * 1.02
        elif mutate == "plain_step":
            new[(10, 8, 8)]["row"]["row_plain"] = new[(10, 7, 8)]["row"]["row_plain"] - 1e-8
        else:                                                              # all rows up: value - u above the bound
            known, new, pq2v = case({f: x + 4e-5 for f, x in v.items()})
        r = R.apply_rule(known, new, pq2v, SHA_OK)[0]["result"]
        assert r["value"] is None and r["test"] in ("holds", "fails"), mutate


def test_a_changed_known_file_or_value_gives_no_verdict():
    v = power_rows()
    v = {f: x + (V6 - v[6]) for f, x in v.items()}
    known, new, pq2v = case(v)
    sha = dict(SHA_OK)
    sha["pq2_rows/pq2_O10_F5_n8.json"] = False
    r = R.apply_rule(known, new, pq2v, sha)[0]["result"]
    assert r["test"] == "not formed" and r["value"] is None
    pq2v = dict(pq2v, value=pq2v["value"] + 1e-15)                         # PQ2's value is not its row
    r = R.apply_rule(known, new, pq2v, SHA_OK)[0]["result"]
    assert r["test"] == "not formed" and r["value"] is None


def test_the_known_files_are_the_pinned_committed_files():
    for name, h in R.KNOWN_SHA256.items():
        assert hashlib.sha256((W5 / name).read_bytes()).hexdigest() == h, name
    assert all(R.known_files_ok().values())
    d = json.loads((W5 / "pq2_value.json").read_text())["result"]
    assert d["value"] == V6 and d["u"] == U6
    assert R.pq2.load_rows()[(10, 6, 8)]["row"]["row"] == V6


def test_parts_and_merges_are_refused_outside_the_rule(tmp_path, monkeypatch):
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    for f, k in ((6, 0), (7, 2), (8, 4), (8, -1), (9, 0)):
        with pytest.raises(SystemExit):
            R.run_part(f, k, directory=tmp_path)
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    with pytest.raises(SystemExit):
        R.run_part(7, 0, directory=tmp_path)
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    R.part_file(7, 0, tmp_path).write_text("{}")
    with pytest.raises(SystemExit):                                       # never rerun
        R.run_part(7, 0, directory=tmp_path)
    with pytest.raises(SystemExit):                                       # part 1 missing; part 0 not PQ3's
        R.load_parts(7, tmp_path)
    with pytest.raises(SystemExit):
        R.run_merge(6, tmp_path, tmp_path)
    R.row_file(8, tmp_path).write_text("{}")
    with pytest.raises(SystemExit):                                       # merged once
        R.run_merge(8, tmp_path, tmp_path)
    with pytest.raises(SystemExit):
        R.load_new_rows(tmp_path)


def test_a_part_of_another_row_is_refused(tmp_path):
    good = {"rule": "PQ3", "tool": "fo_split_p", "index": 0, "parts": 2, "omega": 10, "omega_f": 7,
            "quadrature_n": 8, "chunk": 1500, "threads": "1"}
    R.part_file(7, 1, tmp_path).write_text(json.dumps(dict(good, index=1)))
    for key, val in (("rule", "PQ2"), ("parts", 4), ("omega", 8), ("quadrature_n", 10), ("threads", "2"),
                     ("index", 1)):
        R.part_file(7, 0, tmp_path).write_text(json.dumps(dict(good, **{key: val})))
        with pytest.raises(SystemExit):
            R.load_parts(7, tmp_path)
    R.part_file(7, 0, tmp_path).write_text(json.dumps(good))
    assert [p["index"] for p in R.load_parts(7, tmp_path)] == [0, 1]


def test_the_committed_value_is_the_rule_applied_to_the_committed_rows():
    if not R.VALUE_FILE.exists():
        pytest.skip("rule PQ3 not yet applied")
    data, text = R.apply_rule(R.pq2.load_rows(), R.load_new_rows(),
                              json.loads(R.pq2.VALUE_FILE.read_text())["result"], R.known_files_ok())
    assert json.loads(R.VALUE_FILE.read_text()) == json.loads(json.dumps(data))
    assert R.OUTPUT_FILE.read_text() == text


def test_the_law_through_456_is_pq2s_on_its_committed_rows():
    """PQ3's power_law through Omega_F = 4, 5, 6 on PQ2's committed rows gives PQ2's committed p, power tail and
    rho, bit for bit (PQ2's formula moved up by two is the same formula)."""
    rows = R.pq2.load_rows()
    d = json.loads(R.pq2.VALUE_FILE.read_text())["result"]
    law = R.power_law(*(rows[(10, f, 8)]["row"]["row"] for f in (4, 5, 6)), 6)
    assert law["p"] == d["p"] and law["tail"] == d["power_tail"] and law["rho"] == d["rho"]
    assert law["D_prev"] == d["D5"] and law["D"] == d["D6"]
