"""Tests of rule QS1 (Q57 of 2^3S at quadrature order 12, helium/w5/qs1_q57_s.py), rule S9 (rules S5 to S8 with
QS1's Q57, helium/w5/s9_q57s.py) and their comparison (compare_qs1.py). W5 run 29. Fast: the rows are read from
helium/w5/qs1_rows/, not recomputed (the row (12, 12) takes several minutes on the cloud runner)."""

import contextlib
import copy
import io
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import qs1_q57_s as Q  # noqa: E402


def committed_inputs():
    return Q.load_rows(), *Q.reference_inputs()


def test_rule_on_committed_rows_reproduces_value_file():
    rows, h5_rows, h5_e, q1 = committed_inputs()
    out = Q.apply_rule(rows, h5_rows, h5_e, q1)
    stored = json.loads((W5 / "qs1_value.json").read_text())
    assert out["all_checks_pass"] is True and stored["all_checks_pass"] is True
    assert out["value"] == stored["value"] and out["u"] == stored["u"]
    assert out["value"] == rows[Q.VALUE_ROW]["values"]["Q57"]
    # u: the same tail function on the basis series (order 12) and on the order series (Omega = 12)
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "h3"))
    from assemble_h3 import basis_uncertainty
    series = [rows[k]["values"]["Q57"] for k in Q.SERIES]
    oseries = [rows[k]["values"]["Q57"] for k in Q.ORDER_SERIES]
    assert out["u"] == basis_uncertainty(series) + basis_uncertainty(oseries)
    assert out["u"] >= abs(oseries[-1] - oseries[-2]) + abs(series[-1] - series[-2])
    assert list(Q.PRODUCTION) == [(8, 12), (10, 12), (12, 12), (12, 10), (12, 8)]
    assert stored["state"] == "2^3S" and stored["rule"] == "QS1"


def test_rule_refuses_a_missing_row():
    rows, h5_rows, h5_e, q1 = committed_inputs()
    del rows[(12, 8)]
    out = Q.apply_rule(rows, h5_rows, h5_e, q1)
    assert out["value"] is None and out["all_checks_pass"] is False


def test_rule_refuses_growing_steps_rows_that_do_not_reproduce_h5_and_another_state():
    rows, h5_rows, h5_e, q1 = committed_inputs()
    bad = copy.deepcopy(rows)
    s1 = bad[(10, 12)]["values"]["Q57"] - bad[(8, 12)]["values"]["Q57"]
    bad[(12, 12)]["values"]["Q57"] = bad[(10, 12)]["values"]["Q57"] + 2 * s1  # a basis step larger than the last
    assert Q.apply_rule(bad, h5_rows, h5_e, q1)["value"] is None
    bad = copy.deepcopy(rows)
    o1 = bad[(12, 10)]["values"]["Q57"] - bad[(12, 8)]["values"]["Q57"]
    bad[(12, 12)]["values"]["Q57"] = bad[(12, 10)]["values"]["Q57"] + 2 * o1  # an order step larger than the last
    out = Q.apply_rule(bad, h5_rows, h5_e, q1)
    assert out["value"] is None
    assert [c["pass"] for c in out["checks"] if c["check"].startswith("(6)")] == [False]
    for key in ((12, 10), (12, 8)):
        bad = copy.deepcopy(rows)
        bad[key]["values"]["Q57"] += 1e-6  # ten times check (2)'s tolerance
        out = Q.apply_rule(bad, h5_rows, h5_e, q1)
        assert out["value"] is None
        assert sorted(c["pass"] for c in out["checks"] if c["check"].startswith("(2)")) == [False, True]
    bad = copy.deepcopy(rows)
    bad[(10, 12)]["E"] = "-2.1331641907789842310"  # a different state at Omega = 10
    assert Q.apply_rule(bad, h5_rows, h5_e, q1)["value"] is None


def test_rows_are_h5s_route_on_h3s_states():
    import q57_log
    rows, _, h5_e, _ = committed_inputs()
    assert sorted(rows) == sorted(Q.PRODUCTION)
    for (omega, n), r in rows.items():
        assert r["omega"] == omega and r["quadrature_n"] == n and r["N"] == h5_e[omega]["N"]
        assert r["state"] == "2^3S"
        v = r["values"]
        # Q57 = f'(0)(1 + gamma) - L2 and the Kato variant, as q57_log.run_one defines them
        assert abs(v["Q57"] - (r["checks"]["f1_nucleus"] * (1 + q57_log.GAMMA) - r["checks"]["L2"])) < 1e-12
        assert abs(v["Q57_kato_cusp"] - (-4.0 * r["checks"]["f0_exact"] * (1 + q57_log.GAMMA) - r["checks"]["L2"])) < 1e-12
    # a higher order means more points (H5's committed rows: 2,180,464 at n = 8 and 4,259,960 at n = 10)
    pts = {n: rows[(12, n)]["checks"]["points"] for n in (8, 10, 12)}
    assert pts[8] == 2180464 and pts[10] == 4259960 and pts[12] > pts[10]


def s9_tmp(tmp_path, monkeypatch, with_qs1=True):
    import s9_q57s as S9
    names = ["qp1_value.json", "s5_values.json", "s6_values.json", "s7_values.json", "s8_values.json"]
    if with_qs1:
        names.append("qs1_value.json")
    for name in names:
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S9, "HERE", tmp_path)
    return S9


def test_s9_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S9 = s9_tmp(tmp_path, monkeypatch)
    with contextlib.redirect_stdout(io.StringIO()):
        assert S9.main([]) == 0
    for name in ("s9_values.json", "s9_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s9_changes_only_2_3S_and_only_through_q57():
    s9 = json.loads((W5 / "s9_values.json").read_text())
    assert s9["rule"] == "S9" and s9["all_guards_pass"] is True
    assert s9["values"]["2^3P"].startswith("unchanged")
    s7 = json.loads((W5 / "s7_values.json").read_text())
    assert s9["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    p = s9["values"]["2^3S"]
    qs1 = json.loads((W5 / "qs1_value.json").read_text())
    assert p["Q57"]["S9 (rule QS1)"] == {"value": qs1["value"], "u": qs1["u"]}
    assert p["terms"]["E_rad2"]["change"] == "0.0" and p["terms"]["E_rad3"]["change"] == "0.0"
    assert p["total"]["replaces_A_T"] == s7["values"]["2^3S"]["A_T"]
    # the changes follow S7's derivative of the total in Q57 of 2^3S
    dq = qs1["value"] - p["Q57"]["S5 to S8 (H5)"]["value"]
    d_tot = float(p["total"]["A_T"]) - float(p["total"]["replaces_A_T"])
    assert abs(d_tot - s7["values"]["2^3S"]["budget"]["Q57"]["dE_dx"] * dq) < 1e-12
    # the guard that 2^3P is rule S8's, recomputed with QP1's Q57
    assert s9["guards"]["(4) 2^3P: rule S8's stored values are reproduced with QP1's Q57"] is True


def test_s9_dry_run_writes_nothing(tmp_path, monkeypatch):
    S9 = s9_tmp(tmp_path, monkeypatch, with_qs1=False)
    with contextlib.redirect_stdout(io.StringIO()):
        assert S9.main(["--dry-run"]) == 0
    assert not (tmp_path / "s9_values.json").exists()


def test_compare_qs1_reproduces_committed_output():
    import compare_qs1
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert compare_qs1.main() == 0
    assert buf.getvalue() == (W5 / "compare_qs1_output.txt").read_text()
