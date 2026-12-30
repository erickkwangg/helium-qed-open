"""Tests of rule QP1 (Q57 of 2^3P on larger bases, helium/w5/qp1_q57_p.py), rule S8 (rules S5 to S7 with QP1's
Q57, helium/w5/s8_q57p.py) and their comparison (compare_qp1.py). W5 run 25. Fast: the rows are read from
helium/w5/qp1_rows/, not recomputed (one row at Omega = 16 takes about 20 minutes on the cloud runner)."""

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

import qp1_q57_p as Q  # noqa: E402


def committed_inputs():
    return Q.load_rows(), *Q.reference_inputs()


def test_rule_on_committed_rows_reproduces_value_file():
    rows, h5_rows, h5_e, q1 = committed_inputs()
    out = Q.apply_rule(rows, h5_rows, h5_e, q1)
    stored = json.loads((W5 / "qp1_value.json").read_text())
    assert out["all_checks_pass"] is True and stored["all_checks_pass"] is True
    assert out["value"] == stored["value"] and out["u"] == stored["u"]
    assert out["value"] == rows[Q.VALUE_ROW]["values"]["Q57"]
    # u is H5's form: the basis tail of the three largest bases plus the order step at the largest
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "h3"))
    from assemble_h3 import basis_uncertainty
    series = [rows[k]["values"]["Q57"] for k in Q.SERIES]
    assert out["u"] == basis_uncertainty(series) + abs(series[-1] - rows[Q.ORDER_ROW]["values"]["Q57"])
    assert [k for k in Q.PRODUCTION] == [(12, 10), (14, 10), (16, 10), (16, 8)]


def test_rule_refuses_a_missing_row():
    rows, h5_rows, h5_e, q1 = committed_inputs()
    del rows[(16, 8)]
    out = Q.apply_rule(rows, h5_rows, h5_e, q1)
    assert out["value"] is None and out["all_checks_pass"] is False


def test_rule_refuses_growing_steps_and_a_row_that_does_not_reproduce_h5():
    rows, h5_rows, h5_e, q1 = committed_inputs()
    bad = copy.deepcopy(rows)
    s1 = bad[(14, 10)]["values"]["Q57"] - bad[(12, 10)]["values"]["Q57"]
    bad[(16, 10)]["values"]["Q57"] = bad[(14, 10)]["values"]["Q57"] + 2 * s1  # a step larger than the last
    assert Q.apply_rule(bad, h5_rows, h5_e, q1)["value"] is None
    bad = copy.deepcopy(rows)
    bad[(12, 10)]["values"]["Q57"] += 1e-6  # ten times check (2)'s tolerance
    out = Q.apply_rule(bad, h5_rows, h5_e, q1)
    assert out["value"] is None
    assert [c["pass"] for c in out["checks"] if c["check"].startswith("(2)")] == [False]
    bad = copy.deepcopy(rows)
    bad[(14, 10)]["E"] = "-2.1331641907789842310"  # a different state at Omega = 14
    assert Q.apply_rule(bad, h5_rows, h5_e, q1)["value"] is None


def test_rows_are_h5s_route_on_h3s_states():
    import q57_log
    rows, _, h5_e, _ = committed_inputs()
    for (omega, n), r in rows.items():
        assert r["omega"] == omega and r["quadrature_n"] == n and r["N"] == h5_e[omega]["N"]
        assert r["state"] == "2^3P"
        v = r["values"]
        # Q57 = f'(0)(1 + gamma) - L2 and the Kato variant, as q57_log.run_one defines them
        assert abs(v["Q57"] - (r["checks"]["f1_nucleus"] * (1 + q57_log.GAMMA) - r["checks"]["L2"])) < 1e-12
        assert abs(v["Q57_kato_cusp"] - (-4.0 * r["checks"]["f0_exact"] * (1 + q57_log.GAMMA) - r["checks"]["L2"])) < 1e-12


def test_s8_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    import s8_q57p as S8
    for name in ("qp1_value.json", "s5_values.json", "s6_values.json", "s7_values.json"):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S8, "HERE", tmp_path)
    with contextlib.redirect_stdout(io.StringIO()):
        assert S8.main([]) == 0
    for name in ("s8_values.json", "s8_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s8_changes_only_2_3P_and_only_through_q57():
    s8 = json.loads((W5 / "s8_values.json").read_text())
    assert s8["rule"] == "S8" and s8["all_guards_pass"] is True
    assert s8["values"]["2^3S"].startswith("unchanged")
    s7 = json.loads((W5 / "s7_values.json").read_text())
    assert s8["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    p = s8["values"]["2^3P"]
    qp1 = json.loads((W5 / "qp1_value.json").read_text())
    assert p["Q57"]["S8 (rule QP1)"] == {"value": qp1["value"], "u": qp1["u"]}
    assert p["terms"]["E_rad2"]["change"] == "0.0" and p["terms"]["E_rad3"]["change"] == "0.0"
    assert p["total"]["replaces_A_T"] == s7["values"]["2^3P"]["A_T"]
    # the changes follow S7's derivatives in Q57 (13.461 for the total)
    dq = qp1["value"] - p["Q57"]["S5 to S7 (H5)"]["value"]
    d_tot = float(p["total"]["A_T"]) - float(p["total"]["replaces_A_T"])
    assert abs(d_tot - s7["values"]["2^3P"]["budget"]["Q57"]["dE_dx"] * dq) < 1e-12


def test_s8_dry_run_writes_nothing(tmp_path, monkeypatch):
    import s8_q57p as S8
    for name in ("s5_values.json", "s6_values.json", "s7_values.json"):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S8, "HERE", tmp_path)
    with contextlib.redirect_stdout(io.StringIO()):
        assert S8.main(["--dry-run"]) == 0
    assert not (tmp_path / "s8_values.json").exists()


def test_compare_qp1_reproduces_committed_output():
    import compare_qp1
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert compare_qp1.main() == 0
    assert buf.getvalue() == (W5 / "compare_qp1_output.txt").read_text()
