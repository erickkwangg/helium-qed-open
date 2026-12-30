"""Tests of rule QP2 (Q57 of 2^3P at quadrature order 12, helium/w5/qp2_q57_p.py), rule S10 (rules S5 to S9 with
QP2's Q57, helium/w5/s10_q57p2.py) and their comparison (compare_qp2.py). W5 run 30. Fast: the rows are read from
helium/w5/qp2_rows/ and helium/w5/qp1_rows/, not recomputed (the row (16, 12) takes about half an hour on the
cloud runner)."""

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

import qp2_q57_p as Q  # noqa: E402


def committed_inputs():
    return Q.load_rows(), *Q.reference_inputs()


def test_rule_on_committed_rows_reproduces_value_file():
    rows, qp1_repro, h5_e, q1 = committed_inputs()
    out = Q.apply_rule(rows, qp1_repro, h5_e, q1)
    stored = json.loads((W5 / "qp2_value.json").read_text())
    assert out["all_checks_pass"] is True and stored["all_checks_pass"] is True
    assert out["value"] == stored["value"] and out["u"] == stored["u"]
    assert out["value"] == rows[Q.VALUE_ROW]["values"]["Q57"]
    # u: the same tail function on the basis series (order 12) and on the order series (Omega = 16)
    sys.path.insert(0, str(ROOT / "helium" / "checks" / "h3"))
    from assemble_h3 import basis_uncertainty
    series = [rows[k]["values"]["Q57"] for k in Q.SERIES]
    oseries = [rows[k]["values"]["Q57"] for k in Q.ORDER_SERIES]
    assert out["u"] == basis_uncertainty(series) + basis_uncertainty(oseries)
    assert out["u"] >= abs(oseries[-1] - oseries[-2]) + abs(series[-1] - series[-2])
    assert list(Q.PRODUCTION) == [(12, 12), (14, 12), (16, 12), (16, 10), (16, 8)] and Q.REPRO == (12, 10)
    assert stored["state"] == "2^3P" and stored["rule"] == "QP2"


def test_two_production_rows_are_qp1s_committed_rows():
    rows, _, _, _ = committed_inputs()
    for key in Q.QP1_PRODUCTION:
        assert rows[key] == json.loads((W5 / "qp1_rows" / Q.row_name(*key)).read_text())
    for key in Q.NEW_PRODUCTION + (Q.REPRO,):
        assert rows[key].get("rule") == "QP2"
    # the Omega = 16 rows of QP1 and QP2 come from the same state
    assert rows[(16, 12)]["E"] == rows[(16, 10)]["E"] == rows[(16, 8)]["E"]
    assert rows[(12, 12)]["E"] == rows[(12, 10)]["E"]


def test_rule_refuses_a_missing_row():
    rows, qp1_repro, h5_e, q1 = committed_inputs()
    for key in ((16, 8), Q.REPRO):
        bad = dict(rows)
        del bad[key]
        out = Q.apply_rule(bad, qp1_repro, h5_e, q1)
        assert out["value"] is None and out["all_checks_pass"] is False


def test_rule_refuses_growing_steps_a_row_that_does_not_reproduce_qp1_and_another_state():
    rows, qp1_repro, h5_e, q1 = committed_inputs()
    bad = copy.deepcopy(rows)
    s1 = bad[(14, 12)]["values"]["Q57"] - bad[(12, 12)]["values"]["Q57"]
    bad[(16, 12)]["values"]["Q57"] = bad[(14, 12)]["values"]["Q57"] + 2 * s1  # a basis step larger than the last
    assert Q.apply_rule(bad, qp1_repro, h5_e, q1)["value"] is None
    bad = copy.deepcopy(rows)
    o1 = bad[(16, 10)]["values"]["Q57"] - bad[(16, 8)]["values"]["Q57"]
    bad[(16, 12)]["values"]["Q57"] = bad[(16, 10)]["values"]["Q57"] + 2 * o1  # an order step larger than the last
    out = Q.apply_rule(bad, qp1_repro, h5_e, q1)
    assert out["value"] is None
    assert [c["pass"] for c in out["checks"] if c["check"].startswith("(6)")] == [False]
    bad = copy.deepcopy(rows)
    bad[Q.REPRO]["values"]["Q57"] += 1e-6  # ten times check (2)'s tolerance
    out = Q.apply_rule(bad, qp1_repro, h5_e, q1)
    assert out["value"] is None
    assert [c["pass"] for c in out["checks"] if c["check"].startswith("(2)")] == [False]
    bad = copy.deepcopy(rows)
    bad[(14, 12)]["E"] = "-2.1331641907789842310"  # a different state at Omega = 14
    assert Q.apply_rule(bad, qp1_repro, h5_e, q1)["value"] is None


def test_rows_are_h5s_route_on_h3s_states():
    import q57_log
    rows, _, h5_e, _ = committed_inputs()
    assert sorted(rows) == sorted(Q.PRODUCTION + (Q.REPRO,))
    for (omega, n), r in rows.items():
        assert r["omega"] == omega and r["quadrature_n"] == n and r["N"] == h5_e[omega]["N"]
        assert r["state"] == "2^3P"
        v = r["values"]
        # Q57 = f'(0)(1 + gamma) - L2 and the Kato variant, as q57_log.run_one defines them
        assert abs(v["Q57"] - (r["checks"]["f1_nucleus"] * (1 + q57_log.GAMMA) - r["checks"]["L2"])) < 1e-12
        assert abs(v["Q57_kato_cusp"] - (-4.0 * r["checks"]["f0_exact"] * (1 + q57_log.GAMMA) - r["checks"]["L2"])) < 1e-12
    # a higher order means more points (QP1's committed rows: 2,180,464 at n = 8 and 4,259,960 at n = 10)
    pts = {n: rows[(16, n)]["checks"]["points"] for n in (8, 10, 12)}
    assert pts[8] == 2180464 and pts[10] == 4259960 and pts[12] > pts[10]
    assert rows[(12, 12)]["checks"]["points"] == rows[(14, 12)]["checks"]["points"] == pts[12]


def s10_tmp(tmp_path, monkeypatch, with_qp2=True):
    import s10_q57p2 as S10
    names = ["qp1_value.json", "qs1_value.json", "s5_values.json", "s6_values.json", "s7_values.json",
             "s8_values.json", "s9_values.json"]
    if with_qp2:
        names.append("qp2_value.json")
    for name in names:
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S10, "HERE", tmp_path)
    return S10


def test_s10_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S10 = s10_tmp(tmp_path, monkeypatch)
    with contextlib.redirect_stdout(io.StringIO()):
        assert S10.main([]) == 0
    for name in ("s10_values.json", "s10_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s10_changes_only_2_3P_and_only_through_q57():
    s10 = json.loads((W5 / "s10_values.json").read_text())
    assert s10["rule"] == "S10" and s10["all_guards_pass"] is True
    assert s10["values"]["2^3S"].startswith("unchanged")
    s7, s8 = json.loads((W5 / "s7_values.json").read_text()), json.loads((W5 / "s8_values.json").read_text())
    assert s10["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    p = s10["values"]["2^3P"]
    qp1, qp2 = (json.loads((W5 / f"{k}_value.json").read_text()) for k in ("qp1", "qp2"))
    assert p["Q57"]["S10 (rule QP2)"] == {"value": qp2["value"], "u": qp2["u"]}
    assert p["Q57"]["S8 (rule QP1)"] == {"value": qp1["value"], "u": qp1["u"]}
    assert p["terms"]["E_rad2"]["change"] == "0.0" and p["terms"]["E_rad3"]["change"] == "0.0"
    assert p["total"]["replaces_A_T"] == s8["values"]["2^3P"]["total"]["A_T"]
    assert p["E_SE"]["B"] == s8["values"]["2^3P"]["E_SE"]["B"]
    # the changes follow S7's derivative of the total in Q57 of 2^3P
    dq = qp2["value"] - qp1["value"]
    d_tot = float(p["total"]["A_T"]) - float(p["total"]["replaces_A_T"])
    assert abs(d_tot - s7["values"]["2^3P"]["budget"]["Q57"]["dE_dx"] * dq) < 1e-12
    # the guard that 2^3S is rule S9's, recomputed with QS1's Q57
    assert s10["guards"]["(4) 2^3S: rule S9's stored values are reproduced with QS1's Q57"] is True


def test_s10_dry_run_writes_nothing(tmp_path, monkeypatch):
    S10 = s10_tmp(tmp_path, monkeypatch, with_qp2=False)
    with contextlib.redirect_stdout(io.StringIO()):
        assert S10.main(["--dry-run"]) == 0
    assert not (tmp_path / "s10_values.json").exists()


def test_s10_writes_nothing_for_a_qp2_file_without_a_value(tmp_path, monkeypatch):
    S10 = s10_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "qp2_value.json").read_text())
    d["value"], d["all_checks_pass"] = None, False
    (tmp_path / "qp2_value.json").write_text(json.dumps(d))
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            rc = S10.main([])
    except TypeError:  # as pushed, S10 stops when mpmath meets the NaN that guard (1) puts in place of the value
        rc = 1
    assert rc == 1
    assert not (tmp_path / "s10_values.json").exists()
    assert not (tmp_path / "s10_values_output.txt").exists()


def test_compare_qp2_reproduces_committed_output():
    import compare_qp2
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert compare_qp2.main() == 0
    assert buf.getvalue() == (W5 / "compare_qp2_output.txt").read_text()
