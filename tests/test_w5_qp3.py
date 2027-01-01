"""Tests of rule QP3 (Q57 of 2^3P at Omega = 18, helium/w5/qp3_q57_p.py), W5 run 86.

The rule's rows need the DGX Spark (sub-task W5a), so the fast tests run the rule on made-up rows in a temporary
folder (QP2's and QP1's committed rows relabelled, with made-up Q57 at Omega = 18; the dry run's rows): the value
and the three parts of u by hand, each check failing on its own, the row guard of the rows command, and that the
value and repro commands write nothing without rows. One slow test (about 90 s) computes the row
(Omega, n) = (6, 10) with the rule's rows command and asks it to reproduce H5's committed row."""

import contextlib
import copy
import io
import json
import math
import os
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h3"))

import qp3_q57_p as Q  # noqa: E402
from assemble_h3 import basis_uncertainty  # noqa: E402


@pytest.fixture
def made_up(tmp_path):
    Q.made_up_rows(tmp_path)
    return Q.load_rows(tmp_path), Q.reference_inputs()


def run(rows, refs):
    return Q.apply_rule(rows, *refs)


def test_rule_constants_are_those_of_the_docstring():
    assert Q.NEW_PRODUCTION == ((18, 12), (18, 10), (18, 8))
    assert Q.QP2_PRODUCTION == ((14, 12), (16, 12))
    assert Q.REPRO == (12, 12) and Q.VALUE_ROW == (18, 12)
    assert Q.SERIES == ((14, 12), (16, 12), (18, 12))
    assert Q.ORDER_SERIES == ((18, 8), (18, 10), (18, 12))
    assert (Q.TOL_ENERGY, Q.TOL_REPRO, Q.TOL_NORM, Q.TOL_Q1) == (1e-20, 1e-7, 1e-7, 1e-12)
    assert Q.ALLOWED == {18: (12, 10, 8), 12: (12,)}
    doc = Q.__doc__
    for text in ("(18, 12), (18, 10), (18, 8)", "(14, 12), (16, 12)", "Reproduction row, fixed now",
                 "noise part: |L2| x eps of the row (18, 12)", "only if QP3's u is below QP2's"):
        assert text in doc


def test_committed_rows_if_any_are_the_rules():
    # The rule was pushed before any of its rows (sub-task W5a makes them on the DGX Spark); whatever rows are
    # committed later must be the rule's own, one file per (Omega, n).
    folder = W5 / "qp3_rows"
    allowed = {Q.row_name(o, n) for o, ns in Q.ALLOWED.items() for n in ns}
    for p in (sorted(folder.iterdir()) if folder.exists() else []):
        assert p.name in allowed
        row = json.loads(p.read_text())
        assert row["rule"] == "QP3" and row["state"] == "2^3P" and Q.row_name(row["omega"], row["quadrature_n"]) == p.name


def test_reference_inputs_hold_omega_18():
    qp2_repro, qp2, h5_e, q1 = Q.reference_inputs()
    assert h5_e[18]["N"] == 2660 and h5_e[12]["N"] == 910
    assert h5_e[18]["E"].startswith("-2.13316419077925")
    assert abs(q1[18] - 15.819308907680562687) < 1e-12
    assert qp2_repro["omega"] == 12 and qp2_repro["quadrature_n"] == 12 and qp2_repro["rule"] == "QP2"
    assert qp2["rule"] == "QP2" and qp2["all_checks_pass"] is True
    assert qp2["value"] == 24.525750937959984 and qp2["u"] == 1.645737312117035e-05


def test_qp2_rows_used_are_qp2s_committed_files(made_up):
    rows, _ = made_up
    for key in Q.QP2_PRODUCTION:
        assert rows[key] == json.loads((W5 / "qp2_rows" / Q.row_name(*key)).read_text())
        assert rows[key]["rule"] == "QP2"


def test_value_and_u_by_hand(made_up):
    rows, refs = made_up
    out = run(rows, refs)
    assert out["all_checks_pass"] is True
    assert out["value"] == rows[(18, 12)]["values"]["Q57"]
    series = [rows[k]["values"]["Q57"] for k in ((14, 12), (16, 12), (18, 12))]
    oseries = [rows[k]["values"]["Q57"] for k in ((18, 8), (18, 10), (18, 12))]
    vr = rows[(18, 12)]
    noise = abs(vr["checks"]["L2"]) * abs(vr["checks"]["norm_quadrature"] / vr["checks"]["norm_exact"] - 1)
    assert out["u_parts"] == {"basis": basis_uncertainty(series), "quadrature_order": basis_uncertainty(oseries),
                              "noise": noise}
    assert out["u"] == basis_uncertainty(series) + basis_uncertainty(oseries) + noise
    # the tail function by hand: ratio below 0.8, so max(d2, d2 q/(1 - q)); here q < 1/2, so d2
    d1, d2 = abs(series[1] - series[0]), abs(series[2] - series[1])
    q = d2 / d1
    assert q < 0.5 and out["u_parts"]["basis"] == max(d2, d2 * q / (1 - q)) == d2
    assert math.isclose(noise, 124.3 * 1e-9, rel_tol=2e-3)


def test_use_clause_and_no_reading_against_qp2(made_up):
    rows, refs = made_up
    out = run(rows, refs)
    qp2 = refs[1]
    assert out["use_clause"] == {"u_below_QP2": out["u"] < qp2["u"]} == {"u_below_QP2": True}
    assert "RA" not in out
    # QP3 - QP2 is the last basis step, and u's basis part is at least that step
    assert out["value"] - qp2["value"] == out["steps"]["16_to_18"]
    assert out["u_parts"]["basis"] >= abs(out["value"] - qp2["value"])
    # the use clause at its edge: a larger order step makes u exceed QP2's; every check still passes
    bad = copy.deepcopy(rows)
    bad[(18, 10)]["values"]["Q57"] = bad[(18, 12)]["values"]["Q57"] - 1.35e-5
    bad[(18, 8)]["values"]["Q57"] = bad[(18, 10)]["values"]["Q57"] - 4.3e-5
    out2 = run(bad, refs)
    assert out2["all_checks_pass"] is True and out2["u"] > qp2["u"]
    assert out2["use_clause"] == {"u_below_QP2": False}


def test_missing_rows_give_no_value(made_up):
    rows, refs = made_up
    for key in Q.PRODUCTION + (Q.REPRO,):
        bad = dict(rows)
        del bad[key]
        out = run(bad, refs)
        assert out["value"] is None and out["u"] is None and out["all_checks_pass"] is False
        assert out["checks"][0]["detail"]["missing"] == [list(key)]


def failing(rows, refs, mutate):
    bad = copy.deepcopy(rows)
    mutate(bad)
    out = run(bad, refs)
    assert out["value"] is None and out["u"] is None and out["all_checks_pass"] is False
    return [c["check"][:3] for c in out["checks"] if not c["pass"]]


def test_check_1_state(made_up):
    rows, refs = made_up

    def energy(b):
        b[(18, 12)]["E"] = "-2.133164190779251307"   # 1.2e-18 from H5's stored energy
    assert failing(rows, refs, energy) == ["(1)"]

    def energy_edge(b):
        b[(18, 12)]["E"] = "-2.13316419077925130579"   # 1.6e-20 from it: fails at 1e-20 (a 53-bit check would not)
    assert failing(rows, refs, energy_edge) == ["(1)"]
    ok = copy.deepcopy(rows)
    ok[(18, 12)]["E"] = "-2.133164190779251305774330"     # 5e-24 from it: passes
    assert run(ok, refs)["all_checks_pass"] is True

    def size(b):
        b[(18, 10)]["N"] = 2659
    assert failing(rows, refs, size) == ["(1)"]

    def label(b):
        b[(18, 8)]["rule"] = "QP2"
    assert failing(rows, refs, label) == ["(1)"]

    def state(b):
        b[(12, 12)]["state"] = "2^3S"
    assert failing(rows, refs, state) == ["(1)"]


def test_check_2_reproduction(made_up):
    rows, refs = made_up

    def off(b):
        b[(12, 12)]["values"]["Q57"] += 2e-7
    assert failing(rows, refs, off) == ["(2)"]

    def off_l2(b):
        b[(12, 12)]["checks"]["L2"] += 2e-7
    assert failing(rows, refs, off_l2) == ["(2)"]


def test_check_3_norm(made_up):
    rows, refs = made_up

    def norm(b):
        c = b[(18, 10)]["checks"]
        c["norm_quadrature"] = c["norm_exact"] * (1 + 2e-7)
    assert failing(rows, refs, norm) == ["(3)"]


def test_check_4_f0(made_up):
    rows, refs = made_up

    def f0(b):
        b[(18, 12)]["checks"]["f0_exact"] *= 1 + 1e-11
    assert failing(rows, refs, f0) == ["(4)"]


def test_check_5_basis_steps(made_up):
    rows, refs = made_up

    def grow(b):
        for n in (12, 10, 8):
            b[(18, n)]["values"]["Q57"] -= 1.2e-5   # step 16 -> 18 now -1.55e-5, above 14 -> 16's -1.42e-5
    assert failing(rows, refs, grow) == ["(5)"]


def test_check_6_order_steps(made_up):
    rows, refs = made_up

    def grow(b):
        b[(18, 8)]["values"]["Q57"] = b[(18, 10)]["values"]["Q57"] - 1e-6   # step 8 -> 10 now below 10 -> 12's
    assert failing(rows, refs, grow) == ["(6)"]


def test_check_7_noise_part(made_up):
    rows, refs = made_up
    vr = rows[(18, 12)]
    step = abs(vr["values"]["Q57"] - rows[(16, 12)]["values"]["Q57"])
    eps = 1.01 * step / abs(vr["checks"]["L2"])   # noise just above the step, eps still below check (3)'s 1e-7
    assert eps < 1e-7

    def noisy(b):
        c = b[(18, 12)]["checks"]
        c["norm_quadrature"] = c["norm_exact"] * (1 + eps)
    assert failing(rows, refs, noisy) == ["(7)"]
    # just below the step it passes
    ok = copy.deepcopy(rows)
    c = ok[(18, 12)]["checks"]
    c["norm_quadrature"] = c["norm_exact"] * (1 + 0.99 * step / abs(c["L2"]))
    out = run(ok, refs)
    assert out["all_checks_pass"] is True and math.isclose(out["u_parts"]["noise"], 0.99 * step, rel_tol=1e-6)


def test_check_8_qp2_record(made_up):
    rows, refs = made_up
    qp2_repro, qp2, h5_e, q1 = refs
    for mutate in (lambda d: d["series_Q57"].__setitem__("16", d["series_Q57"]["16"] + 1e-12),
                   lambda d: d.__setitem__("all_checks_pass", False),
                   lambda d: d.__setitem__("rule", "QP1")):
        bad = copy.deepcopy(qp2)
        mutate(bad)
        out = Q.apply_rule(rows, qp2_repro, bad, h5_e, q1)
        assert out["value"] is None and [c["check"][:3] for c in out["checks"] if not c["pass"]] == ["(8)"]


def test_rows_command_refuses_rows_outside_the_rule(tmp_path, monkeypatch):
    monkeypatch.setattr(Q, "ROWS", tmp_path / "qp3_rows")
    for omega, orders in ((16, [12]), (18, [14]), (12, [10]), (18, [12, 11])):
        with pytest.raises(SystemExit):
            Q.check_row_request(omega, orders, tmp_path / "qp3_rows")
    Q.check_row_request(18, [12, 10, 8], tmp_path / "qp3_rows")
    Q.check_row_request(12, [12], tmp_path / "qp3_rows")
    Q.check_row_request(4, [4], tmp_path / "scratch")       # a scratch folder takes anything
    (tmp_path / "qp3_rows").mkdir()
    (tmp_path / "qp3_rows" / "omega18_n10.json").write_text("{}")
    with pytest.raises(SystemExit):                        # rows are written once
        Q.check_row_request(18, [12, 10, 8], tmp_path / "qp3_rows")
    assert not (tmp_path / "qp3_rows" / "omega18_n12.json").exists()


def test_value_and_repro_write_nothing_without_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(Q, "ROWS", tmp_path / "no_rows")
    out = tmp_path / "out"
    out.mkdir()
    before = sorted(p.name for p in W5.iterdir())
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert Q.main(["value", "--outdir", str(out)]) == 1
        assert Q.main(["repro"]) == 1
    assert "rows missing: nothing written" in buf.getvalue()
    assert "reproduction row (12, 12): all checks pass: False" in buf.getvalue()
    assert list(out.iterdir()) == [] and not (tmp_path / "no_rows").exists()
    assert sorted(p.name for p in W5.iterdir()) == before


def test_repro_command_on_a_reproduction_row(tmp_path, monkeypatch):
    # the made-up reproduction row is QP2's (12, 12) relabelled, so check (2) passes; shifted by 2e-7 it fails
    Q.made_up_rows(tmp_path)
    monkeypatch.setattr(Q, "ROWS", tmp_path)
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert Q.main(["repro"]) == 0
    assert buf.getvalue().count("PASS") == 4 and "all checks pass: True" in buf.getvalue()
    p = tmp_path / Q.row_name(*Q.REPRO)
    r = json.loads(p.read_text())
    r["values"]["Q57"] += 2e-7
    p.write_text(json.dumps(r))
    with contextlib.redirect_stdout(io.StringIO()):
        assert Q.main(["repro"]) == 1


def test_dry_run_passes_and_writes_nothing():
    before = sorted(p.name for p in W5.iterdir())
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        assert Q.main(["dry-run"]) == 0
    text = buf.getvalue()
    assert text.startswith("DRY RUN of rule QP3 on made-up rows (not a value)")
    assert "all checks pass: True" in text and text.count("PASS") == 18 and "FAIL" not in text
    assert sorted(p.name for p in W5.iterdir()) == before


def test_write_value_output(made_up, tmp_path):
    rows, refs = made_up
    out = run(rows, refs)
    lines = Q.write_value(out, tmp_path)
    stored = json.loads((tmp_path / "qp3_value.json").read_text())
    assert stored["value"] == out["value"] and stored["u"] == out["u"]
    text = (tmp_path / "qp3_value_output.txt").read_text()
    assert text == "\n".join(lines) + "\n"
    assert "VALUE: Q57(2^3P) = " in text and "use clause: u(QP3) < u(QP2)" in text and "noise" in text


@pytest.mark.slow
def test_rows_command_reproduces_h5s_omega_6_row(tmp_path):
    """The rows command end to end (solve, H5's route, the row file) at (Omega, n) = (6, 10), against H5's
    committed row (the same code on the same state). About 90 s on the cloud runner."""
    r = subprocess.run([sys.executable, str(W5 / "qp3_q57_p.py"), "rows", "--omega", "6", "--n", "10",
                        "--outdir", str(tmp_path)], capture_output=True, text=True, timeout=1800,
                       env={**os.environ, "OMP_NUM_THREADS": "1"})
    assert r.returncode == 0, r.stderr
    row = json.loads((tmp_path / "omega6_n10.json").read_text())
    h5 = json.loads((ROOT / "helium" / "checks" / "h5" / "q57_log_23P.json").read_text())
    ref = {x["omega"]: x for x in h5["runs"]}[6]
    assert row["rule"] == "QP3" and row["state"] == "2^3P" and row["N"] == ref["N"] == 168
    assert abs(row["values"]["Q57"] - ref["values"]["Q57"]) < 1e-9
    assert abs(row["checks"]["L2"] - ref["checks"]["L2"]) < 1e-9
    assert row["checks"]["points"] == ref["checks"]["points"]
    assert row["peak_memory_gb"] > 0 and row["machine"]["OMP_NUM_THREADS"] == "1"
