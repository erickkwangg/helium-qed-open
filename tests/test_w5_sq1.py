"""Tests of rule SQ1 (the quadrature-order part of S_HR's u for 2^3S and 2^3P from the order steps at a small basis,
helium/w5/sq1_order.py). W5 run 50. SQ1 only reads committed rows, so every test is fast (well under a second each)."""

import contextlib
import io
import json
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import sq1_order as SQ  # noqa: E402

ROWS = W5 / "sq1_rows"
HAVE_ROWS = all((ROWS / name).exists() for rows in SQ.NEW_ROWS.values() for name in rows.values())
needs_rows = pytest.mark.skipif(not HAVE_ROWS, reason="SQ1's four rows are not committed yet")


def load(path):
    return json.loads(Path(path).read_text())


def quiet(argv):
    with contextlib.redirect_stdout(io.StringIO()):
        return SQ.main(argv)


def test_inputs_recompute_what_the_value_rules_stored():
    """Guard (1): SP5's value, Omega step and order step, and SH2's steps and u parts, from their committed rows."""
    p, s = SQ.inputs_p(), SQ.inputs_s()
    assert p["errors"] == [] and s["errors"] == []
    sp5, sh2 = load(W5 / "sp5_value.json"), load(W5 / "sh2_value.json")
    assert p["s_v"] == sp5["value"] == sp5["both"]["(10, 8, 1500)"]
    assert p["D8"] == pytest.approx(sp5["both"]["(8, 10, 1500)"] - sp5["both"]["(8, 8, 1500)"], abs=1e-15)
    assert set(p["kept_u_parts"]) == {"omega_step_x2", "noise", "half_asymmetry"}
    assert p["old_u"] == sp5["u"] and p["old_order_step_x2"] == sp5["u_parts"]["order_step_x2"]
    assert s["D8"] == pytest.approx(sh2["steps"]["order_8_to_10_at_omega_10"], rel=1e-12)
    assert set(s["kept_u_parts"]) == {"omega_step_x2", "rounding", "noise", "half_asymmetry"}
    assert f"{s['s_v']:.9f}" == sh2["S_HR"] and f"{s['old_u']:.2e}" == sh2["u"]
    # the small-basis rows the rule reads
    assert sorted(p["small_rows"]) == [8, 10] and sorted(s["small_rows"]) == [8, 10]


def test_order_step_sits_in_the_state_only_quadratures():
    """The docstring's reading: the order-8 -> 10 step of the value's form is nearly the same at two bases, and for
    2^3P its basis-sum ("smooth") part is about 1e-6 of it; for 2^3S the basis-sum entry smooth_PR moves by < 1e-6."""
    for om, n8, n10 in ((2, W5 / "pfree_trial_rows/order_check/omega2_n8_chunk1500.json",
                         W5 / "pfree_trial_rows/order_check/omega2_n10_chunk1500.json"),
                        (8, W5 / "sp4_rows/omega8_n8_chunk1500.json", W5 / "sp4_rows/omega8_n10_chunk1500.json")):
        a, b = load(n8)["forms"]["both"], load(n10)["forms"]["both"]
        assert a["smooth"] + a["scalar"] == pytest.approx(a["value"], abs=1e-12)
        step = b["value"] - a["value"]
        assert 8.4e-5 < step < 8.6e-5, om
        assert abs(b["smooth"] - a["smooth"]) < 1.5e-6 and (b["scalar"] - a["scalar"]) / step > 0.98, om
    s6 = [load(W5 / f"sh1_rows/omega6_n{n}_chunk1500.json")["rows"][0] for n in (8, 10)]
    s10 = [load(W5 / f"sh2_rows/omega10_n{n}_chunk250.json")["rows"][0] for n in (8, 10)]
    for a, b in (s6, s10):
        step = float(b["S_HR_transformed"]) - float(a["S_HR_transformed"])
        assert 7.85e-5 < step < 7.86e-5
        assert abs(float(b["smooth_PR"]) - float(a["smooth_PR"])) < 1e-6


def made_up_inputs(errors=()):
    return {"state": "2^3P", "value_rule": "X", "value_row": "(10, 8, 1500)", "omega_v": 10, "omega_a": 8,
            "s_v": 100.0, "D8": 1.0e-4, "small_rows": {8: 50.0, 10: 50.0 + 1.01e-4},
            "kept_u_parts": {"omega_step_x2": 2e-5, "noise": 3e-4}, "old_value": 100.0, "old_u": 5e-4,
            "old_order_step_x2": 2e-4, "errors": list(errors)}


def test_rule_arithmetic_by_hand_on_made_up_numbers():
    inp = made_up_inputs()
    s10 = inp["small_rows"][10]
    r = SQ.apply_rule(inp, s10 + 3e-6, s10 + 3e-6 + 1e-7)
    d8, d10, d12, D8 = 1.01e-4, 3e-6, 1e-7, 1.0e-4
    assert r["errors"] == []
    assert r["steps"]["d8"] == pytest.approx(d8, abs=1e-14) and r["steps"]["d12"] == pytest.approx(d12, abs=1e-14)
    assert r["value"] == pytest.approx(100.0 + D8 + d10 + d12, abs=1e-13)
    u_order = 2 * d12 + 2 * abs(D8 - d8) * (1 + (d10 + d12) / d8)
    assert r["u_parts"]["order_term"] == pytest.approx(u_order, rel=1e-6)
    assert r["u"] == pytest.approx(2e-5 + 3e-4 + u_order, rel=1e-9)
    assert "order_step_x2" not in r["u_parts"]


def test_guards_3_and_4_stop_the_rule():
    inp = made_up_inputs()
    s10 = inp["small_rows"][10]
    rising = SQ.apply_rule(inp, s10 + 3e-6, s10 + 3e-6 + 4e-6)              # |d12| > |d10|
    assert any("guard 3" in e for e in rising["errors"])
    inp2 = made_up_inputs()
    inp2["D8"] = 1.03e-4                                                     # 2 % from d8
    far = SQ.apply_rule(inp2, s10 + 3e-6, s10 + 3e-6 + 1e-7)
    assert any("guard 4" in e for e in far["errors"])
    carried = SQ.apply_rule(made_up_inputs(errors=["input failed"]), s10 + 3e-6, s10 + 3e-6 + 1e-7)
    assert carried["errors"] == ["input failed"]


def test_new_row_guard_rejects_wrong_or_failing_rows(tmp_path):
    p = load(W5 / "pfree_trial_rows/order_check/omega2_n10_chunk1500.json")
    (tmp_path / "p.json").write_text(json.dumps(p))
    value, fails = SQ.new_row_value("2^3P", tmp_path / "p.json", 2, 10)
    assert fails == [] and value == p["forms"]["both"]["value"]
    _, fails = SQ.new_row_value("2^3P", tmp_path / "p.json", 2, 12)             # not the row the rule names
    assert any("row is" in f for f in fails)
    p["checkC4_gPq_rel"] = 1e-3
    (tmp_path / "p.json").write_text(json.dumps(p))
    _, fails = SQ.new_row_value("2^3P", tmp_path / "p.json", 2, 10)
    assert any("checkC4_gPq_rel" in f for f in fails)
    s = load(W5 / "sh1_rows/omega6_n10_chunk1500.json")
    (tmp_path / "s.json").write_text(json.dumps(s))
    value, fails = SQ.new_row_value("2^3S", tmp_path / "s.json", 6, 10)
    assert fails == [] and value == float(s["rows"][0]["S_HR_transformed"])
    s["rows"][0]["psi_g"] = 1e-3
    (tmp_path / "s.json").write_text(json.dumps(s))
    _, fails = SQ.new_row_value("2^3S", tmp_path / "s.json", 6, 10)
    assert any("psi" in f for f in fails)
    assert SQ.new_row_value("2^3S", tmp_path / "none.json", 6, 12) == (None, ["none.json: missing"])


def test_missing_rows_and_dry_run_write_nothing(tmp_path):
    assert quiet(["--rows", str(tmp_path), "--outdir", str(tmp_path)]) == 1
    assert list(tmp_path.iterdir()) == []
    assert quiet(["--dry-run", "--outdir", str(tmp_path)]) == 0
    assert list(tmp_path.iterdir()) == []


def test_a_failing_new_row_writes_nothing(tmp_path):
    rows = tmp_path / "rows"
    rows.mkdir()
    if HAVE_ROWS:
        for names in SQ.NEW_ROWS.values():
            for name in names.values():
                shutil.copy(ROWS / name, rows / name)
    else:  # stand-ins with the right keys, from the committed order-10 rows
        for (om, n), name in SQ.NEW_ROWS["2^3P"].items():
            r = load(W5 / "pfree_trial_rows/order_check/omega2_n10_chunk1500.json")
            r["quadrature_n"] = n
            (rows / name).write_text(json.dumps(r))
        for (om, n), name in SQ.NEW_ROWS["2^3S"].items():
            r = load(W5 / "sh1_rows/omega6_n10_chunk1500.json")
            r["rows"][0]["quadrature_n"] = n
            (rows / name).write_text(json.dumps(r))
    bad = rows / SQ.NEW_ROWS["2^3S"][(6, 14)]
    r = load(bad)
    r["rows"][0]["norm_ratio"] = 1.001
    bad.write_text(json.dumps(r))
    out = tmp_path / "out"
    out.mkdir()
    assert quiet(["--rows", str(rows), "--outdir", str(out)]) == 1
    assert list(out.iterdir()) == []


@needs_rows
def test_rerun_reproduces_the_committed_files(tmp_path):
    assert quiet(["--outdir", str(tmp_path)]) == 0
    for name in ("sq1_value.json", "sq1_value_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


@needs_rows
def test_committed_values_by_hand():
    """SQ1's two values and u, redone from the row files without the rule's functions."""
    out = load(W5 / "sq1_value.json")
    assert out["rule"] == "SQ1" and out["all_guards_pass"] is True
    sp5, sh2 = load(W5 / "sp5_value.json"), load(W5 / "sh2_value.json")

    def both(path):
        return load(path)["forms"]["both"]["value"]

    def tr(path):
        return float(load(path)["rows"][0]["S_HR_transformed"])

    cases = {
        "2^3P": (sp5["value"], both(W5 / "sp4_rows/omega8_n10_chunk1500.json") - both(W5 / "sp4_rows/omega8_n8_chunk1500.json"),
                 [both(W5 / "pfree_trial_rows/order_check/omega2_n8_chunk1500.json"),
                  both(W5 / "pfree_trial_rows/order_check/omega2_n10_chunk1500.json"),
                  both(ROWS / "p_omega2_n12_chunk1500.json"), both(ROWS / "p_omega2_n14_chunk1500.json")],
                 sp5["u"] - sp5["u_parts"]["order_step_x2"]),
        "2^3S": (tr(W5 / "sh2_rows/omega12_n8_chunk250.json"),
                 sh2["steps"]["order_8_to_10_at_omega_10"],
                 [tr(W5 / "sh1_rows/omega6_n8_chunk1500.json"), tr(W5 / "sh1_rows/omega6_n10_chunk1500.json"),
                  tr(ROWS / "s_omega6_n12_chunk1500.json"), tr(ROWS / "s_omega6_n14_chunk1500.json")],
                 None),
    }
    for state, (s_v, D8, (s8, s10, s12, s14), kept) in cases.items():
        r = out["states"][state]
        assert r["errors"] == []
        d8, d10, d12 = s10 - s8, s12 - s10, s14 - s12
        assert abs(d12) < abs(d10) < abs(d8) and abs(D8 - d8) <= 0.01 * abs(d8)
        assert r["value"] == pytest.approx(s_v + D8 + d10 + d12, abs=2e-12)
        u_order = 2 * abs(d12) + 2 * abs(D8 - d8) * (1 + abs(d10 + d12) / abs(d8))
        assert r["u_parts"]["order_term"] == pytest.approx(u_order, rel=1e-9, abs=1e-15)
        if kept is not None:
            assert r["u"] == pytest.approx(kept + u_order, rel=1e-9)
        assert r["u"] < r["old"]["u"]
