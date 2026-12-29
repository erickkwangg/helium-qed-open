"""Tests for task W5, run 5: rules SP2 and SP3, S_HR of helium 2^3P with the p-wave piece U_p
(helium/w5/sp2_shr_p.py), and the comparison (helium/w5/compare_sp2.py). All physics numbers are
estimates."""
import copy
import json
import os
import pathlib
import subprocess
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import pwave_trial as pt  # noqa: E402
import sp2_shr_p as sp2  # noqa: E402


@pytest.fixture(scope="module")
def tiny_row():
    return sp2.sp2_row(2, n=3, prec=256, log=lambda *a: None)


def test_row_is_the_trial_code(tiny_row):
    """SP2's row (Omega = 2, order 3) gives the trial's U_p form, SP1's form and <psi|g_p> exactly:
    the rule runs the trial's code unchanged, with noise columns added to the same solve."""
    t = pt.trial_row(2, n=3, prec=256)
    assert tiny_row["S_HR_pwave"] == t["S_HR_pwave"]
    assert tiny_row["S_HR_SP1_form"] == t["S_HR_SP1_form"]
    assert tiny_row["psi_gp"] == t["psi_gp"]
    assert tiny_row["noise_eps"] == sp2.NOISE_EPS and len(tiny_row["noise_changes"]) == sp2.NOISE_DRAWS
    assert abs(tiny_row["ortho_check"]) < 1e-20


def _fake_rows(row, psi_gp, values):
    rows = {}
    for k, g, v in zip(sp2.PRODUCTION, psi_gp, values):
        r = copy.deepcopy(row)
        r["omega"], r["quadrature_n"], r["chunk"] = k
        r["psi_gp"], r["S_HR_pwave"] = g, f"{v:.12f}"
        rows[k] = r
    sp1_rows = {k: {"S_HR_transformed": rows[k]["S_HR_SP1_form"]} for k in sp2.SP1_CHECK_ROWS}
    return rows, sp1_rows


def test_u_parts_and_residual_term(tiny_row):
    """The u parts follow the rule's text: twice the Omega step, twice the order step at Omega = 8,
    the chunk change, and 2 K |<psi|g_p>| with K = max(40, |value step| / |<psi|g_p> step|)."""
    # order: (8, 8, 1500), (8, 10, 1500), (10, 8, 1500), (10, 8, 1000)
    rows, s1 = _fake_rows(tiny_row, [1e-5, 1e-5, 2e-6, 2e-6], [190.0, 190.0003, 190.001, 190.00105])
    res, _ = sp2.apply_rule(rows, sp1_rows=s1)
    up = res["u_parts"]
    assert float(up["omega_step_x2"]) == pytest.approx(2e-3, rel=1e-2)
    assert float(up["order_step_x2"]) == pytest.approx(6e-4, rel=1e-2)
    assert float(up["rounding"]) == pytest.approx(5e-5, rel=1e-2)
    assert res["K_own"] == pytest.approx(1e-3 / 8e-6, rel=1e-9) and res["K"] == res["K_own"]
    assert float(up["residual"]) == pytest.approx(2 * 125 * 2e-6, rel=1e-2)
    rows, s1 = _fake_rows(tiny_row, [1e-5, 1e-5, -1e-5, -1e-5], [190.0, 190.0, 190.0001, 190.0001])
    res, _ = sp2.apply_rule(rows, sp1_rows=s1)
    assert res["K"] == 40.0 and float(res["u_parts"]["residual"]) == pytest.approx(8e-4, rel=1e-2)


def test_rule_refuses_missing_rows_and_other_noise(tiny_row):
    rows, s1 = _fake_rows(tiny_row, [1e-5] * 4, [190.0] * 4)
    fewer = dict(rows)
    del fewer[(8, 10, 1500)]
    assert sp2.apply_rule(fewer, sp1_rows=s1)[0]["value"] is None
    other = copy.deepcopy(rows)
    other[sp2.VALUE_ROW]["noise_eps"] = 1e-12
    assert sp2.apply_rule(other, sp1_rows=s1)[0]["value"] is None
    # check 4 fails without SP1's committed rows
    res, _ = sp2.apply_rule(rows, sp1_rows={})
    assert res["checks"]["4_sp1_form_reproduced"] is False and res["S_HR"] is None


def test_sp3_differs_from_sp2_only_in_check_4(tiny_row):
    """SP3 = SP2 with check 4's tolerance set to the row's noise term: on rows where SP1's form is off by
    more than 1e-9 but less than the noise term, SP2 fails check 4 only and SP3 passes it; every other
    entry of the two results is the same."""
    rows, s1 = _fake_rows(tiny_row, [1e-5, 1e-5, 2e-6, 2e-6], [190.0, 190.0003, 190.001, 190.00105])
    for k in sp2.PRODUCTION:
        rows[k]["noise_changes"] = [1e-8, 3e-8, 2e-8]
    s1 = {k: {"S_HR_transformed": f"{float(rows[k]['S_HR_SP1_form']) + 5e-9:.12f}"} for k in sp2.SP1_CHECK_ROWS}
    r2, _ = sp2.apply_rule(rows, sp1_rows=s1, rule="SP2")
    r3, _ = sp2.apply_rule(rows, sp1_rows=s1, rule="SP3")
    assert r2["checks"]["4_sp1_form_reproduced"] is False and r3["checks"]["4_sp1_form_reproduced"] is True
    assert {k: v for k, v in r2["checks"].items() if k[0] != "4"} == {k: v for k, v in r3["checks"].items() if k[0] != "4"}
    assert r2["u_parts"] == r3["u_parts"] and r2["K"] == r3["K"] and r2["steps"] == r3["steps"]
    s1 = {k: {"S_HR_transformed": f"{float(rows[k]['S_HR_SP1_form']) + 1e-6:.12f}"} for k in sp2.SP1_CHECK_ROWS}
    assert sp2.apply_rule(rows, sp1_rows=s1, rule="SP3")[0]["checks"]["4_sp1_form_reproduced"] is False
    with pytest.raises(ValueError):
        sp2.apply_rule(rows, sp1_rows=s1, rule="SP4")


@pytest.mark.parametrize("rule", ["SP2", "SP3"])
def test_committed_value_follows_from_the_committed_rows(rule):
    """Rules SP2 and SP3 applied to the committed rows give the committed value files."""
    path = sp2.VALUE_FILES[rule]
    if not path.exists():
        pytest.skip(f"rule {rule} not applied yet")
    committed = json.loads(path.read_text())
    result, _ = sp2.apply_rule(sp2.load_rows(), rule=rule)
    assert json.loads(json.dumps(result)) == committed
    assert tuple(committed["value_row"]) == sp2.VALUE_ROW and committed["rule"] == rule


@pytest.mark.parametrize("value,output", [("sp3_value.json", "compare_sp3_output.txt"),
                                          ("sp2_value.json", "compare_sp2_output.txt")])
def test_compare_output_is_reproduced(value, output):
    """compare_sp2.py, run on the committed files, prints the committed comparison."""
    out = sp2.HERE / output
    if not out.exists():
        pytest.skip("comparison not run yet")
    text = subprocess.run([sys.executable, str(sp2.HERE / "compare_sp2.py"), "--value", value],
                          capture_output=True, text=True, check=True).stdout
    assert text == out.read_text()


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="needs the arXiv sources (W5_SOURCES)")
def test_source_lines():
    import compare_sp1
    assert compare_sp1.check_sources(os.environ["W5_SOURCES"]) == []
