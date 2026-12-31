"""Tests of rule PS7 (helium/w5/ps7_do_rows_p.py): PS1's 3D^o (Q_B) row of 2^3P on larger 3D^o bases.

The rule's constants; its D-only code equals ps_sources.row's 3D^o row bit for bit at a tiny basis (slow, about
15 s); the value, u and checks on made-up rows; refusals; and, once committed, the production rows and the value.
"""

import copy
import json
import math
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))
import ps7_do_rows_p as ps7  # noqa: E402


def test_constants():
    assert ps7.D_SEQUENCE == [(10, 8, 8), (10, 9, 8), (10, 10, 8), (10, 11, 8), (10, 12, 8)]
    assert ps7.PRODUCTION == ps7.D_SEQUENCE + [(8, 10, 8), (10, 10, 10)]
    assert ps7.VALUE_ROW == (10, 12, 8) and ps7.REPRO_ROW == (10, 8, 8)
    assert ps7.STATE_STEP == ((8, 10, 8), (10, 10, 8)) and ps7.ORDER_STEP == ((10, 10, 8), (10, 10, 10))
    assert ps7.CHUNK == 1500 and ps7.PREC == 512 and ps7.NOISE_EPS == 1e-13
    assert ps7.NOISE_SEED == 20261229 + 2            # ps_sources.unit_forms' seed for 3D^o
    assert abs(ps7.P_LIMIT - 0.9129) < 1e-4
    assert ps7.FAMILY == "B" and ps7.ROW_F == 2 / 3
    assert ps7.ps.FAMILY_SIGN["B"] == (1, -1)
    assert [len(ps7.ps.d_basis(o)) for o in (8, 9, 10, 11, 12)] == [495, 660, 858, 1092, 1365]


@pytest.mark.slow
def test_tiny_row_equals_ps_sources_bit_for_bit():
    a = ps7.do_row(3, 2, n=4, log=lambda *x: None)
    b = ps7.ps.row(3, 2, n=4, hermiticity=False, log=lambda *x: None)
    rb = b["rows"]["3Do"]
    for k in ("row", "row_noise", "QQ", "QpQp", "QpQ", "asymmetry"):
        assert a[k] == rb[k], k
    assert a["T"] == b["forms"]["3Do"]["T"] and a["T_noise"] == b["forms"]["3Do"]["T_noise"]
    assert a["norm_ratio"] == b["norm_ratio"] and a["E"] == b["E"] and a["N_d"] == b["N_d"]
    assert max(a["radius_rel"]) < 1e-100


PS1_ROW = json.loads(ps7.PS1_ROW_FILE.read_text())


def made_up_rows(values=None):
    """Seven rows whose numbers are made up (the 3D^o sequence falls; the repro row is PS1's)."""
    if values is None:
        values = {(10, 8, 8): PS1_ROW["rows"]["3Do"]["row"], (10, 9, 8): -0.00104, (10, 10, 8): -0.001045,
                  (10, 11, 8): -0.001049, (10, 12, 8): -0.001052, (8, 10, 8): -0.0010449, (10, 10, 10): -0.0010450001}
    rows = {}
    for key, val in values.items():
        rows[key] = {"omega": key[0], "omega_d": key[1], "quadrature_n": key[2], "N": 572 if key[0] == 10 else 330,
                     "N_d": len(ps7.ps.d_basis(key[1])) if key[1] <= 12 else 0, "E": PS1_ROW["E"],
                     "row": val, "row_noise": val * (1 + 1e-8), "asymmetry": 0.0,
                     "QQ": -0.004, "QpQp": -0.0065, "QpQ": -0.005, "norm_ratio": 1 - 1e-8,
                     "radius_rel": [1e-100, 1e-100, 1e-100, 1e-100], "seconds": 1, "peak_rss_kB": 1000}
    rows[(10, 8, 8)]["row_noise"] = PS1_ROW["rows"]["3Do"]["row_noise"]
    return rows


def test_value_and_u_by_hand():
    rows = made_up_rows()
    res, lines = ps7.apply_rule(rows, PS1_ROW)
    assert all(res["checks"].values()), res["checks"]
    assert res["has_value"] and res["value"] == -0.001052
    d11, d12 = -0.001049 - (-0.001045), -0.001052 - (-0.001049)
    tail, p = ps7.ps3.power_tail((10, 11, 12), (-0.001045, -0.001049, -0.001052))
    basis = max(2 * abs(d12), 11 * abs(d12), tail)
    state = 4 * abs(-0.001045 - (-0.0010449))
    order = 2 * abs(-0.0010450001 - (-0.001045))
    noise = abs(-0.001052 * 1e-8)
    assert math.isclose(res["u"], basis + state + order + noise, rel_tol=1e-12)
    assert math.isclose(res["parts"]["one_over_omega_tail"], 11 * abs(d12), rel_tol=1e-12)
    assert res["reproduction"]["row_rel"] == 0.0 and res["reproduction"]["same_basis_and_state"]
    assert d12 / d11 > 0
    assert any("=> 3D^o (Q_B): value" in x for x in lines)


@pytest.mark.parametrize("change, check", [
    (lambda r: r[(10, 12, 8)].update(row=-0.001045), "7_power_law"),                 # D12 = +4e-6, sign flips
    (lambda r: r[(10, 12, 8)].update(row=-0.0010527), "7_power_law"),                # |D12| > 0.9129 |D11|
    (lambda r: r[(10, 10, 8)].update(norm_ratio=1 + 2e-6), "1_quadrature_norm"),
    (lambda r: r[(10, 11, 8)].update(QpQ=-0.0052), "2_cauchy_schwarz"),
    (lambda r: r[(10, 9, 8)].update(QQ=1e-6), "3_negative_diagonals"),
    (lambda r: r[(10, 12, 8)].update(row_noise=-0.001052 * 1.02), "4_noise_and_asymmetry_small"),
    (lambda r: r[(10, 12, 8)].update(asymmetry=3e-5), "4_noise_and_asymmetry_small"),
    (lambda r: r[(10, 8, 8)].update(row=PS1_ROW["rows"]["3Do"]["row"] * (1 + 1e-9)), "5_reproduces_ps1"),
    (lambda r: r[(10, 8, 8)].update(E="-2.1"), "5_reproduces_ps1"),
    (lambda r: r[(8, 10, 8)].update(radius_rel=[1e-19, 0, 0, 0]), "6_radius"),
])
def test_each_check_can_fail(change, check):
    rows = made_up_rows()
    change(rows)
    res, lines = ps7.apply_rule(rows, PS1_ROW)
    assert not res["checks"][check]
    assert not res["has_value"] and res["value"] is None and res["u"] is None
    assert any("=> no value" in x for x in lines)


def test_ps1_row_file_is_ps1s_value_row():
    assert PS1_ROW["rule"] == "PS1" and (PS1_ROW["omega"], PS1_ROW["omega_d"], PS1_ROW["quadrature_n"]) == (10, 8, 8)
    assert PS1_ROW["N_d"] == 495 and PS1_ROW["chunk"] == 1500 and PS1_ROW["noise_eps"] == 1e-13
    assert round(PS1_ROW["rows"]["3Do"]["row"], 9) == ps7.PS1_DO["value"]


def test_refusals(tmp_path):
    with pytest.raises(SystemExit):
        ps7.run_row(10, 13, 8, directory=tmp_path)                   # not a production row
    with pytest.raises(SystemExit):
        ps7.load_rows(tmp_path)                                      # rows missing
    rows = made_up_rows()
    for key, r in rows.items():
        d = dict(r, chunk=1500, noise_eps=1e-13, noise_seed=ps7.NOISE_SEED, prec=512, rule="PS7")
        ps7.row_file(key, tmp_path).write_text(json.dumps(d))
    assert set(ps7.load_rows(tmp_path)) == set(ps7.PRODUCTION)
    bad = dict(json.loads(ps7.row_file((10, 9, 8), tmp_path).read_text()), rule="PS3")
    ps7.row_file((10, 9, 8), tmp_path).write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        ps7.load_rows(tmp_path)
    ps7.row_file((10, 12, 8), tmp_path).write_text("{}")
    with pytest.raises(SystemExit):
        ps7.run_row(10, 12, 8, directory=tmp_path)                   # never rerun


def committed():
    if not all(ps7.row_file(k).exists() for k in ps7.PRODUCTION) or not ps7.VALUE_FILE.exists():
        pytest.skip("rule PS7's rows and value are not committed yet")
    return ps7.load_rows(), json.loads(ps7.VALUE_FILE.read_text())


def test_committed_rows_and_value():
    rows, value = committed()
    for key, r in rows.items():
        assert r["rule"] == "PS7" and r["N_d"] == len(ps7.ps.d_basis(key[1]))
        assert r["host"]["omp_num_threads"] == "1"
    res, lines = ps7.apply_rule(rows, PS1_ROW)
    assert json.loads(json.dumps(res)) == value
    out = ps7.OUTPUT_FILE.read_text().splitlines()
    assert out == lines
