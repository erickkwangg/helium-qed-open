"""Task W5, run 79: rule PQ1 (helium/w5/pq1_qd_row_p.py) and its tool (helium/w5/pq_transformed_qd_p.py), PS2's
3P^o (Q_D) spin row of 2^3P by PT1's transformed sum with stage D12's u_D. Estimates; the tests check the code
and the committed files, not the physics of the value."""

import copy
import json
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pq1_qd_row_p as rule  # noqa: E402
import pq_transformed_qd_p as pq  # noqa: E402

ROWS = sorted((W5 / "pq1_rows").glob("pq1_O*_n*.json"))
HAVE_ROWS = len(ROWS) == len(rule.PRODUCTION)
HAVE_VALUE = rule.VALUE_FILE.exists() and rule.OUTPUT_FILE.exists()


@pytest.fixture(scope="module")
def tiny():
    """One tiny row's state, matrices and quadrature sums (Omega 2, order 3; about 5 s)."""
    import sp1_shr_p as sp1
    st, S, H = sp1.solve_p(2, prec=256)
    acc = pq.quadrature_sums(st, n=3)
    return st, S, H, acc


def test_normalization_is_pt1s_times_ten_thirds():
    # PS2's 3P^o factor 20/3 against PT1's 2: the forms' factor 20/27 = (10/3)(2/9), the corrections' 20/9 = (10/3)(2/3)
    assert pq.FACTOR == pytest.approx(20 / 3, rel=0, abs=1e-15)
    assert pq.FACTOR / 9 == pytest.approx((10 / 3) * (2 / 9), rel=1e-15)
    assert pq.FACTOR / 3 == pytest.approx((10 / 3) * (2 / 3), rel=1e-15)


def test_tiny_checks_a_b_and_norm(tiny):
    st, S, H, acc = tiny
    assert acc["split_X"] < 1e-14 and acc["split_u"] < 1e-14
    dev = np.max(np.abs(acc["s_a"] - acc["s_a_ps"])) / np.max(np.abs(acc["s_a_ps"]))
    assert dev < 1e-13
    assert abs(acc["norm"] / (3 * float(st.s.mid())) - 1) < 1e-2


def test_assembly_identity_with_exact_basis_u(tiny):
    """Check D's identity with every quadrature of u = B y replaced by its exact basis value: the transformed sum
    must equal the plain sum to rounding (tests P, the projections and the factors 20/27 and 20/9)."""
    st, S, H, acc = tiny
    acc = dict(acc)
    y = acc["y"]
    Sf, Hf = pq.pt.to_float(S), pq.pt.to_float(H)
    E = float(st.energy.mid())
    x = np.array([float(v.mid()) for v in st.x])
    acc["s_gy"] = 3 * (Hf @ y - E * (Sf @ y))
    acc["ay"] = float(y @ acc["s_a"])
    acc["psi_y"] = float(3 * x @ Sf @ y)
    acc["gyy"] = float(3 * y @ (Hf @ y - E * (Sf @ y)))
    form, _ = pq.assemble(st, S, H, acc, prec=256)
    assert form["checkD_sg_dev"] < 1e-14
    assert abs(form["T_y"] - form["T_plain"]) <= 1e-11 * (abs(form["T_y"]) + abs(form["correction_y"]))
    # a wrong correction factor is caught: 2/3 in place of 20/9 breaks it
    k_wrong = (2.0 / 3.0) / float(st.s.mid())
    k_right = pq.FACTOR / (3.0 * float(st.s.mid()))
    T_wrong = form["T_y"] - form["correction_y"] + form["correction_y"] * k_wrong / k_right
    assert abs(T_wrong - form["T_plain"]) > 1e-3 * abs(form["T_plain"])


def test_zero_u_gives_the_plain_sum(tiny):
    st, S, H, acc = tiny
    acc = dict(acc)
    for key in ("s_g", "s_g_kin"):
        acc[key] = np.zeros_like(acc[key])
    for key in ("psi_u", "au", "guu"):
        acc[key] = 0.0
    with np.errstate(invalid="ignore"):          # check C's ratio is 0/0 when s_g = 0
        form, rw = pq.assemble(st, S, H, acc, prec=256)
    assert form["correction"] == 0.0
    assert form["T"] == form["T_plain"]
    assert rw["row"] == rw["row_plain"] == pytest.approx(form["T_plain"] / (3 * math.pi), rel=1e-15)


def test_tiny_row_moves_down_from_plain(tiny):
    st, S, H, acc = tiny
    form, rw = pq.assemble(st, S, H, acc, prec=256)
    assert form["T"] < 0 and form["T_plain"] < 0
    assert rw["row"] < rw["row_plain"]


def _made_up_rows(vals, plain=None, ps2_dev=1e-12):
    plain = plain or {(6, 8): -0.002378000419, (8, 8): -0.002390285318, (10, 8): -0.002397970948,
                      (6, 10): -0.002378000427}
    rows = {}
    for k in rule.PRODUCTION:
        rows[k] = {"omega": k[0], "quadrature_n": k[1], "chunk": rule.CHUNK, "noise_eps": rule.NOISE_EPS,
                   "check_b": True, "y_default": True, "rule": "PQ1", "norm_ratio": 1 + 1e-8,
                   "checkA_split_X": 5e-16, "checkA_split_u": 1e-16,
                   "form": {"checkB_dev": 1e-16, "checkB_scale": 1.0, "checkC_rel": 1e-6, "checkD_sg_dev": 1e-6,
                            "checkD_T_rel": 1e-4, "T": vals[k] * 3 * math.pi, "T_plain": plain[k] * 3 * math.pi,
                            "correction": -4e-3},
                   "row": {"row": vals[k], "row_plain": plain[k], "row_noise": vals[k] + 1e-12},
                   "ps2_plain_dev": ps2_dev}
    return rows


VALS = {(6, 8): -0.002410, (8, 8): -0.002420, (10, 8): -0.002425, (6, 10): -0.0024100001}
PS2 = {"value": -0.002397970948, "u": 3.74e-5}


def test_dry_run_value_and_u():
    data, text = rule.apply_rule(_made_up_rows(VALS), PS2)
    res = data["result"]
    assert all(p for p, _ in data["checks"].values())
    assert res["value"] == VALS[(10, 8)]
    d8, d10 = -1e-5, -5e-6
    assert res["D8"] == pytest.approx(d8, rel=1e-9) and res["D10"] == pytest.approx(d10, rel=1e-9)
    p = res["p"]
    assert (10**-p - 8**-p) / (8**-p - 6**-p) == pytest.approx(0.5, rel=1e-9)
    basis = max(2 * abs(d10), abs(d10) * 0.5 / 0.5, abs(d10 / (10**-p - 8**-p)) * 10**-p)
    assert res["u_parts"]["basis"] == pytest.approx(basis, rel=1e-9)
    assert res["u"] == pytest.approx(basis + 2 * 1e-10 + 1e-12, rel=1e-6)
    assert res["RA"] == "consistent"
    assert "=> 3Po (Q_D): value" in text


def test_dry_run_guards():
    # check E fails: no value
    data, _ = rule.apply_rule(_made_up_rows(VALS, ps2_dev=1e-6), PS2)
    assert data["result"]["value"] is None and not data["checks"]["(6) check E"][0]
    # check (9): a value far above the plain bound
    high = {k: v + 1e-3 for k, v in VALS.items()}
    data, _ = rule.apply_rule(_made_up_rows(high), PS2)
    assert data["result"]["value"] is None and not data["checks"]["(9) below the plain bound"][0]
    # no power law fits (rho >= ln(10/8)/ln(8/6)): no value
    slow = {(6, 8): -0.002410, (8, 8): -0.002420, (10, 8): -0.002428, (6, 10): -0.002410}
    data, _ = rule.apply_rule(_made_up_rows(slow), PS2)
    assert data["result"]["value"] is None and data["result"]["u_parts"]["basis"] is None
    # (8): the transformation does not help
    worse = {(6, 8): -0.00240, (8, 8): -0.00242, (10, 8): -0.00243, (6, 10): -0.00240}
    data, _ = rule.apply_rule(_made_up_rows(worse), PS2)
    assert data["result"]["value"] is None and not data["checks"]["(8) helps, noise small"][0]
    # RA inconsistent but the value stands
    far = {"value": -0.0023, "u": 1e-6}
    data, _ = rule.apply_rule(_made_up_rows(VALS), far)
    assert data["result"]["value"] is not None and data["result"]["RA"] == "inconsistent"


def test_load_rows_rejects_other_rows(tmp_path):
    rows = _made_up_rows(VALS)
    for k, d in rows.items():
        (tmp_path / rule.row_file(k).name).write_text(json.dumps(d))
    assert set(rule.load_rows(tmp_path)) == set(rule.PRODUCTION)
    bad = copy.deepcopy(rows[(8, 8)])
    bad["y_default"] = False
    (tmp_path / rule.row_file((8, 8)).name).write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        rule.load_rows(tmp_path)
    with pytest.raises(SystemExit):
        rule.run_row(12, 8, tmp_path / "x.json")


@pytest.mark.skipif(not HAVE_ROWS, reason="PQ1's production rows are not committed yet")
def test_committed_rows_are_production_rows_and_match_ps2():
    rows = rule.load_rows()
    for key, d in rows.items():
        ref, name = pq.ps2_reference(*key)
        assert ref is not None
        assert abs(d["row"]["row_plain"] - ref) <= 1e-9
        assert d["ps2_plain_dev"] == pytest.approx(d["row"]["row_plain"] - ref, abs=1e-18)


@pytest.mark.skipif(not (HAVE_ROWS and HAVE_VALUE), reason="PQ1's value is not committed yet")
def test_committed_value_reproduced():
    data, text = rule.apply_rule(rule.load_rows())
    stored = json.loads(rule.VALUE_FILE.read_text())
    assert json.loads(json.dumps(data)) == stored
    assert rule.OUTPUT_FILE.read_text() == text


@pytest.mark.slow
def test_tiny_plain_row_equals_ps2_code():
    """The tool's plain row at a tiny basis equals ps_sources.qd_row's 3P^o row (PS2's own code path)."""
    import ps_sources as ps
    d = pq.row(2, n=3)
    o = ps.qd_row(2, 1, 1, n=3, log=lambda *a: None)
    assert abs(d["row"]["row_plain"] - o["rows"]["3Po"]["row"]) <= 1e-15
    assert d["checkA_split_X"] < 1e-14 and d["norm_ratio"] == pytest.approx(o["norm_ratio"], rel=1e-14)
