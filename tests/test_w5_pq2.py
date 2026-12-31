"""Task W5, run 82: rule PQ2 (helium/w5/pq2_fo_row_p.py), run 81's tool fo_transformed_qd_p.py applied to the
3F^o (Q_D) spin row of 2^3P by PT1's transformed sum with stage D12's u_D. Estimates; the tests check the code and
the committed files, not the physics of the value."""

import json
import math
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import fo_transformed_qd_p as fo  # noqa: E402
import pq2_fo_row_p as rule  # noqa: E402

ROWS = sorted((W5 / "pq2_rows").glob("pq2_O*_F*_n*.json"))
HAVE_ROWS = len(ROWS) == len(rule.PRODUCTION)
HAVE_VALUE = rule.VALUE_FILE.exists() and rule.OUTPUT_FILE.exists()

# the committed plain rows at the production sizes (NOTES 90d and PS2's, PS3's files), for the made-up rows
PLAIN = {(10, 4, 8): -0.00041119118083360356, (10, 5, 8): -0.0004229652234726124,
         (10, 6, 8): -0.0004320081340940669, (8, 6, 8): -0.00043200887563803224,
         (6, 2, 10): -0.00037209228236729, (6, 2, 8): -0.00037209228156307795}
VALS = {(10, 4, 8): -0.000489, (10, 5, 8): -0.000492, (10, 6, 8): -0.0004935,
        (8, 6, 8): -0.00049351, (6, 2, 10): -0.00047695740, (6, 2, 8): -0.00047695739}
PS6 = {"value": -0.0004569689669022583, "u": 5.198622855544628e-05}


def _made_up_rows(vals, plain=None, ref_dev=1e-19, check_d=1e-4):
    plain = plain or PLAIN
    rows = {}
    for k in rule.PRODUCTION:
        rows[k] = {"omega": k[0], "omega_f": k[1], "quadrature_n": k[2], "chunk": rule.CHUNK,
                   "noise_eps": rule.NOISE_EPS, "check_b": True, "y_default": True, "rule": "PQ2",
                   "quadrature_rule": "log", "row_label": "3Fo (Q_D)", "norm_ratio": 1 + 1e-8,
                   "checkA_split_X": 5e-16, "checkA_split_u": 1e-16,
                   "form": {"checkB_dev": 1e-16, "checkB_scale": 1.0, "checkC_rel": 1e-6, "checkD_sg_dev": 1e-6,
                            "checkD_T_rel": check_d, "T": vals[k] * 3 * math.pi, "T_plain": plain[k] * 3 * math.pi,
                            "correction": -4e-4},
                   "row": {"row": vals[k], "row_plain": plain[k], "row_noise": vals[k] + 1e-12},
                   "reference_plain_dev": ref_dev}
    return rows


def test_production_set_and_pairs():
    assert len(set(rule.PRODUCTION)) == 6
    assert rule.VALUE_ROW == rule.SEQUENCE[-1] == rule.STATE_PAIR[1]
    assert set(rule.STATE_PAIR) | set(rule.ORDER_PAIR) | set(rule.SEQUENCE) == set(rule.PRODUCTION)
    assert [k[1] for k in rule.SEQUENCE] == [4, 5, 6] and {k[0] for k in rule.SEQUENCE} == {10}
    assert rule.P_LIMIT == pytest.approx(math.log(1.2) / math.log(1.25), rel=1e-15)
    assert 0.817 < rule.P_LIMIT < 0.8172


def test_every_production_row_has_a_committed_plain_row():
    # check E can apply to all six rows; the committed plain rows are the ones the made-up rows use
    for k in rule.PRODUCTION:
        ref, where = fo.reference_row(*k)
        assert ref is not None, k
        assert ref == PLAIN[k], (k, where)


def test_plain_bound_is_ps6s_committed_row():
    r = json.loads((W5 / "ps6_rows" / "ps6_O10_F11_n8.json").read_text())
    assert (r["omega"], r["omega_f"], r["quadrature_n"]) == (10, 11, 8)
    assert r["row"] == rule.PLAIN_BOUND
    assert json.loads(rule.PS6_VALUE_FILE.read_text())["value"] == rule.PLAIN_BOUND


def test_dry_run_value_and_u():
    data, text = rule.apply_rule(_made_up_rows(VALS), PS6)
    res = data["result"]
    assert all(p for p, _ in data["checks"].values()), data["checks"]
    assert res["value"] == VALS[(10, 6, 8)]
    d5, d6 = -3e-6, -1.5e-6
    assert res["D5"] == pytest.approx(d5, rel=1e-9) and res["D6"] == pytest.approx(d6, rel=1e-9)
    p = res["p"]
    assert (6**-p - 5**-p) / (5**-p - 4**-p) == pytest.approx(0.5, rel=1e-9)
    power = abs(d6 / (6**-p - 5**-p)) * 6**-p
    assert res["power_tail"] == pytest.approx(power, rel=1e-9)
    basis = max(2 * abs(d6), abs(d6) * 0.5 / 0.5, power)
    assert res["u_parts"]["basis"] == pytest.approx(basis, rel=1e-9)
    assert res["u_parts"]["state"] == pytest.approx(4e-8, rel=1e-6)
    assert res["u_parts"]["quadrature"] == pytest.approx(2e-11, rel=1e-3)
    assert res["u_parts"]["noise"] == pytest.approx(1e-12, rel=1e-3)
    assert res["u"] == pytest.approx(basis + 4e-8 + 2e-11 + 1e-12, rel=1e-9)
    assert res["RA"] == "consistent" and res["u_below_ps6"]
    assert "=> 3Fo (Q_D): value" in text and "a later rule may put PQ2's row in use" in text


def test_dry_run_guards():
    # check E fails: no value
    data, _ = rule.apply_rule(_made_up_rows(VALS, ref_dev=2e-12), PS6)
    assert data["result"]["value"] is None and not data["checks"]["(6) check E"][0]
    # check D fails: no value
    data, _ = rule.apply_rule(_made_up_rows(VALS, check_d=2e-3), PS6)
    assert data["result"]["value"] is None and not data["checks"]["(5) check D"][0]
    # check (9): a value above the plain bound
    high = {k: x + 6e-5 for k, x in VALS.items()}
    data, _ = rule.apply_rule(_made_up_rows(high), PS6)
    assert data["result"]["value"] is None and not data["checks"]["(9) below the plain bound"][0]
    # no power law fits (rho >= ln(6/5)/ln(5/4)): no value
    slow = dict(VALS)
    slow[(10, 6, 8)] = VALS[(10, 5, 8)] - 2.5e-6
    slow[(8, 6, 8)] = slow[(10, 6, 8)]
    data, _ = rule.apply_rule(_made_up_rows(slow), PS6)
    assert data["result"]["value"] is None and data["result"]["u_parts"]["basis"] is None
    # (8): the transformation does not help (a step larger than the plain rows' 9.04e-6)
    worse = dict(VALS)
    worse[(10, 4, 8)], worse[(10, 5, 8)] = -0.000460, -0.000480
    worse[(10, 6, 8)] = worse[(8, 6, 8)] = -0.000490
    data, _ = rule.apply_rule(_made_up_rows(worse), PS6)
    assert data["result"]["value"] is None and not data["checks"]["(8) helps, noise small"][0]
    # (7): a positive row
    pos = _made_up_rows(VALS)
    pos[(6, 2, 8)]["form"]["T"] = 1e-3
    data, _ = rule.apply_rule(pos, PS6)
    assert data["result"]["value"] is None and not data["checks"]["(7) negative, rho < 1"][0]
    # RA inconsistent but the value stands; u above PS6's: the use clause keeps PS6's row
    far = {"value": -0.0004, "u": 1e-7}
    data, text = rule.apply_rule(_made_up_rows(VALS), far)
    assert data["result"]["value"] is not None and data["result"]["RA"] == "inconsistent"
    assert not data["result"]["u_below_ps6"] and "PS6's row stays in use" in text


def test_oscillating_steps_have_no_power_tail():
    osc = dict(VALS)
    osc[(10, 6, 8)] = osc[(8, 6, 8)] = VALS[(10, 5, 8)] + 1e-6
    data, _ = rule.apply_rule(_made_up_rows(osc), PS6)
    res = data["result"]
    assert res["power_tail"] is None and res["p"] is None
    rho = 1e-6 / 3e-6
    assert res["u_parts"]["basis"] == pytest.approx(max(2e-6, 1e-6 * rho / (1 - rho)), rel=1e-6)


def test_load_rows_rejects_a_wrong_row(tmp_path):
    rows = _made_up_rows(VALS)
    for k, d in rows.items():
        (tmp_path / rule.row_file(k).name).write_text(json.dumps(d))
    assert set(rule.load_rows(tmp_path)) == set(rule.PRODUCTION)
    bad = dict(rows[(10, 5, 8)], chunk=1000)
    (tmp_path / rule.row_file((10, 5, 8)).name).write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        rule.load_rows(tmp_path)
    bad = dict(rows[(10, 5, 8)], quadrature_rule="gauss")
    (tmp_path / rule.row_file((10, 5, 8)).name).write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        rule.load_rows(tmp_path)
    (tmp_path / rule.row_file((10, 5, 8)).name).unlink()
    with pytest.raises(SystemExit):
        rule.load_rows(tmp_path)


def test_run_row_refuses_other_sizes():
    with pytest.raises(SystemExit):
        rule.run_row(10, 7, 8, "/dev/null")


@pytest.mark.skipif(not HAVE_ROWS, reason="PQ2's production rows are not committed yet")
def test_committed_rows_are_the_production_rows():
    rows = rule.load_rows()
    for k, d in rows.items():
        assert d["reference_file"] is not None and d["reference_row"] == PLAIN[k]
        assert d["N_f"] == len(fo.ps.f_basis(k[1]))


@pytest.mark.skipif(not (HAVE_ROWS and HAVE_VALUE), reason="rule PQ2 has not been applied yet")
def test_committed_value_is_the_rule_applied_to_the_committed_rows():
    data, text = rule.apply_rule(rule.load_rows())
    assert json.loads(rule.VALUE_FILE.read_text()) == json.loads(json.dumps(data))
    assert rule.OUTPUT_FILE.read_text() == text
