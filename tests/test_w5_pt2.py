"""Tests of rule PT2 (helium/w5/pt2_spin_rows_omega12_p.py, W5 run 67): PT1's transformed 3P^o (Q_B) and 1P^o (Q_C)
rows of 2^3P at Omega = 12. Written after the rule's push and before its row finished; the rule unchanged. Fast: the
value step only reads stored rows, and every row here is made up from PT1's committed (10, 8) row, except in the
last two tests, which are skipped until PT2's row and value are committed."""

import copy
import json
import math
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt1_spin_rows_p as pt1  # noqa: E402
import pt2_spin_rows_omega12_p as P  # noqa: E402

# made-up steps from (10, 8) to (12, 8): transformed rows by variant and row, plain rows by row
STEPS = {("full", "3Po"): -3.0e-5, ("nuclear", "3Po"): -1.03e-4, ("full", "1Po"): 2.0e-8, ("nuclear", "1Po"): 2.0e-8}
PLAIN = {"3Po": -2.4e-4, "1Po": -7.0e-5}


def fake_row(steps=STEPS, plain=PLAIN):
    """PT1's committed (10, 8) row, moved by made-up steps and labelled as PT2's (12, 8) row. Not a real row."""
    d = copy.deepcopy(json.loads((W5 / "pt1_rows" / "pt1_O10_n8.json").read_text()))
    d.update(omega=12, N=910, rule="PT2", threads="2", peak_rss_kB=1, ps1_reference=None, ps1_reference_file=None,
             ps1_plain_dev=None)
    for (var, lab), s in steps.items():
        r = d["rows"][var][lab]
        r["row"] += s
        r["row_noise"] += s
        r["row_plain"] += plain[lab]
    return d


def apply(row):
    pv, prow = P.load_inputs()
    return P.apply_rule({P.VALUE_ROW: row}, pv, prow)


def test_constants_and_pt1s_code_unchanged():
    assert P.VALUE_ROW == (12, 8) and P.PRODUCTION == ((12, 8),) and P.PREV == ((8, 8), (10, 8))
    assert P.pt1 is pt1 and P.LABELS == ("3Po", "1Po") and P.VARIANTS == ("nuclear", "full")
    assert P.P_LIMIT == math.log(12 / 10) / math.log(10 / 8) and abs(P.P_LIMIT - 0.8171) < 1e-4
    assert pt1.CHUNK == 1500 and pt1.NOISE_EPS == 1e-13 and pt1.PRODUCTION == ((6, 8), (8, 8), (10, 8), (6, 10))
    assert P.row_file((12, 8)).name == "pt2_O12_n8.json" and P.ROWS_DIR == W5 / "pt2_rows"
    assert P.VALUE_FILE == W5 / "pt2_value.json" and P.OUTPUT_FILE == W5 / "pt2_value_output.txt"


def test_pt1s_committed_inputs_pass_check_6():
    pv, prow = P.load_inputs()
    assert pv["rule"] == "PT1" and set(prow) == set(pt1.PRODUCTION)
    c = P.input_checks(fake_row(), pv, prow)
    assert list(c) == ["(6a) PT1's file", "(6b) PT1's committed rows", "(6c) settings", "(6d) the plain sum continues"]
    assert all(ok for ok, _ in c.values())


def test_value_and_u_on_made_up_rows_by_hand():
    res, text = apply(fake_row())
    assert all(ok for ok, _ in res["checks"].values()) and "(6) check E" not in res["checks"]
    pv = json.loads((W5 / "pt1_value.json").read_text())
    for lab, var in (("3Po", "full"), ("1Po", "nuclear")):
        y = res["rows"][lab]["variants"][var]
        rec = pv["rows"][lab]["variants"][var]["rows"]
        v8, v10 = rec["8,8"], rec["10,8"]
        v12 = v10 + STEPS[(var, lab)]
        d10, d12 = v10 - v8, v12 - v10
        rho = abs(d12 / d10)
        tail, p = P.ps3.power_tail((8, 10, 12), (v8, v10, v12))
        basis = max(2 * abs(d12), abs(d12) * rho / (1 - rho), tail or 0.0)
        quad = pv["rows"][lab]["variants"][var]["u_parts"]["quadrature"]
        assert y["u_parts"]["basis"] == basis and y["u_parts"]["quadrature"] == quad
        assert y["rho"] == rho and y["D12"] == d12 and y["power_tail"] == tail and y["p"] == p
        assert y["candidate_u"] == basis + quad + y["u_parts"]["noise"] + y["u_parts"]["half_asymmetry"]
        assert y["candidate_value"] == v12 and y["check7"] and y["check8"]
    # 1Po: the 'nuclear' variant, as in PT1; it has a value here
    assert res["rows"]["1Po"]["variant"] == "nuclear" and res["rows"]["1Po"]["value"] is not None
    assert "Every number here is an estimate" in text


def test_check_9_on_made_up_rows_both_ways():
    """3P^o: with 'nuclear' stepping by -1.03e-4 (ratio 0.68, about PT1's power law) check (9) passes and 'full' is
    used; with -9.0e-5 (ratio 0.60, a faster convergence) its u falls below the gap and the row has no value, as the
    forecast says."""
    res, _ = apply(fake_row())
    x = res["rows"]["3Po"]
    assert x["check9"] is True and x["variant"] == "full" and x["value"] == x["variants"]["full"]["candidate_value"]
    assert x["u"] == x["variants"]["full"]["candidate_u"] < x["variants"]["nuclear"]["candidate_u"]
    assert x["change_from_pt1"]["value"] == pytest.approx(STEPS[("full", "3Po")], rel=1e-9)
    steps = dict(STEPS)
    steps[("nuclear", "3Po")] = -9.0e-5
    res2, text2 = apply(fake_row(steps))
    y = res2["rows"]["3Po"]
    assert y["check9"] is False and y["value"] is None and y["u"] is None and y["change_from_pt1"] is None
    assert "=> 3Po: variant 'full', check (9) FAIL: no value" in text2
    assert res2["rows"]["1Po"]["value"] is not None  # (9) concerns 3P^o only


@pytest.mark.parametrize("what", ["norm", "check A", "check C", "chunk", "omega", "plain step grows",
                                  "plain step changes sign", "PT1 check fails"])
def test_a_failed_global_check_gives_no_value(what, monkeypatch):
    row = fake_row()
    pv, prow = P.load_inputs()
    if what == "norm":
        row["norm_ratio"] = 1 + 2e-6
    elif what == "check A":
        row["checkA_dev"] = 1e-11 * row["checkA_scale"]
    elif what == "check C":
        row["forms"]["full"]["3Po"]["checkC_rel"] = 2e-3
    elif what == "chunk":
        row["chunk"] = 1000
    elif what == "omega":
        row["omega"] = 10
    elif what == "plain step grows":
        row["rows"]["full"]["1Po"]["row_plain"] += -1.0e-4  # |D12_plain| > |D10_plain| = 1.03e-4
    elif what == "plain step changes sign":
        row["rows"]["full"]["3Po"]["row_plain"] += 4.0e-4
    else:
        pv = copy.deepcopy(pv)
        pv["checks"]["(5) check D"][0] = False
    res, _ = P.apply_rule({P.VALUE_ROW: row}, pv, prow)
    assert not all(ok for ok, _ in res["checks"].values())
    assert res["rows"]["3Po"]["value"] is None and res["rows"]["1Po"]["value"] is None


def test_variant_checks_7_and_8():
    # (7): Cauchy-Schwarz broken in 'nuclear' 3P^o: that variant has no value; 'full' is used, and (9) is not applied
    row = fake_row()
    r = row["rows"]["nuclear"]["3Po"]
    r["QpQ"] = -2 * math.sqrt(r["QQ"] * r["QpQp"])
    res, _ = apply(row)
    x = res["rows"]["3Po"]
    assert x["variants"]["nuclear"]["check7"] is False and x["variants"]["nuclear"]["value"] is None
    assert x["variant"] == "full" and x["value"] is not None and x["check9"] is True
    # (8): the transformed step no smaller than the plain step in 'full' 1P^o ('nuclear' is the one used for 1P^o)
    steps = dict(STEPS)
    steps[("nuclear", "1Po")] = -8.0e-5
    res2, _ = apply(fake_row(steps))
    assert res2["rows"]["1Po"]["variants"]["nuclear"]["check8"] is False and res2["rows"]["1Po"]["value"] is None


def test_power_law_boundary():
    v8, v10 = -0.0158968, -0.0159615
    d10 = v10 - v8
    below = P.basis_term(v8, v10, v10 + 0.80 * d10)
    above = P.basis_term(v8, v10, v10 + 0.82 * d10)
    assert below[0] is not None and below[4] is not None and below[5] > 0
    assert above[0] is None and above[4] is None  # rho >= 0.8171: no p > 0 fits, so no value
    flipped = P.basis_term(v8, v10, v10 - 0.3 * d10)  # D12 of the other sign: no power tail, the other two terms
    assert flipped[4] is None and flipped[0] == pytest.approx(2 * abs(0.3 * d10), rel=1e-12)  # 2|D12| > geometric


def test_refusals(tmp_path):
    with pytest.raises(SystemExit):
        P.run_row(10, 8, directory=tmp_path)  # not the production row
    (tmp_path / "pt2_O12_n8.json").write_text("{}")
    with pytest.raises(SystemExit):
        P.run_row(12, 8, directory=tmp_path)  # never rerun
    with pytest.raises(SystemExit):
        P.load_rows(tmp_path / "empty")  # missing row
    bad = fake_row()
    bad["rule"] = "PT1"
    (tmp_path / "pt2_O12_n8.json").write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        P.load_rows(tmp_path)  # not PT2's row


def test_applied_once(monkeypatch, tmp_path):
    f = tmp_path / "pt2_value.json"
    f.write_text("{}")
    monkeypatch.setattr(P, "VALUE_FILE", f)
    with pytest.raises(SystemExit):
        P.main(["value"])


ROW_FILE = W5 / "pt2_rows" / "pt2_O12_n8.json"


@pytest.mark.skipif(not ROW_FILE.exists(), reason="PT2's row is not committed yet")
def test_committed_row_is_pt2s():
    d = json.loads(ROW_FILE.read_text())
    assert d["rule"] == "PT2" and (d["omega"], d["quadrature_n"]) == (12, 8) and d["chunk"] == 1500
    assert d["noise_eps"] == 1e-13 and d["check_b"] is True and d["threads"] == "2"
    assert d["ps1_reference_file"] is None and d["ps1_plain_dev"] is None  # PS1 has no row at Omega = 12


@pytest.mark.skipif(not (W5 / "pt2_value.json").exists(), reason="PT2's value is not committed yet")
def test_committed_value_reproduced():
    res, text = P.apply_rule(P.load_rows(), *P.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads((W5 / "pt2_value.json").read_text())
    assert text == (W5 / "pt2_value_output.txt").read_text()
