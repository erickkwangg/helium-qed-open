"""Tests of rule PT3 (helium/w5/pt3_quadrature_omega10_p.py, W5 run 68): PT1's transformed 3P^o (Q_B) and 1P^o (Q_C)
rows of 2^3P at Omega = 10 with quadrature order 10. Written after the rule's push and before its row finished; the
rule unchanged. Fast: the reading step only reads stored rows, and every row here is made up from PT1's committed
(10, 8) row, except in the last two tests, which are skipped until PT3's row and reading are committed."""

import copy
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt1_spin_rows_p as pt1  # noqa: E402
import pt3_quadrature_omega10_p as P  # noqa: E402

PT1_ROW = W5 / "pt1_rows" / "pt1_O10_n8.json"


def fake_row(step=0.0, d_factor=0.02, sg_factor=0.02, c_factor=0.01):
    """PT1's committed (10, 8) row, labelled as PT3's (10, 10) row, with check D's two numbers and check C scaled by
    made-up factors and every transformed row moved by a made-up step. Not a real row."""
    d = copy.deepcopy(json.loads(PT1_ROW.read_text()))
    d.update(quadrature_n=10, rule="PT3", threads="2", peak_rss_kB=1, ps1_reference=None, ps1_reference_file=None,
             ps1_plain_dev=None)
    for v in d["forms"]:
        for lab in d["forms"][v]:
            f = d["forms"][v][lab]
            f["checkD_T_rel"] *= d_factor
            f["checkD_sg_dev"] *= sg_factor
            f["checkC_rel"] *= c_factor
    for v in d["rows"]:
        for lab in d["rows"][v]:
            r = d["rows"][v][lab]
            r["row"] += step
            r["row_noise"] += step
    return d


def apply(row):
    pv, prow = P.load_inputs()
    return P.apply_rule({P.ROW: row}, pv, prow)


def test_constants_and_pt1s_code_unchanged():
    assert P.ROW == (10, 10) and P.PRODUCTION == ((10, 10),) and P.LOWER == (10, 8)
    assert P.pt1 is pt1 and P.LABELS == ("3Po", "1Po") and P.VARIANTS == ("nuclear", "full")
    assert P.IN_USE == {"3Po": "full", "1Po": "nuclear"} and P.RATIO_LIMIT == 0.1
    assert pt1.CHUNK == 1500 and pt1.NOISE_EPS == 1e-13 and pt1.PRODUCTION == ((6, 8), (8, 8), (10, 8), (6, 10))
    assert P.row_file((10, 10)).name == "pt3_O10_n10.json" and P.ROWS_DIR == W5 / "pt3_rows"
    assert P.VALUE_FILE == W5 / "pt3_reading.json" and P.OUTPUT_FILE == W5 / "pt3_reading_output.txt"


def test_pt1s_committed_inputs_pass_check_6():
    pv, prow = P.load_inputs()
    assert pv["rule"] == "PT1" and set(prow) == set(pt1.PRODUCTION)
    c = P.input_checks(fake_row(), pv, prow)
    assert list(c) == ["(6a) PT1's file", "(6b) PT1's committed row", "(6c) settings and state"]
    assert all(ok for ok, _ in c.values())


def test_the_variant_in_use_is_pt1s():
    pv = json.loads((W5 / "pt1_value.json").read_text())
    for lab, var in P.IN_USE.items():
        assert pv["rows"][lab]["variant"] == var


def test_reading_1_quadrature_and_not_shown():
    res, text = apply(fake_row())
    assert all(ok for ok, _ in res["checks"].values()) and "(6) check E" not in res["checks"]
    r = res["reading_1"]
    lower = json.loads(PT1_ROW.read_text())
    want = max(lower["forms"]["full"][lab]["checkD_T_rel"] * 0.02 / lower["forms"]["full"][lab]["checkD_T_rel"]
               for lab in P.LABELS)
    assert r["r_T"] == pytest.approx(want, rel=1e-12) and r["r_sg"] == pytest.approx(0.02, rel=1e-12)
    assert r["verdict"] == "Q" and r["variants_share_check_D"] is True
    assert "reading (Q), quadrature order" in text
    # either ratio above 0.1 gives (N)
    for kw in ({"d_factor": 0.5}, {"sg_factor": 0.2}, {"d_factor": 1.0, "sg_factor": 1.0}):
        res2, text2 = apply(fake_row(**kw))
        assert res2["reading_1"]["verdict"] == "N" and "reading (N), not shown" in text2


def test_reading_1_boundary():
    # r_T and r_sg at the limit itself: (Q); the limit is 0.1, compared with <=
    res, _ = apply(fake_row(d_factor=0.1, sg_factor=0.1))
    r = res["reading_1"]
    assert r["r_T"] == pytest.approx(0.1, rel=1e-12)
    assert r["verdict"] == ("Q" if (r["r_T"] <= 0.1 and r["r_sg"] <= 0.1) else "N")
    res2, _ = apply(fake_row(d_factor=0.1001))
    assert res2["reading_1"]["verdict"] == "N"


def test_reading_2_by_hand():
    pv = json.loads((W5 / "pt1_value.json").read_text())
    lower = json.loads(PT1_ROW.read_text())
    for step in (1e-9, -2e-9, 2e-8):
        res, text = apply(fake_row(step=step))
        for lab in P.LABELS:
            for var, y in res["reading_2"][lab].items():
                rec = pv["rows"][lab]["variants"][var]
                q10 = (lower["rows"][var][lab]["row"] + step) - lower["rows"][var][lab]["row"]
                cover = rec["u_parts"]["quadrature"] + rec["u_parts"]["noise"]
                assert y["q10"] == q10 and y["cover"] == cover and y["pt1_u"] == rec["candidate_u"]
                assert y["verdict"] == ("S" if 2 * abs(q10) <= cover else "U")
                if y["verdict"] == "U":
                    grow = 2 * abs(q10) - rec["u_parts"]["quadrature"]
                    assert y["excess"]["u_growth"] == grow
                    assert y["excess"]["u_growth_fraction"] == grow / rec["candidate_u"]
                    assert y["excess"]["over_cover"] == 2 * abs(q10) - cover
                else:
                    assert y["excess"] is None
        assert "full" not in res["reading_2"]["1Po"]  # 1P^o: 'nuclear' only, as in PT1
    # with a step of 1e-9 every row is covered; with 2e-8 the 3P^o 'full' and 1P^o rows are not (limits 6.7e-9, 6.4e-10)
    res, _ = apply(fake_row(step=1e-9))
    assert res["reading_2"]["3Po"]["full"]["verdict"] == "S"
    res, text = apply(fake_row(step=2e-8))
    assert res["reading_2"]["3Po"]["full"]["verdict"] == "U" and res["reading_2"]["1Po"]["nuclear"]["verdict"] == "U"
    assert res["reading_2"]["3Po"]["nuclear"]["verdict"] == "S"  # its noise term at (10, 8) is 5.7e-8
    assert "reading (U), understated" in text and "Every number here is an estimate" in text


@pytest.mark.parametrize("what", ["norm", "check A", "check B", "check C", "check D sg", "check D T", "chunk",
                                  "omega", "order", "N", "energy", "PT1 check fails", "PT1 row differs"])
def test_a_failed_global_check_gives_no_reading(what):
    row = fake_row()
    pv, prow = P.load_inputs()
    if what == "norm":
        row["norm_ratio"] = 1 + 2e-6
    elif what == "check A":
        row["checkA_dev"] = 1e-11 * row["checkA_scale"]
    elif what == "check B":
        f = row["forms"]["nuclear"]["1Po"]
        f["checkB_dev"] = 1e-9 * f["checkB_scale"]
    elif what == "check C":
        row["forms"]["full"]["3Po"]["checkC_rel"] = 2e-4  # order 10: PT1's limit 1e-4
    elif what == "check D sg":
        row["forms"]["full"]["1Po"]["checkD_sg_dev"] = 2e-4
    elif what == "check D T":
        row["forms"]["nuclear"]["3Po"]["checkD_T_rel"] = 2e-3
    elif what == "chunk":
        row["chunk"] = 1000
    elif what == "omega":
        row["omega"] = 12
    elif what == "order":
        row["quadrature_n"] = 8
    elif what == "N":
        row["N"] = 910
    elif what == "energy":
        row["E"] = row["E"][:-1] + ("1" if row["E"][-1] != "1" else "2")
    elif what == "PT1 check fails":
        pv = copy.deepcopy(pv)
        pv["checks"]["(5) check D"][0] = False
    else:
        prow = copy.deepcopy(prow)
        prow[(10, 8)]["rows"]["full"]["3Po"]["row"] += 1e-15
    res, text = P.apply_rule({P.ROW: row}, pv, prow)
    assert not all(ok for ok, _ in res["checks"].values())
    assert res["reading_1"] is None and "gives no reading" in text
    assert all(y["verdict"] is None for lab in P.LABELS for y in res["reading_2"][lab].values())


def test_variant_checks_7_and_8():
    import math
    row = fake_row(step=2e-8)
    r = row["rows"]["full"]["3Po"]
    r["QpQ"] = -2 * math.sqrt(r["QQ"] * r["QpQp"])  # (7): Cauchy-Schwarz broken
    row["rows"]["nuclear"]["1Po"]["asymmetry"] = 0.03 * abs(row["rows"]["nuclear"]["1Po"]["row"])  # (8)
    res, _ = apply(row)
    assert res["reading_1"]["verdict"] == "Q"  # the global checks still pass
    a = res["reading_2"]["3Po"]["full"]
    b = res["reading_2"]["1Po"]["nuclear"]
    assert a["check7"] is False and a["verdict"] is None and a["excess"] is None
    assert b["check8"] is False and b["verdict"] is None
    assert res["reading_2"]["3Po"]["nuclear"]["verdict"] == "S"


def test_refusals(tmp_path):
    with pytest.raises(SystemExit):
        P.run_row(10, 8, directory=tmp_path)  # not the production row
    with pytest.raises(SystemExit):
        P.run_row(12, 10, directory=tmp_path)
    (tmp_path / "pt3_O10_n10.json").write_text("{}")
    with pytest.raises(SystemExit):
        P.run_row(10, 10, directory=tmp_path)  # never rerun
    with pytest.raises(SystemExit):
        P.load_rows(tmp_path / "empty")  # missing row
    bad = fake_row()
    bad["rule"] = "PT1"
    (tmp_path / "pt3_O10_n10.json").write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        P.load_rows(tmp_path)  # not PT3's row


def test_applied_once(monkeypatch, tmp_path):
    f = tmp_path / "pt3_reading.json"
    f.write_text("{}")
    monkeypatch.setattr(P, "VALUE_FILE", f)
    with pytest.raises(SystemExit):
        P.main(["reading"])


ROW_FILE = W5 / "pt3_rows" / "pt3_O10_n10.json"


@pytest.mark.skipif(not ROW_FILE.exists(), reason="PT3's row is not committed yet")
def test_committed_row_is_pt3s():
    d = json.loads(ROW_FILE.read_text())
    assert d["rule"] == "PT3" and (d["omega"], d["quadrature_n"]) == (10, 10) and d["chunk"] == 1500
    assert d["noise_eps"] == 1e-13 and d["check_b"] is True and d["threads"] == "2"
    assert d["ps1_reference_file"] is None and d["ps1_plain_dev"] is None  # PS1 has no row at (10, 10)
    lower = json.loads(PT1_ROW.read_text())
    assert d["N"] == lower["N"] and d["E"] == lower["E"]


@pytest.mark.skipif(not (W5 / "pt3_reading.json").exists(), reason="PT3's reading is not committed yet")
def test_committed_reading_reproduced():
    res, text = P.apply_rule(P.load_rows(), *P.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads((W5 / "pt3_reading.json").read_text())
    assert text == (W5 / "pt3_reading_output.txt").read_text()
