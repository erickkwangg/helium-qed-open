"""Tests of rule PT4 (helium/w5/pt4_spin_rows_omega12_n10_p.py, W5 run 69): PT1's transformed 3P^o (Q_B) and 1P^o (Q_C)
rows of 2^3P at (Omega, order) = (12, 10), formed in four parts. Written after the rule's push, while its parts ran;
the rule unchanged. Fast: the value step only reads stored rows, and every row and part here is made up from PT3's
committed (10, 10) row, except in the tests of the committed files, which are skipped until those are committed, and
one slow test of the rule's point count."""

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
import pt2_spin_rows_omega12_p as pt2  # noqa: E402
import pt3_quadrature_omega10_p as pt3  # noqa: E402
import pt4_spin_rows_omega12_n10_p as P  # noqa: E402
import pt_split_p as split  # noqa: E402

PT3_ROW_FILE = W5 / "pt3_rows" / "pt3_O10_n10.json"
# made-up steps from (10, 10) to (12, 10): transformed rows by variant and row, plain rows by row
STEPS = {("full", "3Po"): -3.0e-5, ("nuclear", "3Po"): -1.03e-4, ("full", "1Po"): -2.0e-8,
         ("nuclear", "1Po"): -2.0e-8}
PLAIN = {"3Po": -2.4e-4, "1Po": -7.0e-5}


def fake_parts(N=910, E="E made up"):
    parts = []
    for k in range(P.K_PARTS):
        ch = list(range(k, P.N_CHUNKS, P.K_PARTS))
        pts = 1500 * len(ch) - ((1500 * P.N_CHUNKS - P.N_POINTS) if (P.N_CHUNKS - 1) in ch else 0)
        parts.append({"tool": "pt_split_p", "rule": "PT4", "omega": 12, "quadrature_n": 10, "chunk": 1500,
                      "parts": P.K_PARTS, "index": k, "chunks": ch, "points": pts, "N": N, "E": E,
                      "seconds": 1500 + k, "host": {"cpu": "made up"}, "threads": "1", "peak_rss_kB": 2000000 + k})
    return parts


def fake_row(steps=STEPS, plain=PLAIN, parts=None):
    """PT3's committed (10, 10) row, moved by made-up steps and labelled as PT4's merged (12, 10) row. Not a real row."""
    d = copy.deepcopy(json.loads(PT3_ROW_FILE.read_text()))
    parts = parts or fake_parts()
    d.update(omega=12, N=910, E="E made up", rule="PT4", threads="2", peak_rss_kB=1)
    for (var, lab), s in steps.items():
        r = d["rows"][var][lab]
        r["row"] += s
        r["row_noise"] += s
        r["row_plain"] += plain[lab]
    d["split"] = {"parts": P.K_PARTS, "part_seconds": [p["seconds"] for p in parts],
                  "part_hosts": [p["host"] for p in parts], "part_threads": [p["threads"] for p in parts],
                  "part_peak_rss_kB": [p["peak_rss_kB"] for p in parts], "merge_seconds": 1}
    return d


def apply(row, parts=None):
    return P.apply_rule({P.VALUE_ROW: row}, parts or fake_parts(), *P.load_inputs())


def test_constants_and_the_code_used_unchanged():
    assert P.VALUE_ROW == (12, 10) and P.PRODUCTION == ((12, 10),) and P.K_PARTS == 4
    assert P.N_POINTS == 4259960 and P.N_CHUNKS == 2840 and P.PT1_PREV == ((8, 8), (10, 8))
    assert P.PT3_ROW == (10, 10) and P.PT2_ROW == (12, 8)
    assert P.pt1 is pt1 and P.pt2 is pt2 and P.pt3 is pt3 and P.split is split
    assert P.LABELS == ("3Po", "1Po") and P.VARIANTS == ("nuclear", "full")
    assert P.P_LIMIT == math.log(12 / 10) / math.log(10 / 8)
    assert pt1.CHUNK == 1500 and pt1.NOISE_EPS == 1e-13
    assert P.row_file().name == "pt4_O12_n10.json" and P.ROWS_DIR == W5 / "pt4_rows"
    assert P.part_file(3).name == "pt4_O12_n10_part3of4.json" and P.PARTS_DIR == W5 / "pt4_rows" / "parts"
    assert P.VALUE_FILE == W5 / "pt4_value.json" and P.OUTPUT_FILE == W5 / "pt4_value_output.txt"


def test_committed_inputs_pass_check_6():
    pv, prow, r3, rows3, rows2 = P.load_inputs()
    assert pv["rule"] == "PT1" and r3["rule"] == "PT3" and set(rows3) == {(10, 10)} and set(rows2) == {(12, 8)}
    c = P.input_checks(fake_row(), fake_parts(), pv, prow, r3, rows3)
    assert list(c) == ["(6a) PT1's file", "(6b) PT1's committed rows", "(6c) PT3's file and row",
                       "(6d) settings and parts", "(6e) the plain sum continues"]
    assert all(ok for ok, _ in c.values())


def test_value_and_u_on_made_up_rows_by_hand():
    res, text = apply(fake_row())
    assert all(ok for ok, _ in res["checks"].values()) and "(6) check E" not in res["checks"]
    pv = json.loads((W5 / "pt1_value.json").read_text())
    rows1 = pt1.load_rows()
    row3 = json.loads(PT3_ROW_FILE.read_text())
    for lab, var in (("3Po", "full"), ("3Po", "nuclear"), ("1Po", "nuclear")):
        y = res["rows"][lab]["variants"][var]
        v8, v10_8 = rows1[(8, 8)]["rows"][var][lab]["row"], rows1[(10, 8)]["rows"][var][lab]["row"]
        v10 = row3["rows"][var][lab]["row"]
        v12 = v10 + STEPS[(var, lab)]
        q10 = v10 - v10_8
        d10, d12 = v10_8 - v8, v12 - v10
        rho = abs(d12 / d10)
        assert y["D10"] == pytest.approx(d10, rel=1e-9, abs=1e-18) and y["D12"] == pytest.approx(d12, rel=1e-9)
        assert y["rho"] == pytest.approx(rho, rel=1e-9)
        tail = None
        if d10 * d12 > 0:
            tail, p = P.ps3.power_tail((8, 10, 12), (v8 + q10, v10, v12))
            assert y["power_tail"] == tail and y["p"] == p
        else:
            assert y["power_tail"] is None and y["p"] is None
        basis = max(2 * abs(d12), abs(d12) * rho / (1 - rho), tail or 0.0)
        quad = max(pv["rows"][lab]["variants"][var]["u_parts"]["quadrature"], 2 * abs(q10))
        assert y["u_parts"]["basis"] == pytest.approx(basis, rel=1e-9) and y["u_parts"]["quadrature"] == quad
        assert y["candidate_u"] == y["u_parts"]["basis"] + quad + y["u_parts"]["noise"] + y["u_parts"]["half_asymmetry"]
        assert y["candidate_value"] == v12 and y["check7"] and y["check8"]
        assert y["rows"]["10,10"] == v10 and y["rows"]["10,8"] == v10_8 and y["rows"]["8,8"] == v8
        # PT2's row enters as information only
        assert y["information"]["order_step_12"] == v12 - pt2.load_rows()[(12, 8)]["rows"][var][lab]["row"]
    # 3P^o 'full': the power tail (same signs); 1P^o here: D10 > 0 > D12, so no power tail
    assert res["rows"]["3Po"]["variants"]["full"]["power_tail"] is not None
    assert res["rows"]["1Po"]["variants"]["nuclear"]["power_tail"] is None
    assert res["rows"]["1Po"]["variant"] == "nuclear" and res["rows"]["1Po"]["value"] is not None
    assert res["rows"]["3Po"]["variant"] == "full" and res["rows"]["3Po"]["check9"] is True
    assert "Every number here is an estimate" in text and "As information: check D" in text


def test_the_quadrature_term_is_the_larger_one():
    res, _ = apply(fake_row())
    pv = json.loads((W5 / "pt1_value.json").read_text())
    for lab, var in (("3Po", "full"), ("3Po", "nuclear"), ("1Po", "nuclear")):
        y = res["rows"][lab]["variants"][var]
        a = pv["rows"][lab]["variants"][var]["u_parts"]["quadrature"]
        assert y["quadrature_pt1"] == a and y["u_parts"]["quadrature"] == max(a, y["twice_q10"])
    # PT3's 2|q10| and PT1's term: 3P^o 'full' keeps PT1's (5.3e-9 > 1.6e-9); 'nuclear' takes 2|q10| (1.08e-9 > 8.9e-10)
    assert res["rows"]["3Po"]["variants"]["full"]["u_parts"]["quadrature"] == pytest.approx(5.342e-9, rel=1e-3)
    assert res["rows"]["3Po"]["variants"]["nuclear"]["u_parts"]["quadrature"] == pytest.approx(1.0786e-9, rel=1e-3)


def test_check_9_on_made_up_rows_both_ways():
    res, _ = apply(fake_row())
    x = res["rows"]["3Po"]
    assert x["check9"] is True and x["variant"] == "full" and x["value"] == x["variants"]["full"]["candidate_value"]
    assert x["u"] == x["variants"]["full"]["candidate_u"] < x["variants"]["nuclear"]["candidate_u"]
    steps = dict(STEPS)
    steps[("nuclear", "3Po")] = -9.0e-5  # 'nuclear' converging faster: its u falls below the gap
    res2, text2 = apply(fake_row(steps))
    y = res2["rows"]["3Po"]
    assert y["check9"] is False and y["value"] is None and y["u"] is None and y["change_from_pt1"] is None
    assert "=> 3Po: variant 'full', check (9) FAIL: no value" in text2
    assert res2["rows"]["1Po"]["value"] is not None  # (9) concerns 3P^o only


def test_no_power_law_gives_no_value():
    steps = dict(STEPS)
    steps[("full", "3Po")] = -5.5e-5  # rho = 0.85 > 0.8171 with D10 = -6.47e-5
    res, _ = apply(fake_row(steps))
    y = res["rows"]["3Po"]["variants"]["full"]
    assert y["rho"] > P.P_LIMIT and y["u_parts"]["basis"] is None and y["value"] is None
    assert res["rows"]["3Po"]["variant"] == "nuclear"  # the other variant keeps its value; (9) needs both


@pytest.mark.parametrize("what", ["norm", "check A", "check B", "check C", "check D sg", "check D T", "chunk",
                                  "omega", "order", "N", "plain step grows", "plain step changes sign",
                                  "PT1 check fails", "PT1 row differs", "PT3 check fails", "PT3 row differs",
                                  "part threads", "part missing chunk", "part N", "part E", "part rule",
                                  "row's part record", "row's part count"])
def test_a_failed_global_check_gives_no_value(what):
    parts = fake_parts()
    row = fake_row(parts=parts)
    pv, prow, r3, rows3, rows2 = P.load_inputs()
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
        row["forms"]["nuclear"]["1Po"]["checkD_T_rel"] = 1.1e-3
    elif what == "chunk":
        row["chunk"] = 1000
    elif what == "omega":
        row["omega"] = 10
    elif what == "order":
        row["quadrature_n"] = 8
    elif what == "N":
        row["N"] = 572
        for p in parts:
            p["N"] = 572
    elif what == "plain step grows":
        row["rows"]["full"]["1Po"]["row_plain"] += -1.0e-4  # |D12_plain| > |D10_plain| = 1.03e-4
    elif what == "plain step changes sign":
        row["rows"]["full"]["3Po"]["row_plain"] += 4.0e-4
    elif what == "PT1 check fails":
        pv = copy.deepcopy(pv)
        pv["checks"]["(5) check D"][0] = False
    elif what == "PT1 row differs":
        prow = copy.deepcopy(prow)
        prow[(8, 8)]["rows"]["full"]["3Po"]["row"] += 1e-15
    elif what == "PT3 check fails":
        r3 = copy.deepcopy(r3)
        r3["checks"]["(5) check D"][0] = False
    elif what == "PT3 row differs":
        rows3 = copy.deepcopy(rows3)
        rows3[(10, 10)]["rows"]["nuclear"]["1Po"]["row"] += 1e-15
    elif what == "part threads":
        parts[2]["threads"] = "2"
        row["split"]["part_threads"][2] = "2"
    elif what == "part missing chunk":
        parts[1]["chunks"] = parts[1]["chunks"][:-1]
    elif what == "part N":
        parts[3]["N"] = 911
    elif what == "part E":
        parts[0]["E"] = "another state"
    elif what == "part rule":
        parts[0]["rule"] = "PT2"
    elif what == "row's part record":
        row["split"]["part_seconds"][0] += 1
    else:
        row["split"]["parts"] = 3
    res, text = P.apply_rule({P.VALUE_ROW: row}, parts, pv, prow, r3, rows3, rows2)
    assert not all(ok for ok, _ in res["checks"].values())
    assert all(res["rows"][lab]["value"] is None for lab in P.LABELS)
    assert "FAIL" in text


def test_variant_checks_7_and_8():
    row = fake_row()
    r = row["rows"]["full"]["3Po"]
    r["QpQ"] = -2 * math.sqrt(r["QQ"] * r["QpQp"])  # (7): Cauchy-Schwarz broken
    row["rows"]["nuclear"]["1Po"]["asymmetry"] = 0.03 * abs(row["rows"]["nuclear"]["1Po"]["row"])  # (8)
    res, _ = apply(row)
    assert all(ok for ok, _ in res["checks"].values())
    a = res["rows"]["3Po"]["variants"]["full"]
    assert a["check7"] is False and a["value"] is None
    assert res["rows"]["3Po"]["variant"] == "nuclear" and res["rows"]["3Po"]["value"] is not None
    b = res["rows"]["1Po"]["variants"]["nuclear"]
    assert b["check8"] is False and res["rows"]["1Po"]["value"] is None
    # (8) also asks that the transformation help: |D12| < |D12_plain|
    steps = dict(STEPS)
    steps[("nuclear", "1Po")] = -8.0e-5  # larger than the plain step 7.0e-5
    res2, _ = apply(fake_row(steps))
    assert res2["rows"]["1Po"]["variants"]["nuclear"]["check8"] is False and res2["rows"]["1Po"]["value"] is None


def test_refusals(tmp_path, monkeypatch):
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    with pytest.raises(SystemExit):
        P.run_part(4, directory=tmp_path)  # not a part of 4
    with pytest.raises(SystemExit):
        P.run_part(-1, directory=tmp_path)
    (tmp_path / P.part_file(0).name).write_text("{}")
    with pytest.raises(SystemExit):
        P.run_part(0, directory=tmp_path)  # never rerun
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    with pytest.raises(SystemExit):
        P.run_part(1, directory=tmp_path)  # one thread only
    with pytest.raises(SystemExit):
        P.run_merge(rows_dir=tmp_path, parts_dir=tmp_path / "none")  # missing parts
    monkeypatch.setenv("OMP_NUM_THREADS", "1")
    with pytest.raises(SystemExit):
        P.run_merge(rows_dir=tmp_path, parts_dir=tmp_path)  # two threads only
    monkeypatch.setenv("OMP_NUM_THREADS", "2")
    (tmp_path / P.row_file().name).write_text("{}")
    with pytest.raises(SystemExit):
        P.run_merge(rows_dir=tmp_path, parts_dir=tmp_path)  # never re-formed
    with pytest.raises(SystemExit):
        P.load_rows(tmp_path / "empty")  # missing row
    bad = fake_row()
    bad["rule"] = "PT3"
    (tmp_path / P.row_file().name).write_text(json.dumps(bad))
    with pytest.raises(SystemExit):
        P.load_rows(tmp_path)  # not PT4's row
    d = tmp_path / "parts"
    d.mkdir()
    for p in fake_parts():
        (d / P.part_file(p["index"]).name).write_text(json.dumps(p))
    assert [p["index"] for p in P.load_parts(d)] == [0, 1, 2, 3]
    q = fake_parts()[2]
    q["rule"] = "PT2"
    (d / P.part_file(2).name).write_text(json.dumps(q))
    with pytest.raises(SystemExit):
        P.load_parts(d)  # not PT4's part


def test_applied_once(monkeypatch, tmp_path):
    f = tmp_path / "pt4_value.json"
    f.write_text("{}")
    monkeypatch.setattr(P, "VALUE_FILE", f)
    with pytest.raises(SystemExit):
        P.main(["value"])


@pytest.mark.slow
def test_the_rules_points_and_the_parts_chunks():
    full = split.pt.ep.log_rule(10)
    assert full[0].size == P.N_POINTS
    sizes = []
    for k in range(P.K_PARTS):
        pts, mine = split.part_points(10, P.K_PARTS, k)
        assert mine == list(range(k, P.N_CHUNKS, P.K_PARTS))
        sizes.append(pts[0].size)
    assert sum(sizes) == P.N_POINTS


PARTS = [P.part_file(k) for k in range(P.K_PARTS)]
ROW_FILE = P.row_file()


@pytest.mark.skipif(not all(f.exists() for f in PARTS), reason="PT4's parts are not all committed yet")
def test_committed_parts_are_pt4s():
    e12 = pt2.load_rows()[(12, 8)]["E"]  # the same state as PT2's row (Omega = 12)
    parts = P.load_parts()
    for k, p in enumerate(parts):
        assert p["rule"] == "PT4" and p["tool"] == "pt_split_p" and p["index"] == k and p["parts"] == 4
        assert (p["omega"], p["quadrature_n"], p["chunk"]) == (12, 10, 1500) and p["threads"] == "1"
        assert p["N"] == 910 and p["E"] == e12 and p["chunks"] == list(range(k, P.N_CHUNKS, P.K_PARTS))
    assert sum(p["points"] for p in parts) == P.N_POINTS


@pytest.mark.skipif(not ROW_FILE.exists(), reason="PT4's row is not committed yet")
def test_committed_row_is_pt4s():
    d = json.loads(ROW_FILE.read_text())
    assert d["rule"] == "PT4" and (d["omega"], d["quadrature_n"]) == (12, 10) and d["chunk"] == 1500
    assert d["noise_eps"] == 1e-13 and d["check_b"] is True and d["threads"] == "2" and d["N"] == 910
    assert d["E"] == pt2.load_rows()[(12, 8)]["E"] and d["split"]["parts"] == 4
    assert d["ps1_reference_file"] is None and d["ps1_plain_dev"] is None  # PS1 has no row at (12, 10)
    ok, _ = P.split_check(d, P.load_parts())
    assert ok


@pytest.mark.skipif(not P.VALUE_FILE.exists(), reason="PT4's value is not committed yet")
def test_committed_value_reproduced():
    res, text = P.apply_rule(P.load_rows(), P.load_parts(), *P.load_inputs())
    assert json.loads(json.dumps(res)) == json.loads(P.VALUE_FILE.read_text())
    assert text == P.OUTPUT_FILE.read_text()
