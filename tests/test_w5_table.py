"""Tests of W5's per-term table (helium/w5/table_w5.py, W5 runs 24, 25, 29, 30, 45, 49, 51, 53, 65, 66, 67 and
73). Fast: the script only reads stored values."""

import contextlib
import copy
import io
import json
import sys
from decimal import Decimal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))
sys.path.insert(0, str(ROOT / "helium" / "checks" / "c0"))

import c0_reassemble as c0  # noqa: E402
import table_w5 as T  # noqa: E402


def s14_vp_row(d):
    """2^3P's E_VP row of rule S14, as the table compared it before rule S22 replaced it (W5 run 85): kept on record
    under replaced_by_S22."""
    rows = [r for r in d["replaced_by_S22"]["rows"] if r["row"] == "E_VP" and r["state"] == "2^3P"]
    assert len(rows) == 1 and rows[0]["rule"] == "S14"
    return rows[0]


def inputs():
    s5, s6, s7 = T.load("s5_values.json"), T.load("s6_values.json"), T.load("s7_values.json")
    _, t5, _ = c0.load_inputs(c0.load_records())
    return t5, s5, s6, s7


def test_rerun_reproduces_committed_files(tmp_path):
    assert T.main(["--outdir", str(tmp_path)]) == 0
    for name in ("table_w5.json", "table_w5_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_committed_table_uses_no_h2_and_leaves_four_rows_pending():
    d = json.loads((W5 / "table_w5.json").read_text())
    assert d["h2"] is None
    assert all(d["guards"].values())
    assert sorted((p["row"], p["state"]) for p in d["pending"]) == [
        ("E_SE", "2^3P"), ("E_SE", "2^3S"), ("total of the four", "2^3P"), ("total of the four", "2^3S")]
    assert all("h2" not in r for r in d["terms"] + d["second_order"])
    # every compared row: 11 Table 5 rows (E_SE He+, 3 x 3 of E_VP/E_rad2/E_rad3, He+ total) and 12 second-order rows
    assert len(d["terms"]) == 11 and len(d["second_order"]) == 12


def test_section2_rule_and_reference_u():
    assert T.verdict(Decimal("1"), Decimal("1")) == "agree"
    assert T.verdict(Decimal("-2"), Decimal("1")) == "in between"
    assert T.verdict(Decimal("3"), Decimal("1")) == "in between"
    assert T.verdict(Decimal("3.0001"), Decimal("1")) == "more than 3U apart (unconfirmed)"
    assert T.ref_u({"value": "-36.094", "uncertainty": ""}) == Decimal("0.0005")
    assert T.ref_u({"value": "190.798218", "uncertainty": "0.000003"}) == Decimal("0.000003")
    d = json.loads((W5 / "table_w5.json").read_text())
    shr_p = [r for r in d["second_order"] if r["row"] == "S_HR" and r["state"] == "2^3P"][0]
    assert shr_p["u_ref"] == "3.0e-6"  # Table 3 prints (3) for this row


def test_rows_agree_with_their_rules_and_earlier_comparisons():
    d = json.loads((W5 / "table_w5.json").read_text())
    s5 = T.load("s5_values.json")
    cs5 = T.load("compare_s5.json")
    s13, s14, s22 = T.load("s13_values.json"), T.load("s14_values.json"), T.load("s22_values.json")
    for r in d["terms"]:
        if r["row"] == "E_VP" and r["state"] == "2^3S":  # rule S13's value (W5 run 51; before: S9)
            assert r["rule"] == "S13" and r["ours"] == s13["values"][r["state"]]["terms"]["E_VP"]["value"]
            continue
        if r["row"] == "E_VP" and r["state"] == "2^3P":  # rule S22's value (W5 run 85; before: S14, S13, S12)
            assert r["rule"] == "S22" and r["ours"] == s22["values"][r["state"]]["terms"]["E_VP"]["value"]
            assert s14_vp_row(d)["ours"] == s14["values"][r["state"]]["terms"]["E_VP"]["value"]
            continue
        if r["row"] in ("E_VP", "E_rad2", "E_rad3"):
            assert r["ours"] == s5["values"][r["state"]][r["row"]]["value"]
            c = cs5[f"{r['row']} {r['state']}"]
            assert abs(Decimal(c["diff"]) - Decimal(r["diff"])) < Decimal("1e-8")
    # the row S8 replaces stays on record and reproduces compare_s5.py's comparison
    rep = d["replaced_by_S8"]["rows"]
    assert [(r["row"], r["state"], r["rule"]) for r in rep] == [("E_VP", "2^3P", "S5")]
    c = cs5["E_VP 2^3P"]
    assert abs(Decimal(c["diff"]) - Decimal(rep[0]["diff"])) < Decimal("1e-8")
    assert c["verdict"].replace("disagree (unconfirmed)", "more than 3U apart (unconfirmed)") == rep[0]["verdict"]
    # the row S9 replaces stays on record and reproduces compare_s5.py's comparison, with C0's M4 reading
    rep = d["replaced_by_S9"]["rows"]
    assert [(r["row"], r["state"], r["rule"]) for r in rep] == [("E_VP", "2^3S", "S5")]
    c = cs5["E_VP 2^3S"]
    assert abs(Decimal(c["diff"]) - Decimal(rep[0]["diff"])) < Decimal("1e-8")
    assert c["verdict"].replace("disagree (unconfirmed)", "more than 3U apart (unconfirmed)") == rep[0]["verdict"]
    assert c["verdict_truncation"].replace("disagree (unconfirmed)", "more than 3U apart (unconfirmed)") == \
        rep[0]["M4_truncation_reading"]["verdict"]
    he = [r for r in d["terms"] if r["row"] == "total of the four"][0]
    s7 = T.load("s7_values.json")
    assert he["state"] == "He+(1S)" and he["ours"] == s7["values"]["He+(1S)"]["total"]
    # the He+ reference is the sum of the four printed entries, with four half-units
    assert he["printed"] == str(Decimal("-367.554") + Decimal("-34.716") + Decimal("-69.885") + Decimal("0.215"))
    assert Decimal(he["U"]) == Decimal("0.002")
    so1 = T.load("so1_value.json")
    row3pe = [r for r in d["second_order"] if r["row"] == "3Pe (Q_B)"][0]
    assert Decimal(row3pe["ours"]) == Decimal(repr(so1["results"]["3Pe row"]["value"]))
    assert Decimal(row3pe["M3_twice_printed"]["printed_x2"]) == 2 * Decimal(row3pe["printed"])


def test_h2_path_arithmetic_on_made_up_printed_values():
    """The --h2 path on fake printed entries (not Table 5's), so no comparison with the paper is made here."""
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"] = "1.000"
        fake[key]["uncertainty"] = ""
    h2 = Decimal("0.5")
    rows, pending = T.term_rows(fake, s5, s6, s7, h2)
    assert pending == []
    for st in ("2^3S", "2^3P"):
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        v = s6["values"][st]
        assert Decimal(se["ours"]) == Decimal(v["A"]) + Decimal(v["B"]) * h2
        assert Decimal(se["U"]) == Decimal(v["u_num_A"]) + h2 * Decimal(v["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        w = s7["values"][st]
        assert Decimal(tot["ours"]) == Decimal(w["A_T"]) + Decimal(w["B"]) * h2
        assert Decimal(tot["printed"]) == Decimal("4.000") and Decimal(tot["U"]) == (
            Decimal(w["u_num_A_T_joint"]) + h2 * Decimal(w["u_B"]) + Decimal("0.002"))


def test_2_3P_rows_of_rule_s8_stay_on_record():
    """From W5 run 25 to run 29 the 2^3P E_VP, E_SE and total were rule S8's (S5 to S7's stay under replaced_by_S8);
    from run 30 S8's stay under replaced_by_S10."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s6, s7, s8 = T.load("s6_values.json"), T.load("s7_values.json"), T.load("s8_values.json")
    v = s8["values"]["2^3P"]
    pend = {(p["row"], p["state"]): p for p in d["replaced_by_S10"]["pending"]}
    assert pend[("E_SE", "2^3P")]["rule"] == "S8" and pend[("E_SE", "2^3P")]["A"] == v["E_SE"]["A"]
    assert pend[("total of the four", "2^3P")]["A"] == v["total"]["A_T"]
    rows10 = d["replaced_by_S10"]["rows"]
    assert [(r["row"], r["state"], r["rule"]) for r in rows10] == [("E_VP", "2^3P", "S8")]
    assert rows10[0]["ours"] == v["terms"]["E_VP"]["value"]
    rp = {(p["row"], p["state"]): p for p in d["replaced_by_S8"]["pending"]}
    assert rp[("E_SE", "2^3P")]["A"] == s6["values"]["2^3P"]["A"]
    assert rp[("total of the four", "2^3P")]["A"] == s7["values"]["2^3P"]["A_T"]
    # the --h2 path on made-up printed values uses S8's A for 2^3P and S6's B
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.5")
    rows, _ = T.term_rows(fake, *T.overlay_s8(s5, s6, s7, s8), h2)
    se = [r for r in rows if r["row"] == "E_SE" and r["state"] == "2^3P"][0]
    assert Decimal(se["ours"]) == Decimal(v["E_SE"]["A"]) + Decimal(s6["values"]["2^3P"]["B"]) * h2
    tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == "2^3P"][0]
    assert Decimal(tot["ours"]) == Decimal(v["total"]["A_T"]) + Decimal(s7["values"]["2^3P"]["B"]) * h2


def test_2_3S_rows_take_rule_s9s_values():
    """From W5 run 29 to run 50 the 2^3S E_VP, E_SE and total were rule S9's; S5 to S7's stay under replaced_by_S9,
    and from run 51 S9's stay under replaced_by_S13."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s6, s7 = T.load("s6_values.json"), T.load("s7_values.json")
    s8, s9 = T.load("s8_values.json"), T.load("s9_values.json")
    v = s9["values"]["2^3S"]
    pend = {(p["row"], p["state"]): p for p in d["replaced_by_S13"]["pending"]}
    assert pend[("E_SE", "2^3S")]["rule"] == "S9" and pend[("E_SE", "2^3S")]["A"] == v["E_SE"]["A"]
    assert pend[("total of the four", "2^3S")]["rule"] == "S9"
    assert pend[("total of the four", "2^3S")]["A"] == v["total"]["A_T"]
    rp = {(p["row"], p["state"]): p for p in d["replaced_by_S9"]["pending"]}
    assert rp[("E_SE", "2^3S")]["A"] == s6["values"]["2^3S"]["A"]
    assert rp[("total of the four", "2^3S")]["A"] == s7["values"]["2^3S"]["A_T"]
    assert all(d["guards"][k] for k in ("S9 guards", "S9 replaces S5's, S6's and S7's stored 2^3S values",
                                         "S9 changes only 2^3S's E_VP, E_SE and total"))
    # the --h2 path on made-up printed values uses S9's A for 2^3S, S8's for 2^3P, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.5")
    rows, _ = T.term_rows(fake, *T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), h2)
    for st, sx in (("2^3S", s9), ("2^3P", s8)):
        w = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(w["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(w["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2


def test_2_3P_rows_take_rule_s10s_values():
    """From W5 run 30 the 2^3P E_VP, E_SE and total were rule S10's (Q57 of 2^3P from rule QP2). From run 45 its E_VP
    still was, and S10's E_SE and total stay on record under replaced_by_S11; from run 49 S10's E_VP stays on record
    under replaced_by_S12."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s6, s7 = T.load("s6_values.json"), T.load("s7_values.json")
    s9, s10 = T.load("s9_values.json"), T.load("s10_values.json")
    v = s10["values"]["2^3P"]
    pend = {(p["row"], p["state"]): p for p in d["replaced_by_S11"]["pending"]}
    assert pend[("E_SE", "2^3P")]["rule"] == "S10" and pend[("E_SE", "2^3P")]["A"] == v["E_SE"]["A"]
    assert pend[("total of the four", "2^3P")]["rule"] == "S10"
    assert pend[("total of the four", "2^3P")]["A"] == v["total"]["A_T"]
    assert d["replaced_by_S11"]["rows"] == []  # S11 replaces no compared row (E_VP stays S10's)
    assert all(d["guards"][k] for k in ("S10 guards", "S10 replaces S8's stored 2^3P values",
                                         "S10 changes only 2^3P's E_VP, E_SE and total"))
    vp = [r for r in d["replaced_by_S12"]["rows"] if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp["rule"] == "S10" and vp["ours"] == v["terms"]["E_VP"]["value"]
    assert vp["first_compared_by"].startswith("this script (S10's value")
    # the --h2 path on made-up printed values uses S10's A for 2^3P, S9's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.5")
    s8 = T.load("s8_values.json")
    rows, _ = T.term_rows(fake, *T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10), h2)
    for st, sx in (("2^3S", s9), ("2^3P", s10)):
        w = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(w["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(w["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2


def test_2_3P_rows_take_rule_s11s_values():
    """From W5 run 45 the 2^3P E_SE and total were rule S11's (rule PT1's 3P^o and 1P^o spin rows in S_spin), with
    E_VP still rule S10's; from run 49 they stay on record under replaced_by_S12."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11 = (T.load(f"s{k}_values.json") for k in (8, 9, 10, 11))
    v, v10 = s11["values"]["2^3P"], s10["values"]["2^3P"]
    pend = {(p["row"], p["state"]): p for p in d["replaced_by_S12"]["pending"]}
    assert pend[("E_SE", "2^3P")]["rule"] == "S11" and pend[("E_SE", "2^3P")]["A"] == v["E_SE"]["A"]
    assert pend[("E_SE", "2^3P")]["u_num_A"] == f"{Decimal(v['E_SE']['u_num_A']):.2e}"
    assert pend[("total of the four", "2^3P")]["rule"] == "S11"
    assert pend[("total of the four", "2^3P")]["A"] == v["total"]["A_T"]
    assert pend[("total of the four", "2^3P")]["u_num_A"] == f"{Decimal(v['total']['u_num_A_T_joint']):.2e}"
    vp = [r for r in d["replaced_by_S12"]["rows"] if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp["rule"] == "S10" and vp["ours"] == v10["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S11 guards", "S11 replaces S10's stored 2^3P values and keeps its E_VP",
                                         "S11 changes only 2^3P's E_SE and total"))
    # S11's change of E_SE and of the total is its change of S_spin (coefficient 1); B is S10's
    ds = Decimal(repr(v["S_spin"]["change"]))
    for new, old in ((v["E_SE"]["A"], v10["E_SE"]["A"]), (v["total"]["A_T"], v10["total"]["A_T"])):
        assert abs(Decimal(new) - Decimal(old) - ds) < Decimal("1e-12")
    assert v["E_SE"]["B"] == v10["E_SE"]["B"] and v["total"]["B"] == v10["total"]["B"]
    # the --h2 path on made-up printed values uses S11's A for 2^3P, S9's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.5")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    rows, _ = T.term_rows(fake, *T.overlay_s11(*o10, s11), h2)
    for st, sx in (("2^3S", s9), ("2^3P", s11)):
        w = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(w["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(w["E_SE"]["u_num_A"]) + h2 * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(w["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2


def test_second_order_rows_take_pt1s_two_rows():
    """From W5 run 45 the 2^3P 3P^o (Q_B) and 1P^o (Q_C) rows were rule PT1's; PS1's stay under replaced_by_PT1. From
    W5 run 77 PT1's two rows are on record under replaced_by_PT10 (test_second_order_3po_1po_of_2_3P_are_pt10s_rows)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    pt1, ps1 = T.load("pt1_value.json"), T.load("ps1_value.json")
    rows = {(r["state"], r["row"]): r for r in d["second_order"]}
    rep = {r["row"]: r for r in d["replaced_by_PT1"]}
    assert sorted(rep) == ["1Po (Q_C)", "3Po (Q_B)"]
    rec = {r["row"]: r for r in d["replaced_by_PT10"]}
    for label, key in (("3Po (Q_B)", "3Po"), ("1Po (Q_C)", "1Po")):
        r = rec[label]
        assert r["rule"] == "PT1" and r["first_compared_by"] == "compare_pt1.py"
        assert Decimal(r["ours"]) == Decimal(repr(pt1["rows"][key]["value"]))
        assert Decimal(r["u_exact"]) == Decimal(repr(pt1["rows"][key]["u"]))
        # section 2's rule by hand: U = u + half a unit of the printed last digit (doubled for twice the printed)
        printed = Decimal(r["printed"])
        assert Decimal(r["U"]) == Decimal(r["u_exact"]) + Decimal("0.0000005")
        m = r["M3_twice_printed"]
        d2 = Decimal(r["ours"]) - 2 * printed
        assert Decimal(m["diff"]) == d2 and m["verdict"] == ("agree" if abs(d2) <= Decimal(m["U"]) else "not agree")
        assert r["verdict"] == "more than 3U apart (unconfirmed)"
        old = rep[label]
        assert old["rule"] == "PS1" and old["first_compared_by"] == "compare_ps1.py"
        assert Decimal(old["ours"]) == Decimal(repr(ps1["rows"][key]["value"]))
        assert old["printed"] == r["printed"]
    # the D-family rows stay PS1's, the Q_D rows PS2's (from W5 run 65 the 3Fo (Q_D) row is PS3's:
    # test_second_order_3fo_of_2_3P_is_ps3s_row; from W5 run 73 the 3Do (Q_B) row is PS7's:
    # test_second_order_3do_qb_of_2_3P_is_ps7s_row; from W5 run 89 both D^o rows are PD1's:
    # test_second_order_do_rows_of_2_3P_are_pd1s_rows)
    assert rows[("2^3P", "1Do (Q_C)")]["rule"] == "PD1" and rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1"
    # (from W5 run 80 the 3Po (Q_D) row is PQ1's: test_second_order_3po_qd_of_2_3P_is_pq1s_row)
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    assert all(d["guards"][k] for k in ("PT1 checks and values", "PT1's two rows in the table are the ones S11 used",
                                         "PT1 changes only 2^3P's 3Po (Q_B) and 1Po (Q_C) rows"))
    # the counts did not change with PT1's switch (W5 run 30's to run 50's: 13, 2, 8; 4 pending); in runs 51 and 52
    # SQ1's S_HR row of 2^3P was "in between" (12, 3, 8), and from run 53 SP7's is "more than 3U apart (unconfirmed)"
    # (test_second_order_s_hr_of_2_3P_is_sp7s_row)
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}


def test_s11_guard_catches_a_changed_e_vp(monkeypatch, tmp_path):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s11_values.json":
            d = copy.deepcopy(d)
            d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S11 must keep S10's E_VP
        return d

    monkeypatch.setattr(T, "load", tampered)
    assert T.main(["--outdir", str(tmp_path)]) == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_pt1_guard_catches_a_row_that_s11_did_not_use(monkeypatch, tmp_path):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "pt1_value.json":
            d = copy.deepcopy(d)
            d["rows"]["1Po"]["value"] = -0.05703  # not the row rule S11 put in S_spin
        return d

    monkeypatch.setattr(T, "load", tampered)
    assert T.main(["--outdir", str(tmp_path)]) == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_s10_guard_catches_a_replaced_value_that_is_not_s8s(monkeypatch, tmp_path):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s10_values.json":
            d = copy.deepcopy(d)
            d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S8's stored value
        return d

    monkeypatch.setattr(T, "load", tampered)
    assert T.main(["--outdir", str(tmp_path)]) == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_s9_guard_catches_a_change_outside_2_3S(monkeypatch, tmp_path):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s9_values.json":
            d = copy.deepcopy(d)
            d["values"]["2^3S"]["terms"]["E_VP"]["replaces"] = "-36.0"  # not S5's stored value
        return d

    monkeypatch.setattr(T, "load", tampered)
    assert T.main(["--outdir", str(tmp_path)]) == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_h2_refuses_to_write_into_w5():
    with pytest.raises(SystemExit):
        T.main(["--h2=0.5"])


def test_guard_catches_a_changed_earlier_comparison(monkeypatch, tmp_path):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "compare_s5.json":
            d = copy.deepcopy(d)
            d["E_rad3 2^3S"]["verdict"] = "in between"
        return d

    monkeypatch.setattr(T, "load", tampered)
    assert T.main(["--outdir", str(tmp_path)]) == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s12s_values():
    """From W5 run 49 to run 50 the 2^3P E_VP, E_SE and total were rule S12's (rule SP5's S_HR of 2^3P in place of
    SP3's); from run 51 they stay on record under replaced_by_S13."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12 = (T.load(f"s{k}_values.json") for k in (8, 9, 10, 11, 12))
    v, v11 = s12["values"]["2^3P"], s11["values"]["2^3P"]
    pend = {(p["row"], p["state"]): p for p in d["replaced_by_S13"]["pending"]}
    assert pend[("E_SE", "2^3P")]["rule"] == "S12" and pend[("E_SE", "2^3P")]["A"] == v["E_SE"]["A"]
    assert pend[("E_SE", "2^3P")]["u_num_A"] == f"{Decimal(v['E_SE']['u_num_A']):.2e}"
    assert pend[("total of the four", "2^3P")]["rule"] == "S12"
    assert pend[("total of the four", "2^3P")]["A"] == v["total"]["A_T"]
    assert pend[("total of the four", "2^3P")]["u_num_A"] == f"{Decimal(v['total']['u_num_A_T_joint']):.2e}"
    vp = [r for r in d["replaced_by_S13"]["rows"] if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp["rule"] == "S12" and vp["ours"] == v["terms"]["E_VP"]["value"]
    assert vp["u"] == f"{Decimal(v['terms']['E_VP']['u_num']):.2e}"
    assert vp["first_compared_by"].startswith("this script (S12's value")
    # section 2's rule on this row by hand: U = u + half a unit of the printed -34.381
    assert Decimal(vp["U"]) == Decimal(v["terms"]["E_VP"]["u_num"]) + Decimal("0.0005")
    assert Decimal(vp["diff"]) == Decimal(vp["ours"]) - Decimal("-34.381")
    assert vp["verdict"] == T.verdict(Decimal(vp["diff"]), Decimal(vp["U"]))
    # S12 left the 2^3S rows untouched (rule S9's), and E_rad2 and E_rad3 of 2^3P are still rule S5's
    assert pend[("E_SE", "2^3S")]["rule"] == "S9" and pend[("E_SE", "2^3S")]["A"] == s9["values"]["2^3S"]["E_SE"]["A"]
    for t in ("E_rad2", "E_rad3"):
        r = [x for x in d["terms"] if x["row"] == t and x["state"] == "2^3P"][0]
        assert r["rule"] == "S5" and r["ours"] == v["terms"][t]["value"] == v11["terms"][t]["value"]
    assert all(d["guards"][k] for k in ("S12 guards", "S12 replaces S11's stored 2^3P E_SE and total and S10's E_VP",
                                         "S12 changes only 2^3P's E_VP, E_SE and total"))
    # what S12 replaces stays on record: S11's E_SE and total, S10's E_VP
    rep = d["replaced_by_S12"]
    assert [(r["row"], r["rule"]) for r in rep["rows"]] == [("E_VP", "S10")]
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S11", v11["E_SE"]["A"]), ("total of the four", "S11", v11["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S12's A for 2^3P, S9's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.5")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    rows, _ = T.term_rows(fake, *T.overlay_s12(*T.overlay_s11(*o10, s11), s12), h2)
    for st, sx in (("2^3S", s9), ("2^3P", s12)):
        w = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(w["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(w["E_SE"]["u_num_A"]) + h2 * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(w["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(w["total"]["u_num_A_T_joint"]) + h2 * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp_fake = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp_fake["ours"] == v["terms"]["E_VP"]["value"]


def test_second_order_s_hr_of_2_3P_is_sp5s_row():
    """From W5 run 49 to run 50 section 2's S_HR row of 2^3P was rule SP5's (the value and u rule S12 used); SP3's row
    stays on record under replaced_by_SP5, and from run 51 SP5's under replaced_by_SQ1. Section 2's rule redone by
    hand, with Table 3's stated (3) as u(reference)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    sp5, sp3, s12 = T.load("sp5_value.json"), T.load("sp3_value.json"), T.load("s12_values.json")
    r = [x for x in d["replaced_by_SQ1"] if x["row"] == "S_HR" and x["state"] == "2^3P"][0]
    assert r["rule"] == "SP5" and r["first_compared_by"] == "this script (SP5's row; SP3's row: compare_sp2.py)"
    assert Decimal(r["ours"]) == Decimal(repr(sp5["value"])) and Decimal(r["u_exact"]) == Decimal(repr(sp5["u"]))
    used = s12["values"]["2^3P"]["S_HR"]["S12 (rule SP5)"]
    assert used == {"value": sp5["value"], "u": sp5["u"]}
    assert r["printed"] == "190.798218" and r["u_ref"] == "3.0e-6"
    d_hand = Decimal(repr(sp5["value"])) - Decimal("190.798218")
    U_hand = Decimal(repr(sp5["u"])) + Decimal("0.000003")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert r["verdict"] == ("agree" if abs(d_hand) <= U_hand else "not agree")
    rep = d["replaced_by_SP5"]
    assert len(rep) == 1 and rep[0]["rule"] == "SP3" and rep[0]["ours"] == sp3["S_HR"]
    assert rep[0]["first_compared_by"] == "compare_sp2.py (SP3's row)" and rep[0]["printed"] == r["printed"]
    assert all(d["guards"][k] for k in ("SP5 checks and value", "SP5's S_HR row in the table is the value and u S12 used",
                                         "SP5 changes only 2^3P's S_HR row"))
    # the spin rows are as before the switch (PT1's, PS1's, PS2's); from run 51 2^3S's S_HR row is SQ1's, and from
    # run 53 2^3P's is SP7's; from run 77 the 3Po (Q_B) row is PT10's (test_second_order_3po_1po_of_2_3P_are_pt10s_rows)
    rules = {(x["state"], x["row"]): x["rule"] for x in d["second_order"]}
    assert rules[("2^3S", "S_HR")] == "SQ1" and rules[("2^3P", "S_HR")] == "SP7"
    assert rules[("2^3P", "3Po (Q_B)")] == "PT10"


@pytest.mark.parametrize("what", ["E_rad2", "replaces_A_T"])
def test_s12_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s12_values.json":
            d = copy.deepcopy(d)
            if what == "E_rad2":
                d["values"]["2^3P"]["terms"]["E_rad2"]["value"] = "-69.0"  # S12 must not change E_rad2
            else:
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S11's stored value
        return d

    monkeypatch.setattr(T, "load", tampered)
    assert T.main(["--outdir", str(tmp_path)]) == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "check"])
def test_sp5_guard_catches_a_row_that_s12_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "sp5_value.json":
            d = copy.deepcopy(d)
            if what == "value":
                d["value"] = 190.7985  # not the value rule S12 used
            else:
                d["checks"]["5_d2_ortho"] = False
        return d

    monkeypatch.setattr(T, "load", tampered)
    assert T.main(["--outdir", str(tmp_path)]) == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_rows_take_rule_s13s_values():
    """From W5 run 51 the E_VP, E_SE and total of 2^3S are rule S13's (rule SQ1's S_HR in place of SH2's), and those
    of 2^3P were in runs 51 and 52 (in place of SP5's); from run 53 S13's 2^3P rows stay on record under
    replaced_by_S14. What S13 replaces (S9's 2^3S rows, S12's 2^3P rows) stays on record under replaced_by_S13."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13 = (T.load(f"s{k}_values.json") for k in (8, 9, 10, 11, 12, 13))
    rp = {(p["row"], p["state"]): p for p in d["replaced_by_S13"]["pending"]}
    for st, prev, rule in (("2^3S", s9, "S9"), ("2^3P", s12, "S12")):
        v, w = s13["values"][st], prev["values"][st]
        here = d if st == "2^3S" else d["replaced_by_S14"]
        pend = {(p["row"], p["state"]): p for p in here["pending"]}
        assert pend[("E_SE", st)]["rule"] == "S13" and pend[("E_SE", st)]["A"] == v["E_SE"]["A"]
        assert pend[("E_SE", st)]["u_num_A"] == f"{Decimal(v['E_SE']['u_num_A']):.2e}"
        assert pend[("total of the four", st)]["rule"] == "S13" and pend[("total of the four", st)]["A"] == v["total"]["A_T"]
        assert pend[("total of the four", st)]["u_num_A"] == f"{Decimal(v['total']['u_num_A_T_joint']):.2e}"
        vp = [r for r in (d["terms"] if st == "2^3S" else here["rows"]) if r["row"] == "E_VP" and r["state"] == st][0]
        assert vp["rule"] == "S13" and vp["ours"] == v["terms"]["E_VP"]["value"]
        assert vp["u"] == f"{Decimal(v['terms']['E_VP']['u_num']):.2e}"
        assert vp["first_compared_by"].startswith("this script (S13's value")
        # section 2's rule on this row by hand: U = u + half a unit of the printed value
        printed = {"2^3S": "-36.094", "2^3P": "-34.381"}[st]
        assert Decimal(vp["U"]) == Decimal(v["terms"]["E_VP"]["u_num"]) + Decimal("0.0005")
        assert Decimal(vp["diff"]) == Decimal(vp["ours"]) - Decimal(printed)
        assert vp["verdict"] == T.verdict(Decimal(vp["diff"]), Decimal(vp["U"])) == "more than 3U apart (unconfirmed)"
        # on record: the rows S13 replaces, with their rule's values
        assert rp[("E_SE", st)]["rule"] == rule and rp[("E_SE", st)]["A"] == w["E_SE"]["A"]
        assert rp[("total of the four", st)]["rule"] == rule and rp[("total of the four", st)]["A"] == w["total"]["A_T"]
        old = [r for r in d["replaced_by_S13"]["rows"] if r["row"] == "E_VP" and r["state"] == st][0]
        assert old["rule"] == rule and old["ours"] == w["terms"]["E_VP"]["value"]
    # the M4 reading of E_VP(2^3S) is still shown, on S13's value
    vs = [r for r in d["terms"] if r["row"] == "E_VP" and r["state"] == "2^3S"][0]
    m = vs["M4_truncation_reading"]
    assert Decimal(m["diff"]) == Decimal(vs["ours"]) - Decimal("-36.0945") and m["verdict"] == "in between"
    assert all(d["guards"][k] for k in ("S13 guards", "S13 replaced S_HR in both states",
                                         "S13 replaces S12's stored 2^3P values and S9's stored 2^3S values",
                                         "S13 changes only the E_VP, E_SE and total of 2^3S and 2^3P"))
    # E_rad2, E_rad3 and He+ are untouched
    for r in d["terms"]:
        if r["row"] in ("E_rad2", "E_rad3") or r["state"] == "He+(1S)":
            assert r["rule"] in ("S5", "S6", "S7")
    # the --h2 path on made-up printed values, with rules up to S13, uses S13's A for both states and S6's B
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.5")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    rows, _ = T.term_rows(fake, *T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), h2)
    for st in ("2^3S", "2^3P"):
        w = s13["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(w["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(w["E_SE"]["u_num_A"]) + h2 * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(w["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(w["total"]["u_num_A_T_joint"]) + h2 * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))


def test_second_order_s_hr_rows_are_sq1s():
    """From W5 run 51 section 2's S_HR row of 2^3S is rule SQ1's (the value and u rule S13 used), and that of 2^3P was
    in runs 51 and 52; from run 53 SQ1's 2^3P row stays on record under replaced_by_SP7. SH2's and SP5's rows stay
    on record under replaced_by_SQ1. Section 2's rule redone by hand: u(reference) is Table 3's stated (3) for 2^3P
    and half a unit of the printed last digit for 2^3S (Table 2)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    sq1, s13, sh2, sp5 = T.load("sq1_value.json"), T.load("s13_values.json"), T.load("sh2_value.json"), T.load("sp5_value.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    assert [(x["state"], x["row"]) for x in d["replaced_by_SP7"]] == [("2^3P", "S_HR")]
    rows[("2^3P", "S_HR")] = d["replaced_by_SP7"][0]
    printed = {"2^3S": ("203.050945", Decimal("0.0000005"), "5.0e-7"), "2^3P": ("190.798218", Decimal("0.000003"), "3.0e-6")}
    verdicts = {}
    for st in ("2^3S", "2^3P"):
        r = rows[(st, "S_HR")]
        v, u = sq1["states"][st]["value"], sq1["states"][st]["u"]
        assert r["rule"] == "SQ1" and r["first_compared_by"].startswith("this script (SQ1's row")
        assert Decimal(r["ours"]) == Decimal(repr(v)) and Decimal(r["u_exact"]) == Decimal(repr(u))
        assert s13["values"][st]["S_HR"]["S13 (rule SQ1)"] == {"value": v, "u": u}
        p, uref, uref_s = printed[st]
        assert r["printed"] == p and r["u_ref"] == uref_s
        d_hand, U_hand = Decimal(repr(v)) - Decimal(p), Decimal(repr(u)) + uref
        assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
        verdicts[st] = ("agree" if abs(d_hand) <= U_hand else
                        "more than 3U apart (unconfirmed)" if abs(d_hand) > 3 * U_hand else "in between")
        assert r["verdict"] == verdicts[st]
    assert verdicts == {"2^3S": "agree", "2^3P": "in between"}  # 0.79 U and 1.44 U
    rep = {x["state"]: x for x in d["replaced_by_SQ1"]}
    assert sorted(rep) == ["2^3P", "2^3S"]
    assert rep["2^3S"]["rule"] == "SH2" and rep["2^3S"]["ours"] == sh2["S_HR"] and rep["2^3S"]["verdict"] == "agree"
    assert rep["2^3P"]["rule"] == "SP5" and Decimal(rep["2^3P"]["ours"]) == Decimal(repr(sp5["value"]))
    assert rep["2^3P"]["verdict"] == "agree"
    assert all(d["guards"][k] for k in ("SQ1 guards and values", "SQ1's two S_HR rows in the table are the values and u S13 used",
                                         "SQ1 changes only the S_HR rows of 2^3S and 2^3P"))


@pytest.mark.parametrize("what", ["E_rad2", "replaces_A_T", "unchanged 2^3S"])
def test_s13_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s13_values.json":
            d = copy.deepcopy(d)
            if what == "E_rad2":
                d["values"]["2^3S"]["terms"]["E_rad2"]["value"] = "-72.0"  # S13 must not change E_rad2
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S12's stored value
            else:
                d["values"]["2^3S"] = "unchanged: rule S9 (made up)"  # the table needs both states replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "guards"])
def test_sq1_guard_catches_a_row_that_s13_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "sq1_value.json":
            d = copy.deepcopy(d)
            if what == "value":
                d["states"]["2^3S"]["value"] = 203.0512  # not the value rule S13 used
            else:
                d["all_guards_pass"] = False
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s14s_values():
    """From W5 run 53 the E_VP, E_SE and total of 2^3P are rule S14's (rule SP7's S_HR in place of SQ1's); S13's 2^3P
    rows stay on record under replaced_by_S14, and 2^3S's rows stay S13's. From W5 run 65 2^3P's E_SE and total are
    rule S15's and S14's stay on record under replaced_by_S15; its E_VP is still S14's."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14 = (T.load(f"s{k}_values.json") for k in (8, 9, 10, 11, 12, 13, 14))
    v, w = s14["values"]["2^3P"], s13["values"]["2^3P"]
    assert s14["values"]["2^3S"].startswith("unchanged: rule S13")
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend14 = {(p["row"], p["state"]): p for p in d["replaced_by_S15"]["pending"]}
    assert pend14[("E_SE", "2^3P")]["rule"] == "S14" and pend14[("E_SE", "2^3P")]["A"] == v["E_SE"]["A"]
    assert pend14[("E_SE", "2^3P")]["u_num_A"] == f"{Decimal(v['E_SE']['u_num_A']):.2e}"
    assert pend14[("total of the four", "2^3P")]["rule"] == "S14"
    assert pend14[("total of the four", "2^3P")]["A"] == v["total"]["A_T"]
    assert pend14[("total of the four", "2^3P")]["u_num_A"] == f"{Decimal(v['total']['u_num_A_T_joint']):.2e}"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == v["terms"]["E_VP"]["value"]
    assert vp["u"] == f"{Decimal(v['terms']['E_VP']['u_num']):.2e}"
    assert vp["first_compared_by"].startswith("this script (S14's value; S13's")
    # section 2's rule on this row by hand: U = u + half a unit of the printed -34.381
    assert Decimal(vp["U"]) == Decimal(v["terms"]["E_VP"]["u_num"]) + Decimal("0.0005")
    assert Decimal(vp["diff"]) == Decimal(vp["ours"]) - Decimal("-34.381")
    assert vp["verdict"] == T.verdict(Decimal(vp["diff"]), Decimal(vp["U"])) == "more than 3U apart (unconfirmed)"
    # 2^3S's rows are still S13's, and E_rad2 and E_rad3 of 2^3P are still rule S5's
    assert pend[("E_SE", "2^3S")]["rule"] == "S13" and pend[("E_SE", "2^3S")]["A"] == s13["values"]["2^3S"]["E_SE"]["A"]
    for t in ("E_rad2", "E_rad3"):
        r = [x for x in d["terms"] if x["row"] == t and x["state"] == "2^3P"][0]
        assert r["rule"] == "S5" and r["ours"] == v["terms"][t]["value"] == w["terms"][t]["value"]
    assert all(d["guards"][k] for k in ("S14 guards", "S14 replaced S_HR of 2^3P and left 2^3S unchanged",
                                         "S14 replaces S13's stored 2^3P values",
                                         "S14 changes only 2^3P's E_VP, E_SE and total"))
    # what S14 replaces stays on record: S13's 2^3P E_VP, E_SE and total
    rep = d["replaced_by_S14"]
    assert [(r["row"], r["state"], r["rule"], r["ours"]) for r in rep["rows"]] == [
        ("E_VP", "2^3P", "S13", w["terms"]["E_VP"]["value"])]
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S13", w["E_SE"]["A"]), ("total of the four", "S13", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S14's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("-0.25")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o13 = T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13)
    rows, _ = T.term_rows(fake, *T.overlay_s14(*o13, s14), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s14)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + abs(h2) * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))


def test_second_order_s_hr_of_2_3P_is_sp7s_row():
    """From W5 run 53 section 2's S_HR row of 2^3P is rule SP7's (the value and u rule S14 used); SQ1's 2^3P row stays
    on record under replaced_by_SP7. Section 2's rule redone by hand, with Table 3's stated (3) as u(reference)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    sp7, sq1, s14 = T.load("sp7_value.json"), T.load("sq1_value.json"), T.load("s14_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    r = rows[("2^3P", "S_HR")]
    assert r["rule"] == "SP7" and r["first_compared_by"].startswith("this script (SP7's row; SQ1's and SP5's rows")
    assert Decimal(r["ours"]) == Decimal(repr(sp7["value"])) and Decimal(r["u_exact"]) == Decimal(repr(sp7["u"]))
    assert s14["values"]["2^3P"]["S_HR"]["S14 (rule SP7)"] == {"value": sp7["value"], "u": sp7["u"]}
    assert r["printed"] == "190.798218" and r["u_ref"] == "3.0e-6"
    d_hand = Decimal(repr(sp7["value"])) - Decimal("190.798218")
    U_hand = Decimal(repr(sp7["u"])) + Decimal("0.000003")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) > 3 * U_hand and r["verdict"] == "more than 3U apart (unconfirmed)"  # 8.57 U
    rep = d["replaced_by_SP7"]
    assert len(rep) == 1 and rep[0]["rule"] == "SQ1" and rep[0]["verdict"] == "in between"
    assert Decimal(rep[0]["ours"]) == Decimal(repr(sq1["states"]["2^3P"]["value"])) and rep[0]["printed"] == r["printed"]
    # only that row changed: 2^3S's S_HR row is still SQ1's, the spin rows as before (from W5 run 77 the 3Po (Q_B) row
    # is PT10's: test_second_order_3po_1po_of_2_3P_are_pt10s_rows)
    assert rows[("2^3S", "S_HR")]["rule"] == "SQ1" and rows[("2^3P", "3Po (Q_B)")]["rule"] == "PT10"
    assert all(d["guards"][k] for k in ("SP7 checks and value", "SP7's S_HR row in the table is the value and u S14 used",
                                         "SP7 changes only 2^3P's S_HR row"))
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    # (until W5 run 92 the summary said "no reading found earlier" here, wrong from W5 run 58: it now names SP10's and
    # SP11's reading, NOTES 67d and 68e)
    assert ("S_HR 2^3P: more than 3U apart (unconfirmed); SP10 and SP11 (NOTES 67d, 68e): its basis steps do not "
            "fall over Omega = 10 to 14, so SP7's u, from one basis step, is not shown to be safe; how this row's u is "
            "set is the owner's decision (NOTES 72h item 2)") in text
    assert "no reading found earlier" not in text  # every row that does not agree now has a reading


@pytest.mark.parametrize("what", ["E_rad2", "replaces_A_T", "2^3S changed", "2^3P unchanged"])
def test_s14_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s14_values.json":
            d = copy.deepcopy(d)
            if what == "E_rad2":
                d["values"]["2^3P"]["terms"]["E_rad2"]["value"] = "-69.0"  # S14 must not change E_rad2
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S13's stored value
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S14 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S13 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "check"])
def test_sp7_guard_catches_a_row_that_s14_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "sp7_value.json":
            d = copy.deepcopy(d)
            if what == "value":
                d["value"] = 190.7986  # not the value rule S14 used
            else:
                d["checks"]["9_same_as_sp6"] = False
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s15s_values():
    """From W5 run 65 the E_SE and total of 2^3P were rule S15's (rule PS3's 3Fo (Q_D) row in S_spin, counted twice);
    S14's 2^3P E_SE and total stay on record under replaced_by_S15; 2^3P's E_VP stays S14's and 2^3S's rows S13's.
    From W5 run 66 S15's 2^3P E_SE and total are on record under replaced_by_S16 (test_2_3P_rows_take_rule_s16s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15 = (T.load(f"s{k}_values.json") for k in range(8, 16))
    v, w = s15["values"]["2^3P"], s14["values"]["2^3P"]
    assert s15["values"]["2^3S"].startswith("unchanged: rule S13")
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend15 = {(p["row"], p["state"]): p for p in d["replaced_by_S16"]["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend15[(row, "2^3P")]["rule"] == "S15" and pend15[(row, "2^3P")]["A"] == v[sec][key]
        assert pend15[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        # S15's change is its change of S_spin (coefficient 1), by hand
        ds = Decimal(repr(v["S_spin"]["change"]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("1e-12")
    assert pend[("E_SE", "2^3S")]["rule"] == "S13"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S15 guards", "S15 changed 2^3P and left 2^3S unchanged",
                                         "S15 replaces S14's stored 2^3P E_SE and total and keeps its E_VP",
                                         "S15 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S15"]
    assert rep["rows"] == []  # E_VP is not replaced; without --h2 E_SE and the total are pending
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S14", w["E_SE"]["A"]), ("total of the four", "S14", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S15's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.75")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    rows, _ = T.term_rows(fake, *T.overlay_s15(*o14, s15), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s15)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + h2 * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + h2 * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


def test_second_order_3fo_of_2_3P_is_ps3s_row():
    """From W5 run 65 section 2's 3Fo (Q_D) row of 2^3P was rule PS3's (the value and u rule S15 put in S_spin);
    PS2's row stays on record under replaced_by_PS3. Section 2's rule redone by hand (half a unit of -0.000495). From
    W5 run 66 PS3's row is on record under replaced_by_PS5 (test_second_order_3fo_of_2_3P_is_ps5s_row)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    ps3, ps2, s15 = T.load("ps3_value.json"), T.load("ps2_value.json"), T.load("s15_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    assert len(d["replaced_by_PS5"]) == 1
    r = d["replaced_by_PS5"][0]
    assert (r["state"], r["row"]) == ("2^3P", "3Fo (Q_D)")
    assert r["rule"] == "PS3" and r["first_compared_by"] == "this script (PS3's row; PS2's row: compare_ps2.py)"
    assert Decimal(r["ours"]) == Decimal(repr(ps3["value"])) and Decimal(r["u_exact"]) == Decimal(repr(ps3["u"]))
    parts = {p["row"]: p for p in s15["values"]["2^3P"]["S_spin"]["S15 (rule PS3's 3Fo row)"]["parts"]}
    assert parts["3Fo (Q_D)"] == {"row": "3Fo (Q_D)", "rule": "PS3", "factor": 2, "value": ps3["value"], "u": ps3["u"]}
    assert r["printed"] == "-0.000495" and r["u_ref"] == "5.0e-7" and "M3_twice_printed" not in r
    d_hand = Decimal(repr(ps3["value"])) - Decimal("-0.000495")
    U_hand = Decimal(repr(ps3["u"])) + Decimal("0.0000005")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) <= U_hand and r["verdict"] == "agree" and r["ratio"] == "0.58"
    rep = d["replaced_by_PS3"]
    assert len(rep) == 1 and rep[0]["rule"] == "PS2" and rep[0]["verdict"] == "agree" and rep[0]["ratio"] == "0.48"
    assert Decimal(rep[0]["ours"]) == Decimal(repr(ps2["rows"]["3Fo"]["value"])) and rep[0]["printed"] == r["printed"]
    assert rep[0]["first_compared_by"] == "compare_ps2.py"
    # only that row changed: the other two Q_D rows are PS2's, the S_HR row SP7's
    # (from W5 run 80 the 3Po (Q_D) row is PQ1's: test_second_order_3po_qd_of_2_3P_is_pq1s_row)
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    assert rows[("2^3P", "S_HR")]["rule"] == "SP7"
    assert all(d["guards"][k] for k in ("PS3 checks and value",
                                         "PS3's 3Fo (Q_D) row in the table is the value and u S15 used",
                                         "PS3 changes only 2^3P's 3Fo (Q_D) row"))
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "2^3S changed", "2^3P unchanged"])
def test_s15_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s15_values.json":
            d = copy.deepcopy(d)
            if what == "E_VP":
                d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S15 must keep S14's E_VP
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S14's stored value
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S15 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S14 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "check", "has_value"])
def test_ps3_guard_catches_a_row_that_s15_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "ps3_value.json":
            d = copy.deepcopy(d)
            if what == "value":
                d["value"] = -0.00045  # not the value rule S15 used
            elif what == "check":
                d["checks"]["7_power_law"] = False
            else:
                d["has_value"] = False
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s16s_values():
    """From W5 run 66 the E_SE and total of 2^3P were rule S16's (rule PS5's 3Fo (Q_D) row in S_spin in place of PS3's,
    counted twice); S15's 2^3P E_SE and total stay on record under replaced_by_S16; 2^3P's E_VP stays S14's and
    2^3S's rows S13's. From W5 run 67 S16's 2^3P E_SE and total are on record under replaced_by_S17
    (test_2_3P_rows_take_rule_s17s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16 = (T.load(f"s{k}_values.json") for k in range(8, 17))
    v, w = s16["values"]["2^3P"], s15["values"]["2^3P"]
    assert s16["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S15"
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend16 = {(p["row"], p["state"]): p for p in d["replaced_by_S17"]["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend16[(row, "2^3P")]["rule"] == "S16" and pend16[(row, "2^3P")]["A"] == v[sec][key]
        assert pend16[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        # S16's change is its change of S_spin (coefficient 1), by hand: twice PS5's row minus PS3's
        ds = Decimal(repr(v["S_spin"]["change"]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("1e-12")
    ps5, ps3 = T.load("ps5_value.json"), T.load("ps3_value.json")
    assert abs(v["S_spin"]["change"] - 2 * (ps5["value"] - ps3["value"])) < 1e-15
    assert abs(v["S_spin"]["change_u"] - 2 * (ps5["u"] - ps3["u"])) < 1e-15
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == s14["values"]["2^3P"]["terms"]["E_VP"]["value"]
    assert vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S16 guards", "S16 changed 2^3P and left 2^3S unchanged",
                                         "S16 replaces S15's stored 2^3P E_SE and total and keeps its E_VP",
                                         "S16 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S16"]
    assert rep["rows"] == []  # E_VP is not replaced; without --h2 E_SE and the total are pending
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S15", w["E_SE"]["A"]), ("total of the four", "S15", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S16's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("-0.6")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    rows, _ = T.term_rows(fake, *T.overlay_s16(*T.overlay_s15(*o14, s15), s16), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s16)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + abs(h2) * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


def test_second_order_3fo_of_2_3P_is_ps5s_row():
    """From W5 run 66 section 2's 3Fo (Q_D) row of 2^3P was rule PS5's (the value and u rule S16 put in S_spin); PS3's
    row stays on record under replaced_by_PS5. Section 2's rule redone by hand (half a unit of -0.000495). From W5
    run 67 PS5's row is on record under replaced_by_PS6 (test_second_order_3fo_of_2_3P_is_ps6s_row)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    ps5, ps3, s16 = T.load("ps5_value.json"), T.load("ps3_value.json"), T.load("s16_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    assert len(d["replaced_by_PS6"]) == 1
    r = d["replaced_by_PS6"][0]
    assert (r["state"], r["row"]) == ("2^3P", "3Fo (Q_D)")
    assert r["rule"] == "PS5"
    assert r["first_compared_by"] == "this script (PS5's row; PS3's row: this script; PS2's row: compare_ps2.py)"
    assert Decimal(r["ours"]) == Decimal(repr(ps5["value"])) and Decimal(r["u_exact"]) == Decimal(repr(ps5["u"]))
    parts = {p["row"]: p for p in s16["values"]["2^3P"]["S_spin"]["S16 (rule PS5's 3Fo row)"]["parts"]}
    assert parts["3Fo (Q_D)"] == {"row": "3Fo (Q_D)", "rule": "PS5", "factor": 2, "value": ps5["value"], "u": ps5["u"]}
    assert r["printed"] == "-0.000495" and r["u_ref"] == "5.0e-7" and "M3_twice_printed" not in r
    d_hand = Decimal(repr(ps5["value"])) - Decimal("-0.000495")
    U_hand = Decimal(repr(ps5["u"])) + Decimal("0.0000005")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) <= U_hand and r["verdict"] == "agree" and r["ratio"] == "0.69"
    rep = d["replaced_by_PS5"]
    assert len(rep) == 1 and rep[0]["rule"] == "PS3" and rep[0]["verdict"] == "agree" and rep[0]["ratio"] == "0.58"
    assert Decimal(rep[0]["ours"]) == Decimal(repr(ps3["value"])) and rep[0]["printed"] == r["printed"]
    # only that row changed: the other two Q_D rows are PS2's, the S_HR row SP7's, the Q_B and Q_C rows PT1's and PS1's
    # (from W5 run 80 the 3Po (Q_D) row is PQ1's: test_second_order_3po_qd_of_2_3P_is_pq1s_row)
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    assert rows[("2^3P", "S_HR")]["rule"] == "SP7"
    # from W5 run 77 the 3Po (Q_B) and 1Po (Q_C) rows are PT10's (test_second_order_3po_1po_of_2_3P_are_pt10s_rows)
    assert rows[("2^3P", "3Po (Q_B)")]["rule"] == rows[("2^3P", "1Po (Q_C)")]["rule"] == "PT10"
    # the 1Do (Q_C) row is PS1's; from W5 run 73 the 3Do (Q_B) row is PS7's (test_second_order_3do_qb_of_2_3P_is_ps7s_row);
    # from W5 run 89 both D^o rows are PD1's (test_second_order_do_rows_of_2_3P_are_pd1s_rows)
    assert rows[("2^3P", "1Do (Q_C)")]["rule"] == "PD1" and rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1"
    assert all(d["guards"][k] for k in ("PS5 checks and value",
                                         "PS5's 3Fo (Q_D) row in the table is the value and u S16 used",
                                         "PS5 changes only 2^3P's 3Fo (Q_D) row"))
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged"])
def test_s16_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s16_values.json":
            d = copy.deepcopy(d)
            if what == "E_VP":
                d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S16 must keep S15's (S14's) E_VP
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S15's stored value
            elif what == "replaces_rule":
                d["values"]["2^3P"]["replaces_rule"] = "S14"  # S16 replaces S15's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S16 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S15 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "has_value"])
def test_ps5_guard_catches_a_row_that_s16_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "ps5_value.json":
            d = copy.deepcopy(d)
            if what == "value":
                d["value"] = -0.000449650323  # PS4's row, not the value rule S16 used
            elif what == "u":
                d["u"] = 7.0e-5
            elif what == "check":
                d["checks"]["5_inputs"] = False
            else:
                d["has_value"] = False
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s17s_values():
    """From W5 run 67 the E_SE and total of 2^3P were rule S17's (rule PS6's 3Fo (Q_D) row in S_spin in place of PS5's,
    counted twice); S16's 2^3P E_SE and total stay on record under replaced_by_S17; 2^3P's E_VP stays S14's and
    2^3S's rows S13's. From W5 run 73 S17's 2^3P E_SE and total are on record under replaced_by_S18
    (test_2_3P_rows_take_rule_s18s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17 = (T.load(f"s{k}_values.json") for k in range(8, 18))
    v, w = s17["values"]["2^3P"], s16["values"]["2^3P"]
    assert s17["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S16"
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend17 = {(p["row"], p["state"]): p for p in d["replaced_by_S18"]["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend17[(row, "2^3P")]["rule"] == "S17" and pend17[(row, "2^3P")]["A"] == v[sec][key]
        assert pend17[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        # S17's change is its change of S_spin (coefficient 1), by hand: twice PS6's row minus PS5's
        ds = Decimal(repr(v["S_spin"]["change"]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("1e-12")
    ps6, ps5 = T.load("ps6_value.json"), T.load("ps5_value.json")
    assert abs(v["S_spin"]["change"] - 2 * (ps6["value"] - ps5["value"])) < 1e-15
    assert abs(v["S_spin"]["change_u"] - 2 * (ps6["u"] - ps5["u"])) < 1e-15
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == s14["values"]["2^3P"]["terms"]["E_VP"]["value"]
    assert vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S17 guards", "S17 changed 2^3P and left 2^3S unchanged",
                                         "S17 replaces S16's stored 2^3P E_SE and total and keeps its E_VP",
                                         "S17 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S17"]
    assert rep["rows"] == []  # E_VP is not replaced; without --h2 E_SE and the total are pending
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S16", w["E_SE"]["A"]), ("total of the four", "S16", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S17's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("-0.6")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    rows, _ = T.term_rows(fake, *T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s17)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + abs(h2) * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


def test_second_order_3fo_of_2_3P_is_ps6s_row():
    """From W5 run 67 section 2's 3Fo (Q_D) row of 2^3P is rule PS6's (the value and u rule S17 put in S_spin); PS5's
    row stays on record under replaced_by_PS6. Section 2's rule redone by hand (half a unit of -0.000495). From W5
    run 83 PS6's row is on record under replaced_by_PQ2 (test_second_order_3fo_of_2_3P_is_pq2s_row)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    ps6, ps5, s17 = T.load("ps6_value.json"), T.load("ps5_value.json"), T.load("s17_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    assert len(d["replaced_by_PQ2"]) == 1
    r = d["replaced_by_PQ2"][0]
    assert (r["state"], r["row"]) == ("2^3P", "3Fo (Q_D)")
    assert r["rule"] == "PS6"
    assert r["first_compared_by"] == ("this script (PS6's row; PS5's and PS3's rows: this script; PS2's row: "
                                      "compare_ps2.py)")
    assert Decimal(r["ours"]) == Decimal(repr(ps6["value"])) and Decimal(r["u_exact"]) == Decimal(repr(ps6["u"]))
    parts = {p["row"]: p for p in s17["values"]["2^3P"]["S_spin"]["S17 (rule PS6's 3Fo row)"]["parts"]}
    assert parts["3Fo (Q_D)"] == {"row": "3Fo (Q_D)", "rule": "PS6", "factor": 2, "value": ps6["value"], "u": ps6["u"]}
    assert r["printed"] == "-0.000495" and r["u_ref"] == "5.0e-7" and "M3_twice_printed" not in r
    d_hand = Decimal(repr(ps6["value"])) - Decimal("-0.000495")
    U_hand = Decimal(repr(ps6["u"])) + Decimal("0.0000005")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) <= U_hand and r["verdict"] == "agree" and r["ratio"] == "0.72"
    rep = d["replaced_by_PS6"]
    assert len(rep) == 1 and rep[0]["rule"] == "PS5" and rep[0]["verdict"] == "agree" and rep[0]["ratio"] == "0.69"
    assert Decimal(rep[0]["ours"]) == Decimal(repr(ps5["value"])) and rep[0]["printed"] == r["printed"]
    # only that row changed: the other two Q_D rows are PS2's, the S_HR row SP7's, the Q_B and Q_C rows PT1's and PS1's
    # (from W5 run 80 the 3Po (Q_D) row is PQ1's: test_second_order_3po_qd_of_2_3P_is_pq1s_row)
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    assert rows[("2^3P", "S_HR")]["rule"] == "SP7"
    # from W5 run 77 the 3Po (Q_B) and 1Po (Q_C) rows are PT10's (test_second_order_3po_1po_of_2_3P_are_pt10s_rows)
    assert rows[("2^3P", "3Po (Q_B)")]["rule"] == rows[("2^3P", "1Po (Q_C)")]["rule"] == "PT10"
    # the 1Do (Q_C) row is PS1's; from W5 run 73 the 3Do (Q_B) row is PS7's (test_second_order_3do_qb_of_2_3P_is_ps7s_row);
    # from W5 run 89 both D^o rows are PD1's (test_second_order_do_rows_of_2_3P_are_pd1s_rows)
    assert rows[("2^3P", "1Do (Q_C)")]["rule"] == "PD1" and rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1"
    assert all(d["guards"][k] for k in ("PS6 checks and value",
                                         "PS6's 3Fo (Q_D) row in the table is the value and u S17 used",
                                         "PS6 changes only 2^3P's 3Fo (Q_D) row"))
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged"])
def test_s17_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s17_values.json":
            d = copy.deepcopy(d)
            if what == "E_VP":
                d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S17 must keep S16's (S14's) E_VP
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S16's stored value
            elif what == "replaces_rule":
                d["values"]["2^3P"]["replaces_rule"] = "S15"  # S17 replaces S16's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S17 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S16 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "has_value"])
def test_ps6_guard_catches_a_row_that_s17_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "ps6_value.json":
            d = copy.deepcopy(d)
            if what == "value":
                d["value"] = -0.000453612949  # PS5's row, not the value rule S17 used
            elif what == "u":
                d["u"] = 6.0e-5
            elif what == "check":
                d["checks"]["5_inputs"] = False
            else:
                d["has_value"] = False
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s18s_values():
    """From W5 run 73 the E_SE and total of 2^3P are rule S18's (rule PS7's 3Do (Q_B) row in S_spin in place of PS1's,
    counted once; PS6's 3Fo row kept); S17's 2^3P E_SE and total stay on record under replaced_by_S18; 2^3P's E_VP
    stays S14's and 2^3S's rows S13's. From W5 run 77 S18's 2^3P E_SE and total are on record under replaced_by_S19
    (test_2_3P_rows_take_rule_s19s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17, s18 = (T.load(f"s{k}_values.json") for k in range(8, 19))
    v, w = s18["values"]["2^3P"], s17["values"]["2^3P"]
    assert s18["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S17"
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend18 = {(p["row"], p["state"]): p for p in d["replaced_by_S19"]["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend18[(row, "2^3P")]["rule"] == "S18" and pend18[(row, "2^3P")]["A"] == v[sec][key]
        assert pend18[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        # S18's change is its change of S_spin (coefficient 1), by hand: PS7's row minus PS1's, once
        ds = Decimal(repr(v["S_spin"]["change"]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("1e-12")
    ps7, ps1 = T.load("ps7_value.json"), T.load("ps1_value.json")
    assert abs(v["S_spin"]["change"] - (ps7["value"] - ps1["rows"]["3Do"]["value"])) < 1e-15
    assert abs(v["S_spin"]["change_u"] - (ps7["u"] - ps1["rows"]["3Do"]["u"])) < 1e-15
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == s14["values"]["2^3P"]["terms"]["E_VP"]["value"]
    assert vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S18 guards", "S18 changed 2^3P and left 2^3S unchanged",
                                         "S18 replaces S17's stored 2^3P E_SE and total and keeps its E_VP",
                                         "S18 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S18"]
    assert rep["rows"] == []  # E_VP is not replaced; without --h2 E_SE and the total are pending
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S17", w["E_SE"]["A"]), ("total of the four", "S17", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S18's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("-0.6")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    o17 = T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17)
    rows, _ = T.term_rows(fake, *T.overlay_s18(*o17, s18), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s18)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + abs(h2) * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


def test_second_order_3do_qb_of_2_3P_is_ps7s_row():
    """From W5 run 73 section 2's 3Do (Q_B) row of 2^3P is rule PS7's (the value and u rule S18 put in S_spin, counted
    once); PS1's row stays on record under replaced_by_PS7. Section 2's rule redone by hand (half a unit of -0.000555),
    and M3's comparison with twice the printed value (u(reference) doubled), as for PS1's row. From W5 run 89 PS7's
    row is on record under replaced_by_PD1 (test_second_order_do_rows_of_2_3P_are_pd1s_rows)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    ps7, ps1, s18 = T.load("ps7_value.json"), T.load("ps1_value.json"), T.load("s18_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    hit = [x for x in d["replaced_by_PD1"] if (x["state"], x["row"]) == ("2^3P", "3Do (Q_B)")]
    assert len(hit) == 1
    r = hit[0]
    assert r["rule"] == "PS7" and r["first_compared_by"] == "this script (PS7's row; PS1's row: compare_ps1.py)"
    assert Decimal(r["ours"]) == Decimal(repr(ps7["value"])) and Decimal(r["u_exact"]) == Decimal(repr(ps7["u"]))
    parts = {p["row"]: p for p in s18["values"]["2^3P"]["S_spin"]["S18 (rule PS7's 3Do row)"]["parts"]}
    assert parts["3Do (Q_B)"] == {"row": "3Do (Q_B)", "rule": "PS7", "factor": 1, "value": ps7["value"], "u": ps7["u"]}
    assert r["printed"] == "-0.000555" and r["u_ref"] == "5.0e-7"
    d_hand = Decimal(repr(ps7["value"])) - Decimal("-0.000555")
    U_hand = Decimal(repr(ps7["u"])) + Decimal("0.0000005")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) > 3 * U_hand and r["verdict"] == "more than 3U apart (unconfirmed)" and r["ratio"] == "8.75"
    m = r["M3_twice_printed"]
    d2 = Decimal(repr(ps7["value"])) - Decimal("-0.001110")
    U2 = Decimal(repr(ps7["u"])) + Decimal("0.000001")
    assert m["printed_x2"] == "-0.001110" and Decimal(m["diff"]) == d2 and Decimal(m["U"]) == U2
    assert abs(d2) <= U2 and m["verdict"] == "agree"
    assert abs(d2) / U2 > Decimal("0.87")  # 0.88 U: agree, nearer the edge than PS1's 0.78 U
    rep = d["replaced_by_PS7"]
    assert len(rep) == 1 and rep[0]["rule"] == "PS1" and rep[0]["first_compared_by"] == "compare_ps1.py"
    assert (rep[0]["state"], rep[0]["row"]) == ("2^3P", "3Do (Q_B)")
    assert Decimal(rep[0]["ours"]) == Decimal(repr(ps1["rows"]["3Do"]["value"])) and rep[0]["printed"] == r["printed"]
    assert rep[0]["verdict"] == "more than 3U apart (unconfirmed)" and rep[0]["ratio"] == "4.86"
    assert rep[0]["M3_twice_printed"]["verdict"] == "agree"
    # only that row changed: the 1Do (Q_C) row is PS1's, the Q_D rows PS2's and PS6's, the S_HR row SP7's (from W5
    # run 89 both D^o rows are PD1's: test_second_order_do_rows_of_2_3P_are_pd1s_rows)
    assert rows[("2^3P", "1Do (Q_C)")]["rule"] == rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1"
    # (from W5 run 80 the 3Po (Q_D) row is PQ1's: test_second_order_3po_qd_of_2_3P_is_pq1s_row)
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    # (from W5 run 83 the 3Fo (Q_D) row was PQ2's: test_second_order_3fo_of_2_3P_is_pq2s_row; from W5 run 92 it is
    # PQ3's: test_second_order_3fo_of_2_3P_is_pq3s_row)
    assert rows[("2^3P", "3Fo (Q_D)")]["rule"] == "PQ3" and rows[("2^3P", "S_HR")]["rule"] == "SP7"
    # from W5 run 77 the 3Po (Q_B) and 1Po (Q_C) rows are PT10's (test_second_order_3po_1po_of_2_3P_are_pt10s_rows)
    assert rows[("2^3P", "3Po (Q_B)")]["rule"] == rows[("2^3P", "1Po (Q_C)")]["rule"] == "PT10"
    assert all(d["guards"][k] for k in ("PS7 checks and value",
                                         "PS7's 3Do (Q_B) row in the table is the value and u S18 used",
                                         "S18's other six spin parts are S17's",
                                         "PS7 changes only 2^3P's 3Do (Q_B) row"))
    # the plain verdict of the row stays 'more than 3U apart', so the counts do not change
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    assert "3Do (Q_B) 2^3P: more than 3U apart (unconfirmed); M3: against twice the printed value, agree" in text


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged"])
def test_s18_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s18_values.json":
            d = copy.deepcopy(d)
            if what == "E_VP":
                d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S18 must keep S17's (S14's) E_VP
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S17's stored value
            elif what == "replaces_rule":
                d["values"]["2^3P"]["replaces_rule"] = "S16"  # S18 replaces S17's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S18 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S17 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "has_value", "another part of S18"])
def test_ps7_guard_catches_a_row_that_s18_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "ps7_value.json" and what != "another part of S18":
            d = copy.deepcopy(d)
            if what == "value":
                d["value"] = -0.0010331714265705255  # PS1's row, not the value rule S18 used
            elif what == "u":
                d["u"] = 9.8e-5
            elif what == "check":
                d["checks"]["5_reproduces_ps1"] = False
            else:
                d["has_value"] = False
        if name == "s18_values.json" and what == "another part of S18":
            d = copy.deepcopy(d)
            parts = d["values"]["2^3P"]["S_spin"]["S18 (rule PS7's 3Do row)"]["parts"]
            fo = [p for p in parts if p["row"] == "3Fo (Q_D)"][0]
            fo["value"] = -0.000453612949  # PS5's 3Fo row, not the one S17 (and so S18) used
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s19s_values():
    """From W5 run 77 the E_SE and total of 2^3P are rule S19's (rule PT10's 3Po (Q_B) and 1Po (Q_C) rows in S_spin in
    place of PT1's, each counted once; PS7's 3Do and PS6's 3Fo rows kept); S18's 2^3P E_SE and total stay on record
    under replaced_by_S19; 2^3P's E_VP stays S14's and 2^3S's rows S13's. From W5 run 80 S19's 2^3P E_SE and total
    are on record under replaced_by_S20 (test_2_3P_rows_take_rule_s20s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17, s18, s19 = (T.load(f"s{k}_values.json") for k in range(8, 20))
    v, w = s19["values"]["2^3P"], s18["values"]["2^3P"]
    assert s19["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S18"
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend19 = {(p["row"], p["state"]): p for p in d["replaced_by_S20"]["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend19[(row, "2^3P")]["rule"] == "S19" and pend19[(row, "2^3P")]["A"] == v[sec][key]
        assert pend19[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        # S19's change is its change of S_spin (coefficient 1), by hand: PT10's two rows minus PT1's, once each
        ds = Decimal(repr(v["S_spin"]["change"]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("1e-12")
    pt10, pt1 = T.load("pt10_value.json"), T.load("pt1_value.json")
    keys = ("3Po", "1Po")
    assert abs(v["S_spin"]["change"] - sum(pt10["rows"][k]["value"] - pt1["rows"][k]["value"] for k in keys)) < 1e-15
    assert abs(v["S_spin"]["change_u"] - sum(pt10["rows"][k]["u"] - pt1["rows"][k]["u"] for k in keys)) < 1e-15
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == s14["values"]["2^3P"]["terms"]["E_VP"]["value"]
    assert vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S19 guards", "S19 changed 2^3P and left 2^3S unchanged",
                                         "S19 replaces S18's stored 2^3P E_SE and total and keeps its E_VP",
                                         "S19 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S19"]
    assert rep["rows"] == []  # E_VP is not replaced; without --h2 E_SE and the total are pending
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S18", w["E_SE"]["A"]), ("total of the four", "S18", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S19's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.7")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    o18 = T.overlay_s18(*T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17), s18)
    rows, _ = T.term_rows(fake, *T.overlay_s19(*o18, s19), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s19)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + abs(h2) * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


def test_second_order_3po_1po_of_2_3P_are_pt10s_rows():
    """From W5 run 77 section 2's 3Po (Q_B) and 1Po (Q_C) rows of 2^3P are rule PT10's (the values and u rule S19 put
    in S_spin, each counted once); PT1's rows stay on record under replaced_by_PT10. Section 2's rule redone by hand
    (half a unit of -0.008025 and of -0.028515), and M3's comparison with twice the printed value (u(reference)
    doubled), as for PT1's rows."""
    d = json.loads((W5 / "table_w5.json").read_text())
    pt10, pt1, s19 = T.load("pt10_value.json"), T.load("pt1_value.json"), T.load("s19_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    parts = {p["row"]: p for p in s19["values"]["2^3P"]["S_spin"]["S19 (rule PT10's 3Po and 1Po rows)"]["parts"]}
    rep = {r["row"]: r for r in d["replaced_by_PT10"]}
    assert len(d["replaced_by_PT10"]) == 2 and sorted(rep) == ["1Po (Q_C)", "3Po (Q_B)"]
    for label, key, printed in (("3Po (Q_B)", "3Po", "-0.008025"), ("1Po (Q_C)", "1Po", "-0.028515")):
        r = rows[("2^3P", label)]
        assert r["rule"] == "PT10" and r["first_compared_by"] == "this script (PT10's row; PT1's row: compare_pt1.py)"
        x = pt10["rows"][key]
        assert Decimal(r["ours"]) == Decimal(repr(x["value"])) and Decimal(r["u_exact"]) == Decimal(repr(x["u"]))
        assert parts[label] == {"row": label, "rule": "PT10", "factor": 1, "value": x["value"], "u": x["u"]}
        assert r["printed"] == printed and r["u_ref"] == "5.0e-7"
        d_hand = Decimal(repr(x["value"])) - Decimal(printed)
        U_hand = Decimal(repr(x["u"])) + Decimal("0.0000005")
        assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
        assert abs(d_hand) > 3 * U_hand and r["verdict"] == "more than 3U apart (unconfirmed)"
        m = r["M3_twice_printed"]
        d2 = Decimal(repr(x["value"])) - 2 * Decimal(printed)
        U2 = Decimal(repr(x["u"])) + Decimal("0.000001")
        assert m["printed_x2"] == str(2 * Decimal(printed)) and Decimal(m["diff"]) == d2 and Decimal(m["U"]) == U2
        assert abs(d2) <= U2 and m["verdict"] == "agree"
        old = rep[label]
        assert old["state"] == "2^3P" and old["rule"] == "PT1" and old["first_compared_by"] == "compare_pt1.py"
        assert Decimal(old["ours"]) == Decimal(repr(pt1["rows"][key]["value"])) and old["printed"] == printed
        assert old["verdict"] == "more than 3U apart (unconfirmed)" and old["M3_twice_printed"]["verdict"] == "agree"
    # against twice the printed value: 3Po 0.90 U (PT1's 0.68 U), nearer the edge; 1Po 0.26 U (PT1's 0.28 U)
    m3 = rows[("2^3P", "3Po (Q_B)")]["M3_twice_printed"]
    assert Decimal("0.89") < abs(Decimal(m3["diff"])) / Decimal(m3["U"]) < Decimal("0.91")
    m1 = rows[("2^3P", "1Po (Q_C)")]["M3_twice_printed"]
    assert Decimal("0.25") < abs(Decimal(m1["diff"])) / Decimal(m1["U"]) < Decimal("0.27")
    # only those rows changed: the 3Do (Q_B) row is PS7's, the 1Do (Q_C) row PS1's, the Q_D rows PS2's and PS6's,
    # the S_HR row SP7's (from W5 run 89 both D^o rows are PD1's: test_second_order_do_rows_of_2_3P_are_pd1s_rows)
    assert rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1" and rows[("2^3P", "1Do (Q_C)")]["rule"] == "PD1"
    # (from W5 run 80 the 3Po (Q_D) row is PQ1's: test_second_order_3po_qd_of_2_3P_is_pq1s_row)
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    # (from W5 run 83 the 3Fo (Q_D) row was PQ2's: test_second_order_3fo_of_2_3P_is_pq2s_row; from W5 run 92 it is
    # PQ3's: test_second_order_3fo_of_2_3P_is_pq3s_row)
    assert rows[("2^3P", "3Fo (Q_D)")]["rule"] == "PQ3" and rows[("2^3P", "S_HR")]["rule"] == "SP7"
    assert all(d["guards"][k] for k in ("PT10 checks and values",
                                         "PT10's two rows in the table are the values and u S19 used",
                                         "S19's other five spin parts are S18's",
                                         "PT10 changes only 2^3P's 3Po (Q_B) and 1Po (Q_C) rows"))
    # the plain verdicts of both rows stay 'more than 3U apart', so the counts do not change
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    for label in ("3Po (Q_B)", "1Po (Q_C)"):
        assert f"{label} 2^3P: more than 3U apart (unconfirmed); M3: against twice the printed value, agree" in text


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged"])
def test_s19_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s19_values.json":
            d = copy.deepcopy(d)
            if what == "E_VP":
                d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S19 must keep S18's (S14's) E_VP
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S18's stored value
            elif what == "replaces_rule":
                d["values"]["2^3P"]["replaces_rule"] = "S17"  # S19 replaces S18's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S19 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S18 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "check9", "another part of S19"])
def test_pt10_guard_catches_a_row_that_s19_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "pt10_value.json" and what != "another part of S19":
            d = copy.deepcopy(d)
            if what == "value":
                d["rows"]["3Po"]["value"] = -0.015961474492800547  # PT1's row, not the value rule S19 used
            elif what == "u":
                d["rows"]["1Po"]["u"] = 1.7475122254112518e-07  # PT1's u
            elif what == "check":
                d["checks"]["(5) check D"][0] = False
            else:
                d["rows"]["3Po"]["check9"] = False
        if name == "s19_values.json" and what == "another part of S19":
            d = copy.deepcopy(d)
            parts = d["values"]["2^3P"]["S_spin"]["S19 (rule PT10's 3Po and 1Po rows)"]["parts"]
            do = [p for p in parts if p["row"] == "3Do (Q_B)"][0]
            do["value"] = -0.0010331714265705255  # PS1's 3Do row, not the one S18 (and so S19) used
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s20s_values():
    """From W5 run 80 the E_SE and total of 2^3P are rule S20's (rule PQ1's 3Po (Q_D) row in S_spin in place of PS2's,
    still counted twice; PT10's, PS7's and PS6's rows kept); S19's 2^3P E_SE and total stay on record under
    replaced_by_S20; 2^3P's E_VP stays S14's and 2^3S's rows S13's. From W5 run 83 S20's 2^3P E_SE and total are on
    record under replaced_by_S21 (test_2_3P_rows_take_rule_s21s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17, s18, s19, s20 = (T.load(f"s{k}_values.json") for k in range(8, 21))
    v, w = s20["values"]["2^3P"], s19["values"]["2^3P"]
    assert s20["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S19"
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend20 = {(p["row"], p["state"]): p for p in d["replaced_by_S21"]["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend20[(row, "2^3P")]["rule"] == "S20" and pend20[(row, "2^3P")]["A"] == v[sec][key]
        assert pend20[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        # S20's change is its change of S_spin (coefficient 1), by hand: PQ1's row minus PS2's, twice
        ds = Decimal(repr(v["S_spin"]["change"]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("1e-12")
    pq1, ps2 = T.load("pq1_value.json"), T.load("ps2_value.json")
    assert abs(v["S_spin"]["change"] - 2 * (pq1["result"]["value"] - ps2["rows"]["3Po"]["value"])) < 1e-15
    assert abs(v["S_spin"]["change_u"] - 2 * (pq1["result"]["u"] - ps2["rows"]["3Po"]["u"])) < 1e-15
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == s14["values"]["2^3P"]["terms"]["E_VP"]["value"]
    assert vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S20 guards", "S20 changed 2^3P and left 2^3S unchanged",
                                         "S20 replaces S19's stored 2^3P E_SE and total and keeps its E_VP",
                                         "S20 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S20"]
    assert rep["rows"] == []  # E_VP is not replaced; without --h2 E_SE and the total are pending
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S19", w["E_SE"]["A"]), ("total of the four", "S19", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S20's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.7")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    o18 = T.overlay_s18(*T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17), s18)
    rows, _ = T.term_rows(fake, *T.overlay_s20(*T.overlay_s19(*o18, s19), s20), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s20)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + abs(h2) * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


def test_second_order_3po_qd_of_2_3P_is_pq1s_row():
    """From W5 run 80 section 2's 3Po (Q_D) row of 2^3P is rule PQ1's (the value and u rule S20 put in S_spin,
    counted twice); PS2's row stays on record under replaced_by_PQ1. Section 2's rule redone by hand (half a unit of
    the printed -0.002429); no M3 comparison, as for every Q_D row."""
    d = json.loads((W5 / "table_w5.json").read_text())
    pq1, ps2, s20 = T.load("pq1_value.json"), T.load("ps2_value.json"), T.load("s20_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    parts = {p["row"]: p for p in s20["values"]["2^3P"]["S_spin"]["S20 (rule PQ1's 3Po (Q_D) row)"]["parts"]}
    r = rows[("2^3P", "3Po (Q_D)")]
    x = pq1["result"]
    assert r["rule"] == "PQ1" and r["first_compared_by"] == "this script (PQ1's row; PS2's row: compare_ps2.py)"
    assert Decimal(r["ours"]) == Decimal(repr(x["value"])) and Decimal(r["u_exact"]) == Decimal(repr(x["u"]))
    assert parts["3Po (Q_D)"] == {"row": "3Po (Q_D)", "rule": "PQ1", "factor": 2, "value": x["value"], "u": x["u"]}
    assert r["printed"] == "-0.002429" and r["u_ref"] == "5.0e-7" and "M3_twice_printed" not in r
    d_hand = Decimal(repr(x["value"])) - Decimal("-0.002429")
    U_hand = Decimal(repr(x["u"])) + Decimal("0.0000005")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) <= U_hand and r["verdict"] == "agree" and r["ratio"] == "0.66"
    rep = d["replaced_by_PQ1"]
    assert len(rep) == 1 and rep[0]["state"] == "2^3P" and rep[0]["row"] == "3Po (Q_D)"
    assert rep[0]["rule"] == "PS2" and rep[0]["first_compared_by"] == "compare_ps2.py"
    assert Decimal(rep[0]["ours"]) == Decimal(repr(ps2["rows"]["3Po"]["value"])) and rep[0]["printed"] == r["printed"]
    assert rep[0]["verdict"] == "agree" and rep[0]["ratio"] == "0.82"
    # PQ1's row sits nearer the printed value than PS2's, in units of its own (smaller) U
    assert abs(Decimal(r["diff"])) < abs(Decimal(rep[0]["diff"])) and Decimal(r["U"]) < Decimal(rep[0]["U"])
    # only that row changed: the 3Do (Q_D) row is PS2's, the 3Fo (Q_D) row PS6's, PT10's two rows, PS7's 3Do (Q_B)
    # row, PS1's 1Do (Q_C) row and SP7's S_HR row as before (from W5 run 83 the 3Fo (Q_D) row was PQ2's:
    # test_second_order_3fo_of_2_3P_is_pq2s_row; from W5 run 89 both D^o rows are PD1's:
    # test_second_order_do_rows_of_2_3P_are_pd1s_rows; from W5 run 92 the 3Fo (Q_D) row is PQ3's:
    # test_second_order_3fo_of_2_3P_is_pq3s_row)
    assert rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2" and rows[("2^3P", "3Fo (Q_D)")]["rule"] == "PQ3"
    assert rows[("2^3P", "3Po (Q_B)")]["rule"] == rows[("2^3P", "1Po (Q_C)")]["rule"] == "PT10"
    assert rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1" and rows[("2^3P", "1Do (Q_C)")]["rule"] == "PD1"
    assert rows[("2^3P", "S_HR")]["rule"] == "SP7"
    assert all(d["guards"][k] for k in ("PQ1 checks and value",
                                         "PQ1's 3Po (Q_D) row in the table is the value and u S20 used",
                                         "S20's other six spin parts are S19's",
                                         "PQ1 changes only 2^3P's 3Po (Q_D) row"))
    # PS2's row agreed too, so the counts do not change
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    assert "What PQ1 replaces, kept on record (rule PS2" in text


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged"])
def test_s20_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s20_values.json":
            d = copy.deepcopy(d)
            if what == "E_VP":
                d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S20 must keep S19's (S14's) E_VP
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S19's stored value
            elif what == "replaces_rule":
                d["values"]["2^3P"]["replaces_rule"] = "S18"  # S20 replaces S19's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S20 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S19 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "another part of S20"])
def test_pq1_guard_catches_a_row_that_s20_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "pq1_value.json" and what != "another part of S20":
            d = copy.deepcopy(d)
            if what == "value":
                d["result"]["value"] = -0.0023979709477853586  # PS2's row, not the value rule S20 used
            elif what == "u":
                d["result"]["u"] = 3.738222608839568e-05  # PS2's u
            else:
                d["checks"]["(6) check E"][0] = False
        if name == "s20_values.json" and what == "another part of S20":
            d = copy.deepcopy(d)
            parts = d["values"]["2^3P"]["S_spin"]["S20 (rule PQ1's 3Po (Q_D) row)"]["parts"]
            qd = [p for p in parts if p["row"] == "3Do (Q_D)"][0]
            qd["value"] = -1.3e-05  # not PS2's 3Do (Q_D) row, which S19 (and so S20) used
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s21s_values():
    """From W5 run 83 the E_SE and total of 2^3P are rule S21's (rule PQ2's 3Fo (Q_D) row in S_spin in place of PS6's,
    still counted twice; PT10's, PS7's and PQ1's rows kept); S20's 2^3P E_SE and total stay on record under
    replaced_by_S21; 2^3P's E_VP stays S14's and 2^3S's rows S13's. From W5 run 85 S21's 2^3P E_SE and total and
    S14's E_VP are on record under replaced_by_S22 (test_2_3P_rows_take_rule_s22s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17, s18, s19, s20, s21 = (T.load(f"s{k}_values.json")
                                                                           for k in range(8, 22))
    v, w = s21["values"]["2^3P"], s20["values"]["2^3P"]
    assert s21["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S20"
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    pend21 = {(p["row"], p["state"]): p for p in d["replaced_by_S22"]["pending"]}  # S22 replaced them (W5 run 85)
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend21[(row, "2^3P")]["rule"] == "S21" and pend21[(row, "2^3P")]["A"] == v[sec][key]
        assert pend21[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        # S21's change is its change of S_spin (coefficient 1), by hand: PQ2's row minus PS6's, twice
        ds = Decimal(repr(v["S_spin"]["change"]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("1e-12")
    pq2, ps6 = T.load("pq2_value.json"), T.load("ps6_value.json")
    assert abs(v["S_spin"]["change"] - 2 * (pq2["result"]["value"] - ps6["value"])) < 1e-15
    assert abs(v["S_spin"]["change_u"] - 2 * (pq2["result"]["u"] - ps6["u"])) < 1e-15
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = s14_vp_row(d)  # S22 replaced it (W5 run 85); on record
    assert vp["rule"] == "S14" and vp["ours"] == s14["values"]["2^3P"]["terms"]["E_VP"]["value"]
    assert vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert all(d["guards"][k] for k in ("S21 guards", "S21 changed 2^3P and left 2^3S unchanged",
                                         "S21 replaces S20's stored 2^3P E_SE and total and keeps its E_VP",
                                         "S21 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S21"]
    assert rep["rows"] == []  # E_VP is not replaced; without --h2 E_SE and the total are pending
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S20", w["E_SE"]["A"]), ("total of the four", "S20", w["total"]["A_T"])]
    # the --h2 path on made-up printed values uses S21's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.7")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    o18 = T.overlay_s18(*T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17), s18)
    o20 = T.overlay_s20(*T.overlay_s19(*o18, s19), s20)
    rows, _ = T.term_rows(fake, *T.overlay_s21(*o20, s21), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s21)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        assert Decimal(se["U"]) == Decimal(x["E_SE"]["u_num_A"]) + abs(h2) * Decimal(s6["values"][st]["u_B"]) + Decimal("0.0005")
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


def test_second_order_3fo_of_2_3P_is_pq2s_row():
    """From W5 run 83 section 2's 3Fo (Q_D) row of 2^3P is rule PQ2's (the value and u rule S21 put in S_spin,
    counted twice); PS6's row stays on record under replaced_by_PQ2. Section 2's rule redone by hand (half a unit of
    the printed -0.000495); no M3 comparison, as for every Q_D row. From W5 run 92 PQ2's row is on record under
    replaced_by_PQ3 (test_second_order_3fo_of_2_3P_is_pq3s_row)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    pq2, ps6, s21 = T.load("pq2_value.json"), T.load("ps6_value.json"), T.load("s21_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    parts = {p["row"]: p for p in s21["values"]["2^3P"]["S_spin"]["S21 (rule PQ2's 3Fo (Q_D) row)"]["parts"]}
    hit = [x for x in d["replaced_by_PQ3"] if (x["state"], x["row"]) == ("2^3P", "3Fo (Q_D)")]
    assert len(hit) == 1
    r = hit[0]
    x = pq2["result"]
    assert r["rule"] == "PQ2" and r["first_compared_by"] == ("this script (PQ2's row; PS6's, PS5's and PS3's rows: "
                                                             "this script; PS2's row: compare_ps2.py)")
    assert Decimal(r["ours"]) == Decimal(repr(x["value"])) and Decimal(r["u_exact"]) == Decimal(repr(x["u"]))
    assert parts["3Fo (Q_D)"] == {"row": "3Fo (Q_D)", "rule": "PQ2", "factor": 2, "value": x["value"], "u": x["u"]}
    assert r["printed"] == "-0.000495" and r["u_ref"] == "5.0e-7" and "M3_twice_printed" not in r
    d_hand = Decimal(repr(x["value"])) - Decimal("-0.000495")
    U_hand = Decimal(repr(x["u"])) + Decimal("0.0000005")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) <= U_hand and r["verdict"] == "agree" and r["ratio"] == "0.69"
    rep = d["replaced_by_PQ2"]
    assert len(rep) == 1 and rep[0]["state"] == "2^3P" and rep[0]["row"] == "3Fo (Q_D)" and rep[0]["rule"] == "PS6"
    assert Decimal(rep[0]["ours"]) == Decimal(repr(ps6["value"])) and rep[0]["printed"] == r["printed"]
    assert rep[0]["verdict"] == "agree" and rep[0]["ratio"] == "0.72"
    # PQ2's row sits nearer the printed value than PS6's, with a smaller U
    assert abs(Decimal(r["diff"])) < abs(Decimal(rep[0]["diff"])) and Decimal(r["U"]) < Decimal(rep[0]["U"])
    # PQ2's use clause: its u is below PS6's, and its record of PS6's row is PS6's stored one
    assert x["u"] < ps6["u"] and x["u_below_ps6"] is True and (x["ps6_value"], x["ps6_u"]) == (ps6["value"], ps6["u"])
    # only that row changed: PQ1's 3Po (Q_D) row, PS2's 3Do (Q_D) row, PT10's two rows, PS7's 3Do (Q_B) row, PS1's
    # 1Do (Q_C) row and SP7's S_HR row as before (from W5 run 89 both D^o rows are PD1's:
    # test_second_order_do_rows_of_2_3P_are_pd1s_rows; from W5 run 92 the 3Fo (Q_D) row is PQ3's:
    # test_second_order_3fo_of_2_3P_is_pq3s_row)
    assert rows[("2^3P", "3Fo (Q_D)")]["rule"] == "PQ3"
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    assert rows[("2^3P", "3Po (Q_B)")]["rule"] == rows[("2^3P", "1Po (Q_C)")]["rule"] == "PT10"
    assert rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1" and rows[("2^3P", "1Do (Q_C)")]["rule"] == "PD1"
    assert rows[("2^3P", "S_HR")]["rule"] == "SP7"
    assert all(d["guards"][k] for k in ("PQ2 checks and value",
                                         "PQ2's use clause: its u below PS6's and its record of PS6's row PS6's stored one",
                                         "PQ2's 3Fo (Q_D) row in the table is the value and u S21 used",
                                         "S21's other six spin parts are S20's",
                                         "PQ2 changes only 2^3P's 3Fo (Q_D) row"))
    # PS6's row agreed too, so the counts do not change
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    assert "What PQ2 replaced, kept on record (rule PS6" in text


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged"])
def test_s21_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s21_values.json":
            d = copy.deepcopy(d)
            if what == "E_VP":
                d["values"]["2^3P"]["terms"]["E_VP"]["value"] = "-34.0"  # S21 must keep S20's (S14's) E_VP
            elif what == "replaces_A_T":
                d["values"]["2^3P"]["total"]["replaces_A_T"] = "-462.0"  # not S20's stored value
            elif what == "replaces_rule":
                d["values"]["2^3P"]["replaces_rule"] = "S19"  # S21 replaces S20's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S21 may not touch 2^3S
            else:
                d["values"]["2^3P"] = "unchanged: rule S20 (made up)"  # the table needs 2^3P replaced
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "use clause", "PS6's record", "another part of S21"])
def test_pq2_guard_catches_a_row_that_s21_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "pq2_value.json" and what != "another part of S21":
            d = copy.deepcopy(d)
            if what == "value":
                d["result"]["value"] = -0.0004569689669022583  # PS6's row, not the value rule S21 used
            elif what == "u":
                d["result"]["u"] = 5.198622855544628e-05  # PS6's u (so the use clause fails too)
            elif what == "check":
                d["checks"]["(6) check E"][0] = False
            elif what == "use clause":
                d["result"]["u_below_ps6"] = False  # PQ2's own record says its row may not be used
            else:
                d["result"]["ps6_u"] = 5.0e-05  # not PS6's stored u
        if name == "s21_values.json" and what == "another part of S21":
            d = copy.deepcopy(d)
            parts = d["values"]["2^3P"]["S_spin"]["S21 (rule PQ2's 3Fo (Q_D) row)"]["parts"]
            qd = [p for p in parts if p["row"] == "3Po (Q_D)"][0]
            qd["value"] = -0.00242  # not PQ1's 3Po (Q_D) row, which S20 (and so S21) used
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_2_3P_rows_take_rule_s22s_values():
    """From W5 run 85 the E_VP, E_SE and total of 2^3P are rule S22's (rule EP1's E4 in place of W3's rule D1P
    input; S21's S_spin, SP7's S_HR and QP2's Q57 kept); S21's 2^3P E_SE and total and S14's E_VP stay on record
    under replaced_by_S22; 2^3S's rows stay S13's. Each change is its derivative in E4 times EP1 - W3, by hand. From
    W5 run 89 the E_SE and total of 2^3P were rule S23's and S22's are on record under replaced_by_S23
    (test_2_3P_rows_take_rule_s23s_values); from W5 run 92 they are rule S24's (test_2_3P_rows_take_rule_s24s_values);
    its E_VP stays S22's."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17, s18, s19, s20, s21, s22 = (T.load(f"s{k}_values.json")
                                                                                for k in range(8, 23))
    ep1 = T.load("ep1_value.json")
    v, w = s22["values"]["2^3P"], s21["values"]["2^3P"]
    assert s22["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S21"
    de = Decimal(repr(ep1["value"])) - Decimal(repr(ep1["w3_D1P_E4"]["value"]))
    assert v["E4"]["S22 (rule EP1's E4)"] == {"value": ep1["value"], "u": ep1["u"]}
    assert v["E4"]["W3's rule D1P (as S5 to S21)"] == ep1["w3_D1P_E4"]
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    rec23 = {(p["row"], p["state"]): p for p in d["replaced_by_S23"]["pending"]}
    for row, key, ukey, term in (("E_SE", "A", "u_num_A", "E_SE"), ("total of the four", "A_T", "u_num_A_T_joint",
                                                                     "total")):
        sec = "E_SE" if row == "E_SE" else "total"
        # S23's from W5 run 89, S24's from W5 run 92 (test_2_3P_rows_take_rule_s24s_values)
        assert pend[(row, "2^3P")]["rule"] == "S24"
        assert rec23[(row, "2^3P")]["rule"] == "S22" and rec23[(row, "2^3P")]["A"] == v[sec][key]
        assert rec23[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        dd = Decimal(repr(v["E4"]["dE_dE4"][term]))
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - dd * de) < Decimal("2e-12")
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = [r for r in d["terms"] if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp["rule"] == "S22" and vp["ours"] == v["terms"]["E_VP"]["value"]
    assert vp["u"] == f"{Decimal(v['terms']['E_VP']['u_num']):.2e}"
    assert vp["first_compared_by"].startswith("this script (S22's value; S14's, S13's")
    dd = Decimal(repr(v["E4"]["dE_dE4"]["E_VP"]))
    assert abs(Decimal(vp["ours"]) - Decimal(s14["values"]["2^3P"]["terms"]["E_VP"]["value"]) - dd * de) < Decimal("2e-13")
    # section 2's rule on this row by hand: U = u + half a unit of the printed -34.381; the verdict is S14's
    assert Decimal(vp["U"]) == Decimal(v["terms"]["E_VP"]["u_num"]) + Decimal("0.0005")
    assert Decimal(vp["diff"]) == Decimal(vp["ours"]) - Decimal("-34.381")
    assert vp["verdict"] == T.verdict(Decimal(vp["diff"]), Decimal(vp["U"])) == "more than 3U apart (unconfirmed)"
    assert Decimal(vp["U"]) < Decimal(s14_vp_row(d)["U"])  # E4's u is smaller
    for t in ("E_rad2", "E_rad3"):
        r = [x for x in d["terms"] if x["row"] == t and x["state"] == "2^3P"][0]
        assert r["rule"] == "S5" and r["ours"] == v["terms"][t]["value"] == w["terms"][t]["value"]
    assert all(d["guards"][k] for k in ("S22 guards", "S22 changed 2^3P and left 2^3S unchanged",
                                         "S22 replaces S21's stored 2^3P E_VP, E_SE and total; E_rad2, E_rad3 and B "
                                         "unchanged", "S22's S_spin, S_HR and Q57 are the entries S21 stored",
                                         "S22 changes only 2^3P's E_VP, E_SE and total", "EP1 checks and value",
                                         "EP1's use clause: its u below W3's and its record of W3's E4 W3's stored one",
                                         "the E4 S22 used is EP1's value and u, and the E4 it replaced EP1's record of "
                                         "W3's"))
    rep = d["replaced_by_S22"]
    assert [(r["row"], r["rule"], r["ours"]) for r in rep["rows"]] == [
        ("E_VP", "S14", s14["values"]["2^3P"]["terms"]["E_VP"]["value"])]
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S21", w["E_SE"]["A"]), ("total of the four", "S21", w["total"]["A_T"])]
    # E4 is not a second-order row: no second-order row is S22's or EP1's, and the 3Fo (Q_D) row was still PQ2's
    # (from W5 run 92 it is PQ3's: test_second_order_3fo_of_2_3P_is_pq3s_row)
    assert all(r["rule"] not in ("S22", "EP1") for r in d["second_order"])
    assert [r["rule"] for r in d["second_order"] if (r["state"], r["row"]) == ("2^3P", "3Fo (Q_D)")] == ["PQ3"]
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    assert "What S22 replaces, kept on record (rule S21's 2^3P E_SE and total, and rule S14's 2^3P E_VP)" in text
    # the --h2 path on made-up printed values uses S22's A for 2^3P, S13's for 2^3S, and S6's B for both
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.7")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    o18 = T.overlay_s18(*T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17), s18)
    o21 = T.overlay_s21(*T.overlay_s20(*T.overlay_s19(*o18, s19), s20), s21)
    rows, _ = T.term_rows(fake, *T.overlay_s22(*o21, s22), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s22)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == v["terms"]["E_VP"]["value"]


@pytest.mark.parametrize("what", ["E_rad2", "replaces_A_T", "replaces E_VP", "replaces_rule", "2^3S changed",
                                  "2^3P unchanged", "S_spin"])
def test_s22_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s22_values.json":
            d = copy.deepcopy(d)
            v = d["values"]["2^3P"]
            if what == "E_rad2":
                v["terms"]["E_rad2"]["value"] = "-69.0"  # S22 must keep S21's E_rad2 (it does not contain E4)
            elif what == "replaces_A_T":
                v["total"]["replaces_A_T"] = "-462.0"  # not S21's stored value
            elif what == "replaces E_VP":
                v["terms"]["E_VP"]["replaces"] = "-34.0"  # not S21's (S14's) stored E_VP
            elif what == "replaces_rule":
                v["replaces_rule"] = "S20"  # S22 replaces S21's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S22 may not touch 2^3S
            elif what == "2^3P unchanged":
                d["values"]["2^3P"] = "unchanged: rule S21 (made up)"  # the table needs 2^3P replaced
            else:
                v["S_spin"]["S21 (rule PQ2's 3Fo (Q_D) row)"]["value"] = -0.0801  # not the S_spin S21 stored
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "use clause", "W3's record", "state"])
def test_ep1_guard_catches_an_e4_that_s22_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "ep1_value.json":
            d = copy.deepcopy(d)
            if what == "value":
                d["value"] = -1.9673561334836605  # W3's E4, not the value rule S22 used
            elif what == "u":
                d["u"] = 2.0e-05  # above W3's u, so the use clause fails (and it is not the u S22 used)
            elif what == "check":
                d["checks"]["(6) the basis steps of E4 fall"]["pass"] = False
            elif what == "use clause":
                d["u_below_w3"] = False  # EP1's own record says its value may not be used
            elif what == "W3's record":
                d["w3_D1P_E4"]["u"] = 1.5e-05  # not W3's stored u
            else:
                d["state"] = "2^3S"
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_second_order_do_rows_of_2_3P_are_pd1s_rows():
    """From W5 run 89 section 2's 3Do (Q_B) and 1Do (Q_C) rows of 2^3P are rule PD1's (the values and u rule S23 put
    in S_spin, each counted once); PS7's 3Do row and PS1's 1Do row stay on record under replaced_by_PD1. Section 2's
    rule redone by hand (half a unit of -0.000555 and of -0.000106), and M3's comparison with twice the printed value
    (u(reference) doubled), as for PS7's and PS1's rows; PD1's use clauses hold."""
    d = json.loads((W5 / "table_w5.json").read_text())
    pd1, ps7, ps1 = T.load("pd1_value.json"), T.load("ps7_value.json"), T.load("ps1_value.json")
    s23 = T.load("s23_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    parts = {p["row"]: p for p in
             s23["values"]["2^3P"]["S_spin"]["S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"]["parts"]}
    want = {"3Do (Q_B)": ("3Do", "-0.000555", "-0.001110",
                          "this script (PD1's row; PS7's row: this script; PS1's row: compare_ps1.py)"),
            "1Do (Q_C)": ("1Do", "-0.000106", "-0.000212", "this script (PD1's row; PS1's row: compare_ps1.py)")}
    ratios = {}
    for label, (key, printed, twice, first) in want.items():
        x = pd1["result"][key]
        r = rows[("2^3P", label)]
        assert r["rule"] == "PD1" and r["first_compared_by"] == first
        assert Decimal(r["ours"]) == Decimal(repr(x["value"])) and Decimal(r["u_exact"]) == Decimal(repr(x["u"]))
        assert parts[label] == {"row": label, "rule": "PD1", "factor": 1, "value": x["value"], "u": x["u"]}
        assert r["printed"] == printed and r["u_ref"] == "5.0e-7"
        d_hand = Decimal(repr(x["value"])) - Decimal(printed)
        U_hand = Decimal(repr(x["u"])) + Decimal("0.0000005")
        assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
        assert abs(d_hand) > 3 * U_hand and r["verdict"] == "more than 3U apart (unconfirmed)"
        m = r["M3_twice_printed"]
        d2 = Decimal(repr(x["value"])) - Decimal(twice)
        U2 = Decimal(repr(x["u"])) + Decimal("0.000001")
        assert m["printed_x2"] == twice and Decimal(m["diff"]) == d2 and Decimal(m["U"]) == U2
        assert abs(d2) <= U2 and m["verdict"] == "agree"
        ratios[label] = abs(d2) / U2
        # PD1's use clause: the row's u below the u of the row in use
        assert x["u"] < x["in_use_u"] and x["u_below_in_use"] is True
    # and PD1's record of each row in use is that row's stored value and u
    assert (pd1["result"]["3Do"]["in_use_value"], pd1["result"]["3Do"]["in_use_u"]) == (ps7["value"], ps7["u"])
    assert ((pd1["result"]["1Do"]["in_use_value"], pd1["result"]["1Do"]["in_use_u"])
            == (ps1["rows"]["1Do"]["value"], ps1["rows"]["1Do"]["u"]))
    # against twice the printed value: 3Do 0.79 U (PS7's 0.88 U), 1Do 0.90 U (PS1's 0.86 U), each with a smaller U
    assert Decimal("0.78") < ratios["3Do (Q_B)"] < Decimal("0.80")
    assert Decimal("0.89") < ratios["1Do (Q_C)"] < Decimal("0.90")
    rep = {(x["state"], x["row"]): x for x in d["replaced_by_PD1"]}
    assert len(d["replaced_by_PD1"]) == 2 and set(rep) == {("2^3P", "3Do (Q_B)"), ("2^3P", "1Do (Q_C)")}
    old3, old1 = rep[("2^3P", "3Do (Q_B)")], rep[("2^3P", "1Do (Q_C)")]
    assert old3["rule"] == "PS7" and Decimal(old3["ours"]) == Decimal(repr(ps7["value"]))
    assert old1["rule"] == "PS1" and old1["first_compared_by"] == "compare_ps1.py"
    assert Decimal(old1["ours"]) == Decimal(repr(ps1["rows"]["1Do"]["value"]))
    for label, old in (("3Do (Q_B)", old3), ("1Do (Q_C)", old1)):
        assert old["printed"] == rows[("2^3P", label)]["printed"]
        assert old["verdict"] == "more than 3U apart (unconfirmed)" and old["M3_twice_printed"]["verdict"] == "agree"
        # PD1's row has a U more than three times smaller than the row it replaces
        assert Decimal(rows[("2^3P", label)]["U"]) < Decimal(old["U"]) / 3
    # only those rows changed: PT10's 3Po (Q_B) and 1Po (Q_C), PQ1's 3Po (Q_D), PS2's 3Do (Q_D), PQ2's 3Fo (Q_D) and
    # SP7's S_HR rows as before (from W5 run 92 the 3Fo (Q_D) row is PQ3's: test_second_order_3fo_of_2_3P_is_pq3s_row)
    assert rows[("2^3P", "3Po (Q_B)")]["rule"] == rows[("2^3P", "1Po (Q_C)")]["rule"] == "PT10"
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    assert rows[("2^3P", "3Fo (Q_D)")]["rule"] == "PQ3" and rows[("2^3P", "S_HR")]["rule"] == "SP7"
    assert all(d["guards"][k] for k in ("PD1 checks and values",
                                         "PD1's use clauses: each row's u below the u of the row in use, and its "
                                         "record of that row the stored one",
                                         "PD1's two rows in the table are the values and u S23 used",
                                         "S23's other five spin parts are S22's",
                                         "PD1 changes only 2^3P's 3Do (Q_B) and 1Do (Q_C) rows"))
    # the plain verdicts of the rows stay 'more than 3U apart', so the counts do not change
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    for label in want:
        assert f"{label} 2^3P: more than 3U apart (unconfirmed); M3: against twice the printed value, agree" in text
    assert "What PD1 replaces, kept on record (rule PS7's 3Do (Q_B) row" in text


def test_2_3P_rows_take_rule_s23s_values():
    """From W5 run 89 the E_SE and total of 2^3P are rule S23's (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows in S_spin in
    place of PS7's and PS1's; EP1's E4, SP7's S_HR and QP2's Q57 kept); S22's 2^3P E_SE and total stay on record
    under replaced_by_S23; 2^3P's E_VP stays S22's, 2^3S's rows S13's. Each change is the change of S_spin
    (coefficient 1), by hand. From W5 run 92 the E_SE and total of 2^3P are rule S24's and S23's are on record under
    replaced_by_S24 (test_2_3P_rows_take_rule_s24s_values)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17, s18, s19, s20, s21, s22, s23 = (T.load(f"s{k}_values.json")
                                                                                     for k in range(8, 24))
    v, w = s23["values"]["2^3P"], s22["values"]["2^3P"]
    assert s23["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S22"
    sn = v["S_spin"]
    ds = (Decimal(repr(sn["S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"]["value"]))
          - Decimal(repr(sn["S21 (rule PQ2's 3Fo (Q_D) row)"]["value"])))
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    rec24 = {(p["row"], p["state"]): p for p in d["replaced_by_S24"]["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend[(row, "2^3P")]["rule"] == "S24"  # from W5 run 92 (test_2_3P_rows_take_rule_s24s_values)
        assert rec24[(row, "2^3P")]["rule"] == "S23" and rec24[(row, "2^3P")]["A"] == v[sec][key]
        assert rec24[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("2e-12")
        assert Decimal(v[sec][ukey]) < Decimal(w[sec][ukey])  # S_spin's u is smaller
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = [r for r in d["terms"] if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp["rule"] == "S22" and vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    for t in ("E_rad2", "E_rad3"):
        r = [x for x in d["terms"] if x["row"] == t and x["state"] == "2^3P"][0]
        assert r["rule"] == "S5" and r["ours"] == v["terms"][t]["value"] == w["terms"][t]["value"]
    assert all(d["guards"][k] for k in ("S23 guards", "S23 changed 2^3P and left 2^3S unchanged",
                                         "S23 replaces S22's stored 2^3P E_SE and total and keeps its E_VP; E_rad2, "
                                         "E_rad3 and B unchanged",
                                         "S23's E4, S_HR and Q57 are the entries S22 stored, and the S_spin it replaces "
                                         "S22's", "S23 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S23"]
    assert rep["rows"] == []  # 2^3P's E_SE and total contain h2, so they are pending rows
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S22", w["E_SE"]["A"]), ("total of the four", "S22", w["total"]["A_T"])]
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    assert "What S23 replaces, kept on record (rule S22's 2^3P E_SE and total):" in text
    # the --h2 path on made-up printed values uses S23's A for 2^3P, S13's for 2^3S, and S6's B for both; E_VP S22's
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.7")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    o18 = T.overlay_s18(*T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17), s18)
    o22 = T.overlay_s22(*T.overlay_s21(*T.overlay_s20(*T.overlay_s19(*o18, s19), s20), s21), s22)
    rows, _ = T.term_rows(fake, *T.overlay_s23(*o22, s23), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s23)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged", "E4",
                                  "S_spin"])
def test_s23_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s23_values.json":
            d = copy.deepcopy(d)
            v = d["values"]["2^3P"]
            if what == "E_VP":
                v["terms"]["E_VP"]["value"] = "-34.0"  # S23 must keep S22's E_VP (it does not contain S_spin)
            elif what == "replaces_A_T":
                v["total"]["replaces_A_T"] = "-462.0"  # not S22's stored value
            elif what == "replaces_rule":
                v["replaces_rule"] = "S21"  # S23 replaces S22's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S23 may not touch 2^3S
            elif what == "2^3P unchanged":
                d["values"]["2^3P"] = "unchanged: rule S22 (made up)"  # the table needs 2^3P replaced
            elif what == "E4":
                v["E4"]["S22 (rule EP1's E4)"]["value"] = -1.9673561334836605  # W3's E4, not the E4 S22 stored
            else:
                v["S_spin"]["S21 (rule PQ2's 3Fo (Q_D) row)"]["value"] = -0.0801  # not the S_spin S22 stored
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["3Do value", "1Do u", "check", "use clause", "PS1's record", "rows"])
def test_pd1_guard_catches_a_row_that_s23_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "pd1_value.json":
            d = copy.deepcopy(d)
            r3, r1 = d["result"]["3Do"], d["result"]["1Do"]
            if what == "3Do value":
                r3["value"] = -0.0010590561579958309  # PS7's row, not the value rule S23 used
            elif what == "1Do u":
                r1["u"] = 1.5e-05  # above PS1's u, so the use clause fails (and it is not the u S23 used)
            elif what == "check":
                d["checks"]["3Do (7) diagonal forms, rho < 1"][0] = False
            elif what == "use clause":
                r1["u_below_in_use"] = False  # PD1's own record says its 1Do row may not be used
            elif what == "PS1's record":
                r1["in_use_u"] = 1.5e-05  # not PS1's stored u
            else:
                d["rows_label"] = "3Do (Q_B)"
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


def test_second_order_3fo_of_2_3P_is_pq3s_row():
    """From W5 run 92 section 2's 3Fo (Q_D) row of 2^3P is rule PQ3's (the value and u rule S24 put in S_spin,
    counted twice); PQ2's row stays on record under replaced_by_PQ3. Section 2's rule redone by hand (half a unit of
    the printed -0.000495); no M3 comparison, as for every Q_D row; PQ3's use clause holds."""
    d = json.loads((W5 / "table_w5.json").read_text())
    pq3, pq2, s24 = T.load("pq3_value.json"), T.load("pq2_value.json"), T.load("s24_values.json")
    rows = {(x["state"], x["row"]): x for x in d["second_order"]}
    parts = {p["row"]: p for p in s24["values"]["2^3P"]["S_spin"]["S24 (rule PQ3's 3Fo (Q_D) row)"]["parts"]}
    r = rows[("2^3P", "3Fo (Q_D)")]
    x = pq3["result"]
    assert r["rule"] == "PQ3" and r["first_compared_by"] == ("this script (PQ3's row; PQ2's, PS6's, PS5's and PS3's "
                                                             "rows: this script; PS2's row: compare_ps2.py)")
    assert Decimal(r["ours"]) == Decimal(repr(x["value"])) and Decimal(r["u_exact"]) == Decimal(repr(x["u"]))
    assert parts["3Fo (Q_D)"] == {"row": "3Fo (Q_D)", "rule": "PQ3", "factor": 2, "value": x["value"], "u": x["u"]}
    assert r["printed"] == "-0.000495" and r["u_ref"] == "5.0e-7" and "M3_twice_printed" not in r
    d_hand = Decimal(repr(x["value"])) - Decimal("-0.000495")
    U_hand = Decimal(repr(x["u"])) + Decimal("0.0000005")
    assert Decimal(r["diff"]) == d_hand and Decimal(r["U"]) == U_hand
    assert abs(d_hand) <= U_hand and r["verdict"] == "agree" and r["ratio"] == "0.62"
    rep = d["replaced_by_PQ3"]
    assert len(rep) == 1 and rep[0]["state"] == "2^3P" and rep[0]["row"] == "3Fo (Q_D)" and rep[0]["rule"] == "PQ2"
    assert Decimal(rep[0]["ours"]) == Decimal(repr(pq2["result"]["value"])) and rep[0]["printed"] == r["printed"]
    assert rep[0]["verdict"] == "agree" and rep[0]["ratio"] == "0.69"
    # PQ3's row sits nearer the printed value than PQ2's, with a smaller U
    assert abs(Decimal(r["diff"])) < abs(Decimal(rep[0]["diff"])) and Decimal(r["U"]) < Decimal(rep[0]["U"])
    # PQ3's use clause: its u is below PQ2's (its test holds), and its record of PQ2's row is PQ2's stored one
    assert x["u"] < pq2["result"]["u"] and x["u_below_pq2"] is True and x["use_allowed"] is True
    assert x["test"] == "holds" and (x["pq2_value"], x["pq2_u"]) == (pq2["result"]["value"], pq2["result"]["u"])
    # only that row changed: PQ1's 3Po (Q_D) row, PS2's 3Do (Q_D) row, PT10's two rows, PD1's two D^o rows and SP7's
    # S_HR row as before
    assert rows[("2^3P", "3Po (Q_D)")]["rule"] == "PQ1" and rows[("2^3P", "3Do (Q_D)")]["rule"] == "PS2"
    assert rows[("2^3P", "3Po (Q_B)")]["rule"] == rows[("2^3P", "1Po (Q_C)")]["rule"] == "PT10"
    assert rows[("2^3P", "3Do (Q_B)")]["rule"] == "PD1" and rows[("2^3P", "1Do (Q_C)")]["rule"] == "PD1"
    assert rows[("2^3P", "S_HR")]["rule"] == "SP7"
    assert all(d["guards"][k] for k in ("PQ3 checks and value",
                                         "PQ3's use clause: its u below PQ2's or its test 'fails', the use allowed, "
                                         "and its record of PQ2's row PQ2's stored one",
                                         "PQ3's 3Fo (Q_D) row in the table is the value and u S24 used",
                                         "S24's other six spin parts are S23's",
                                         "PQ3 changes only 2^3P's 3Fo (Q_D) row"))
    # PQ2's row agreed too, so the counts do not change
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    assert "What PQ3 replaces, kept on record (rule PQ2" in text
    assert "What PQ2 replaced, kept on record (rule PS6" in text


def test_2_3P_rows_take_rule_s24s_values():
    """From W5 run 92 the E_SE and total of 2^3P are rule S24's (rule PQ3's 3Fo (Q_D) row in S_spin in place of
    PQ2's, counted twice; EP1's E4, SP7's S_HR and QP2's Q57 kept); S23's 2^3P E_SE and total stay on record under
    replaced_by_S24; 2^3P's E_VP stays S22's, 2^3S's rows S13's. Each change is the change of S_spin (coefficient 1),
    by hand."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12, s13, s14, s15, s16, s17, s18, s19, s20, s21, s22, s23, s24 = (
        T.load(f"s{k}_values.json") for k in range(8, 25))
    v, w = s24["values"]["2^3P"], s23["values"]["2^3P"]
    assert s24["values"]["2^3S"].startswith("unchanged: rule S13") and v["replaces_rule"] == "S23"
    sn = v["S_spin"]
    ds = (Decimal(repr(sn["S24 (rule PQ3's 3Fo (Q_D) row)"]["value"]))
          - Decimal(repr(sn["S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"]["value"])))
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    for row, key, ukey in (("E_SE", "A", "u_num_A"), ("total of the four", "A_T", "u_num_A_T_joint")):
        sec = "E_SE" if row == "E_SE" else "total"
        assert pend[(row, "2^3P")]["rule"] == "S24" and pend[(row, "2^3P")]["A"] == v[sec][key]
        assert pend[(row, "2^3P")]["u_num_A"] == f"{Decimal(v[sec][ukey]):.2e}"
        assert abs(Decimal(v[sec][key]) - Decimal(w[sec][key]) - ds) < Decimal("2e-12")
        assert Decimal(v[sec][ukey]) < Decimal(w[sec][ukey])  # S_spin's u is smaller
    assert pend[("E_SE", "2^3S")]["rule"] == pend[("total of the four", "2^3S")]["rule"] == "S13"
    vp = [r for r in d["terms"] if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp["rule"] == "S22" and vp["ours"] == w["terms"]["E_VP"]["value"] == v["terms"]["E_VP"]["value"]
    assert vp["ours"] == s22["values"]["2^3P"]["terms"]["E_VP"]["value"]
    for t in ("E_rad2", "E_rad3"):
        r = [x for x in d["terms"] if x["row"] == t and x["state"] == "2^3P"][0]
        assert r["rule"] == "S5" and r["ours"] == v["terms"][t]["value"] == w["terms"][t]["value"]
    assert all(d["guards"][k] for k in ("S24 guards", "S24 changed 2^3P and left 2^3S unchanged",
                                         "S24 replaces S23's stored 2^3P E_SE and total and keeps its E_VP; E_rad2, "
                                         "E_rad3 and B unchanged",
                                         "S24's E4, S_HR and Q57 are the entries S23 stored, and the S_spin it replaces "
                                         "S23's", "S24 changes only 2^3P's E_SE and total"))
    rep = d["replaced_by_S24"]
    assert rep["rows"] == []  # 2^3P's E_SE and total contain h2, so they are pending rows
    assert [(p["row"], p["rule"], p["A"]) for p in rep["pending"]] == [
        ("E_SE", "S23", w["E_SE"]["A"]), ("total of the four", "S23", w["total"]["A_T"])]
    assert d["verdict_counts"] == {"agree": 12, "in between": 2, "more than 3U apart (unconfirmed)": 9}
    text = (W5 / "table_w5_output.txt").read_text()
    assert "What S24 replaces, kept on record (rule S23's 2^3P E_SE and total):" in text
    assert "What S23 replaces, kept on record (rule S22's 2^3P E_SE and total):" in text
    # the --h2 path on made-up printed values uses S24's A for 2^3P, S13's for 2^3S, and S6's B for both; E_VP S22's
    t5, s5, s6, s7 = inputs()
    fake = copy.deepcopy(t5)
    for key in fake:
        fake[key]["value"], fake[key]["uncertainty"] = "1.000", ""
    h2 = Decimal("0.7")
    o10 = T.overlay_s10(*T.overlay_s9(*T.overlay_s8(s5, s6, s7, s8), s9), s10)
    o14 = T.overlay_s14(*T.overlay_s13(*T.overlay_s12(*T.overlay_s11(*o10, s11), s12), s13), s14)
    o18 = T.overlay_s18(*T.overlay_s17(*T.overlay_s16(*T.overlay_s15(*o14, s15), s16), s17), s18)
    o22 = T.overlay_s22(*T.overlay_s21(*T.overlay_s20(*T.overlay_s19(*o18, s19), s20), s21), s22)
    rows, _ = T.term_rows(fake, *T.overlay_s24(*T.overlay_s23(*o22, s23), s24), h2)
    for st, sx in (("2^3S", s13), ("2^3P", s24)):
        x = sx["values"][st]
        se = [r for r in rows if r["row"] == "E_SE" and r["state"] == st][0]
        assert Decimal(se["ours"]) == Decimal(x["E_SE"]["A"]) + Decimal(s6["values"][st]["B"]) * h2
        tot = [r for r in rows if r["row"] == "total of the four" and r["state"] == st][0]
        assert Decimal(tot["ours"]) == Decimal(x["total"]["A_T"]) + Decimal(s7["values"][st]["B"]) * h2
        assert Decimal(tot["U"]) == (Decimal(x["total"]["u_num_A_T_joint"]) + abs(h2) * Decimal(s7["values"][st]["u_B"])
                                     + Decimal("0.002"))
    vp2 = [r for r in rows if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp2["ours"] == w["terms"]["E_VP"]["value"]


@pytest.mark.parametrize("what", ["E_VP", "replaces_A_T", "replaces_rule", "2^3S changed", "2^3P unchanged", "E4",
                                  "S_spin"])
def test_s24_guard_catches_a_change_it_may_not_make(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "s24_values.json":
            d = copy.deepcopy(d)
            v = d["values"]["2^3P"]
            if what == "E_VP":
                v["terms"]["E_VP"]["value"] = "-34.0"  # S24 must keep S23's E_VP (it does not contain S_spin)
            elif what == "replaces_A_T":
                v["total"]["replaces_A_T"] = "-462.0"  # not S23's stored value
            elif what == "replaces_rule":
                v["replaces_rule"] = "S22"  # S24 replaces S23's values
            elif what == "2^3S changed":
                d["values"]["2^3S"] = copy.deepcopy(real("s13_values.json")["values"]["2^3S"])  # S24 may not touch 2^3S
            elif what == "2^3P unchanged":
                d["values"]["2^3P"] = "unchanged: rule S23 (made up)"  # the table needs 2^3P replaced
            elif what == "E4":
                v["E4"]["S22 (rule EP1's E4)"]["value"] = -1.9673561334836605  # W3's E4, not the E4 S23 stored
            else:
                v["S_spin"]["S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"]["value"] = -0.0801  # not S23's S_spin
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()


@pytest.mark.parametrize("what", ["value", "u", "check", "use clause", "PQ2's record", "row", "another part of S24",
                                  "test"])
def test_pq3_guard_catches_a_row_that_s24_did_not_use(monkeypatch, tmp_path, what):
    real = T.load

    def tampered(name):
        d = real(name)
        if name == "pq3_value.json" and what != "another part of S24":
            d = copy.deepcopy(d)
            r = d["result"]
            if what == "value":
                r["value"] = -0.0004919336958246243  # PQ2's row, not the value rule S24 used
            elif what == "u":
                r["u"] = 4.0e-06  # above PQ2's u with the test holding, so the use clause fails
            elif what == "check":
                d["checks"]["(8) helps, noise small"][0] = False
            elif what == "use clause":
                r["use_allowed"] = False  # PQ3's own record says its row may not be used
            elif what == "PQ2's record":
                r["pq2_u"] = 4.0e-06  # not PQ2's stored u
            elif what == "row":
                d["row"] = "3Po (Q_D)"
            else:
                r["test"] = "not formed"  # no verdict, so no use
        if name == "s24_values.json" and what == "another part of S24":
            d = copy.deepcopy(d)
            parts = d["values"]["2^3P"]["S_spin"]["S24 (rule PQ3's 3Fo (Q_D) row)"]["parts"]
            parts[4]["value"] += 1e-9  # S24's 3Po (Q_D) part is no longer S23's
        return d

    monkeypatch.setattr(T, "load", tampered)
    with contextlib.redirect_stdout(io.StringIO()):
        rc = T.main(["--outdir", str(tmp_path)])
    assert rc == 1
    assert not (tmp_path / "table_w5.json").exists()
