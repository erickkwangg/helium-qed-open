"""Tests of W5's per-term table (helium/w5/table_w5.py, W5 runs 24, 25, 29, 30, 45 and 49). Fast: the script only reads
stored values."""

import copy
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
    s9, s12 = T.load("s9_values.json"), T.load("s12_values.json")
    for r in d["terms"]:
        if r["row"] == "E_VP" and r["state"] == "2^3P":  # rule S12's value (W5 run 49; S10's from run 30, S8's from 25)
            assert r["rule"] == "S12" and r["ours"] == s12["values"]["2^3P"]["terms"]["E_VP"]["value"]
            continue
        if r["row"] == "E_VP" and r["state"] == "2^3S":  # rule S9's value (W5 run 29)
            assert r["rule"] == "S9" and r["ours"] == s9["values"]["2^3S"]["terms"]["E_VP"]["value"]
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
    """From W5 run 29 the 2^3S E_VP, E_SE and total are rule S9's; S5 to S7's stay under replaced_by_S9."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s6, s7 = T.load("s6_values.json"), T.load("s7_values.json")
    s8, s9 = T.load("s8_values.json"), T.load("s9_values.json")
    v = s9["values"]["2^3S"]
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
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
    """From W5 run 45 the 2^3P 3P^o (Q_B) and 1P^o (Q_C) rows are rule PT1's; PS1's stay under replaced_by_PT1."""
    d = json.loads((W5 / "table_w5.json").read_text())
    pt1, ps1 = T.load("pt1_value.json"), T.load("ps1_value.json")
    rows = {(r["state"], r["row"]): r for r in d["second_order"]}
    rep = {r["row"]: r for r in d["replaced_by_PT1"]}
    assert sorted(rep) == ["1Po (Q_C)", "3Po (Q_B)"]
    for label, key in (("3Po (Q_B)", "3Po"), ("1Po (Q_C)", "1Po")):
        r = rows[("2^3P", label)]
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
    # the D-family rows stay PS1's, the Q_D rows PS2's
    assert rows[("2^3P", "3Do (Q_B)")]["rule"] == rows[("2^3P", "1Do (Q_C)")]["rule"] == "PS1"
    assert {rows[("2^3P", k)]["rule"] for k in ("3Po (Q_D)", "3Do (Q_D)", "3Fo (Q_D)")} == {"PS2"}
    assert all(d["guards"][k] for k in ("PT1 checks and values", "PT1's two rows in the table are the ones S11 used",
                                         "PT1 changes only 2^3P's 3Po (Q_B) and 1Po (Q_C) rows"))
    # the counts did not change with the switch (W5 run 30's: 13, 2, 8; 4 pending)
    assert d["verdict_counts"] == {"agree": 13, "in between": 2, "more than 3U apart (unconfirmed)": 8}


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
    """From W5 run 49 the 2^3P E_VP, E_SE and total are rule S12's (rule SP5's S_HR of 2^3P in place of SP3's)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    s8, s9, s10, s11, s12 = (T.load(f"s{k}_values.json") for k in (8, 9, 10, 11, 12))
    v, v11 = s12["values"]["2^3P"], s11["values"]["2^3P"]
    pend = {(p["row"], p["state"]): p for p in d["pending"]}
    assert pend[("E_SE", "2^3P")]["rule"] == "S12" and pend[("E_SE", "2^3P")]["A"] == v["E_SE"]["A"]
    assert pend[("E_SE", "2^3P")]["u_num_A"] == f"{Decimal(v['E_SE']['u_num_A']):.2e}"
    assert pend[("total of the four", "2^3P")]["rule"] == "S12"
    assert pend[("total of the four", "2^3P")]["A"] == v["total"]["A_T"]
    assert pend[("total of the four", "2^3P")]["u_num_A"] == f"{Decimal(v['total']['u_num_A_T_joint']):.2e}"
    vp = [r for r in d["terms"] if r["row"] == "E_VP" and r["state"] == "2^3P"][0]
    assert vp["rule"] == "S12" and vp["ours"] == v["terms"]["E_VP"]["value"]
    assert vp["u"] == f"{Decimal(v['terms']['E_VP']['u_num']):.2e}"
    assert vp["first_compared_by"].startswith("this script (S12's value")
    # section 2's rule on this row by hand: U = u + half a unit of the printed -34.381
    assert Decimal(vp["U"]) == Decimal(v["terms"]["E_VP"]["u_num"]) + Decimal("0.0005")
    assert Decimal(vp["diff"]) == Decimal(vp["ours"]) - Decimal("-34.381")
    assert vp["verdict"] == T.verdict(Decimal(vp["diff"]), Decimal(vp["U"]))
    # the 2^3S rows are untouched (rule S9's), and so are E_rad2 and E_rad3 of 2^3P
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
    """From W5 run 49 section 2's S_HR row of 2^3P is rule SP5's (the value and u rule S12 used); SP3's row stays on
    record under replaced_by_SP5. Section 2's rule redone by hand, with Table 3's stated (3) as u(reference)."""
    d = json.loads((W5 / "table_w5.json").read_text())
    sp5, sp3, s12 = T.load("sp5_value.json"), T.load("sp3_value.json"), T.load("s12_values.json")
    r = [x for x in d["second_order"] if x["row"] == "S_HR" and x["state"] == "2^3P"][0]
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
    # every other second-order row is as before the switch: S_HR of 2^3S is SH2's, the 2^3P spin rows PT1's, PS1's, PS2's
    rules = {(x["state"], x["row"]): x["rule"] for x in d["second_order"]}
    assert rules[("2^3S", "S_HR")] == "SH2" and rules[("2^3P", "3Po (Q_B)")] == "PT1"
    assert d["verdict_counts"] == {"agree": 13, "in between": 2, "more than 3U apart (unconfirmed)": 8}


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
