"""Tests of W5's per-term table (helium/w5/table_w5.py, W5 run 24). Fast: the script only reads stored values."""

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
    for r in d["terms"]:
        if r["row"] in ("E_VP", "E_rad2", "E_rad3"):
            assert r["ours"] == s5["values"][r["state"]][r["row"]]["value"]
            c = cs5[f"{r['row']} {r['state']}"]
            assert abs(Decimal(c["diff"]) - Decimal(r["diff"])) < Decimal("1e-8")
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
