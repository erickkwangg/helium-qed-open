"""Tests of rule S19 (rule S18 for 2^3P with rule PT10's 3Po (Q_B) and 1Po (Q_C) spin rows in S_spin in place of
PT1's, helium/w5/s19_spin_pt10.py). W5 run 77. S19 only reads committed values; a run of all of it takes about 5 s, so
only two tests run all of it in the fast set, and the one that tampers with S18's stored parts is marked slow. A
failure of guard (1) stops S19 before any evaluation, so those tests are fast."""

import contextlib
import io
import json
import math
import shutil
import sys
from decimal import Decimal
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

INPUTS = (["pt1_value.json", "ps1_value.json", "ps2_value.json", "ps3_value.json", "ps5_value.json", "ps6_value.json",
           "ps7_value.json", "sp7_value.json"] + [f"s{k}_values.json" for k in range(5, 19)])
NEW, CUR = "S19 (rule PT10's 3Po and 1Po rows)", "S18 (rule PS7's 3Do row)"
ORDER = ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)", "3Do (Q_D)", "3Fo (Q_D)"]


def load(name):
    return json.loads((W5 / name).read_text())


def s19_tmp(tmp_path, monkeypatch, with_pt10=True):
    import s19_spin_pt10 as S19
    for name in INPUTS + (["pt10_value.json"] if with_pt10 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S19, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a test file that imported it earlier in the same
    # process leaves mpmath at the precision conftest.py restores (W5 run 80: S20's tests import S19's module)
    monkeypatch.setattr(S19.mp.mp, "dps", 40)
    return S19


def run_quiet(S19, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S19.main(argv)
    return rc, out.getvalue()


def test_s19_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S19 = s19_tmp(tmp_path, monkeypatch)
    assert run_quiet(S19, [])[0] == 0
    for name in ("s19_values.json", "s19_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s19_dry_run_writes_nothing(tmp_path, monkeypatch):
    S19 = s19_tmp(tmp_path, monkeypatch, with_pt10=False)
    rc, text = run_quiet(S19, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "PT10 x1: -0.015800000000 (u 9.00e-05)" in text and "PT10 x1: -0.057100000000 (u 5.00e-07)" in text
    assert not (tmp_path / "s19_values.json").exists() and not (tmp_path / "s19_values_output.txt").exists()


def test_s_spin_by_hand_from_the_committed_files():
    """S_spin of 2^3P redone without S19's, S18's, S17's, S16's, S15's or S11's code: PT10's 3Po and 1Po, PS7's 3Do and
    PS1's 1Do (Q_B and Q_C, once), PS2's 3Po and 3Do of Q_D and PS6's 3Fo of Q_D (twice), u added linearly; it differs
    from S18's by PT10 - PT1 for the two rows, once each."""
    s19, s18, pt10, pt1, ps1, ps2, ps6, ps7 = (load(n) for n in (
        "s19_values.json", "s18_values.json", "pt10_value.json", "pt1_value.json", "ps1_value.json", "ps2_value.json",
        "ps6_value.json", "ps7_value.json"))
    assert s19["rule"] == "S19" and s19["all_guards_pass"] is True and all(s19["guards"].values())
    assert len(s19["guards"]) == 23
    assert pt10["rule"] == "PT10" and len(pt10["checks"]) == 11 and all(c[0] is True for c in pt10["checks"].values())
    rows = [(pt10["rows"]["3Po"], 1), (ps7, 1), (pt10["rows"]["1Po"], 1), (ps1["rows"]["1Do"], 1),
            (ps2["rows"]["3Po"], 2), (ps2["rows"]["3Do"], 2), (ps6, 2)]
    v = math.fsum(f * r["value"] for r, f in rows)
    u = math.fsum(f * r["u"] for r, f in rows)
    s = s19["values"]["2^3P"]["S_spin"]
    assert s[NEW]["value"] == pytest.approx(v, rel=1e-15) and s[NEW]["u"] == pytest.approx(u, rel=1e-15)
    assert [p["row"] for p in s[NEW]["parts"]] == ORDER == [p["row"] for p in s[CUR]["parts"]]
    assert [(p["rule"], p["factor"]) for p in s[NEW]["parts"]] == [
        ("PT10", 1), ("PS7", 1), ("PT10", 1), ("PS1", 1), ("PS2", 2), ("PS2", 2), ("PS6", 2)]
    assert s[NEW]["parts"][1] == s[CUR]["parts"][1] and s[NEW]["parts"][3:] == s[CUR]["parts"][3:]
    for i, key in ((0, "3Po"), (2, "1Po")):
        x, o = pt10["rows"][key], pt1["rows"][key]
        assert s[NEW]["parts"][i] == {"row": ORDER[i], "rule": "PT10", "factor": 1, "value": x["value"], "u": x["u"]}
        assert s[CUR]["parts"][i] == {"row": ORDER[i], "rule": "PT1", "factor": 1, "value": o["value"], "u": o["u"]}
        # PT10's record of PT1's row, which guard (1) reads, is PT1's stored row
        assert x["pt1_value"] == {"value": o["value"], "u": o["u"], "variant": o["variant"]}
    st18 = s18["values"]["2^3P"]["S_spin"][CUR]
    assert s[CUR] == {"value": st18["value"], "u": st18["u"], "parts": st18["parts"]}
    dv = sum(pt10["rows"][k]["value"] - pt1["rows"][k]["value"] for k in ("3Po", "1Po"))
    du = sum(pt10["rows"][k]["u"] - pt1["rows"][k]["u"] for k in ("3Po", "1Po"))
    assert s["change"] == pytest.approx(dv, rel=1e-9, abs=1e-17)
    assert s["change_u"] == pytest.approx(du, rel=1e-9, abs=1e-17)
    assert s["rule PT10 as stored (the 3Po (Q_B) and 1Po (Q_C) rows, each counted once)"] == {
        k: {"value": pt10["rows"][k]["value"], "u": pt10["rows"][k]["u"]} for k in ("3Po", "1Po")}
    assert s["replaced 3Po (Q_B) and 1Po (Q_C) rows (rule PT1)"] == {
        k: {"value": pt1["rows"][k]["value"], "u": pt1["rows"][k]["u"]} for k in ("3Po", "1Po")}
    info = s["information (not a guard)"]
    assert info["3Po"]["u_PT10_below_u_PT1"] is True and info["1Po"]["u_PT10_below_u_PT1"] is False
    assert all(abs(info[k]["PT10_minus_PT1"]) < info[k]["u_PT10_plus_u_PT1"] for k in ("3Po", "1Po"))
    # PT10's choice of variant, which guard (1) checks: 'full' for 3Po (the smaller u), 'nuclear' for 1Po
    r3 = pt10["rows"]["3Po"]
    assert r3["variant"] == "full" and r3["variants"]["full"]["u"] < r3["variants"]["nuclear"]["u"]
    assert pt10["rows"]["1Po"]["variant"] == "nuclear"


def test_s19_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S18's by S19's change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S18's, exactly; S_HR and Q57 are S18's; 2^3S and He+ are not touched."""
    s19, s18, s7 = load("s19_values.json"), load("s18_values.json"), load("s7_values.json")
    assert s19["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s19["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s19["values"]["2^3P"], s18["values"]["2^3P"]
    assert p["replaces_rule"] == "S18"
    assert p["S_spin"]["dE_dS_spin"] == {"E_SE": 1.0, "E_VP": 0.0, "E_rad2": 0.0, "E_rad3": 0.0, "total": 1.0}
    ds = Decimal(repr(p["S_spin"][NEW]["value"])) - Decimal(repr(p["S_spin"][CUR]["value"]))
    assert abs(Decimal(p["E_SE"]["A"]) - Decimal(q["E_SE"]["A"]) - ds) < Decimal("1e-12")
    assert abs(Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"]) - ds) < Decimal("1e-12")
    assert p["terms"]["E_SE"]["replaces"] == q["terms"]["E_SE"]["value"] and p["E_SE"]["A"] == p["terms"]["E_SE"]["value"]
    assert p["total"]["replaces_A_T"] == q["total"]["A_T"]
    assert p["total"]["replaces_u_num_joint"] == q["total"]["u_num_A_T_joint"]
    for t in ("E_VP", "E_rad2", "E_rad3"):
        assert p["terms"][t]["change"] == "0.0"
        assert p["terms"][t]["value"] == q["terms"][t]["value"] and p["terms"][t]["u_num"] == q["terms"][t]["u_num"]
    assert p["E_SE"]["B"] == q["E_SE"]["B"] and p["E_SE"]["u_B"] == q["E_SE"]["u_B"]
    assert p["total"]["B"] == q["total"]["B"] and p["total"]["u_B50"] == q["total"]["u_B50"]
    # u combined linearly: E_SE's and the total's u_num change by u(S_spin)'s change (to the 4 stored digits)
    du = p["S_spin"]["change_u"]
    assert float(p["E_SE"]["u_num_A"]) == pytest.approx(float(q["E_SE"]["u_num_A"]) + du, rel=2e-3)
    assert float(p["total"]["u_num_A_T_joint"]) == pytest.approx(float(q["total"]["u_num_A_T_joint"]) + du, rel=2e-3)
    assert p["largest_u_parts_of_A_T"]["S_spin"] == pytest.approx(p["S_spin"][NEW]["u"], rel=1e-12)
    unit_khz = Decimal(q["total"]["A_T_kHz"]) / Decimal(q["total"]["A_T"])
    assert abs(Decimal(p["total"]["change_kHz"]) - (Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"])) * unit_khz) < Decimal("1e-5")
    # the inputs S19 kept: S_HR (rule SP7's) and Q57 (rule QP2's), as S18 stored them
    assert p["S_HR"] == q["S_HR"] and p["Q57"] == q["Q57"]


def test_replace_rows_changes_the_3po_qb_and_1po_qc_parts_only():
    """Only the Q_B part named 3Po and the Q_C part named 1Po are replaced, with factor 1; the Q_D part named 3Po
    (counted twice) is not."""
    import s19_spin_pt10 as S19
    parts = [("3Po (Q_B)", "PT1", 1, -0.016, 1.3e-4), ("3Do (Q_B)", "PS7", 1, -0.00106, 5.7e-5),
             ("1Po (Q_C)", "PT1", 1, -0.057, 1.7e-7), ("3Po (Q_D)", "PS2", 2, -0.0024, 3.7e-5)]
    out = S19.replace_rows(parts, {"3Po": (-0.0159, 6.3e-5), "1Po": (-0.0571, 3.3e-7)})
    assert out == [("3Po (Q_B)", "PT10", 1, -0.0159, 6.3e-5), parts[1], ("1Po (Q_C)", "PT10", 1, -0.0571, 3.3e-7),
                   parts[3]]


def _pt10_tampered(d, what):
    if what == "the file is not PT10's":
        d["rule"] = "PT4"
    elif what == "one of PT10's checks fails":
        d["checks"]["(5) check D"][0] = False
    elif what == "PT10 has a check S19 does not know":
        d["checks"]["(6g) made up"] = [True, ""]
    elif what == "a row has no value":
        d["rows"]["1Po"]["value"] = None
    elif what == "a row's check (9) fails":
        d["rows"]["3Po"]["check9"] = False
    elif what == "a row's value is not its variant's":
        d["rows"]["3Po"]["value"] = -0.0159926
    elif what == "a row's variant is not its rule's choice":
        r = d["rows"]["3Po"]
        r["variant"], r["value"], r["u"] = "nuclear", r["variants"]["nuclear"]["value"], r["variants"]["nuclear"]["u"]
    elif what == "a variant's check (7) fails":
        d["rows"]["1Po"]["variants"]["nuclear"]["check7"] = False
    else:  # PT10's record of PT1's row is not PT1's stored row
        d["rows"]["3Po"]["pt1_value"]["value"] = -0.0159614745


@pytest.mark.parametrize("what", ["the file is not PT10's", "one of PT10's checks fails",
                                  "PT10 has a check S19 does not know", "a row has no value",
                                  "a row's check (9) fails", "a row's value is not its variant's",
                                  "a row's variant is not its rule's choice", "a variant's check (7) fails",
                                  "PT10's record of PT1 is not PT1's"])
def test_s19_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S19 = s19_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "pt10_value.json").read_text())
    _pt10_tampered(d, what)
    (tmp_path / "pt10_value.json").write_text(json.dumps(d))
    rc, text = run_quiet(S19, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s19_values.json").exists() and not (tmp_path / "s19_values_output.txt").exists()


@pytest.mark.slow  # runs all of S19
def test_s19_writes_nothing_when_s18s_stored_parts_differ(tmp_path, monkeypatch):
    S19 = s19_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s18_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][CUR]["parts"][1]["value"] += 1e-9  # not what S11's functions and PS7's row give
    (tmp_path / "s18_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S19, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert ("(3) S18's stored parts and S_spin are reproduced; one 3Po (Q_B) and one 1Po (Q_C) part, PT1's x1; only "
            "they change: FAIL") in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s19_values.json").exists()


def test_s19_output_lists_2_3P_only():
    text = (W5 / "s19_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Po (Q_B)   PT10 x1: -0.015992641179 (u 6.29e-05) | PT1 x1: -0.015961474493 (u 1.29e-04)" in text
    assert "1Po (Q_C)   PT10 x1: -0.057030349120 (u 3.32e-07) | PT1 x1: -0.057030328319 (u 1.75e-07)" in text
    assert "3Do (Q_B)   PS7 x1: -0.001059056158 (u 5.71e-05) | PS7 x1: -0.001059056158 (u 5.71e-05)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
