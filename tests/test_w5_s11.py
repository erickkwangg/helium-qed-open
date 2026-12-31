"""Tests of rule S11 (rules S5 to S10 with rule PT1's 3P^o and 1P^o spin rows of 2^3P in S_spin,
helium/w5/s11_spin_p.py). W5 run 45. Fast: S11 only reads committed values (a run takes about 5 s)."""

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

INPUTS = ["ps1_value.json", "ps2_value.json", "s5_values.json", "s6_values.json", "s7_values.json", "s8_values.json",
          "s9_values.json", "s10_values.json"]


def load(name):
    return json.loads((W5 / name).read_text())


def s11_tmp(tmp_path, monkeypatch, with_pt1=True):
    import s11_spin_p as S11
    for name in INPUTS + (["pt1_value.json"] if with_pt1 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S11, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a later rule's test file that imported it earlier in
    # the same process leaves mpmath at the precision conftest.py restores (W5 run 81, as run 80 for S19 and S20)
    monkeypatch.setattr(S11.mp.mp, "dps", 40)
    return S11


def run_quiet(S11, argv):
    with contextlib.redirect_stdout(io.StringIO()):
        return S11.main(argv)


def test_s11_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S11 = s11_tmp(tmp_path, monkeypatch)
    assert run_quiet(S11, []) == 0
    for name in ("s11_values.json", "s11_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s_spin_parts_recomputed_without_the_rules_code():
    """S_spin of 2^3P by hand from the committed rule files: S6's formula (NOTES 15e), u combined linearly."""
    s11, pt1, ps1, ps2 = load("s11_values.json"), load("pt1_value.json"), load("ps1_value.json"), load("ps2_value.json")
    assert s11["rule"] == "S11" and s11["all_guards_pass"] is True and all(s11["guards"].values())
    s = s11["values"]["2^3P"]["S_spin"]
    new = [(pt1["rows"]["3Po"], 1), (ps1["rows"]["3Do"], 1), (pt1["rows"]["1Po"], 1), (ps1["rows"]["1Do"], 1)]
    new += [(ps2["rows"][k], 2) for k in ("3Po", "3Do", "3Fo")]
    v = math.fsum(f * r["value"] for r, f in new)
    u = math.fsum(f * r["u"] for r, f in new)
    assert abs(s["S11"]["value"] - v) < 1e-15 and abs(s["S11"]["u"] - u) < 1e-15
    # the S_spin that rules S6 to S10 used: PS1's stored sum plus twice PS2's three rows (s6_se.spin_input's formula)
    old = s["S10 (rule S6's: rules PS1 and PS2)"]
    v6 = ps1["sum"]["value"] + 2 * sum(r["value"] for r in ps2["rows"].values())
    u6 = ps1["sum"]["u"] + 2 * sum(r["u"] for r in ps2["rows"].values())
    assert abs(old["value"] - v6) < 1e-15 and abs(old["u"] - u6) < 1e-15
    # the parts: only the 3P^o (Q_B) and 1P^o (Q_C) rows differ, and they are PT1's as PT1 states them
    differ = [a["row"] for a, b in zip(s["S11"]["parts"], old["parts"]) if a != b]
    assert differ == ["3Po (Q_B)", "1Po (Q_C)"]
    by_row = {p["row"]: p for p in s["S11"]["parts"]}
    for label, key in (("3Po (Q_B)", "3Po"), ("1Po (Q_C)", "1Po")):
        assert by_row[label]["rule"] == "PT1" and by_row[label]["factor"] == 1
        assert by_row[label]["value"] == pt1["rows"][key]["value"] and by_row[label]["u"] == pt1["rows"][key]["u"]
    assert [p["factor"] for p in s["S11"]["parts"]] == [1, 1, 1, 1, 2, 2, 2]
    assert abs(s["change"] - (s["S11"]["value"] - old["value"])) < 1e-15


def test_s11_changes_only_2_3P_e_se_and_total_through_s_spin():
    s11, s7, s10 = load("s11_values.json"), load("s7_values.json"), load("s10_values.json")
    assert s11["values"]["2^3S"].startswith("unchanged")
    assert s11["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    p, p10 = s11["values"]["2^3P"], s10["values"]["2^3P"]
    for t in ("E_VP", "E_rad2", "E_rad3"):
        assert p["terms"][t]["change"] == "0.0"
        assert p["terms"][t]["value"] == p["terms"][t]["replaces"] == p10["terms"][t]["value"]
        assert p["terms"][t]["u_num"] == p10["terms"][t]["u_num"]
    assert p["terms"]["E_SE"]["replaces"] == p10["E_SE"]["A"] and p["total"]["replaces_A_T"] == p10["total"]["A_T"]
    assert p["total"]["replaces_u_num_joint"] == p10["total"]["u_num_A_T_joint"]
    assert p["E_SE"]["B"] == p10["E_SE"]["B"] and p["E_SE"]["u_B"] == p10["E_SE"]["u_B"]
    assert p["Q57"]["rule QP2 (as S10)"] == p10["Q57"]["S10 (rule QP2)"]
    # S_spin enters E_SE and the total with coefficient 1: each changes by S_spin's change
    ds = Decimal(repr(p["S_spin"]["change"]))
    assert abs(Decimal(p["E_SE"]["A"]) - Decimal(p10["E_SE"]["A"]) - ds) < Decimal("1e-12")
    assert abs(Decimal(p["total"]["A_T"]) - Decimal(p10["total"]["A_T"]) - ds) < Decimal("1e-12")
    # u combined linearly with |dA/dS_spin| = 1: each u_num changes by u(S_spin)'s change (to the 4 stored digits)
    du = p["S_spin"]["S11"]["u"] - p["S_spin"]["S10 (rule S6's: rules PS1 and PS2)"]["u"]
    assert abs(float(p["E_SE"]["u_num_A"]) - (float(p10["E_SE"]["u_num_A"]) + du)) < 1e-6
    assert abs(float(p["total"]["u_num_A_T_joint"]) - (float(p10["total"]["u_num_A_T_joint"]) + du)) < 1e-6
    assert p["largest_u_parts_of_A_T"]["S_spin"] == pytest.approx(p["S_spin"]["S11"]["u"], rel=1e-12)
    # the kHz change uses rule S5's unit, as S10's A_T_kHz does
    unit_khz = Decimal(p10["total"]["A_T_kHz"]) / Decimal(p10["total"]["A_T"])
    assert abs(Decimal(p["total"]["change_kHz"]) - ds * unit_khz) < Decimal("1e-5")


def test_s11_split_guard_against_s6s_spin_input():
    """With PS1's rows in all four places S11's split gives rule S6's S_spin (guard 3), by S6's own function."""
    import s6_se as s6
    import s11_spin_p as S11
    ps1, ps2 = load("ps1_value.json"), load("ps2_value.json")
    (v6, u6), g = s6.spin_input("2^3P")
    assert all(g.values())
    v, u = S11.spin_sum(S11.spin_parts({}, ps1, ps2))
    assert abs(v - v6) <= 1e-12 * abs(v6) and abs(u - u6) <= 1e-12 * abs(u6)
    rows, g1 = S11.pt1_input()
    assert all(g1.values()) and sorted(rows) == ["1Po", "3Po"]


def test_s11_dry_run_writes_nothing(tmp_path, monkeypatch):
    S11 = s11_tmp(tmp_path, monkeypatch, with_pt1=False)
    assert run_quiet(S11, ["--dry-run"]) == 0
    assert not (tmp_path / "s11_values.json").exists() and not (tmp_path / "s11_values_output.txt").exists()


@pytest.mark.parametrize("what", ["global check", "variant check", "row check 9", "other variant's value"])
def test_s11_writes_nothing_for_a_pt1_file_that_fails_guard_1(tmp_path, monkeypatch, what):
    S11 = s11_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "pt1_value.json").read_text())
    if what == "global check":
        d["checks"]["(4) check C"][0] = False
    elif what == "variant check":
        d["rows"]["3Po"]["variants"]["full"]["check8"] = False
    elif what == "row check 9":
        d["rows"]["3Po"]["check9"] = False
    else:
        d["rows"]["3Po"]["value"] = d["rows"]["3Po"]["variants"]["nuclear"]["value"]
    (tmp_path / "pt1_value.json").write_text(json.dumps(d))
    try:
        rc = run_quiet(S11, [])
    except TypeError:  # a row without a value is NaN; as in rule S10, the evaluation may stop on it
        rc = 1
    assert rc == 1
    assert not (tmp_path / "s11_values.json").exists() and not (tmp_path / "s11_values_output.txt").exists()
