"""Tests of rule S15 (rule S14 for 2^3P with rule PS3's 3Fo (Q_D) spin row in S_spin, helium/w5/s15_spin_ps3.py).
W5 run 65. S15 only reads committed values, but a run of all of it takes about 4 to 8 s, so the tests that run all of
it beyond the first two are marked slow."""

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

INPUTS = ["ps2_value.json", "ps1_value.json", "sp7_value.json"] + [f"s{k}_values.json" for k in range(5, 15)]
NEW, CUR = "S15 (rule PS3's 3Fo row)", "rule S11 (as S12 to S14)"
ORDER = ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)", "3Do (Q_D)", "3Fo (Q_D)"]


def load(name):
    return json.loads((W5 / name).read_text())


def s15_tmp(tmp_path, monkeypatch, with_ps3=True):
    import s15_spin_ps3 as S15
    for name in INPUTS + (["ps3_value.json"] if with_ps3 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S15, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a later rule's test file that imported it earlier in
    # the same process leaves mpmath at the precision conftest.py restores (W5 run 81, as run 80 for S19 and S20)
    monkeypatch.setattr(S15.mp.mp, "dps", 40)
    return S15


def run_quiet(S15, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S15.main(argv)
    return rc, out.getvalue()


def test_s15_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S15 = s15_tmp(tmp_path, monkeypatch)
    assert run_quiet(S15, [])[0] == 0
    for name in ("s15_values.json", "s15_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s15_dry_run_writes_nothing(tmp_path, monkeypatch):
    S15 = s15_tmp(tmp_path, monkeypatch, with_ps3=False)
    rc, text = run_quiet(S15, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "PS3 x2: -0.000500000000 (u 1.00e-05)" in text  # the made-up row
    assert not (tmp_path / "s15_values.json").exists() and not (tmp_path / "s15_values_output.txt").exists()


def test_s_spin_by_hand_from_the_committed_files():
    """S_spin of 2^3P redone without S15's or S11's code: PT1's 3Po and 1Po, PS1's 3Do and 1Do, PS2's 3Po and 3Do of
    Q_D and PS3's 3Fo of Q_D, the Q_D rows twice, u added linearly; it differs from S14's by 2 (PS3 - PS2)."""
    s15, s14, pt1, ps1, ps2, ps3 = (load(n) for n in ("s15_values.json", "s14_values.json", "pt1_value.json",
                                                      "ps1_value.json", "ps2_value.json", "ps3_value.json"))
    assert s15["rule"] == "S15" and s15["all_guards_pass"] is True and all(s15["guards"].values())
    assert ps3["rule"] == "PS3" and ps3["has_value"] is True and len(ps3["checks"]) == 7
    assert all(c is True for c in ps3["checks"].values())
    rows = [(pt1["rows"]["3Po"], 1), (ps1["rows"]["3Do"], 1), (pt1["rows"]["1Po"], 1), (ps1["rows"]["1Do"], 1),
            (ps2["rows"]["3Po"], 2), (ps2["rows"]["3Do"], 2), (ps3, 2)]
    v = math.fsum(f * r["value"] for r, f in rows)
    u = math.fsum(f * r["u"] for r, f in rows)
    s = s15["values"]["2^3P"]["S_spin"]
    assert s[NEW]["value"] == v and s[NEW]["u"] == u
    assert [p["row"] for p in s[NEW]["parts"]] == ORDER == [p["row"] for p in s[CUR]["parts"]]
    assert [(p["rule"], p["factor"]) for p in s[NEW]["parts"]] == [
        ("PT1", 1), ("PS1", 1), ("PT1", 1), ("PS1", 1), ("PS2", 2), ("PS2", 2), ("PS3", 2)]
    assert s[NEW]["parts"][:6] == s[CUR]["parts"][:6]
    assert s[CUR]["parts"][6] == {"row": "3Fo (Q_D)", "rule": "PS2", "factor": 2, "value": ps2["rows"]["3Fo"]["value"],
                                  "u": ps2["rows"]["3Fo"]["u"]}
    st14 = s14["values"]["2^3P"]["S_spin"]["rule S11 (as S12, S13)"]
    assert s[CUR]["value"] == st14["value"] and s[CUR]["u"] == st14["u"]
    assert s["change"] == pytest.approx(2 * (ps3["value"] - ps2["rows"]["3Fo"]["value"]), rel=1e-9, abs=1e-17)
    assert s["change_u"] == pytest.approx(2 * (ps3["u"] - ps2["rows"]["3Fo"]["u"]), rel=1e-9, abs=1e-17)
    assert s["rule PS3 as stored (the 3Fo (Q_D) row, counted twice)"] == {"value": ps3["value"], "u": ps3["u"]}
    info = s["information (not a guard)"]
    assert info["u_PS3_below_u_PS2"] is True and abs(info["PS3_minus_PS2"]) < info["u_PS3_plus_u_PS2"]
    # PS3's own bookkeeping that guard (1) reads: u the sum of its four terms; its first row PS2's stored row
    p = ps3["parts"]
    assert ps3["u"] == p["basis"] + p["state"] + p["order"] + p["noise"]
    assert ps3["sequence"][0] == ps2["rows"]["3Fo"]["value"] and ps3["sequence"][-1] == ps3["value"]


def test_s15_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S14's by S15's change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S14's, exactly; S_HR and Q57 are S14's; 2^3S and He+ are not touched."""
    s15, s14, s7 = load("s15_values.json"), load("s14_values.json"), load("s7_values.json")
    assert s15["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s15["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s15["values"]["2^3P"], s14["values"]["2^3P"]
    assert p["replaces_rule"] == "S14"
    d = p["S_spin"]["dE_dS_spin"]
    assert d == {"E_SE": 1.0, "E_VP": 0.0, "E_rad2": 0.0, "E_rad3": 0.0, "total": 1.0}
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
    # the inputs S15 kept: S_HR (rule SP7's, as S14 used it) and Q57 (rule QP2's)
    assert p["S_HR"]["rule SP7 (as S14)"] == q["S_HR"]["S14 (rule SP7)"]
    assert p["Q57"]["rule QP2 (as S10 to S14)"] == q["Q57"]["rule QP2 (as S10 to S13)"]


def test_replace_row_changes_the_3fo_part_only():
    import s15_spin_ps3 as S15
    parts = [("3Po (Q_B)", "PT1", 1, -0.016, 1e-4), ("3Fo (Q_D)", "PS2", 2, -0.0004, 2e-4),
             ("3Do (Q_D)", "PS2", 2, -1e-5, 2e-6)]
    out = S15.replace_row(parts, (-0.00045, 9e-5))
    assert out == [parts[0], ("3Fo (Q_D)", "PS3", 2, -0.00045, 9e-5), parts[2]]


def _ps3_tampered(d, what):
    if what == "one of PS3's checks fails":
        d["checks"]["7_power_law"] = False
    elif what == "PS3 has no value":
        d["has_value"] = False
    elif what == "PS3's u is not the sum of its terms":
        d["u"] = 9.0e-5
    elif what == "PS3's first row is not PS2's":
        d["sequence"][0] = -0.000411
    else:  # its value is not its value row's
        d["value"] = -0.000445


@pytest.mark.parametrize("what", ["one of PS3's checks fails",
                                  pytest.param("PS3 has no value", marks=pytest.mark.slow),  # these run all of S15
                                  pytest.param("PS3's u is not the sum of its terms", marks=pytest.mark.slow),
                                  pytest.param("PS3's first row is not PS2's", marks=pytest.mark.slow),
                                  pytest.param("PS3's value is not its value row's", marks=pytest.mark.slow)])
def test_s15_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S15 = s15_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "ps3_value.json").read_text())
    _ps3_tampered(d, what)
    (tmp_path / "ps3_value.json").write_text(json.dumps(d))
    if what in ("PS3's u is not the sum of its terms", "PS3's value is not its value row's"):
        # As pushed, S15 puts NaN in place of a row that fails this part of guard (1), and mpmath stops on it with a
        # TypeError before any file is written (as rule S11 does, NOTES 54f); the rule was not changed afterwards.
        with pytest.raises(TypeError):
            run_quiet(S15, [])
    else:
        rc, text = run_quiet(S15, [])
        assert rc == 1 and "FAIL" in text and "No value (a guard failed)." in text
    assert not (tmp_path / "s15_values.json").exists() and not (tmp_path / "s15_values_output.txt").exists()


def test_s15_output_lists_2_3P_only():
    text = (W5 / "s15_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Fo (Q_D)   PS3 x2: -0.000444908521 (u 8.58e-05) | PS2 x2: -0.000411191181 (u 1.75e-04)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
