"""Tests of rule S16 (rule S15 for 2^3P with rule PS5's 3Fo (Q_D) spin row in S_spin in place of PS3's,
helium/w5/s16_spin_ps5.py). W5 run 66. S16 only reads committed values; a run of all of it takes about 5 s, so only
two tests run all of it in the fast set, and the one that tampers with S15's stored parts is marked slow. A failure of
guard (1) stops S16 before any evaluation, so those tests are fast."""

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

INPUTS = (["ps1_value.json", "ps2_value.json", "ps3_value.json", "ps4_value.json", "sp7_value.json"]
          + [f"s{k}_values.json" for k in range(5, 16)])
NEW, CUR = "S16 (rule PS5's 3Fo row)", "S15 (rule PS3's 3Fo row)"
ORDER = ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)", "3Do (Q_D)", "3Fo (Q_D)"]


def load(name):
    return json.loads((W5 / name).read_text())


def s16_tmp(tmp_path, monkeypatch, with_ps5=True):
    import s16_spin_ps5 as S16
    for name in INPUTS + (["ps5_value.json"] if with_ps5 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S16, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a later rule's test file that imported it earlier in
    # the same process leaves mpmath at the precision conftest.py restores (W5 run 81, as run 80 for S19 and S20)
    monkeypatch.setattr(S16.mp.mp, "dps", 40)
    return S16


def run_quiet(S16, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S16.main(argv)
    return rc, out.getvalue()


def test_s16_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S16 = s16_tmp(tmp_path, monkeypatch)
    assert run_quiet(S16, [])[0] == 0
    for name in ("s16_values.json", "s16_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s16_dry_run_writes_nothing(tmp_path, monkeypatch):
    S16 = s16_tmp(tmp_path, monkeypatch, with_ps5=False)
    rc, text = run_quiet(S16, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "PS5 x2: -0.000520000000 (u 2.00e-05)" in text  # the made-up row
    assert not (tmp_path / "s16_values.json").exists() and not (tmp_path / "s16_values_output.txt").exists()


def test_s_spin_by_hand_from_the_committed_files():
    """S_spin of 2^3P redone without S16's, S15's or S11's code: PT1's 3Po and 1Po, PS1's 3Do and 1Do, PS2's 3Po and
    3Do of Q_D and PS5's 3Fo of Q_D, the Q_D rows twice, u added linearly; it differs from S15's by 2 (PS5 - PS3)."""
    s16, s15, pt1, ps1, ps2, ps3, ps5 = (load(n) for n in (
        "s16_values.json", "s15_values.json", "pt1_value.json", "ps1_value.json", "ps2_value.json", "ps3_value.json",
        "ps5_value.json"))
    assert s16["rule"] == "S16" and s16["all_guards_pass"] is True and all(s16["guards"].values())
    assert len(s16["guards"]) == 23
    assert ps5["rule"] == "PS5" and ps5["has_value"] is True and len(ps5["checks"]) == 7
    assert all(c is True for c in ps5["checks"].values())
    rows = [(pt1["rows"]["3Po"], 1), (ps1["rows"]["3Do"], 1), (pt1["rows"]["1Po"], 1), (ps1["rows"]["1Do"], 1),
            (ps2["rows"]["3Po"], 2), (ps2["rows"]["3Do"], 2), (ps5, 2)]
    v = math.fsum(f * r["value"] for r, f in rows)
    u = math.fsum(f * r["u"] for r, f in rows)
    s = s16["values"]["2^3P"]["S_spin"]
    assert s[NEW]["value"] == pytest.approx(v, rel=1e-15) and s[NEW]["u"] == pytest.approx(u, rel=1e-15)
    assert [p["row"] for p in s[NEW]["parts"]] == ORDER == [p["row"] for p in s[CUR]["parts"]]
    assert [(p["rule"], p["factor"]) for p in s[NEW]["parts"]] == [
        ("PT1", 1), ("PS1", 1), ("PT1", 1), ("PS1", 1), ("PS2", 2), ("PS2", 2), ("PS5", 2)]
    assert s[NEW]["parts"][:6] == s[CUR]["parts"][:6]
    assert s[NEW]["parts"][6] == {"row": "3Fo (Q_D)", "rule": "PS5", "factor": 2, "value": ps5["value"], "u": ps5["u"]}
    assert s[CUR]["parts"][6] == {"row": "3Fo (Q_D)", "rule": "PS3", "factor": 2, "value": ps3["value"], "u": ps3["u"]}
    st15 = s15["values"]["2^3P"]["S_spin"][CUR]
    assert s[CUR] == {"value": st15["value"], "u": st15["u"], "parts": st15["parts"]}
    assert s["change"] == pytest.approx(2 * (ps5["value"] - ps3["value"]), rel=1e-9, abs=1e-17)
    assert s["change_u"] == pytest.approx(2 * (ps5["u"] - ps3["u"]), rel=1e-9, abs=1e-17)
    assert s["rule PS5 as stored (the 3Fo (Q_D) row, counted twice)"] == {"value": ps5["value"], "u": ps5["u"]}
    assert s["replaced 3Fo (Q_D) row (rule PS3)"] == {"value": ps3["value"], "u": ps3["u"]}
    info = s["information (not a guard)"]
    assert info["u_PS5_below_u_PS3"] is True and abs(info["PS5_minus_PS3"]) < info["u_PS5_plus_u_PS3"]
    # PS5's own bookkeeping that guard (1) reads: u the sum of its four terms; its state term PS4's, its order term
    # PS3's; its sequence PS4's plus its value, with PS3's value third-last
    ps4 = load("ps4_value.json")
    p = ps5["parts"]
    assert ps5["u"] == p["basis"] + p["state"] + p["order"] + p["noise"]
    assert p["state"] == ps4["parts"]["state"] and p["order"] == ps3["parts"]["order"]
    assert ps5["sequence"] == ps4["sequence"] + [ps5["value"]] and ps5["sequence"][-3] == ps3["value"]


def test_s16_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S15's by S16's change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S15's, exactly; S_HR and Q57 are S15's; 2^3S and He+ are not touched."""
    s16, s15, s7 = load("s16_values.json"), load("s15_values.json"), load("s7_values.json")
    assert s16["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s16["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s16["values"]["2^3P"], s15["values"]["2^3P"]
    assert p["replaces_rule"] == "S15"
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
    # the inputs S16 kept: S_HR (rule SP7's) and Q57 (rule QP2's), as S15 stored them
    assert p["S_HR"] == q["S_HR"] and p["Q57"] == q["Q57"]


def test_replace_row_changes_the_3fo_part_only():
    import s16_spin_ps5 as S16
    parts = [("3Po (Q_B)", "PT1", 1, -0.016, 1e-4), ("3Fo (Q_D)", "PS3", 2, -0.00044, 9e-5),
             ("3Do (Q_D)", "PS2", 2, -1e-5, 2e-6)]
    out = S16.replace_row(parts, (-0.00045, 6e-5))
    assert out == [parts[0], ("3Fo (Q_D)", "PS5", 2, -0.00045, 6e-5), parts[2]]


def _ps5_tampered(d, what):
    if what == "one of PS5's checks fails":
        d["checks"]["7_power_law"] = False
    elif what == "PS5 has no value":
        d["has_value"] = False
    elif what == "PS5's u is not the sum of its terms":
        d["u"] = 6.0e-5
    elif what == "PS5's value is not its value row's":
        d["value"] = -0.000454
    elif what == "PS5's state term is not PS4's":
        d["parts"]["state"] = 5.0e-9
        d["u"] = d["parts"]["basis"] + d["parts"]["state"] + d["parts"]["order"] + d["parts"]["noise"]
    elif what == "PS5's sequence is not PS4's plus its value":
        d["sequence"][2] = -0.000432
    else:  # the value it records as PS4's is not PS4's
        d["ps4_value"]["u"] = 7.0e-5


@pytest.mark.parametrize("what", ["one of PS5's checks fails", "PS5 has no value", "PS5's u is not the sum of its terms",
                                  "PS5's value is not its value row's", "PS5's state term is not PS4's",
                                  "PS5's sequence is not PS4's plus its value", "PS5's record of PS4 is not PS4's"])
def test_s16_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S16 = s16_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "ps5_value.json").read_text())
    _ps5_tampered(d, what)
    (tmp_path / "ps5_value.json").write_text(json.dumps(d))
    rc, text = run_quiet(S16, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s16_values.json").exists() and not (tmp_path / "s16_values_output.txt").exists()


@pytest.mark.slow  # runs all of S16
def test_s16_writes_nothing_when_s15s_stored_parts_differ(tmp_path, monkeypatch):
    S16 = s16_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s15_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][CUR]["parts"][1]["value"] += 1e-9  # not what S11's functions and PS3's row give
    (tmp_path / "s15_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S16, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert "(3) S15's stored parts and S_spin are reproduced; one 3Fo (Q_D) part, PS3's x2; only it changes: FAIL" in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s16_values.json").exists()


def test_s16_output_lists_2_3P_only():
    text = (W5 / "s16_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Fo (Q_D)   PS5 x2: -0.000453612949 (u 5.97e-05) | PS3 x2: -0.000444908521 (u 8.58e-05)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
