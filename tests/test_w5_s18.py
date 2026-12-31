"""Tests of rule S18 (rule S17 for 2^3P with rule PS7's 3Do (Q_B) spin row in S_spin in place of PS1's,
helium/w5/s18_spin_ps7.py). W5 run 73. S18 only reads committed values; a run of all of it takes about 4 s, so only
two tests run all of it in the fast set, and the one that tampers with S17's stored parts is marked slow. A failure of
guard (1) stops S18 before any evaluation, so those tests are fast."""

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

INPUTS = (["ps1_value.json", "ps2_value.json", "ps3_value.json", "ps5_value.json", "ps6_value.json", "sp7_value.json"]
          + [f"s{k}_values.json" for k in range(5, 18)])
NEW, CUR = "S18 (rule PS7's 3Do row)", "S17 (rule PS6's 3Fo row)"
ORDER = ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)", "3Do (Q_D)", "3Fo (Q_D)"]


def load(name):
    return json.loads((W5 / name).read_text())


def s18_tmp(tmp_path, monkeypatch, with_ps7=True):
    import s18_spin_ps7 as S18
    for name in INPUTS + (["ps7_value.json"] if with_ps7 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S18, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a later rule's test file that imported it earlier in
    # the same process leaves mpmath at the precision conftest.py restores (W5 run 81, as run 80 for S19 and S20)
    monkeypatch.setattr(S18.mp.mp, "dps", 40)
    return S18


def run_quiet(S18, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S18.main(argv)
    return rc, out.getvalue()


def test_s18_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S18 = s18_tmp(tmp_path, monkeypatch)
    assert run_quiet(S18, [])[0] == 0
    for name in ("s18_values.json", "s18_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s18_dry_run_writes_nothing(tmp_path, monkeypatch):
    S18 = s18_tmp(tmp_path, monkeypatch, with_ps7=False)
    rc, text = run_quiet(S18, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "PS7 x1: -0.001250000000 (u 3.00e-05)" in text  # the made-up row
    assert not (tmp_path / "s18_values.json").exists() and not (tmp_path / "s18_values_output.txt").exists()


def test_s_spin_by_hand_from_the_committed_files():
    """S_spin of 2^3P redone without S18's, S17's, S16's, S15's or S11's code: PT1's 3Po and 1Po, PS7's 3Do and PS1's
    1Do (Q_B and Q_C, once), PS2's 3Po and 3Do of Q_D and PS6's 3Fo of Q_D (twice), u added linearly; it differs from
    S17's by PS7 - PS1, once."""
    s18, s17, pt1, ps1, ps2, ps6, ps7 = (load(n) for n in (
        "s18_values.json", "s17_values.json", "pt1_value.json", "ps1_value.json", "ps2_value.json", "ps6_value.json",
        "ps7_value.json"))
    assert s18["rule"] == "S18" and s18["all_guards_pass"] is True and all(s18["guards"].values())
    assert len(s18["guards"]) == 22
    assert ps7["rule"] == "PS7" and ps7["has_value"] is True and len(ps7["checks"]) == 7
    assert all(c is True for c in ps7["checks"].values())
    rows = [(pt1["rows"]["3Po"], 1), (ps7, 1), (pt1["rows"]["1Po"], 1), (ps1["rows"]["1Do"], 1),
            (ps2["rows"]["3Po"], 2), (ps2["rows"]["3Do"], 2), (ps6, 2)]
    v = math.fsum(f * r["value"] for r, f in rows)
    u = math.fsum(f * r["u"] for r, f in rows)
    s = s18["values"]["2^3P"]["S_spin"]
    assert s[NEW]["value"] == pytest.approx(v, rel=1e-15) and s[NEW]["u"] == pytest.approx(u, rel=1e-15)
    assert [p["row"] for p in s[NEW]["parts"]] == ORDER == [p["row"] for p in s[CUR]["parts"]]
    assert [(p["rule"], p["factor"]) for p in s[NEW]["parts"]] == [
        ("PT1", 1), ("PS7", 1), ("PT1", 1), ("PS1", 1), ("PS2", 2), ("PS2", 2), ("PS6", 2)]
    assert s[NEW]["parts"][0] == s[CUR]["parts"][0] and s[NEW]["parts"][2:] == s[CUR]["parts"][2:]
    assert s[NEW]["parts"][1] == {"row": "3Do (Q_B)", "rule": "PS7", "factor": 1, "value": ps7["value"], "u": ps7["u"]}
    p1 = ps1["rows"]["3Do"]
    assert s[CUR]["parts"][1] == {"row": "3Do (Q_B)", "rule": "PS1", "factor": 1, "value": p1["value"], "u": p1["u"]}
    st17 = s17["values"]["2^3P"]["S_spin"][CUR]
    assert s[CUR] == {"value": st17["value"], "u": st17["u"], "parts": st17["parts"]}
    assert s["change"] == pytest.approx(ps7["value"] - p1["value"], rel=1e-9, abs=1e-17)
    assert s["change_u"] == pytest.approx(ps7["u"] - p1["u"], rel=1e-9, abs=1e-17)
    assert s["rule PS7 as stored (the 3Do (Q_B) row, counted once)"] == {"value": ps7["value"], "u": ps7["u"]}
    assert s["replaced 3Do (Q_B) row (rule PS1)"] == {"value": p1["value"], "u": p1["u"]}
    info = s["information (not a guard)"]
    assert info["u_PS7_below_u_PS1"] is True and abs(info["PS7_minus_PS1"]) < info["u_PS7_plus_u_PS1"]
    # PS7's own bookkeeping that guard (1) reads: u the sum of its five terms; its basis term the largest tail; its
    # sequence five rows long, ending with its value and starting with PS1's stored 3D^o value (its check 5's row)
    p = ps7["parts"]
    assert ps7["u"] == p["basis"] + p["state"] + p["order"] + p["noise"] + p["half_asymmetry"]
    assert p["basis"] == max(p["twice_step"], p["one_over_omega_tail"], p["power_tail"])
    assert len(ps7["sequence"]) == 5 and ps7["sequence"][-1] == ps7["value"] == ps7["row_at_value_row"]
    assert ps7["sequence"][0] == p1["value"] == ps7["reproduction"]["ps1_row"] == ps7["reproduction"]["ps7_row"]


def test_s18_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S17's by S18's change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S17's, exactly; S_HR and Q57 are S17's; 2^3S and He+ are not touched."""
    s18, s17, s7 = load("s18_values.json"), load("s17_values.json"), load("s7_values.json")
    assert s18["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s18["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s18["values"]["2^3P"], s17["values"]["2^3P"]
    assert p["replaces_rule"] == "S17"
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
    # the inputs S18 kept: S_HR (rule SP7's) and Q57 (rule QP2's), as S17 stored them
    assert p["S_HR"] == q["S_HR"] and p["Q57"] == q["Q57"]


def test_replace_row_changes_the_3do_qb_part_only():
    """Only the Q_B part named 3Do is replaced, with factor 1; the Q_D part named 3Do (counted twice) is not."""
    import s18_spin_ps7 as S18
    parts = [("3Po (Q_B)", "PT1", 1, -0.016, 1e-4), ("3Do (Q_B)", "PS1", 1, -0.00103, 9.8e-5),
             ("3Do (Q_D)", "PS2", 2, -1e-5, 2e-6), ("3Fo (Q_D)", "PS6", 2, -0.00046, 5e-5)]
    out = S18.replace_row(parts, (-0.00106, 5.7e-5))
    assert out == [parts[0], ("3Do (Q_B)", "PS7", 1, -0.00106, 5.7e-5), parts[2], parts[3]]


def _ps7_tampered(d, what):
    if what == "one of PS7's checks fails":
        d["checks"]["7_power_law"] = False
    elif what == "PS7 has no value":
        d["has_value"] = False
    elif what == "PS7's u is not the sum of its terms":
        d["u"] = 5.7e-5
    elif what == "PS7's value is not its value row's":
        d["value"] = -0.001059
    elif what == "PS7's basis term is not its largest tail":
        d["parts"]["basis"] = d["parts"]["one_over_omega_tail"]
        p = d["parts"]
        d["u"] = p["basis"] + p["state"] + p["order"] + p["noise"] + p["half_asymmetry"]
    elif what == "PS7's sequence is not five rows":
        d["sequence"] = d["sequence"][1:]
    elif what == "PS7's first row is not PS1's":
        d["sequence"][0] = -0.001033171
    else:  # the row it records as PS1's is not PS1's stored 3D^o value
        d["reproduction"]["ps1_row"] = -0.001033171


@pytest.mark.parametrize("what", ["one of PS7's checks fails", "PS7 has no value", "PS7's u is not the sum of its terms",
                                  "PS7's value is not its value row's", "PS7's basis term is not its largest tail",
                                  "PS7's sequence is not five rows", "PS7's first row is not PS1's",
                                  "PS7's record of PS1 is not PS1's"])
def test_s18_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S18 = s18_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "ps7_value.json").read_text())
    _ps7_tampered(d, what)
    (tmp_path / "ps7_value.json").write_text(json.dumps(d))
    rc, text = run_quiet(S18, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s18_values.json").exists() and not (tmp_path / "s18_values_output.txt").exists()


@pytest.mark.slow  # runs all of S18
def test_s18_writes_nothing_when_s17s_stored_parts_differ(tmp_path, monkeypatch):
    S18 = s18_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s17_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][CUR]["parts"][6]["value"] += 1e-9  # not what S11's functions and PS6's row give
    (tmp_path / "s17_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S18, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert "(3) S17's stored parts and S_spin are reproduced; one 3Do (Q_B) part, PS1's x1; only it changes: FAIL" in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s18_values.json").exists()


def test_s18_output_lists_2_3P_only():
    text = (W5 / "s18_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Do (Q_B)   PS7 x1: -0.001059056158 (u 5.71e-05) | PS1 x1: -0.001033171427 (u 9.80e-05)" in text
    assert "3Fo (Q_D)   PS6 x2: -0.000456968967 (u 5.20e-05) | PS6 x2: -0.000456968967 (u 5.20e-05)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
