"""Tests of rule S21 (rule S20 for 2^3P with rule PQ2's 3Fo (Q_D) spin row in S_spin in place of PS6's, still counted
twice, helium/w5/s21_spin_pq2.py). W5 run 83. S21 only reads committed values; a run of all of it takes about 5 s, so
only two tests run all of it in the fast set, and the one that tampers with S20's stored parts is marked slow. A
failure of guard (1) stops S21 before any evaluation, so those tests are fast."""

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

INPUTS = (["pt1_value.json", "pt10_value.json", "pq1_value.json", "ps1_value.json", "ps2_value.json",
           "ps3_value.json", "ps5_value.json", "ps6_value.json", "ps7_value.json", "sp7_value.json"]
          + [f"s{k}_values.json" for k in range(5, 21)])
NEW, CUR = "S21 (rule PQ2's 3Fo (Q_D) row)", "S20 (rule PQ1's 3Po (Q_D) row)"
ORDER = ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)", "3Do (Q_D)", "3Fo (Q_D)"]
RA_KEY = "RA (PQ2's reading, reported as its use clause asks; not a guard)"


def load(name):
    return json.loads((W5 / name).read_text())


def s21_tmp(tmp_path, monkeypatch, with_pq2=True):
    import s21_spin_pq2 as S21
    for name in INPUTS + (["pq2_value.json"] if with_pq2 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S21, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a test file that imported it earlier in the same
    # process leaves mpmath at the precision conftest.py restores (W5 run 80, NOTES 89g)
    monkeypatch.setattr(S21.mp.mp, "dps", 40)
    return S21


def run_quiet(S21, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S21.main(argv)
    return rc, out.getvalue()


def test_s21_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S21 = s21_tmp(tmp_path, monkeypatch)
    assert run_quiet(S21, [])[0] == 0
    for name in ("s21_values.json", "s21_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s21_dry_run_writes_nothing(tmp_path, monkeypatch):
    S21 = s21_tmp(tmp_path, monkeypatch, with_pq2=False)
    rc, text = run_quiet(S21, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "PQ2 x2: -0.000610000000 (u 7.00e-06)" in text
    assert not (tmp_path / "s21_values.json").exists() and not (tmp_path / "s21_values_output.txt").exists()


def test_s_spin_by_hand_from_the_committed_files():
    """S_spin of 2^3P redone without S21's, S20's, S19's, S18's, S17's, S16's, S15's or S11's code: PT10's 3Po and 1Po,
    PS7's 3Do and PS1's 1Do (Q_B and Q_C, once), PQ1's 3Po, PS2's 3Do and PQ2's 3Fo of Q_D (twice), u added linearly;
    it differs from S20's by 2 x (PQ2 - PS6) for the 3Fo (Q_D) row; RA and the use clause formed again by hand."""
    s21, s20, pq2, pq1, pt10, ps1, ps2, ps6, ps7 = (load(n) for n in (
        "s21_values.json", "s20_values.json", "pq2_value.json", "pq1_value.json", "pt10_value.json", "ps1_value.json",
        "ps2_value.json", "ps6_value.json", "ps7_value.json"))
    assert s21["rule"] == "S21" and s21["all_guards_pass"] is True and all(s21["guards"].values())
    assert len(s21["guards"]) == 28
    assert pq2["rule"] == "PQ2" and pq2["row"] == "3Fo (Q_D)" and len(pq2["checks"]) == 9
    assert all(c[0] is True for c in pq2["checks"].values())
    x = pq2["result"]
    rows = [(pt10["rows"]["3Po"], 1), (ps7, 1), (pt10["rows"]["1Po"], 1), (ps1["rows"]["1Do"], 1),
            (pq1["result"], 2), (ps2["rows"]["3Do"], 2), (x, 2)]
    v = math.fsum(f * r["value"] for r, f in rows)
    u = math.fsum(f * r["u"] for r, f in rows)
    s = s21["values"]["2^3P"]["S_spin"]
    assert s[NEW]["value"] == pytest.approx(v, rel=1e-15) and s[NEW]["u"] == pytest.approx(u, rel=1e-15)
    assert [p["row"] for p in s[NEW]["parts"]] == ORDER == [p["row"] for p in s[CUR]["parts"]]
    assert [(p["rule"], p["factor"]) for p in s[NEW]["parts"]] == [
        ("PT10", 1), ("PS7", 1), ("PT10", 1), ("PS1", 1), ("PQ1", 2), ("PS2", 2), ("PQ2", 2)]
    assert s[NEW]["parts"][:6] == s[CUR]["parts"][:6]
    assert s[NEW]["parts"][6] == {"row": "3Fo (Q_D)", "rule": "PQ2", "factor": 2, "value": x["value"], "u": x["u"]}
    assert s[CUR]["parts"][6] == {"row": "3Fo (Q_D)", "rule": "PS6", "factor": 2, "value": ps6["value"], "u": ps6["u"]}
    # PQ2's record of PS6's row, which guard (1) reads, is PS6's stored row
    assert x["ps6_value"] == ps6["value"] and x["ps6_u"] == ps6["u"]
    st20 = s20["values"]["2^3P"]["S_spin"][CUR]
    assert s[CUR] == {"value": st20["value"], "u": st20["u"], "parts": st20["parts"]}
    assert s["change"] == pytest.approx(2 * (x["value"] - ps6["value"]), rel=1e-9, abs=1e-17)
    assert s["change_u"] == pytest.approx(2 * (x["u"] - ps6["u"]), rel=1e-9, abs=1e-17)
    assert s["rule PQ2 as stored (the 3Fo (Q_D) row, counted twice)"] == {"value": x["value"], "u": x["u"]}
    assert s["replaced 3Fo (Q_D) row (rule PS6)"] == {"value": ps6["value"], "u": ps6["u"]}
    ra = s[RA_KEY]
    d, uu = x["value"] - ps6["value"], x["u"] + ps6["u"]
    assert ra == {"RA": "consistent" if abs(d) <= uu else "inconsistent", "RA_stored": x["RA"], "PQ2_minus_PS6": d,
                  "u_PQ2_plus_u_PS6": uu, "u_PQ2_below_u_PS6": x["u"] < ps6["u"]}
    assert ra["RA"] == ra["RA_stored"] == "consistent"
    # PQ2's use clause (guard 1): its u below PS6's, as formed again and as PQ2 recorded it
    assert ra["u_PQ2_below_u_PS6"] is True and x["u_below_ps6"] is True


def test_s21_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S20's by S21's change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S20's, exactly; S_HR and Q57 are S20's; 2^3S and He+ are not touched."""
    s21, s20, s7 = load("s21_values.json"), load("s20_values.json"), load("s7_values.json")
    assert s21["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s21["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s21["values"]["2^3P"], s20["values"]["2^3P"]
    assert p["replaces_rule"] == "S20"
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
    # the inputs S21 kept: S_HR (rule SP7's) and Q57 (rule QP2's), as S20 stored them
    assert p["S_HR"] == q["S_HR"] and p["Q57"] == q["Q57"]


def test_replace_row_changes_the_3fo_qd_part_only():
    """Only the Q_D part named 3Fo is replaced, still with factor 2; the other Q_D parts and the Q_B parts are not."""
    import s21_spin_pq2 as S21
    parts = [("3Po (Q_B)", "PT10", 1, -0.016, 6.3e-5), ("3Po (Q_D)", "PQ1", 2, -0.00242, 6.1e-6),
             ("3Do (Q_D)", "PS2", 2, -1.3e-5, 2.5e-6), ("3Fo (Q_D)", "PS6", 2, -0.00046, 5.2e-5)]
    out = S21.replace_row(parts, (-0.00049, 3.9e-6))
    assert out == [parts[0], parts[1], parts[2], ("3Fo (Q_D)", "PQ2", 2, -0.00049, 3.9e-6)]


def test_ra_of_at_the_edge():
    """RA formed again as PQ2's rule forms it: 'consistent' when |PQ2 - PS6| <= u(PQ2) + u(PS6), the edge included."""
    import s21_spin_pq2 as S21
    assert S21.ra_of(-0.5, 0.25, 0.0, 0.25) == "consistent"
    assert S21.ra_of(-0.5, 0.25, 0.0, 0.2) == "inconsistent"
    assert S21.ra_of(0.5, 0.25, 0.0, 0.2) == "inconsistent"
    # the use clause's test in ra_record: strictly below
    assert S21.ra_record(0.0, 0.25, 0.0, 0.25, None)["u_PQ2_below_u_PS6"] is False
    assert S21.ra_record(0.0, 0.2, 0.0, 0.25, None)["u_PQ2_below_u_PS6"] is True


def _pq2_tampered(d, what):
    r = d["result"]
    if what == "the file is not PQ2's":
        d["rule"] = "PQ1"
    elif what == "the row is not 3Fo (Q_D)":
        d["row"] = "3Po (Q_D)"
    elif what == "one of PQ2's checks fails":
        d["checks"]["(6) check E"][0] = False
    elif what == "PQ2 has a check S21 does not know":
        d["checks"]["(10) made up"] = [True, ""]
    elif what == "the row has no value":
        r["value"] = None
    elif what == "the value is not its candidate":
        r["value"] = -0.0004919
    elif what == "u is not positive":
        r["u"] = r["candidate_u"] = 0.0
    elif what == "PQ2's record of PS6 is not PS6's":
        r["ps6_value"] = -0.00045696897
    elif what == "RA is not PQ2's own reading":
        r["RA"] = "inconsistent"
    elif what == "RA was not formed":
        r["RA"] = None
    elif what == "PQ2's own record says its u is not below PS6's":
        r["u_below_ps6"] = False
    else:  # u not below PS6's, formed again (PQ2's record left as it was)
        r["u"] = r["candidate_u"] = 6.0e-5


@pytest.mark.parametrize("what", ["the file is not PQ2's", "the row is not 3Fo (Q_D)", "one of PQ2's checks fails",
                                  "PQ2 has a check S21 does not know", "the row has no value",
                                  "the value is not its candidate", "u is not positive",
                                  "PQ2's record of PS6 is not PS6's", "RA is not PQ2's own reading",
                                  "RA was not formed", "PQ2's own record says its u is not below PS6's",
                                  "u is not below PS6's, formed again"])
def test_s21_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S21 = s21_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "pq2_value.json").read_text())
    _pq2_tampered(d, what)
    (tmp_path / "pq2_value.json").write_text(json.dumps(d))
    rc, text = run_quiet(S21, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s21_values.json").exists() and not (tmp_path / "s21_values_output.txt").exists()
    if what.startswith("PQ2's own record says") or what.startswith("u is not below"):
        # only the use clause fails: the file is otherwise what PQ2 wrote
        assert text.count("FAIL") == 1
        assert "(1) PQ2's use clause is met: u(PQ2) < u(PS6), formed again, and PQ2's u_below_ps6 is True: FAIL" in text


@pytest.mark.slow  # runs all of S21
def test_s21_writes_nothing_when_s20s_stored_parts_differ(tmp_path, monkeypatch):
    S21 = s21_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s20_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][CUR]["parts"][6]["value"] += 1e-9  # not what S11's functions and PS6's row give
    (tmp_path / "s20_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S21, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert "(3) S20's stored parts and S_spin are reproduced; one 3Fo (Q_D) part, PS6's x2; only it changes: FAIL" in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s21_values.json").exists()


def test_s21_output_lists_2_3P_only():
    text = (W5 / "s21_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Fo (Q_D)   PQ2 x2: -0.000491933696 (u 3.93e-06) | PS6 x2: -0.000456968967 (u 5.20e-05)" in text
    assert "3Po (Q_D)   PQ1 x2: -0.002424650901 (u 6.09e-06) | PQ1 x2: -0.002424650901 (u 6.09e-06)" in text
    assert "3Po (Q_B)   PT10 x1: -0.015992641179 (u 6.29e-05) | PT10 x1: -0.015992641179 (u 6.29e-05)" in text
    assert "RA (PQ2's reading, reported as its use clause asks; not a guard): consistent (as stored: consistent)" in text
    assert "u(PQ2) < u(PS6) (PQ2's use clause, guard 1): True" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
