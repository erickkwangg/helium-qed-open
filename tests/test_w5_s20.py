"""Tests of rule S20 (rule S19 for 2^3P with rule PQ1's 3Po (Q_D) spin row in S_spin in place of PS2's, still counted
twice, helium/w5/s20_spin_pq1.py). W5 run 80. S20 only reads committed values; a run of all of it takes about 5 s, so
only two tests run all of it in the fast set, and the one that tampers with S19's stored parts is marked slow. A
failure of guard (1) stops S20 before any evaluation, so those tests are fast."""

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

INPUTS = (["pt1_value.json", "pt10_value.json", "ps1_value.json", "ps2_value.json", "ps3_value.json",
           "ps5_value.json", "ps6_value.json", "ps7_value.json", "sp7_value.json"]
          + [f"s{k}_values.json" for k in range(5, 20)])
NEW, CUR = "S20 (rule PQ1's 3Po (Q_D) row)", "S19 (rule PT10's 3Po and 1Po rows)"
ORDER = ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)", "3Do (Q_D)", "3Fo (Q_D)"]
RA_KEY = "RA (PQ1's reading, reported as its use clause asks; not a guard)"


def load(name):
    return json.loads((W5 / name).read_text())


def s20_tmp(tmp_path, monkeypatch, with_pq1=True):
    import s20_spin_pq1 as S20
    for name in INPUTS + (["pq1_value.json"] if with_pq1 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S20, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a test file that imported it earlier in the same
    # process leaves mpmath at the precision conftest.py restores (W5 run 80: S20's tests import S19's module)
    monkeypatch.setattr(S20.mp.mp, "dps", 40)
    return S20


def run_quiet(S20, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S20.main(argv)
    return rc, out.getvalue()


def test_s20_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S20 = s20_tmp(tmp_path, monkeypatch)
    assert run_quiet(S20, [])[0] == 0
    for name in ("s20_values.json", "s20_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s20_dry_run_writes_nothing(tmp_path, monkeypatch):
    S20 = s20_tmp(tmp_path, monkeypatch, with_pq1=False)
    rc, text = run_quiet(S20, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "PQ1 x2: -0.003100000000 (u 9.00e-06)" in text
    assert not (tmp_path / "s20_values.json").exists() and not (tmp_path / "s20_values_output.txt").exists()


def test_s_spin_by_hand_from_the_committed_files():
    """S_spin of 2^3P redone without S20's, S19's, S18's, S17's, S16's, S15's or S11's code: PT10's 3Po and 1Po, PS7's
    3Do and PS1's 1Do (Q_B and Q_C, once), PQ1's 3Po, PS2's 3Do and PS6's 3Fo of Q_D (twice), u added linearly; it
    differs from S19's by 2 x (PQ1 - PS2) for the 3Po (Q_D) row; RA formed again by hand."""
    s20, s19, pq1, pt10, ps1, ps2, ps6, ps7 = (load(n) for n in (
        "s20_values.json", "s19_values.json", "pq1_value.json", "pt10_value.json", "ps1_value.json", "ps2_value.json",
        "ps6_value.json", "ps7_value.json"))
    assert s20["rule"] == "S20" and s20["all_guards_pass"] is True and all(s20["guards"].values())
    assert len(s20["guards"]) == 25
    assert pq1["rule"] == "PQ1" and pq1["row"] == "3Po (Q_D)" and len(pq1["checks"]) == 9
    assert all(c[0] is True for c in pq1["checks"].values())
    x = pq1["result"]
    rows = [(pt10["rows"]["3Po"], 1), (ps7, 1), (pt10["rows"]["1Po"], 1), (ps1["rows"]["1Do"], 1),
            (x, 2), (ps2["rows"]["3Do"], 2), (ps6, 2)]
    v = math.fsum(f * r["value"] for r, f in rows)
    u = math.fsum(f * r["u"] for r, f in rows)
    s = s20["values"]["2^3P"]["S_spin"]
    assert s[NEW]["value"] == pytest.approx(v, rel=1e-15) and s[NEW]["u"] == pytest.approx(u, rel=1e-15)
    assert [p["row"] for p in s[NEW]["parts"]] == ORDER == [p["row"] for p in s[CUR]["parts"]]
    assert [(p["rule"], p["factor"]) for p in s[NEW]["parts"]] == [
        ("PT10", 1), ("PS7", 1), ("PT10", 1), ("PS1", 1), ("PQ1", 2), ("PS2", 2), ("PS6", 2)]
    assert s[NEW]["parts"][:4] == s[CUR]["parts"][:4] and s[NEW]["parts"][5:] == s[CUR]["parts"][5:]
    old = ps2["rows"]["3Po"]
    assert s[NEW]["parts"][4] == {"row": "3Po (Q_D)", "rule": "PQ1", "factor": 2, "value": x["value"], "u": x["u"]}
    assert s[CUR]["parts"][4] == {"row": "3Po (Q_D)", "rule": "PS2", "factor": 2, "value": old["value"], "u": old["u"]}
    # PQ1's record of PS2's row, which guard (1) reads, is PS2's stored row
    assert x["ps2_value"] == old["value"] and x["ps2_u"] == old["u"]
    st19 = s19["values"]["2^3P"]["S_spin"][CUR]
    assert s[CUR] == {"value": st19["value"], "u": st19["u"], "parts": st19["parts"]}
    assert s["change"] == pytest.approx(2 * (x["value"] - old["value"]), rel=1e-9, abs=1e-17)
    assert s["change_u"] == pytest.approx(2 * (x["u"] - old["u"]), rel=1e-9, abs=1e-17)
    assert s["rule PQ1 as stored (the 3Po (Q_D) row, counted twice)"] == {"value": x["value"], "u": x["u"]}
    assert s["replaced 3Po (Q_D) row (rule PS2)"] == {"value": old["value"], "u": old["u"]}
    ra = s[RA_KEY]
    d, uu = x["value"] - old["value"], x["u"] + old["u"]
    assert ra == {"RA": "consistent" if abs(d) <= uu else "inconsistent", "RA_stored": x["RA"], "PQ1_minus_PS2": d,
                  "u_PQ1_plus_u_PS2": uu, "u_PQ1_below_u_PS2": x["u"] < old["u"]}
    assert ra["RA"] == ra["RA_stored"] == "consistent" and ra["u_PQ1_below_u_PS2"] is True


def test_s20_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S19's by S20's change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S19's, exactly; S_HR and Q57 are S19's; 2^3S and He+ are not touched."""
    s20, s19, s7 = load("s20_values.json"), load("s19_values.json"), load("s7_values.json")
    assert s20["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s20["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s20["values"]["2^3P"], s19["values"]["2^3P"]
    assert p["replaces_rule"] == "S19"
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
    # the inputs S20 kept: S_HR (rule SP7's) and Q57 (rule QP2's), as S19 stored them
    assert p["S_HR"] == q["S_HR"] and p["Q57"] == q["Q57"]


def test_replace_row_changes_the_3po_qd_part_only():
    """Only the Q_D part named 3Po is replaced, still with factor 2; the Q_B part named 3Po (counted once) and the
    other Q_D parts are not."""
    import s20_spin_pq1 as S20
    parts = [("3Po (Q_B)", "PT10", 1, -0.016, 6.3e-5), ("3Po (Q_D)", "PS2", 2, -0.0024, 3.7e-5),
             ("3Do (Q_D)", "PS2", 2, -1.3e-5, 2.5e-6), ("3Fo (Q_D)", "PS6", 2, -0.00046, 5.2e-5)]
    out = S20.replace_row(parts, (-0.00242, 6.1e-6))
    assert out == [parts[0], ("3Po (Q_D)", "PQ1", 2, -0.00242, 6.1e-6), parts[2], parts[3]]


def test_ra_of_at_the_edge():
    """RA formed again as PQ1's rule forms it: 'consistent' when |PQ1 - PS2| <= u(PQ1) + u(PS2), the edge included."""
    import s20_spin_pq1 as S20
    assert S20.ra_of(-0.5, 0.25, 0.0, 0.25) == "consistent"
    assert S20.ra_of(-0.5, 0.25, 0.0, 0.2) == "inconsistent"
    assert S20.ra_of(0.5, 0.25, 0.0, 0.2) == "inconsistent"


def _pq1_tampered(d, what):
    r = d["result"]
    if what == "the file is not PQ1's":
        d["rule"] = "PS2"
    elif what == "the row is not 3Po (Q_D)":
        d["row"] = "3Fo (Q_D)"
    elif what == "one of PQ1's checks fails":
        d["checks"]["(6) check E"][0] = False
    elif what == "PQ1 has a check S20 does not know":
        d["checks"]["(10) made up"] = [True, ""]
    elif what == "the row has no value":
        r["value"] = None
    elif what == "the value is not its candidate":
        r["value"] = -0.0024246
    elif what == "u is not positive":
        r["u"] = r["candidate_u"] = 0.0
    elif what == "PQ1's record of PS2 is not PS2's":
        r["ps2_value"] = -0.0023979709
    elif what == "RA is not PQ1's own reading":
        r["RA"] = "inconsistent"
    else:  # RA was not formed
        r["RA"] = None


@pytest.mark.parametrize("what", ["the file is not PQ1's", "the row is not 3Po (Q_D)", "one of PQ1's checks fails",
                                  "PQ1 has a check S20 does not know", "the row has no value",
                                  "the value is not its candidate", "u is not positive",
                                  "PQ1's record of PS2 is not PS2's", "RA is not PQ1's own reading",
                                  "RA was not formed"])
def test_s20_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S20 = s20_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "pq1_value.json").read_text())
    _pq1_tampered(d, what)
    (tmp_path / "pq1_value.json").write_text(json.dumps(d))
    rc, text = run_quiet(S20, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s20_values.json").exists() and not (tmp_path / "s20_values_output.txt").exists()


@pytest.mark.slow  # runs all of S20
def test_s20_writes_nothing_when_s19s_stored_parts_differ(tmp_path, monkeypatch):
    S20 = s20_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s19_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][CUR]["parts"][5]["value"] += 1e-9  # not what S11's functions and PS2's row give
    (tmp_path / "s19_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S20, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert "(3) S19's stored parts and S_spin are reproduced; one 3Po (Q_D) part, PS2's x2; only it changes: FAIL" in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s20_values.json").exists()


def test_s20_output_lists_2_3P_only():
    text = (W5 / "s20_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Po (Q_D)   PQ1 x2: -0.002424650901 (u 6.09e-06) | PS2 x2: -0.002397970948 (u 3.74e-05)" in text
    assert "3Po (Q_B)   PT10 x1: -0.015992641179 (u 6.29e-05) | PT10 x1: -0.015992641179 (u 6.29e-05)" in text
    assert "3Fo (Q_D)   PS6 x2: -0.000456968967 (u 5.20e-05) | PS6 x2: -0.000456968967 (u 5.20e-05)" in text
    assert "RA (PQ1's reading, reported as its use clause asks; not a guard): consistent (as stored: consistent)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
