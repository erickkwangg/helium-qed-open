"""Tests of rule S24 (rule S23 for 2^3P with rule PQ3's 3F^o (Q_D) spin row in S_spin in place of PQ2's,
helium/w5/s24_spin_pq3.py). W5 run 92. S24 only reads committed values; a run of all of it takes about 9 s, so only
two tests run all of it in the fast set, and the one that tampers with S23's stored S_spin is marked slow. A failure
of guard (1) stops S24 before any evaluation, so those tests are fast."""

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

INPUTS = (["pq2_value.json", "pd1_value.json", "sp7_value.json"] + [f"s{k}_values.json" for k in range(5, 24)])
NEW = "S24 (rule PQ3's 3Fo (Q_D) row)"
CUR = "S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"  # the S_spin rule S23 used
E4_KEY = "S22 (rule EP1's E4)"
RA_KEY = "RA (PQ3's reading, reported as its use clause asks; not a guard)"
TEST_KEY = "the test of PQ2's tail (PQ3's verdict, reported as its use clause asks)"
USE_GUARD = ("(1) PQ3's use clause is met: u(PQ3) < u(PQ2) or the test 'fails', formed again; its use_allowed is True "
             "and its u_below_pq2 is u(PQ3) < u(PQ2)")
TEST_GUARD = ("(1) PQ3's test is formed ('holds' or 'fails') and equals the verdict formed again from its stored steps "
              "and limit, with T1 and T2 as stored")


def load(name):
    return json.loads((W5 / name).read_text())


def pq2_row():
    r = load("pq2_value.json")["result"]
    return r["value"], r["u"]


def s24_tmp(tmp_path, monkeypatch, with_pq3=True):
    import s24_spin_pq3 as S24
    for name in INPUTS + (["pq3_value.json"] if with_pq3 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S24, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a test file that imported it earlier in the same
    # process leaves mpmath at the precision conftest.py restores (W5 run 80, NOTES 89g)
    monkeypatch.setattr(S24.mp.mp, "dps", 40)
    return S24


def run_quiet(S24, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S24.main(argv)
    return rc, out.getvalue()


def test_s24_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S24 = s24_tmp(tmp_path, monkeypatch)
    assert run_quiet(S24, [])[0] == 0
    for name in ("s24_values.json", "s24_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s24_dry_run_writes_nothing(tmp_path, monkeypatch):
    S24 = s24_tmp(tmp_path, monkeypatch, with_pq3=False)
    rc, text = run_quiet(S24, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "3Fo (Q_D)   PQ3 x2: -0.000610000000 (u 2.00e-06) | PQ2 x2:" in text
    assert "The test of PQ2's tail: none (dry run); PQ3's use clause (guard 1), formed again: True" in text
    assert not (tmp_path / "s24_values.json").exists() and not (tmp_path / "s24_values_output.txt").exists()


def test_row_ra_verdict_and_use_clause_by_hand():
    """The row S24 uses is PQ3's stored value and u; the row replaced is PQ2's as its own file gives it; RA, the
    test's verdict (from PQ3's stored rows) and the use clause formed again by hand."""
    s24, pq3 = load("s24_values.json"), load("pq3_value.json")
    pv, pu = pq2_row()
    assert s24["rule"] == "S24" and s24["all_guards_pass"] is True and all(s24["guards"].values())
    assert len(s24["guards"]) == 33
    assert pq3["rule"] == "PQ3" and pq3["row"] == "3Fo (Q_D)" and len(pq3["checks"]) == 10
    assert all(c[0] is True for c in pq3["checks"].values())
    r = pq3["result"]
    s = s24["values"]["2^3P"]["S_spin"]
    assert s["rule PQ3 as stored (the 3Fo (Q_D) row, counted twice)"] == {"value": r["value"], "u": r["u"]}
    assert s["replaced 3Fo (Q_D) row (rule PQ2)"] == {"value": pv, "u": pu}
    assert (r["pq2_value"], r["pq2_u"]) == (pv, pu)
    # PQ3's value is its row at Omega_F = 8; PQ2's value is PQ3's stored row at Omega_F = 6
    assert r["value"] == r["rows"]["8"] and r["rows"]["6"] == pv
    d, uu = r["value"] - pv, r["u"] + pu
    assert s[RA_KEY] == {"RA": "consistent" if abs(d) <= uu else "inconsistent", "RA_stored": r["RA"],
                         "PQ3_minus_PQ2": d, "u_PQ3_plus_u_PQ2": uu, "u_PQ3_below_u_PQ2": r["u"] < pu}
    assert s[RA_KEY]["RA"] == s[RA_KEY]["RA_stored"] == "consistent"
    # the verdict by hand: the steps are the stored rows' differences; T1 and T2 as PQ3's rule states them
    v = {f: r["rows"][str(f)] for f in (5, 6, 7, 8)}
    steps = {f: v[f] - v[f - 1] for f in (6, 7, 8)}
    assert all(steps[f] == r["steps"][str(f)] for f in (6, 7, 8))
    t1 = steps[7] * steps[6] > 0 and steps[8] * steps[6] > 0 and abs(steps[8]) < abs(steps[7]) < abs(steps[6])
    lim = r["law_678"]["limit"]
    t2 = abs(lim - pv) <= pu
    assert t1 and t2 and r["test"] == "holds" and r["T1"] is True and r["T2"] is True
    assert s[TEST_KEY] == {"verdict": "holds", "verdict_formed_again": "holds", "T1": True, "T2": True,
                           "limit_678": lim, "limit_minus_PQ2": lim - pv, "u_PQ2": pu, "use": True}
    # PQ3's use clause (guard 1): its u below PQ2's (the test holds), formed again and as PQ3 recorded it
    assert r["u"] < pu and r["use_allowed"] is True and r["u_below_pq2"] is True


def test_spin_parts_by_hand():
    """S24's seven parts are S23's with the 3F^o (Q_D) part PQ3's (factor 2, rule PQ3), in the same order; S_spin is
    the sum of factor x value, u the sum of factor x u (linear), and the change is twice the row's."""
    s24, s23, pq3 = load("s24_values.json"), load("s23_values.json"), load("pq3_value.json")
    new, old = s24["values"]["2^3P"]["S_spin"][NEW], s24["values"]["2^3P"]["S_spin"][CUR]
    assert old == s23["values"]["2^3P"]["S_spin"][CUR]
    r = pq3["result"]
    want = [dict(p, rule="PQ3", factor=2, value=r["value"], u=r["u"]) if p["row"] == "3Fo (Q_D)" else p
            for p in old["parts"]]
    assert new["parts"] == want
    assert [p["row"] for p in new["parts"]] == ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)",
                                                "3Do (Q_D)", "3Fo (Q_D)"]
    assert [p["rule"] for p in new["parts"]] == ["PT10", "PD1", "PT10", "PD1", "PQ1", "PS2", "PQ3"]
    assert [p["factor"] for p in new["parts"]] == [1, 1, 1, 1, 2, 2, 2]
    assert new["value"] == math.fsum(p["factor"] * p["value"] for p in new["parts"])
    assert new["u"] == math.fsum(p["factor"] * p["u"] for p in new["parts"])
    s = s24["values"]["2^3P"]["S_spin"]
    assert s["change"] == new["value"] - old["value"] and s["change_u"] == new["u"] - old["u"]
    assert s["change"] == pytest.approx(2 * r["minus_pq2"], abs=1e-17)
    assert s["change_u"] == pytest.approx(2 * (r["u"] - r["pq2_u"]), abs=1e-18)


def test_s24_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S23's by the change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S23's, exactly; E4, S_HR and Q57 are S23's; 2^3S and He+ are not touched; u by hand."""
    s24, s23, s7 = load("s24_values.json"), load("s23_values.json"), load("s7_values.json")
    assert s24["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s24["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s24["values"]["2^3P"], s23["values"]["2^3P"]
    assert p["replaces_rule"] == "S23"
    s = p["S_spin"]
    assert s["dE_dS_spin"] == {"E_SE": 1.0, "E_VP": 0.0, "E_rad2": 0.0, "E_rad3": 0.0, "total": 1.0}
    ds = Decimal(repr(s[NEW]["value"])) - Decimal(repr(s[CUR]["value"]))
    assert abs(Decimal(p["E_SE"]["A"]) - Decimal(q["E_SE"]["A"]) - ds) < Decimal("2e-12")
    assert abs(Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"]) - ds) < Decimal("2e-12")
    assert p["terms"]["E_SE"]["replaces"] == q["terms"]["E_SE"]["value"]
    assert p["E_SE"]["A"] == p["terms"]["E_SE"]["value"]
    assert p["total"]["replaces_A_T"] == q["total"]["A_T"]
    assert p["total"]["replaces_u_num_joint"] == q["total"]["u_num_A_T_joint"]
    for t in ("E_VP", "E_rad2", "E_rad3"):
        assert p["terms"][t]["change"] == "0.0"
        assert p["terms"][t]["value"] == q["terms"][t]["value"] and p["terms"][t]["u_num"] == q["terms"][t]["u_num"]
    assert p["E_SE"]["B"] == q["E_SE"]["B"] and p["E_SE"]["u_B"] == q["E_SE"]["u_B"]
    assert p["total"]["B"] == q["total"]["B"] and p["total"]["u_B50"] == q["total"]["u_B50"]
    # the inputs S24 kept: EP1's E4, SP7's S_HR and QP2's Q57, as S23 stored them
    assert p["E4"] == {E4_KEY: q["E4"][E4_KEY]}
    assert p["S_HR"] == q["S_HR"] and p["Q57"] == q["Q57"]
    # u combined linearly, S_spin with coefficient 1: E_SE's u_num and the total's joint u_num change by the change
    # of u(S_spin) (the tolerance covers the stored four digits); S_spin's part of the joint u_num is u(S_spin)
    du = s["change_u"]
    assert float(p["terms"]["E_SE"]["u_num"]) == pytest.approx(float(q["terms"]["E_SE"]["u_num"]) + du, rel=2e-3)
    assert float(p["total"]["u_num_A_T_joint"]) == pytest.approx(float(q["total"]["u_num_A_T_joint"]) + du, rel=2e-3)
    assert p["largest_u_parts_of_A_T"]["S_spin"] == pytest.approx(s[NEW]["u"], rel=1e-12)
    unit_khz = Decimal(q["total"]["A_T_kHz"]) / Decimal(q["total"]["A_T"])
    change = (Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"])) * unit_khz
    assert abs(Decimal(p["total"]["change_kHz"]) - change) < Decimal("1e-5")


def test_ra_verdict_and_use_at_the_edges():
    """RA formed again as PQ3's rule forms it ('consistent' at the edge); the verdict from the steps and the limit
    (T2 at the edge holds; steps that stop falling or change sign fail T1; no limit fails T2); the use clause: u
    strictly below PQ2's, or a verdict 'fails'."""
    import s24_spin_pq3 as S24
    assert S24.ra_of(-0.5, 0.25, 0.0, 0.25) == "consistent"
    assert S24.ra_of(-0.5, 0.25, 0.0, 0.2) == "inconsistent"
    assert S24.ra_of(0.5, 0.25, 0.0, 0.2) == "inconsistent"
    assert S24.ra_record(0.0, 0.25, 0.0, 0.25, None)["u_PQ3_below_u_PQ2"] is False
    assert S24.ra_record(0.0, 0.2, 0.0, 0.25, None)["u_PQ3_below_u_PQ2"] is True
    assert S24.verdict_of((-3.0, -2.0, -1.0), -10.5, -10.0, 0.5) == (True, True, "holds")
    assert S24.verdict_of((-3.0, -2.0, -1.0), -10.5, -10.0, 0.4) == (True, False, "fails")
    assert S24.verdict_of((-3.0, -2.0, -2.0), -10.0, -10.0, 0.5) == (False, True, "fails")
    assert S24.verdict_of((-3.0, 2.0, -1.0), -10.0, -10.0, 0.5) == (False, True, "fails")
    assert S24.verdict_of((-3.0, -2.0, -1.0), None, -10.0, 0.5) == (True, False, "fails")
    assert S24.use_of(1.0, 2.0, "holds") is True and S24.use_of(2.0, 2.0, "holds") is False
    assert S24.use_of(3.0, 2.0, "fails") is True and S24.use_of(3.0, 2.0, "not formed") is False


def test_guard_1_allows_a_larger_u_when_the_test_fails(tmp_path, monkeypatch):
    """PQ3's clause allows the use with u above PQ2's if the test reads 'fails': a PQ3 file made consistent with a
    failing T2 (its limit moved beyond PQ2's u) and a larger u passes guard (1); the same file with the verdict left
    'holds' does not."""
    S24 = s24_tmp(tmp_path, monkeypatch)
    f = tmp_path / "pq3_value.json"
    d = json.loads(f.read_text())
    r = d["result"]
    pv, pu = pq2_row()
    r["law_678"]["limit"] = pv - 2 * pu
    r["u"] = r["candidate_u"] = 5.0e-6  # above PQ2's 3.93e-6; RA stays 'consistent'
    r["T2"], r["test"], r["u_below_pq2"], r["use_allowed"] = False, "fails", False, True
    f.write_text(json.dumps(d))
    got, g = S24.pq3_input()
    assert got is not None and all(g.values())
    assert got[1]["u_PQ3_below_u_PQ2"] is False and got[2]["verdict"] == "fails" and got[2]["use"] is True
    r["test"], r["T2"] = "holds", True  # the verdict no longer follows from the stored limit
    f.write_text(json.dumps(d))
    got, g = S24.pq3_input()
    assert got is None and [k for k, v in g.items() if not v] == [TEST_GUARD, USE_GUARD]


def _tamper(tmp_path, what):
    """One change to PQ3's file (or the PQ2 file S24 reads) in the temporary folder; returns the guards that should
    fail, or None if several may."""
    f = tmp_path / "pq3_value.json"
    d = json.loads(f.read_text())
    r = d["result"]
    fails = None
    if what == "the file is not PQ3's":
        d["rule"] = "PQ4"
    elif what == "the row is not PQ3's":
        d["row"] = "3Po (Q_D)"
    elif what == "one of PQ3's checks fails":
        d["checks"]["(8) helps, noise small"][0] = False
    elif what == "PQ3 has a check S24 does not know":
        d["checks"]["(10) made up"] = [True, ""]
    elif what == "the value is missing":
        r["value"] = None
    elif what == "the u is not positive":
        r["u"] = r["candidate_u"] = 0.0
    elif what == "the value is not its candidate":
        r["candidate_value"] = -0.00049321
    elif what == "PQ3's record of PQ2's row is not PQ2's":
        r["pq2_value"] = -0.000491934
    elif what == "the RA is not PQ3's own reading":
        r["RA"] = "inconsistent"
    elif what == "minus_pq2 is not PQ3 - PQ2":
        r["minus_pq2"] = -1.28e-6
    elif what == "the verdict is not the test formed again":
        r["test"], fails = "fails", [TEST_GUARD]
    elif what == "the verdict is 'not formed'":
        r["test"], fails = "not formed", [TEST_GUARD]
    elif what == "T1 as stored is not T1 formed again":
        r["T1"], fails = False, [TEST_GUARD]
    elif what == "a stored step is missing":
        del r["steps"]["7"]
        fails = [TEST_GUARD, USE_GUARD]
    elif what == "PQ3's own record says its use is not allowed":
        r["use_allowed"], fails = False, [USE_GUARD]
    elif what == "the u is not below PQ2's, formed again, and the test holds":
        r["u"] = r["candidate_u"] = 4.0e-6  # RA stays 'consistent'; PQ3's own records left as they were
        fails = [USE_GUARD]
    else:  # the PQ2 file S24 reads is not the one rule S21's guard reads
        p = json.loads((tmp_path / "pq2_value.json").read_text())
        p["result"]["value"] += 1e-12
        (tmp_path / "pq2_value.json").write_text(json.dumps(p))
    f.write_text(json.dumps(d))
    return fails


@pytest.mark.parametrize("what", ["the file is not PQ3's", "the row is not PQ3's", "one of PQ3's checks fails",
                                  "PQ3 has a check S24 does not know", "the value is missing",
                                  "the u is not positive", "the value is not its candidate",
                                  "PQ3's record of PQ2's row is not PQ2's", "the RA is not PQ3's own reading",
                                  "minus_pq2 is not PQ3 - PQ2", "the verdict is not the test formed again",
                                  "the verdict is 'not formed'", "T1 as stored is not T1 formed again",
                                  "a stored step is missing", "PQ3's own record says its use is not allowed",
                                  "the u is not below PQ2's, formed again, and the test holds",
                                  "the PQ2 file S24 reads is not the one rule S21 reads"])
def test_s24_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S24 = s24_tmp(tmp_path, monkeypatch)
    fails = _tamper(tmp_path, what)
    rc, text = run_quiet(S24, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s24_values.json").exists() and not (tmp_path / "s24_values_output.txt").exists()
    if fails:
        # only those guards fail: the file is otherwise what PQ3 wrote
        assert text.count("FAIL") == len(fails)
        for k in fails:
            assert f"{k}: FAIL" in text


@pytest.mark.slow  # runs all of S24
def test_s24_writes_nothing_when_s23s_stored_s_spin_differs(tmp_path, monkeypatch):
    S24 = s24_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s23_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][CUR]["parts"][4]["value"] += 1e-9  # not what the rule files give
    (tmp_path / "s23_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S24, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert ("(3) S23's stored parts and S_spin are reproduced; one 3Fo (Q_D) part, PQ2's x2; only it changes: "
            "FAIL") in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s24_values.json").exists()


def test_s24_output_lists_2_3P_only():
    text = (W5 / "s24_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Fo (Q_D)   PQ3 x2: -0.000493215007 (u 2.36e-06) | PQ2 x2: -0.000491933696 (u 3.93e-06)" in text
    assert "2^3P S_spin: -0.080191347700 (u 1.030e-04), replacing -0.080188785077 (u 1.062e-04)" in text
    assert ("RA (PQ3's reading, reported as its use clause asks; not a guard): consistent (as stored: consistent)"
            in text)
    assert ("The test of PQ2's tail (PQ3's verdict, reported as its use clause asks): holds (formed again: holds; "
            "T1 True, T2 True") in text
    assert "2^3P E_VP: -34.3838756046868 (u 4.865e-06); was -34.3838756046868 (u 4.865e-06; rule S23); change 0.0" in text
    assert "(joint u 4.962e-04; was -462.527168335125, u 4.993e-04)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
