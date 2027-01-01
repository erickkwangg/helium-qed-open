"""Tests of rule S23 (rule S22 for 2^3P with rule PD1's 3D^o (Q_B) and 1D^o (Q_C) spin rows in S_spin in place of
PS7's and PS1's, helium/w5/s23_spin_pd1.py). W5 run 89. S23 only reads committed values; a run of all of it takes
about 4 s, so only two tests run all of it in the fast set, and the one that tampers with S22's stored S_spin is
marked slow. A failure of guard (1) stops S23 before any evaluation, so those tests are fast."""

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

INPUTS = (["ps1_value.json", "ps7_value.json", "sp7_value.json"] + [f"s{k}_values.json" for k in range(5, 23)])
NEW = "S23 (rule PD1's 3Do (Q_B) and 1Do (Q_C) rows)"
CUR = "S21 (rule PQ2's 3Fo (Q_D) row)"  # the S_spin rule S22 used (S21's, unchanged)
E4_KEY = "S22 (rule EP1's E4)"
RA_KEY = "RA (PD1's reading, reported as its use clause asks; not a guard)"
PD1_ROWS = {"3Do": ("3Do (Q_B)", "PS7"), "1Do": ("1Do (Q_C)", "PS1")}


def load(name):
    return json.loads((W5 / name).read_text())


def in_use():
    ps7, ps1 = load("ps7_value.json"), load("ps1_value.json")
    return {"3Do": (ps7["value"], ps7["u"]), "1Do": (ps1["rows"]["1Do"]["value"], ps1["rows"]["1Do"]["u"])}


def s23_tmp(tmp_path, monkeypatch, with_pd1=True):
    import s23_spin_pd1 as S23
    for name in INPUTS + (["pd1_value.json"] if with_pd1 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S23, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a test file that imported it earlier in the same
    # process leaves mpmath at the precision conftest.py restores (W5 run 80, NOTES 89g)
    monkeypatch.setattr(S23.mp.mp, "dps", 40)
    return S23


def run_quiet(S23, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S23.main(argv)
    return rc, out.getvalue()


def test_s23_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S23 = s23_tmp(tmp_path, monkeypatch)
    assert run_quiet(S23, [])[0] == 0
    for name in ("s23_values.json", "s23_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s23_dry_run_writes_nothing(tmp_path, monkeypatch):
    S23 = s23_tmp(tmp_path, monkeypatch, with_pd1=False)
    rc, text = run_quiet(S23, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "3Do (Q_B)   PD1 x1: -0.001250000000 (u 1.00e-05) | PS7 x1:" in text
    assert "1Do (Q_C)   PD1 x1: -0.000310000000 (u 1.00e-06) | PS1 x1:" in text
    assert not (tmp_path / "s23_values.json").exists() and not (tmp_path / "s23_values_output.txt").exists()


def test_rows_ra_and_use_clauses_by_hand():
    """The two rows S23 uses are PD1's stored values and u; the rows replaced are PS7's and PS1's as their own files
    give them; RA and each use clause formed again by hand."""
    s23, pd1, ref = load("s23_values.json"), load("pd1_value.json"), in_use()
    assert s23["rule"] == "S23" and s23["all_guards_pass"] is True and all(s23["guards"].values())
    assert len(s23["guards"]) == 35
    assert pd1["rule"] == "PD1" and pd1["rows_label"] == "3Do (Q_B), 1Do (Q_C)" and len(pd1["checks"]) == 11
    assert all(c[0] is True for c in pd1["checks"].values())
    s = s23["values"]["2^3P"]["S_spin"]
    used = s["rule PD1 as stored (the 3Do (Q_B) and 1Do (Q_C) rows, each counted once)"]
    gone = s["replaced rows (rule PS7's 3Do (Q_B), rule PS1's 1Do (Q_C))"]
    for lb, (_, rule) in PD1_ROWS.items():
        r = pd1["result"][lb]
        assert used[lb] == {"value": r["value"], "u": r["u"]}
        assert gone[lb] == {"rule": rule, "value": ref[lb][0], "u": ref[lb][1]}
        assert (r["in_use_rule"], r["in_use_value"], r["in_use_u"]) == (rule, ref[lb][0], ref[lb][1])
        d, uu = r["value"] - ref[lb][0], r["u"] + ref[lb][1]
        assert s[RA_KEY][lb] == {"RA": "consistent" if abs(d) <= uu else "inconsistent", "RA_stored": r["RA"],
                                 "in_use_rule": rule, "PD1_minus_in_use": d, "u_PD1_plus_u_in_use": uu,
                                 "u_PD1_below_u_in_use": r["u"] < ref[lb][1]}
        assert s[RA_KEY][lb]["RA"] == s[RA_KEY][lb]["RA_stored"] == "consistent"
        # PD1's use clause (guard 1): the row's u below the u of the row in use, formed again and as PD1 recorded it
        assert s[RA_KEY][lb]["u_PD1_below_u_in_use"] is True and r["u_below_in_use"] is True


def test_spin_parts_by_hand():
    """S23's seven parts are S22's with the 3D^o (Q_B) and 1D^o (Q_C) parts PD1's (factor 1, rule PD1), in the same
    order; S_spin is the sum of factor x value, u the sum of factor x u (linear), and the change is the two rows'."""
    s23, s22, pd1 = load("s23_values.json"), load("s22_values.json"), load("pd1_value.json")
    new, old = s23["values"]["2^3P"]["S_spin"][NEW], s23["values"]["2^3P"]["S_spin"][CUR]
    assert old == s22["values"]["2^3P"]["S_spin"][CUR]
    by_label = {v[0]: k for k, v in PD1_ROWS.items()}
    want = [dict(p, rule="PD1", factor=1, value=pd1["result"][by_label[p["row"]]]["value"],
                 u=pd1["result"][by_label[p["row"]]]["u"]) if p["row"] in by_label else p for p in old["parts"]]
    assert new["parts"] == want
    assert [p["row"] for p in new["parts"]] == ["3Po (Q_B)", "3Do (Q_B)", "1Po (Q_C)", "1Do (Q_C)", "3Po (Q_D)",
                                                "3Do (Q_D)", "3Fo (Q_D)"]
    assert [p["factor"] for p in new["parts"]] == [1, 1, 1, 1, 2, 2, 2]
    assert new["value"] == math.fsum(p["factor"] * p["value"] for p in new["parts"])
    assert new["u"] == math.fsum(p["factor"] * p["u"] for p in new["parts"])
    s = s23["values"]["2^3P"]["S_spin"]
    assert s["change"] == new["value"] - old["value"] and s["change_u"] == new["u"] - old["u"]
    rows = sum(pd1["result"][lb]["minus_in_use"] for lb in PD1_ROWS)
    assert s["change"] == pytest.approx(rows, abs=1e-17)


def test_s23_changes_2_3P_through_s_spin_only():
    """E_SE and the total of 2^3P move from rule S22's by the change of S_spin (coefficient 1); E_VP, E_rad2 and
    E_rad3 are S22's, exactly; E4, S_HR and Q57 are S22's; 2^3S and He+ are not touched; u by hand."""
    s23, s22, s7 = load("s23_values.json"), load("s22_values.json"), load("s7_values.json")
    assert s23["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s23["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s23["values"]["2^3P"], s22["values"]["2^3P"]
    assert p["replaces_rule"] == "S22"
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
    # the inputs S23 kept: EP1's E4, SP7's S_HR and QP2's Q57, as S22 stored them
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


def test_ra_of_at_the_edge():
    """RA formed again as PD1's rule forms it: 'consistent' when |PD1 - in use| <= u(PD1) + u(in use), the edge
    included; the use clause's test strictly below."""
    import s23_spin_pd1 as S23
    assert S23.ra_of(-0.5, 0.25, 0.0, 0.25) == "consistent"
    assert S23.ra_of(-0.5, 0.25, 0.0, 0.2) == "inconsistent"
    assert S23.ra_of(0.5, 0.25, 0.0, 0.2) == "inconsistent"
    assert S23.ra_record("3Do", 0.0, 0.25, 0.0, 0.25, None)["u_PD1_below_u_in_use"] is False
    assert S23.ra_record("1Do", 0.0, 0.2, 0.0, 0.25, None)["u_PD1_below_u_in_use"] is True
    assert S23.ra_record("1Do", 0.0, 0.2, 0.0, 0.25, None)["in_use_rule"] == "PS1"


def _tamper(tmp_path, what):
    """One change to PD1's file (or PS1's) in the temporary folder; returns how many guards should fail, or None
    if more than one may."""
    f = tmp_path / "pd1_value.json"
    d = json.loads(f.read_text())
    r3, r1 = d["result"]["3Do"], d["result"]["1Do"]
    one = None
    if what == "the file is not PD1's":
        d["rule"] = "PD2"
    elif what == "the rows are not PD1's":
        d["rows_label"] = "3Do (Q_B)"
    elif what == "one of PD1's checks fails":
        d["checks"]["1Do (8) helps, noise small"][0] = False
    elif what == "PD1 has a check S23 does not know":
        d["checks"]["(9) made up"] = [True, ""]
    elif what == "the 3Do value is missing":
        r3["value"] = None
    elif what == "the 1Do u is not positive":
        r1["u"] = r1["candidate_u"] = 0.0
    elif what == "the 3Do value is not its candidate":
        r3["candidate_value"] = -0.0010952
    elif what == "PD1's record of PS1's row is not PS1's":
        r1["in_use_value"] = -0.000198981
    elif what == "PD1's record names another rule":
        r3["in_use_rule"] = "PS1"
    elif what == "the 3Do RA is not PD1's own reading":
        r3["RA"] = "inconsistent"
    elif what == "the 1Do minus_in_use is not PD1 - PS1":
        r1["minus_in_use"] = -1.19e-5
    elif what == "PD1's own record says the 3Do u is not below PS7's":
        r3["u_below_in_use"], one = False, 1
    elif what == "the 3Do u is not below PS7's, formed again":
        r3["u"] = r3["candidate_u"] = 6.0e-5  # RA stays 'consistent'; PD1's own record left as it was
        one = 1
    elif what == "the 1Do u is not below PS1's, formed again":
        r1["u"] = r1["candidate_u"] = 1.5e-5
        one = 1
    else:  # PS1's 1Do row has no value
        p = json.loads((tmp_path / "ps1_value.json").read_text())
        p["rows"]["1Do"]["has_value"] = False
        (tmp_path / "ps1_value.json").write_text(json.dumps(p))
    f.write_text(json.dumps(d))
    return one


@pytest.mark.parametrize("what", ["the file is not PD1's", "the rows are not PD1's", "one of PD1's checks fails",
                                  "PD1 has a check S23 does not know", "the 3Do value is missing",
                                  "the 1Do u is not positive", "the 3Do value is not its candidate",
                                  "PD1's record of PS1's row is not PS1's", "PD1's record names another rule",
                                  "the 3Do RA is not PD1's own reading", "the 1Do minus_in_use is not PD1 - PS1",
                                  "PD1's own record says the 3Do u is not below PS7's",
                                  "the 3Do u is not below PS7's, formed again",
                                  "the 1Do u is not below PS1's, formed again", "PS1's 1Do row has no value"])
def test_s23_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S23 = s23_tmp(tmp_path, monkeypatch)
    one = _tamper(tmp_path, what)
    rc, text = run_quiet(S23, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s23_values.json").exists() and not (tmp_path / "s23_values_output.txt").exists()
    if one:
        # only that row's use clause fails: the file is otherwise what PD1 wrote; both rows or neither
        assert text.count("FAIL") == 1
        lb, rule = ("3Do", "PS7") if "3Do" in what else ("1Do", "PS1")
        assert (f"(1) PD1's use clause is met for {lb}: u(PD1) < u({rule}), formed again, and its u_below_in_use "
                "is True: FAIL") in text


@pytest.mark.slow  # runs all of S23
def test_s23_writes_nothing_when_s22s_stored_s_spin_differs(tmp_path, monkeypatch):
    S23 = s23_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s22_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][CUR]["parts"][4]["value"] += 1e-9  # not what the rule files give
    (tmp_path / "s22_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S23, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert ("(3) S22's stored parts and S_spin are reproduced; one 3Do (Q_B) part, PS7's x1, and one 1Do (Q_C) "
            "part, PS1's x1; only they change: FAIL") in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s23_values.json").exists()


def test_s23_output_lists_2_3P_only():
    text = (W5 / "s23_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "3Do (Q_B)   PD1 x1: -0.001095239520 (u 1.76e-05) | PS7 x1: -0.001059056158 (u 5.71e-05)" in text
    assert "1Do (Q_C)   PD1 x1: -0.000210891080 (u 2.36e-07) | PS1 x1: -0.000198981406 (u 1.42e-05)" in text
    assert "2^3P S_spin: -0.080188785077 (u 1.062e-04), replacing -0.080140692041 (u 1.596e-04)" in text
    for lb, rule in (("3Do", "PS7"), ("1Do", "PS1")):
        assert (f"RA for {lb} (PD1's reading, reported as its use clause asks; not a guard): consistent (as stored: "
                f"consistent)") in text
        assert f"u(PD1) < u({rule}) (PD1's use clause, guard 1): True" in text
    assert "2^3P E_VP: -34.3838756046868 (u 4.865e-06); was -34.3838756046868 (u 4.865e-06; rule S22); change 0.0" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_spin" not in text
