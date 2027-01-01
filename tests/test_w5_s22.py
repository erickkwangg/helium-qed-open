"""Tests of rule S22 (rule S21 for 2^3P with rule EP1's E4 in place of W3's rule D1P input, helium/w5/s22_e4_ep1.py).
W5 run 85. S22 only reads committed values; a run of all of it takes about 6 s, so only two tests run all of it in the
fast set, and the one that tampers with S21's stored S_spin is marked slow. A failure of guard (1) stops S22 before
any evaluation, so those tests are fast."""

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

INPUTS = (["pt1_value.json", "pt10_value.json", "pq1_value.json", "pq2_value.json", "ps1_value.json",
           "ps2_value.json", "ps3_value.json", "ps5_value.json", "ps6_value.json", "ps7_value.json", "sp7_value.json"]
          + [f"s{k}_values.json" for k in range(5, 22)])
NEW, CUR = "S22 (rule EP1's E4)", "W3's rule D1P (as S5 to S21)"
SPIN = "S21 (rule PQ2's 3Fo (Q_D) row)"
RA_KEY = "RA (EP1's reading, reported as its use clause asks; not a guard)"
INV_ALPHA = 137.035999206  # rule S5's constant (PYP21 Table 6's caption)


def load(name):
    return json.loads((W5 / name).read_text())


def w3_e4():
    return json.loads((ROOT / "helium" / "w3" / "el1_d1_23P.json").read_text())["rule"]["inputs"]["E4"]


def s22_tmp(tmp_path, monkeypatch, with_ep1=True):
    import s22_e4_ep1 as S22
    for name in INPUTS + (["ep1_value.json"] if with_ep1 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S22, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a test file that imported it earlier in the same
    # process leaves mpmath at the precision conftest.py restores (W5 run 80, NOTES 89g)
    monkeypatch.setattr(S22.mp.mp, "dps", 40)
    return S22


def run_quiet(S22, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S22.main(argv)
    return rc, out.getvalue()


def test_s22_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S22 = s22_tmp(tmp_path, monkeypatch)
    assert run_quiet(S22, [])[0] == 0
    for name in ("s22_values.json", "s22_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_s22_dry_run_writes_nothing(tmp_path, monkeypatch):
    S22 = s22_tmp(tmp_path, monkeypatch, with_ep1=False)
    rc, text = run_quiet(S22, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "All guards pass: True" in text
    assert "2^3P E4: -1.967000000000 (u 3.000e-06; rule EP1)" in text
    assert not (tmp_path / "s22_values.json").exists() and not (tmp_path / "s22_values_output.txt").exists()


def test_e4_ra_and_use_clause_by_hand():
    """E4 as used is EP1's value and u; the E4 replaced is W3's D1P input as its own file and EP1's record give it;
    RA and the use clause formed again by hand."""
    s22, ep1, w3 = load("s22_values.json"), load("ep1_value.json"), w3_e4()
    assert s22["rule"] == "S22" and s22["all_guards_pass"] is True and all(s22["guards"].values())
    assert len(s22["guards"]) == 31
    assert ep1["rule"] == "EP1" and ep1["state"] == "2^3P" and len(ep1["checks"]) == 8
    assert all(c["pass"] is True for c in ep1["checks"].values()) and ep1["all_checks_pass"] is True
    e = s22["values"]["2^3P"]["E4"]
    assert e[NEW] == {"value": ep1["value"], "u": ep1["u"]}
    assert e[CUR] == {"value": float(w3["value"]), "u": float(w3["u"])} == ep1["w3_D1P_E4"]
    assert e["change"] == ep1["value"] - float(w3["value"]) and e["change_u"] == ep1["u"] - float(w3["u"])
    d, uu = ep1["value"] - float(w3["value"]), ep1["u"] + float(w3["u"])
    assert e[RA_KEY] == {"RA": "consistent" if abs(d) <= uu else "inconsistent", "RA_stored": ep1["RA"]["reading"],
                         "EP1_minus_W3": d, "u_EP1_plus_u_W3": uu, "u_EP1_below_u_W3": ep1["u"] < float(w3["u"])}
    assert e[RA_KEY]["RA"] == e[RA_KEY]["RA_stored"] == "consistent"
    # EP1's use clause (guard 1): its u below W3's, as formed again and as EP1 recorded it
    assert e[RA_KEY]["u_EP1_below_u_W3"] is True and ep1["u_below_w3"] is True


def test_derivatives_in_e4_by_hand():
    """dE_SE/dE4 = 2 (6 ln(alpha^-2/2) + 5)(Q7 - 2 E0)/(9 pi) and dE_VP/dE4 = 4 (2 E0 - Q7)/(15 pi), the SymPy
    derivatives of rule S7's expressions written out, at rule S5's inputs of 2^3P (E0 at Omega = 18, H5's Q7)."""
    h5 = ROOT / "helium" / "checks" / "h5"
    q7 = float(json.loads((h5 / "assemble_h5.json").read_text())["2^3P"]["operators"]["Q7"]["ours"])
    runs = json.loads((h5 / "results_h5_23P.json").read_text())["runs"]
    e0 = float([r for r in runs if r["omega"] == 18][0]["E"])
    ln = 2 * math.log(INV_ALPHA) - math.log(2)
    d_se = 2 * (6 * ln + 5) * (q7 - 2 * e0) / (9 * math.pi)
    d_vp = 4 * (2 * e0 - q7) / (15 * math.pi)
    dd = load("s22_values.json")["values"]["2^3P"]["E4"]["dE_dE4"]
    assert dd["E_SE"] == pytest.approx(d_se, rel=1e-12) and dd["E_VP"] == pytest.approx(d_vp, rel=1e-12)
    assert dd["E_rad2"] == dd["E_rad3"] == 0.0
    assert dd["total"] == pytest.approx(d_se + d_vp, rel=1e-12)


def test_s22_changes_2_3P_through_e4_only():
    """E_SE, E_VP and the total of 2^3P move from rule S21's by their derivative in E4 times (EP1 - W3); E_rad2 and
    E_rad3 are S21's, exactly; S_spin, S_HR and Q57 are S21's; 2^3S and He+ are not touched; u by hand."""
    s22, s21, s7 = load("s22_values.json"), load("s21_values.json"), load("s7_values.json")
    assert s22["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s22["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    p, q = s22["values"]["2^3P"], s21["values"]["2^3P"]
    assert p["replaces_rule"] == "S21"
    e = p["E4"]
    de = Decimal(repr(e[NEW]["value"])) - Decimal(repr(e[CUR]["value"]))
    dd = {k: Decimal(repr(x)) for k, x in e["dE_dE4"].items()}
    assert abs(Decimal(p["E_SE"]["A"]) - Decimal(q["E_SE"]["A"]) - dd["E_SE"] * de) < Decimal("2e-12")
    assert abs(Decimal(p["terms"]["E_VP"]["value"]) - Decimal(q["terms"]["E_VP"]["value"]) - dd["E_VP"] * de) < Decimal("2e-13")
    assert abs(Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"]) - dd["total"] * de) < Decimal("2e-12")
    for t in ("E_SE", "E_VP"):
        assert p["terms"][t]["replaces"] == q["terms"][t]["value"]
    assert p["E_SE"]["A"] == p["terms"]["E_SE"]["value"]
    assert p["total"]["replaces_A_T"] == q["total"]["A_T"]
    assert p["total"]["replaces_u_num_joint"] == q["total"]["u_num_A_T_joint"]
    for t in ("E_rad2", "E_rad3"):
        assert p["terms"][t]["change"] == "0.0"
        assert p["terms"][t]["value"] == q["terms"][t]["value"] and p["terms"][t]["u_num"] == q["terms"][t]["u_num"]
    assert p["E_SE"]["B"] == q["E_SE"]["B"] and p["E_SE"]["u_B"] == q["E_SE"]["u_B"]
    assert p["total"]["B"] == q["total"]["B"] and p["total"]["u_B50"] == q["total"]["u_B50"]
    # the inputs S22 kept: S21's S_spin (value, u, parts), SP7's S_HR and QP2's Q57, as S21 stored them
    assert p["S_spin"] == {SPIN: {k: q["S_spin"][SPIN][k] for k in ("value", "u", "parts")}}
    assert p["S_HR"] == q["S_HR"] and p["Q57"] == q["Q57"]
    # u combined linearly: E4's part of the total's joint u_num is |dA_T/dE4| u(E4), before and after
    part = e["E4_part_of_u_num_A_T"]
    assert part["used"] == pytest.approx(abs(e["dE_dE4"]["total"]) * e[NEW]["u"], rel=1e-12)
    assert part["replaced"] == pytest.approx(abs(e["dE_dE4"]["total"]) * e[CUR]["u"], rel=1e-12)
    assert p["largest_u_parts_of_A_T"]["E4"] == pytest.approx(part["used"], rel=1e-12)
    # each term's u_num changes by |dE/dE4| times the change of u(E4) (the parts of E0 and Q7 move far less; the
    # tolerance covers the stored four digits)
    du = e["change_u"]
    for t in ("E_SE", "E_VP"):
        want = float(q["terms"][t]["u_num"]) + abs(e["dE_dE4"][t]) * du
        assert float(p["terms"][t]["u_num"]) == pytest.approx(want, rel=2e-3)
    want = float(q["total"]["u_num_A_T_joint"]) + abs(e["dE_dE4"]["total"]) * du
    assert float(p["total"]["u_num_A_T_joint"]) == pytest.approx(want, rel=2e-3)
    unit_khz = Decimal(q["total"]["A_T_kHz"]) / Decimal(q["total"]["A_T"])
    assert abs(Decimal(p["total"]["change_kHz"]) - (Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"])) * unit_khz) < Decimal("1e-5")


def test_ra_of_at_the_edge():
    """RA formed again as EP1's rule forms it: 'consistent' when |EP1 - W3| <= u(EP1) + u(W3), the edge included."""
    import s22_e4_ep1 as S22
    assert S22.ra_of(-0.5, 0.25, 0.0, 0.25) == "consistent"
    assert S22.ra_of(-0.5, 0.25, 0.0, 0.2) == "inconsistent"
    assert S22.ra_of(0.5, 0.25, 0.0, 0.2) == "inconsistent"
    # the use clause's test in ra_record: strictly below
    assert S22.ra_record(0.0, 0.25, 0.0, 0.25, None)["u_EP1_below_u_W3"] is False
    assert S22.ra_record(0.0, 0.2, 0.0, 0.25, None)["u_EP1_below_u_W3"] is True


def _ep1_tampered(d, what):
    if what == "the file is not EP1's":
        d["rule"] = "EP2"
    elif what == "the state is not 2^3P":
        d["state"] = "2^3S"
    elif what == "one of EP1's checks fails":
        d["checks"]["(6) the basis steps of E4 fall"]["pass"] = False
    elif what == "EP1 has a check S22 does not know":
        d["checks"]["(9) made up"] = {"pass": True, "detail": ""}
    elif what == "all_checks_pass is not True":
        d["all_checks_pass"] = False
    elif what == "the value is missing":
        d["value"] = None
    elif what == "u is not positive":
        d["u"] = 0.0
    elif what == "EP1's record of W3 is not W3's":
        d["w3_D1P_E4"]["value"] = -1.96735613
    elif what == "RA is not EP1's own reading":
        d["RA"]["reading"] = "inconsistent"
    elif what == "RA's minus_w3 is not EP1 - W3":
        d["RA"]["minus_w3"] = -2.0e-6
    elif what == "EP1's own record says its u is not below W3's":
        d["u_below_w3"] = False
    else:  # u not below W3's, formed again (EP1's record left as it was; RA's sum_u then fails too)
        d["u"] = 2.0e-5


@pytest.mark.parametrize("what", ["the file is not EP1's", "the state is not 2^3P", "one of EP1's checks fails",
                                  "EP1 has a check S22 does not know", "all_checks_pass is not True",
                                  "the value is missing", "u is not positive", "EP1's record of W3 is not W3's",
                                  "RA is not EP1's own reading", "RA's minus_w3 is not EP1 - W3",
                                  "EP1's own record says its u is not below W3's", "u is not below W3's, formed again"])
def test_s22_writes_nothing_when_guard_1_fails(tmp_path, monkeypatch, what):
    S22 = s22_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "ep1_value.json").read_text())
    _ep1_tampered(d, what)
    (tmp_path / "ep1_value.json").write_text(json.dumps(d))
    rc, text = run_quiet(S22, [])
    assert rc == 1 and "FAIL" in text and "No value (guard (1) failed; nothing evaluated)." in text
    assert not (tmp_path / "s22_values.json").exists() and not (tmp_path / "s22_values_output.txt").exists()
    if what.startswith("EP1's own record says"):
        # only the use clause fails: the file is otherwise what EP1 wrote
        assert text.count("FAIL") == 1
        assert "(1) EP1's use clause is met: u(EP1) < u(W3), formed again, and EP1's u_below_w3 is True: FAIL" in text


@pytest.mark.slow  # runs all of S22
def test_s22_writes_nothing_when_s21s_stored_s_spin_differs(tmp_path, monkeypatch):
    S22 = s22_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "s21_values.json").read_text())
    d["values"]["2^3P"]["S_spin"][SPIN]["parts"][6]["value"] += 1e-9  # not what the rule files give
    (tmp_path / "s21_values.json").write_text(json.dumps(d))
    rc, text = run_quiet(S22, [])
    assert rc == 1 and "No value (a guard failed)." in text
    assert "(3) S21's stored parts and S_spin of 2^3P are reproduced from the committed rule files: FAIL" in text
    assert text.count("FAIL") == 1
    assert not (tmp_path / "s22_values.json").exists()


def test_s22_output_lists_2_3P_only():
    text = (W5 / "s22_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert ("2^3P E4: -1.967358294568 (u 1.043e-06; rule EP1), replacing -1.967356133484 (u 1.602e-05; W3's rule "
            "D1P)") in text
    assert "RA (EP1's reading, reported as its use clause asks; not a guard): consistent (as stored: consistent)" in text
    assert "u(EP1) < u(W3) (EP1's use clause, guard 1): True" in text
    assert "2^3P S_spin (rule S21's, unchanged): -0.080140692041 (u 1.596e-04)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S E4" not in text
