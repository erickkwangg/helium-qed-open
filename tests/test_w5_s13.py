"""Tests of rule S13 (rules S12 and S9 with rule SQ1's S_HR of 2^3P and 2^3S, helium/w5/s13_shr_sq1.py). W5 run 51.
S13 only reads committed values, but a run of all of it takes about 5 s, so the tests that run all of it more than
twice are marked slow."""

import contextlib
import io
import json
import shutil
import sys
from decimal import Decimal
from pathlib import Path

import mpmath as mp
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

INPUTS = ["sp5_value.json", "sh2_value.json", "ps1_value.json", "ps2_value.json", "s5_values.json",
          "s6_values.json", "s7_values.json", "s8_values.json", "s9_values.json", "s10_values.json",
          "s11_values.json", "s12_values.json"]
NEW = "S13 (rule SQ1)"
CUR = {"2^3P": "S12 (rule SP5)", "2^3S": "S9 (rule SH2)"}
PREV = {"2^3P": "s12_values.json", "2^3S": "s9_values.json"}


def load(name):
    return json.loads((W5 / name).read_text())


def s13_tmp(tmp_path, monkeypatch, with_sq1=True):
    import s13_shr_sq1 as S13
    for name in INPUTS + (["sq1_value.json"] if with_sq1 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S13, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a later rule's test file that imported it earlier in
    # the same process leaves mpmath at the precision conftest.py restores (W5 run 81, as run 80 for S19 and S20)
    monkeypatch.setattr(S13.mp.mp, "dps", 40)
    return S13


def run_quiet(S13, argv):
    with contextlib.redirect_stdout(io.StringIO()):
        return S13.main(argv)


def test_s13_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S13 = s13_tmp(tmp_path, monkeypatch)
    assert run_quiet(S13, []) == 0
    for name in ("s13_values.json", "s13_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_use_rule_by_hand_from_the_committed_files():
    """Rule SQ1's use rule, redone without S13's code: SQ1 replaces SP5 (2^3P) and SH2 (2^3S), neither widened."""
    s13, sq1, sp5, sh2 = load("s13_values.json"), load("sq1_value.json"), load("sp5_value.json"), load("sh2_value.json")
    assert s13["rule"] == "S13" and s13["all_guards_pass"] is True and all(s13["guards"].values())
    assert sq1["rule"] == "SQ1" and sq1["all_guards_pass"] is True
    current = {"2^3P": (sp5["value"], sp5["u"]), "2^3S": (float(sh2["S_HR"]), float(sh2["u"]))}
    for st in ("2^3P", "2^3S"):
        vq, uq = sq1["states"][st]["value"], sq1["states"][st]["u"]
        vc, uc = current[st]
        assert uq < uc and abs(vq - vc) <= uq + uc  # replaced, and no widening
        s = s13["values"][st]["S_HR"]
        assert s[NEW] == {"value": vq, "u": uq} and s[CUR[st]] == {"value": vc, "u": uc}
        assert s["rule SQ1 as stored"] == {"value": vq, "u": uq}
        assert s["use rule"]["u_SQ1_below_u_current"] is True and s["use rule"]["widened"] is False
        assert s["change"] == vq - vc
    # what S12 used for 2^3P is SP5's stored value, and SQ1's "old" for 2^3S is SH2's to its stored digits
    assert load("s12_values.json")["values"]["2^3P"]["S_HR"]["S12 (rule SP5)"] == {"value": sp5["value"], "u": sp5["u"]}
    old = sq1["states"]["2^3S"]["old"]
    assert old["rule"] == "SH2" and f"{old['value']:.9f}" == sh2["S_HR"] and f"{old['u']:.2e}" == sh2["u"]


def test_use_rule_function():
    import s13_shr_sq1 as S13
    cur = (190.798524876, 4.41e-4)
    assert S13.use_rule((190.7986, 2.7e-4), cur) == ((190.7986, 2.7e-4), True, False)
    used, rep, wid = S13.use_rule((190.80, 2.0e-4), cur)  # |diff| 1.5e-3 > 2.0e-4 + 4.41e-4: widened
    assert rep and wid and used[0] == 190.80 and used[1] == pytest.approx(2.0e-4 + abs(190.80 - cur[0]), rel=1e-15)
    assert S13.use_rule((190.7990, 4.0e-4), cur) == ((190.7990, 4.0e-4), True, False)  # 4.8e-4 < 8.41e-4
    assert S13.use_rule((190.7986, 4.41e-4), cur) == (None, False, False)  # u not smaller: the current one stays
    assert S13.use_rule((190.7986, 6.0e-4), cur) == (None, False, False)
    assert S13.use_rule((float("nan"), float("nan")), cur) == (None, False, False)  # SQ1 without a value


def test_s13_changes_both_states_through_s_hr_only():
    """Each value moves from rule S12's (2^3P) or S9's (2^3S) by its exact S_HR coefficient times S_HR's change."""
    s13, s7 = load("s13_values.json"), load("s7_values.json")
    assert s13["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    mp.mp.dps = 30
    alpha = 1 / mp.mpf("137.035999206")  # rule S5's alpha^-1 (PYP21 Table 6's caption)
    c_se = (mp.mpf(5) / 9 + mp.mpf(2) / 3 * mp.log(alpha**-2 / 2)) / mp.pi
    c_vp = -mp.mpf(2) / (15 * mp.pi)
    for st in ("2^3P", "2^3S"):
        p, q = s13["values"][st], load(PREV[st])["values"][st]
        assert p["replaces_rule"] == {"2^3P": "S12", "2^3S": "S9"}[st]
        d = p["S_HR"]["dE_dS_HR"]
        assert d["E_SE"] == pytest.approx(float(c_se), rel=1e-14) and d["E_VP"] == pytest.approx(float(c_vp), rel=1e-14)
        assert d["E_rad2"] == d["E_rad3"] == 0.0 and d["total"] == pytest.approx(float(c_se + c_vp), rel=1e-14)
        dx = Decimal(repr(p["S_HR"][NEW]["value"])) - Decimal(repr(p["S_HR"][CUR[st]]["value"]))
        for t, c in (("E_SE", c_se), ("E_VP", c_vp)):
            assert abs(Decimal(p["terms"][t]["value"]) - Decimal(q["terms"][t]["value"]) - Decimal(str(c)) * dx) < Decimal("1e-12")
            assert p["terms"][t]["replaces"] == q["terms"][t]["value"]
        assert abs(Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"]) - Decimal(str(c_se + c_vp)) * dx) < Decimal("1e-12")
        assert p["E_SE"]["A"] == p["terms"]["E_SE"]["value"] and p["total"]["replaces_A_T"] == q["total"]["A_T"]
        assert p["total"]["replaces_u_num_joint"] == q["total"]["u_num_A_T_joint"]
        for t in ("E_rad2", "E_rad3"):
            assert p["terms"][t]["change"] == "0.0"
            assert p["terms"][t]["value"] == q["terms"][t]["value"] and p["terms"][t]["u_num"] == q["terms"][t]["u_num"]
        assert p["E_SE"]["B"] == q["E_SE"]["B"] and p["E_SE"]["u_B"] == q["E_SE"]["u_B"]
        assert p["total"]["B"] == q["total"]["B"] and p["total"]["u_B50"] == q["total"]["u_B50"]
        # u combined linearly: each u_num changes by |coefficient| x (u(SQ1) - u(current)) (to the 4 stored digits)
        du = p["S_HR"][NEW]["u"] - p["S_HR"][CUR[st]]["u"]
        for t, c in (("E_SE", c_se), ("E_VP", c_vp)):
            want = float(q["terms"][t]["u_num"]) + abs(float(c)) * du
            assert float(p["terms"][t]["u_num"]) == pytest.approx(want, rel=2e-3)
        want = float(q["total"]["u_num_A_T_joint"]) + abs(float(c_se + c_vp)) * du
        assert float(p["total"]["u_num_A_T_joint"]) == pytest.approx(want, rel=2e-3)
        assert p["largest_u_parts_of_A_T"]["S_HR"] == pytest.approx(abs(float(c_se + c_vp)) * p["S_HR"][NEW]["u"],
                                                                    rel=1e-12)
        unit_khz = Decimal(q["total"]["A_T_kHz"]) / Decimal(q["total"]["A_T"])
        assert abs(Decimal(p["total"]["change_kHz"]) - (Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"])) * unit_khz) < Decimal("1e-5")
    # the inputs S13 kept: 2^3P's S_spin (rule S11's) and Q57 (rule QP2's) as S12; 2^3S's Q57 (rule QS1's) as S9
    p12 = load("s12_values.json")["values"]["2^3P"]
    assert s13["values"]["2^3P"]["S_spin"]["rule S11 (as S12)"] == p12["S_spin"]["rule S11 (as stored)"]
    assert s13["values"]["2^3P"]["Q57"]["rule QP2 (as S10 to S12)"] == p12["Q57"]["rule QP2 (as S10, S11)"]
    assert s13["values"]["2^3S"]["Q57"]["rule QS1 (as S9)"] == load("s9_values.json")["values"]["2^3S"]["Q57"]["S9 (rule QS1)"]


def test_s13_dry_run_writes_nothing(tmp_path, monkeypatch):
    S13 = s13_tmp(tmp_path, monkeypatch, with_sq1=False)
    assert run_quiet(S13, ["--dry-run"]) == 0
    assert not (tmp_path / "s13_values.json").exists() and not (tmp_path / "s13_values_output.txt").exists()


@pytest.mark.parametrize("what", ["u not smaller in either state",
                                  pytest.param("SQ1's guards fail", marks=pytest.mark.slow),  # these run all of S13
                                  pytest.param("an error listed for 2^3S", marks=pytest.mark.slow),
                                  pytest.param("SQ1's old 2^3P value is not SP5's", marks=pytest.mark.slow),
                                  pytest.param("SQ1's u is not the sum of its parts", marks=pytest.mark.slow)])
def test_s13_writes_nothing_when_the_use_rule_or_guard_1_fails(tmp_path, monkeypatch, what):
    S13 = s13_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "sq1_value.json").read_text())
    if what == "u not smaller in either state":
        d["states"]["2^3P"]["u"], d["states"]["2^3S"]["u"] = 5.0e-4, 5.0e-4
    elif what == "SQ1's guards fail":
        d["all_guards_pass"] = False
    elif what == "an error listed for 2^3S":
        d["states"]["2^3S"]["errors"] = ["made up"]
    elif what == "SQ1's old 2^3P value is not SP5's":
        d["states"]["2^3P"]["old"]["value"] = 190.7985
    else:
        d["states"]["2^3P"]["u"] = 2.0e-4
    (tmp_path / "sq1_value.json").write_text(json.dumps(d))
    assert run_quiet(S13, []) == 1
    assert not (tmp_path / "s13_values.json").exists() and not (tmp_path / "s13_values_output.txt").exists()


@pytest.mark.slow
def test_s13_keeps_a_state_whose_u_is_not_smaller(tmp_path, monkeypatch):
    """With 2^3S's u made larger than SH2's (and its u parts to match), S13 replaces 2^3P only."""
    S13 = s13_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "sq1_value.json").read_text())
    r = d["states"]["2^3S"]
    r["u_parts"]["noise"] += 6.0e-4 - r["u"]
    r["u"] = sum(r["u_parts"].values())
    (tmp_path / "sq1_value.json").write_text(json.dumps(d))
    assert run_quiet(S13, []) == 0
    out = json.loads((tmp_path / "s13_values.json").read_text())
    assert out["values"]["2^3S"].startswith("unchanged: rule S9")
    assert out["values"]["2^3P"] == load("s13_values.json")["values"]["2^3P"]


def test_s13_output_lists_both_states():
    text = (W5 / "s13_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert text.count("widened: False") == 2 and "S12 (rule SP5)" in text and "S9 (rule SH2)" in text
