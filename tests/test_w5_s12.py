"""Tests of rule S12 (rules S5 to S11 with rule SP5's S_HR of 2^3P in place of rule SP3's, helium/w5/s12_shr_p.py).
W5 run 49. S12 only reads committed values, but a run takes about 5 s, so two of the four tests that run all of it
are marked slow (the fast part takes about 12 s)."""

import contextlib
import io
import json
import math
import shutil
import sys
from decimal import Decimal
from pathlib import Path

import mpmath as mp
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

INPUTS = ["sp3_value.json", "ps1_value.json", "ps2_value.json", "s5_values.json", "s6_values.json", "s7_values.json",
          "s8_values.json", "s9_values.json", "s10_values.json", "s11_values.json"]
NEW, OLD = "S12 (rule SP5)", "S11 (rule SP3)"


def load(name):
    return json.loads((W5 / name).read_text())


def s12_tmp(tmp_path, monkeypatch, with_sp=True):
    import s12_shr_p as S12
    for name in INPUTS + (["sp4_value.json", "sp5_value.json"] if with_sp else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S12, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a later rule's test file that imported it earlier in
    # the same process leaves mpmath at the precision conftest.py restores (W5 run 81, as run 80 for S19 and S20)
    monkeypatch.setattr(S12.mp.mp, "dps", 40)
    return S12


def run_quiet(S12, argv):
    with contextlib.redirect_stdout(io.StringIO()):
        return S12.main(argv)


def test_s12_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S12 = s12_tmp(tmp_path, monkeypatch)
    assert run_quiet(S12, []) == 0
    for name in ("s12_values.json", "s12_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_use_rule_by_hand_from_the_committed_files():
    """Rule SP4's use rule (carried by SP5), redone without S12's code: SP5 replaces SP3, not widened."""
    s12, sp5, sp4, sp3 = load("s12_values.json"), load("sp5_value.json"), load("sp4_value.json"), load("sp3_value.json")
    assert s12["rule"] == "S12" and s12["all_guards_pass"] is True and all(s12["guards"].values())
    assert sp5["rule"] == "SP5" and len(sp5["checks"]) == 6 and all(v is True for v in sp5["checks"].values())
    assert sp4["rule"] == "SP4" and sp4["value"] is None and sp4["checks"]["5_d2_ortho"] is False
    v5, u5, v3, u3 = sp5["value"], sp5["u"], float(sp3["S_HR"]), float(sp3["u"])
    assert u5 < u3 and abs(v5 - v3) <= u5 + u3  # replaced, and no widening
    s = s12["values"]["2^3P"]["S_HR"]
    assert s[NEW] == {"value": v5, "u": u5} and s[OLD] == {"value": v3, "u": u3}
    assert s["use rule"]["u_SP5_below_u_SP3"] is True and s["use rule"]["widened"] is False
    assert s["change"] == v5 - v3


def test_use_rule_function():
    import s12_shr_p as S12
    old = (190.797771735, 1.47e-3)
    assert S12.use_rule((190.7985, 4.4e-4), old) == ((190.7985, 4.4e-4), True, False)
    used, rep, wid = S12.use_rule((190.801, 1.0e-3), old)  # |diff| 3.2e-3 > 1.0e-3 + 1.47e-3: widened
    assert rep and wid and used[0] == 190.801 and used[1] == pytest.approx(1.0e-3 + abs(190.801 - old[0]), rel=1e-15)
    assert S12.use_rule((190.80, 1.0e-3), old) == ((190.80, 1.0e-3), True, False)  # |diff| 2.2e-3 < 2.47e-3
    assert S12.use_rule((190.7985, 1.47e-3), old) == (None, False, False)  # u not smaller: SP3 stays
    assert S12.use_rule((190.7985, 2.0e-3), old) == (None, False, False)
    assert S12.use_rule((float("nan"), float("nan")), old) == (None, False, False)  # SP5 without a value


def test_s12_changes_2_3P_through_s_hr_only():
    """Each 2^3P value moves by its exact S_HR coefficient times S_HR's change; nothing else moves."""
    s12, s11, s7 = load("s12_values.json"), load("s11_values.json"), load("s7_values.json")
    assert s12["values"]["2^3S"].startswith("unchanged")
    assert s12["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    p, p11 = s12["values"]["2^3P"], s11["values"]["2^3P"]
    # the coefficients, independently: alpha^-1 of rule S5 (PYP21 Table 6's caption)
    mp.mp.dps = 30
    alpha = 1 / mp.mpf("137.035999206")
    c_se = (mp.mpf(5) / 9 + mp.mpf(2) / 3 * mp.log(alpha**-2 / 2)) / mp.pi
    c_vp = -mp.mpf(2) / (15 * mp.pi)
    d = p["S_HR"]["dE_dS_HR"]
    assert d["E_SE"] == pytest.approx(float(c_se), rel=1e-14) and d["E_VP"] == pytest.approx(float(c_vp), rel=1e-14)
    assert d["E_rad2"] == d["E_rad3"] == 0.0 and d["total"] == pytest.approx(float(c_se + c_vp), rel=1e-14)
    dx = Decimal(repr(p["S_HR"][NEW]["value"])) - Decimal(repr(p["S_HR"][OLD]["value"]))
    for t, c in (("E_SE", c_se), ("E_VP", c_vp)):
        assert abs(Decimal(p["terms"][t]["value"]) - Decimal(p11["terms"][t]["value"]) - Decimal(str(c)) * dx) < Decimal("1e-12")
        assert p["terms"][t]["replaces"] == p11["terms"][t]["value"]
    assert abs(Decimal(p["total"]["A_T"]) - Decimal(p11["total"]["A_T"]) - Decimal(str(c_se + c_vp)) * dx) < Decimal("1e-12")
    assert p["E_SE"]["A"] == p["terms"]["E_SE"]["value"] and p["total"]["replaces_A_T"] == p11["total"]["A_T"]
    assert p["total"]["replaces_u_num_joint"] == p11["total"]["u_num_A_T_joint"]
    for t in ("E_rad2", "E_rad3"):
        assert p["terms"][t]["change"] == "0.0"
        assert p["terms"][t]["value"] == p11["terms"][t]["value"] and p["terms"][t]["u_num"] == p11["terms"][t]["u_num"]
    assert p["E_SE"]["B"] == p11["E_SE"]["B"] and p["E_SE"]["u_B"] == p11["E_SE"]["u_B"]
    assert p["total"]["B"] == p11["total"]["B"] and p["total"]["u_B50"] == p11["total"]["u_B50"]
    assert p["Q57"]["rule QP2 (as S10, S11)"] == p11["Q57"]["rule QP2 (as S10)"]
    assert p["S_spin"]["rule S11 (as stored)"] == {k: p11["S_spin"]["S11"][k] for k in ("value", "u")}
    # u combined linearly: each u_num changes by |coefficient| x (u(SP5) - u(SP3)) (to the 4 stored digits)
    du = p["S_HR"][NEW]["u"] - p["S_HR"][OLD]["u"]
    for t, c in (("E_SE", c_se), ("E_VP", c_vp)):
        want = float(p11["terms"][t]["u_num"]) + abs(float(c)) * du
        assert float(p["terms"][t]["u_num"]) == pytest.approx(want, rel=2e-3)
    want = float(p11["total"]["u_num_A_T_joint"]) + abs(float(c_se + c_vp)) * du
    assert float(p["total"]["u_num_A_T_joint"]) == pytest.approx(want, rel=2e-3)
    assert p["largest_u_parts_of_A_T"]["S_HR"] == pytest.approx(abs(float(c_se + c_vp)) * p["S_HR"][NEW]["u"], rel=1e-12)
    # the kHz change uses rule S5's unit, as S11's A_T_kHz does
    unit_khz = Decimal(p11["total"]["A_T_kHz"]) / Decimal(p11["total"]["A_T"])
    assert abs(Decimal(p["total"]["change_kHz"]) - (Decimal(p["total"]["A_T"]) - Decimal(p11["total"]["A_T"])) * unit_khz) < Decimal("1e-5")


def test_s12_dry_run_writes_nothing(tmp_path, monkeypatch):
    S12 = s12_tmp(tmp_path, monkeypatch, with_sp=False)
    assert run_quiet(S12, ["--dry-run"]) == 0
    assert not (tmp_path / "s12_values.json").exists() and not (tmp_path / "s12_values_output.txt").exists()


@pytest.mark.parametrize("what", ["a check of SP5", "no value in SP5", "u(SP5) not smaller",
                                  pytest.param("SP4 with a value", marks=pytest.mark.slow),  # these two run all of S12
                                  pytest.param("SP3 not passing", marks=pytest.mark.slow)])
def test_s12_writes_nothing_when_the_use_rule_or_guard_1_fails(tmp_path, monkeypatch, what):
    S12 = s12_tmp(tmp_path, monkeypatch)
    name = {"SP4 with a value": "sp4_value.json", "SP3 not passing": "sp3_value.json"}.get(what, "sp5_value.json")
    d = json.loads((tmp_path / name).read_text())
    if what == "a check of SP5":
        d["checks"]["3_sp3_rows_reproduced"] = False
    elif what == "no value in SP5":
        d["value"] = None
    elif what == "SP4 with a value":
        d["value"] = d["both"]["(10, 8, 1500)"]
    elif what == "u(SP5) not smaller":
        d["u"] = 1.5e-3
    else:
        d["all_checks_pass"] = False
    (tmp_path / name).write_text(json.dumps(d))
    assert run_quiet(S12, []) == 1
    assert not (tmp_path / "s12_values.json").exists() and not (tmp_path / "s12_values_output.txt").exists()


def test_s12_output_lists_the_inputs_it_kept():
    text = (W5 / "s12_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert "widened: False" in text and "rule SP5" in text and "rule SP3" in text
    assert math.isfinite(load("s12_values.json")["values"]["2^3P"]["S_HR"]["change"])
