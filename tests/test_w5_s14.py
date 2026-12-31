"""Tests of rule S14 (rule S13 for 2^3P with rule SP7's S_HR, helium/w5/s14_shr_sp7.py). W5 run 53. S14 only reads
committed values, but a run of all of it takes about 5 to 8 s, so the tests that run all of it beyond the first
two are marked slow."""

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

INPUTS = ["sq1_value.json", "sp6_value.json", "ps1_value.json", "ps2_value.json"] + [
    f"s{k}_values.json" for k in range(5, 14)]
NEW, CUR = "S14 (rule SP7)", "S13 (rule SQ1)"


def load(name):
    return json.loads((W5 / name).read_text())


def s14_tmp(tmp_path, monkeypatch, with_sp7=True):
    import s14_shr_sp7 as S14
    for name in INPUTS + (["sp7_value.json"] if with_sp7 else []):
        shutil.copy(W5 / name, tmp_path / name)
    monkeypatch.setattr(S14, "HERE", tmp_path)
    # the 40 digits the rule sets when it is first imported; a later rule's test file that imported it earlier in
    # the same process leaves mpmath at the precision conftest.py restores (W5 run 81, as run 80 for S19 and S20)
    monkeypatch.setattr(S14.mp.mp, "dps", 40)
    return S14


def run_quiet(S14, argv):
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        rc = S14.main(argv)
    return rc, out.getvalue()


def test_s14_rerun_reproduces_committed_files(tmp_path, monkeypatch):
    S14 = s14_tmp(tmp_path, monkeypatch)
    assert run_quiet(S14, [])[0] == 0
    for name in ("s14_values.json", "s14_values_output.txt"):
        assert (tmp_path / name).read_text() == (W5 / name).read_text(), name


def test_use_rule_by_hand_from_the_committed_files():
    """Rule SP6's use rule (carried to SP7), redone without S14's code: SP7 replaces SQ1's S_HR(2^3P), not widened."""
    s14, sp7, sp6, sq1, s13 = (load(n) for n in ("s14_values.json", "sp7_value.json", "sp6_value.json",
                                                 "sq1_value.json", "s13_values.json"))
    assert s14["rule"] == "S14" and s14["all_guards_pass"] is True and all(s14["guards"].values())
    assert sp7["rule"] == "SP7" and len(sp7["checks"]) == 9 and all(c is True for c in sp7["checks"].values())
    vq, uq = sq1["states"]["2^3P"]["value"], sq1["states"]["2^3P"]["u"]
    vn, un = sp7["value"], sp7["u"]
    assert un < uq and abs(vn - vq) <= un + uq  # replaced, and no widening
    s = s14["values"]["2^3P"]["S_HR"]
    assert s[NEW] == {"value": vn, "u": un} and s[CUR] == {"value": vq, "u": uq}
    assert s["rule SP7 as stored"] == {"value": vn, "u": un}
    assert s["use rule"]["u_SP7_below_u_current"] is True and s["use rule"]["widened"] is False
    assert s["use rule"]["abs_SP7_minus_current"] == abs(vn - vq) and s["use rule"]["u_SP7_plus_u_current"] == un + uq
    assert s["change"] == vn - vq
    # the S_HR S14 replaces is the one S13 used; SP7's value is s_LD + SQ1's correction; SP6 differs in the noise only
    assert s13["values"]["2^3P"]["S_HR"][CUR] == {"value": vq, "u": uq}
    assert sp7["sq1_value"] == vq and sp7["sq1_u"] == uq
    assert sp7["sq1_correction"] == sq1["states"]["2^3P"]["correction"]
    assert vn == pytest.approx(sp7["s_LD"] + sp7["sq1_correction"], rel=1e-15)
    assert abs(math.fsum(sp7["u_parts"].values()) - un) <= 1e-15
    assert sp6["value"] == vn and sp6["u"] != un
    assert {k for k in sp7["u_parts"] if sp7["u_parts"][k] != sp6["u_parts"][k]} == {"noise_ld"}
    assert sp6["u"] < un  # SP7's u, the one S14 takes, is the larger of the two


def test_use_rule_is_s13s():
    import s13_shr_sq1 as S13
    import s14_shr_sp7 as S14
    assert S14.use_rule is S13.use_rule
    cur = (190.798614871, 2.72e-4)
    assert S14.use_rule((190.798615831, 4.34e-5), cur) == ((190.798615831, 4.34e-5), True, False)
    used, rep, wid = S14.use_rule((190.70, 1.0e-4), cur)  # the dry run's made-up value: widened
    assert rep and wid and used[1] == pytest.approx(1.0e-4 + abs(190.70 - cur[0]), rel=1e-15)
    assert S14.use_rule((190.7986, 2.72e-4), cur) == (None, False, False)  # u not smaller: SQ1 stays


def test_s14_changes_2_3P_through_s_hr_only():
    """Each 2^3P value moves from rule S13's by its exact S_HR coefficient times S_HR's change; 2^3S and He+ are not
    touched."""
    s14, s13, s7 = load("s14_values.json"), load("s13_values.json"), load("s7_values.json")
    assert s14["values"]["He+(1S)"] == s7["values"]["He+(1S)"]
    assert s14["values"]["2^3S"] == "unchanged: rule S13 (s13_values.json)"
    mp.mp.dps = 30
    alpha = 1 / mp.mpf("137.035999206")  # rule S5's alpha^-1 (PYP21 Table 6's caption)
    c_se = (mp.mpf(5) / 9 + mp.mpf(2) / 3 * mp.log(alpha**-2 / 2)) / mp.pi
    c_vp = -mp.mpf(2) / (15 * mp.pi)
    p, q = s14["values"]["2^3P"], s13["values"]["2^3P"]
    assert p["replaces_rule"] == "S13"
    d = p["S_HR"]["dE_dS_HR"]
    assert d["E_SE"] == pytest.approx(float(c_se), rel=1e-14) and d["E_VP"] == pytest.approx(float(c_vp), rel=1e-14)
    assert d["E_rad2"] == d["E_rad3"] == 0.0 and d["total"] == pytest.approx(float(c_se + c_vp), rel=1e-14)
    dx = Decimal(repr(p["S_HR"][NEW]["value"])) - Decimal(repr(p["S_HR"][CUR]["value"]))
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
    # u combined linearly: each u_num changes by |coefficient| x (u(SP7) - u(SQ1)) (to the 4 stored digits)
    du = p["S_HR"][NEW]["u"] - p["S_HR"][CUR]["u"]
    for t, c in (("E_SE", c_se), ("E_VP", c_vp)):
        want = float(q["terms"][t]["u_num"]) + abs(float(c)) * du
        assert float(p["terms"][t]["u_num"]) == pytest.approx(want, rel=2e-3)
    want = float(q["total"]["u_num_A_T_joint"]) + abs(float(c_se + c_vp)) * du
    assert float(p["total"]["u_num_A_T_joint"]) == pytest.approx(want, rel=2e-3)
    assert p["largest_u_parts_of_A_T"]["S_HR"] == pytest.approx(abs(float(c_se + c_vp)) * p["S_HR"][NEW]["u"], rel=1e-12)
    unit_khz = Decimal(q["total"]["A_T_kHz"]) / Decimal(q["total"]["A_T"])
    assert abs(Decimal(p["total"]["change_kHz"]) - (Decimal(p["total"]["A_T"]) - Decimal(q["total"]["A_T"])) * unit_khz) < Decimal("1e-5")
    # the inputs S14 kept: 2^3P's S_spin (rule S11's) and Q57 (rule QP2's), as S13
    assert p["S_spin"]["rule S11 (as S12, S13)"] == q["S_spin"]["rule S11 (as S12)"]
    assert p["Q57"]["rule QP2 (as S10 to S13)"] == q["Q57"]["rule QP2 (as S10 to S12)"]


def test_s14_dry_run_writes_nothing(tmp_path, monkeypatch):
    S14 = s14_tmp(tmp_path, monkeypatch, with_sp7=False)
    rc, text = run_quiet(S14, ["--dry-run"])
    assert rc == 0 and "DRY RUN" in text and "widened: True" in text and "All guards pass: True" in text
    assert not (tmp_path / "s14_values.json").exists() and not (tmp_path / "s14_values_output.txt").exists()


def set_omega_step(d, value):
    """Make SP7's (or SP6's) u larger by its Omega-step part, keeping u the sum of its parts."""
    d["u_parts"]["omega_step_x2"] = value
    d["u"] = math.fsum(d["u_parts"].values())


@pytest.mark.parametrize("what", ["u not smaller",
                                  pytest.param("one of SP7's checks fails", marks=pytest.mark.slow),  # these run all
                                  pytest.param("SP6's value is not SP7's", marks=pytest.mark.slow),  # of S14
                                  pytest.param("SP7's u is not the sum of its parts", marks=pytest.mark.slow),
                                  pytest.param("SP7's SQ1 value is not SQ1's", marks=pytest.mark.slow)])
def test_s14_writes_nothing_when_the_use_rule_or_guard_1_fails(tmp_path, monkeypatch, what):
    S14 = s14_tmp(tmp_path, monkeypatch)
    d = json.loads((tmp_path / "sp7_value.json").read_text())
    d6 = json.loads((tmp_path / "sp6_value.json").read_text())
    if what == "u not smaller":  # guard (1) still passes: SP6's parts are changed the same way
        set_omega_step(d, 3.0e-4)
        set_omega_step(d6, 3.0e-4)
    elif what == "one of SP7's checks fails":
        d["checks"]["7_scaled_rounding"] = False
    elif what == "SP6's value is not SP7's":
        d6["value"] = 190.7986
    elif what == "SP7's u is not the sum of its parts":
        d["u"] = 4.0e-5
    else:
        d["sq1_value"] = 190.7986
    (tmp_path / "sp7_value.json").write_text(json.dumps(d))
    (tmp_path / "sp6_value.json").write_text(json.dumps(d6))
    rc, text = run_quiet(S14, [])
    assert rc == 1
    assert not (tmp_path / "s14_values.json").exists() and not (tmp_path / "s14_values_output.txt").exists()
    if what == "u not smaller":
        assert "No value: by rule SP6's use rule (carried to SP7) SQ1's S_HR stays." in text and "FAIL" not in text
    elif what == "SP7's u is not the sum of its parts":
        # guard (1) leaves SP7 without a value, so S14 stops at the use rule (as S13 does); the guards line says why
        assert "u the sum of its parts, value s_LD + SQ1's correction: FAIL" in text
        assert "No value: by rule SP6's use rule (carried to SP7) SQ1's S_HR stays." in text
    else:
        assert "FAIL" in text and "No value (a guard failed)." in text


def test_s14_output_lists_2_3P_only():
    text = (W5 / "s14_values_output.txt").read_text()
    assert "All guards pass: True" in text and "FAIL" not in text
    assert text.count("widened: False") == 1 and "S13 (rule SQ1)" in text
    assert "2^3S: unchanged, rule S13 (s13_values.json)." in text and "2^3S S_HR" not in text
