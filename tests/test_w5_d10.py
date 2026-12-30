"""Tests for W5 stage D10, part 1 (helium/w5/d10_vp_gauge.py): E_VP's electron-electron operator in
Coulomb gauge against our own Feynman-gauge result (stage D8 part 1); and part 2
(helium/w5/d10_e9_gauge.py): E_SE's row E_9 in Coulomb gauge against stage D6 part 1's Feynman gauge.

Fast tests read the committed output and re-run the cheap parts (the propagator algebra, the
bound-state continuity identity with its negative control, current conservation at second order).
The slow tests recompute part 2's d = 3 rows with a negative control, and re-run each script (about
two and four minutes) in a temporary copy of the folder, checking that it reproduces the committed
JSON exactly; no test rewrites a committed file.
"""

import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d10_vp_gauge as d10  # noqa: E402


def _stored():
    return json.loads((W5 / "d10_vp_gauge.json").read_text())


def test_committed_result():
    res = _stored()
    assert res["coulomb_gauge_pdp_coefficient_alpha2"] == "26/63"
    assert res["feynman_gauge_pdp_coefficient_alpha2_d8"] == "26/63"
    assert res["equal"] is True
    assert res["coulomb_gauge_pdp_parts"] == {"m1": "16/45", "m2": "2/35"}
    d8 = json.loads((W5 / "d8_vp_lowenergy.json").read_text())
    assert d8["ee_pdp_coefficient_alpha2_total"] == res["feynman_gauge_pdp_coefficient_alpha2_d8"]
    assert all(ok for _, ok in res["checks"]) and len(res["checks"]) >= 40


def test_committed_differences():
    diffs = _stored()["differences_from_FD_at_eta2_times_q2"]
    assert diffs["c"]["C"].startswith("0 identically")
    assert diffs["a"]["FK"].startswith("0 identically") and diffs["b"]["FK"].startswith("0 identically")
    for pres, gauge in (("a", "C"), ("b", "C"), ("d", "C"), ("d", "FK")):
        assert diffs[pres][gauge].startswith("(p'^2 - p^2) x") and "nonzero off the shell" in diffs[pres][gauge]
    text = (W5 / "d10_vp_gauge_output.txt").read_text()
    assert "FAIL" not in text and "checks:" in text and "0 failed" in text
    assert "No printed helium coefficient is used or compared." in text


def test_propagator_forms_recomputed():
    d10.CHECKS.clear()
    d10.propagator_forms()
    assert len(d10.CHECKS) == 4 and all(ok for _, ok in d10.CHECKS)


def test_bound_state_continuity_and_its_negative_control():
    assert d10.bound_state_continuity() is True
    assert d10.bound_state_continuity(momentum_dependent=True) is False


def test_current_conservation_second_order():
    s = d10.setup(order=2)
    X1, X2 = d10.current_conservation(s, 2)
    assert X1.applyfunc(sp.expand) == sp.zeros(2) and X2.applyfunc(sp.expand) == sp.zeros(2)
    # negative control: electron 1's current with electron 2's energy transfer is not conserved off the shell
    bad = (s["q02"] * s["G1"][0] - d10.ETA * sum((s["q"][k] * s["G1"][k + 1] for k in range(3)), sp.zeros(2)))
    bad = bad.applyfunc(lambda x: d10.trunc(x, 3))
    assert bad.applyfunc(sp.expand) != sp.zeros(2)


def test_shell_divisibility_helper():
    s = d10.setup(order=2)
    p1, p2, p1f, p2f = s["p1"], s["p2"], s["p1f"], s["p2f"]
    shell = sp.expand(sum(c ** 2 for c in p1f) + sum(c ** 2 for c in p2f) - sum(c ** 2 for c in p1) - sum(c ** 2 for c in p2))
    ok, _ = d10.divisible_by_shell(sp.expand(shell * p1[0]), s)
    assert ok
    ok2, _ = d10.divisible_by_shell(sp.expand(p1[0] * p2[1]), s)
    assert not ok2


@pytest.mark.slow
def test_script_reproduces_committed_json(tmp_path):
    for f in ("d8_vp_lowenergy.py", "d8_vp_lowenergy.json", "d10_vp_gauge.py"):
        shutil.copy(W5 / f, tmp_path / f)
    out = subprocess.run([sys.executable, str(tmp_path / "d10_vp_gauge.py")], capture_output=True, text=True,
                         timeout=1200, cwd=tmp_path)
    assert out.returncode == 0, out.stderr
    assert (tmp_path / "d10_vp_gauge.json").read_text() == (W5 / "d10_vp_gauge.json").read_text()


# ------------------------------------------------------------------------------------------------
# Stage D10 part 2 (helium/w5/d10_e9_gauge.py): E_9 in Coulomb gauge against d6_e9_e11.py's Feynman gauge


def test_e9_committed_result():
    res = json.loads((W5 / "d10_e9_gauge.json").read_text())
    assert res["dimensions"] == [3, 4] and res["c_zero_in_every_d"] is True
    rows = res["coulomb_minus_feynman_times_q2_at_eta2"]
    for d in ("3", "4"):
        assert rows[d]["c"] == "0 identically (off the shell too)"
        for pres in ("a", "b", "d"):
            assert "F1p" in rows[d][pres] and "vanishes on the shell" in rows[d][pres]
            assert "F2p" not in rows[d][pres] and "F1pp" not in rows[d][pres]
    assert all(ok for _, ok in res["checks"]) and len(res["checks"]) >= 40
    text = (W5 / "d10_e9_gauge_output.txt").read_text()
    assert "FAIL" not in text and "0 failed" in text and "No printed coefficient is used or compared." in text


@pytest.mark.slow
def test_e9_d3_recomputed_and_negative_control():
    import d10_e9_gauge as e9
    assert e9.analyse(3, "c") == 0
    scal = e9.analyse(3, "a")
    P1, P2, q = e9.pieces(3)[1:4]
    om1 = sum(P1[k] * q[k] for k in range(3))
    om2 = sum(P2[k] * q[k] for k in range(3))
    assert sp.expand(scal - 2 * e9.F1p * om1 * (om1 - om2)) == 0
    Dbad, _ = e9.difference(3, "c", transverse=False)
    assert sp.expand(Dbad[0, 0].coeff(e9.ETA, 2)) != 0


@pytest.mark.slow
def test_e9_script_reproduces_committed_json(tmp_path):
    for f in ("d6_e9_e11.py", "d10_e9_gauge.py"):
        shutil.copy(W5 / f, tmp_path / f)
    out = subprocess.run([sys.executable, str(tmp_path / "d10_e9_gauge.py")], capture_output=True, text=True,
                         timeout=1800, cwd=tmp_path)
    assert out.returncode == 0, out.stderr
    assert (tmp_path / "d10_e9_gauge.json").read_text() == (W5 / "d10_e9_gauge.json").read_text()
