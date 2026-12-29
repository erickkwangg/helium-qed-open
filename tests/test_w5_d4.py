"""Tests of W5 run 14, stage D4 parts 1 and 1b: E_L1^Lambda and E_L2^Lambda (A, B, C, the identity 2ph:to:3ph and the
assembled H_L2) of E_SE's low-energy part (helium/w5/d4_low_energy.py, d4_l2c.py) and their comparison with PYP21r
(helium/w5/compare_d4.py, compare_d4b.py)."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import compare_d4  # noqa: E402
import compare_d4b  # noqa: E402
import d4_l2c as d4b  # noqa: E402
import d4_low_energy as d4  # noqa: E402
import d6_e5_e6 as d64  # noqa: E402

R = sp.Rational


def test_stored_output_passes_its_checks():
    ours = json.loads((W5 / "d4_low_energy.json").read_text())
    assert ours["all_checks_pass"]
    assert all(ours["checks"].values())
    assert len(ours["checks"]) == 24


def test_prefactors_and_I_eps_rule():
    assert d4.prefactors() == (1, 2)
    assert d4.rule_check()
    rest, pole = d4.expand_with_I(sp.Integer(1))
    assert pole == R(1, 6) and sp.simplify(rest - R(5, 18)) == 0


def test_angular_average_and_resolvent():
    assert d4.resolvent_series() == [-1, 1, -1, 1]
    assert d4.angular_average_d3() == (R(2, 3), 0)
    assert d4.double_commutator_matrix_check()


def test_pointwise_identities_d2():
    assert d4.check_double_commutator_is_laplacian(2)
    assert d4.check_identity_14(2)
    assert d4.check_current_p4(2)
    assert d4.check_current_orbit_orbit(2)
    assert d4.check_identity_L2A(2)
    assert not d4.check_identity_L2A(2, sign_p2=+1)      # negative control


def test_momentum_space_double_commutators():
    assert sp.expand(d4.dc_p_K_p(1) + d4.qq) == 0
    assert sp.expand(d4.dc_p_K_p(2) + d4.qq) == 0
    kern, s1s2 = d4.breit_ee_kernels()
    assert kern["tensor_spin_average"] == 0
    # the orbit-orbit kernel is transverse: -(4 pi/q^2)(P1.P2 - (P1.q)(P2.q)/q^2)
    target = -(4 * sp.pi / d4.qq) * (d4.P1P2 - d4.P1q * d4.P2q / d4.qq)
    assert sp.simplify(kern["orbit_orbit"] - target) == 0


def test_E_L2B_kernel_symmetric_under_electron_exchange():
    # exchange 1 <-> 2 maps P1 <-> P2 and q -> -q; the kernel must be invariant
    ker = sp.expand((d4.dc_A_K_p(1) + d4.dc_A_K_p(2)) * 4 * sp.pi / d4.qq)
    swapped = ker.subs({d4.P1P1: d4.P2P2, d4.P2P2: d4.P1P1, d4.P1q: -d4.P2q, d4.P2q: -d4.P1q}, simultaneous=True)
    assert sp.simplify(ker - swapped) == 0


def test_comparison_all_rows_equal():
    res = json.loads((W5 / "compare_d4.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 21
    assert all(r["result"] == "equal" for r in res["rows"])


def test_comparison_detects_a_changed_coefficient(tmp_path):
    """A deliberately wrong stored coefficient must make the comparison fail."""
    src = json.loads((W5 / "d4_low_energy.json").read_text())
    src["H_L1"]["ee_sigma1.sigma2_q^2"]["finite"] = "5/27"
    work = tmp_path / "w5"
    work.mkdir()
    for f in ("compare_d4.py", "d4_low_energy.py", "d3_second_order.json"):
        shutil.copy(W5 / f, work / f)
    (work / "d4_low_energy.json").write_text(json.dumps(src))
    out = subprocess.run([sys.executable, str(work / "compare_d4.py")], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 1
    assert "DIFFERENT" in out.stdout


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_source_lines():
    assert compare_d4.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d4b.check_sources(os.environ["W5_SOURCES"]) == []


# ---- part 1b ----

def test_part1b_stored_output_and_comparison():
    ours = json.loads((W5 / "d4_l2c.json").read_text())
    assert ours["all_checks_pass"] and all(ours["checks"].values())
    res = json.loads((W5 / "compare_d4b.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 18


def test_one_loop_integrals():
    assert sp.simplify(sp.gammasimp(d4b.G(1, 1) - d64.bubble(d4.D))) == 0
    assert d4b.G(1, 0) == 0 and d4b.G(0, 1) == 0 and d4b.G(2, -1) == 0      # scaleless
    C, terms = d4b.reduce_IC()
    assert sp.simplify(C.subs(d4.D, 3) - R(1, 16)) == 0
    assert sum(t[4] == "True" for t in terms) == 2                           # only G(1,1) and G(2,1) survive


def test_coordinate_route_d3():
    two_r4, coord = d4b.coordinate_route_d3()
    assert two_r4 and sp.simplify(coord + 2 * sp.pi**2) == 0


def test_part1b_pointwise_identities_d2():
    assert d4b.check_EL2C_commutator(2)
    assert d4b.check_TTK(2)


def test_gradK_gradV_with_negative_control():
    assert d4b.check_gradK_gradV()
    assert not d4b.check_gradK_gradV(sign_FF=2)


def test_part1b_comparison_detects_a_changed_coefficient(tmp_path):
    src = json.loads((W5 / "d4_l2c.json").read_text())
    src["H_L2"]["pi alpha^3 q"]["finite"] = "1/3"
    work = tmp_path / "w5"
    work.mkdir()
    shutil.copy(W5 / "compare_d4b.py", work / "compare_d4b.py")
    (work / "d4_l2c.json").write_text(json.dumps(src))
    out = subprocess.run([sys.executable, str(work / "compare_d4b.py")], capture_output=True, text=True, cwd=tmp_path)
    assert out.returncode == 1
    assert "DIFFERENT" in out.stdout


@pytest.mark.slow
def test_whole_script_reproduces_stored_output(tmp_path):
    work = tmp_path / "w5"
    work.mkdir()
    for f in ("d4_low_energy.py", "d3_second_order.json", "d2_h5_se.json", "d6_e1_e16.json", "d6_e5_e6.json"):
        shutil.copy(W5 / f, work / f)
    subprocess.run([sys.executable, str(work / "d4_low_energy.py")], check=True, capture_output=True, cwd=tmp_path)
    new = json.loads((work / "d4_low_energy.json").read_text())
    old = json.loads((W5 / "d4_low_energy.json").read_text())
    assert new == old


@pytest.mark.slow
def test_part1b_whole_script_reproduces_stored_output(tmp_path):
    work = tmp_path / "w5"
    work.mkdir()
    for f in list(W5.glob("d*.py")) + list(W5.glob("d*.json")):     # the stage scripts it imports and their outputs
        shutil.copy(f, work / f.name)
    subprocess.run([sys.executable, str(work / "d4_l2c.py")], check=True, capture_output=True, cwd=tmp_path)
    new = json.loads((work / "d4_l2c.json").read_text())
    old = json.loads((W5 / "d4_l2c.json").read_text())
    assert new == old
