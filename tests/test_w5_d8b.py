"""Tests of W5 run 8: stage D8 part 2a, the high-energy electron-nucleus vacuum polarization in d dimensions
(helium/w5/d8_vp_highenergy.py); stage D7 part 2a, the hydrogenic nS expectation values of the first-order
operators (helium/w5/d7_hydrogen_ops.py); and stage D8 part 2b, H_L^en rewritten and the delta terms of E_VP^en
assembled (helium/w5/d8_vp_en_assembly.py); and stage D3 part 2a, the d-dimensional [Z^2/r^4]_eps as the cutoff
operator plus delta terms (helium/w5/d3_ddim_r4.py); with their comparisons (compare_d8b.py, compare_d7b.py,
compare_d8c.py, compare_d3b.py)."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import mpmath as mp
import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d7_hydrogen_ops as d7b  # noqa: E402
import d8_vp_en_assembly as d8c  # noqa: E402
import d8_vp_highenergy as d8b  # noqa: E402


# ---------------------------------------------------------------------------------------------- D8 part 2a

def test_committed_values_d8b():
    res = json.loads((W5 / "d8_vp_highenergy.json").read_text())
    assert res["T_numerator"] == "4 + q1.q2"
    assert res["E_H1"] == {"finite": "-2/7", "pole": "0"}
    assert res["E_H2"] == {"finite": "-32/225", "pole": "1/15"}
    assert res["moments"] == {"-2": "1/15", "-3": "1/140", "-4": "1/945"}


def test_forward_numerator_two_routes():
    T_avg, T_trace, q1q2, ok = d8b.forward_numerator()
    assert ok
    assert sp.expand(T_avg - 4 - q1q2) == 0
    assert sp.expand(T_avg - T_trace) == 0
    T_cl, w = d8b.clifford_trace_route()
    assert sp.expand(T_cl - 4 - w) == 0


def test_reduction_rules():
    t = sp.Symbol("t", positive=True)
    # 1/(q1^2 (q1^2 + t) q2^4 q12^2) -> -(1/t) A(2, 1, 1)
    assert d8b.reduce_term(sp.Integer(1), {"1": 1, "2": 2, "12": 1}, "1") == [(-1 / t, 2, 1)]
    # q12^2/(q12^2 + t) / (q1^4 q2^4) -> -t A(2, 2, 1)
    assert d8b.reduce_term(sp.Integer(1), {"1": 2, "2": 2, "12": -1}, "12") == [(-t, 2, 2)]
    # a massless line with exponent 0 leaves a scaleless one-loop factor: zero
    assert d8b.reduce_term(sp.Integer(1), {"1": 0, "2": 2, "12": 0}, "1") == []


def test_two_loop_formula_and_spectral_integrals():
    n1, n2, n3, d = sp.symbols("n1 n2 n3 d", positive=True)
    assert sp.gammasimp(d8b.a8_nested(n1, n2, n3, d) / d8b.a8_closed(n1, n2, n3, d)) == 1
    for name, rel in d8b.numeric_one_loop_checks():
        assert rel < 1e-12, name
    for s, m in ((-2, sp.Rational(1, 15)), (-3, sp.Rational(1, 140))):
        assert sp.nsimplify(sp.simplify(d8b.M_closed(sp.Integer(s)))) == m


def test_e_h1_in_three_dimensions_by_hand():
    """E_H1 at d = 3: 4 (4 pi)^3 (-1/pi) M(-3) [-(2) A(2,1,1) + A(2,2,1)] with A at m^2 = 1."""
    d = sp.Integer(3)
    val = 4 * (4 * sp.pi) ** 3 * (-1 / sp.pi) * sp.Rational(1, 140) * (-2 * d8b.a8_closed(2, 1, 1, d) + d8b.a8_closed(2, 2, 1, d))
    assert sp.nsimplify(sp.simplify(val)) == sp.Rational(-2, 7)


@pytest.mark.slow
def test_d8b_script_reproduces_the_committed_json(tmp_path):
    shutil.copy(W5 / "d8_vp_highenergy.py", tmp_path)
    subprocess.run([sys.executable, str(tmp_path / "d8_vp_highenergy.py")], capture_output=True, text=True, check=True)
    assert json.loads((tmp_path / "d8_vp_highenergy.json").read_text()) == json.loads((W5 / "d8_vp_highenergy.json").read_text())


def test_comparison_d8b_is_reproduced():
    res = subprocess.run([sys.executable, str(W5 / "compare_d8b.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_d8b_output.txt").read_text().splitlines()
    produced = res.stdout.splitlines()
    assert [x for x in committed if not x.startswith("Source lines")] == [x for x in produced if not x.startswith("Source lines")]
    assert "9 of 9 rows equal." in res.stdout


# ---------------------------------------------------------------------------------------------- D7 part 2a

def test_committed_values_d7b():
    res = json.loads((W5 / "d7_hydrogen_ops.json").read_text())
    s1 = res["states"]["1s"]
    assert s1["Z^3/r^3"] == "-4*Z**6*log(Z) - 4*Z**6*log(2)"
    assert s1["Z^2/r^4"] == "8*Z**6*log(Z) - 8*Z**6 + 8*Z**6*log(2)"
    assert res["states"]["2s"]["p Z^2/r^2 p"] == "5*Z**6/16"
    assert sorted(res["states"]) == ["1s", "2s", "3s", "4s", "5s"]


def test_cutoff_limits_against_numerical_integration():
    e3, e4 = d7b.numeric_check(2, Zval=3, a=mp.mpf("1e-22"))
    assert e3 < 1e-17 and e4 < 1e-17


def test_cutoff_definition_has_no_leftover_cutoff_terms():
    """The closed form of <1/r^4> for 1s, by direct SymPy limit of the definition (a second route).

    SymPy writes the integral with Ei(-2Za) on its principal branch, which leaves an imaginary constant
    (-8 i pi Z^4, from log(-x)) in a manifestly real integral; the test checks that this is all of the
    imaginary part and that the real part equals the closed form."""
    Z, r, a = d7b.Z, d7b.r, sp.Symbol("a", positive=True)
    f = 4 * Z**3 * sp.exp(-2 * Z * r)
    f0, f1 = f.subs(r, 0), sp.diff(f, r).subs(r, 0)
    integral = sp.integrate(f / r**2, (r, a, sp.oo))
    lim = sp.expand(sp.limit(integral - f0 / a + f1 * (sp.EulerGamma + sp.log(a)), a, 0))
    re_part, im_part = lim.as_real_imag()
    assert sp.simplify(im_part + 8 * sp.pi * Z**4) == 0
    assert sp.simplify(sp.expand_log(re_part - d7b.inv_r4(1), force=True)) == 0


def test_d7b_values_reproduced():
    res = json.loads((W5 / "d7_hydrogen_ops.json").read_text())
    for n in (1, 3, 5):
        z2r4 = sp.expand(sp.expand_log(d7b.Z**2 * d7b.inv_r4(n), force=True))
        z3r3 = sp.expand(sp.expand_log(d7b.Z**3 * d7b.inv_r3(n), force=True))
        assert str(z2r4) == res["states"][f"{n}s"]["Z^2/r^4"]
        assert str(z3r3) == res["states"][f"{n}s"]["Z^3/r^3"]
    dphi = d7b.ddim_pdeltap()
    assert dphi.has(sp.Symbol("epsilon", positive=True))


def test_comparison_d7b_is_reproduced():
    res = subprocess.run([sys.executable, str(W5 / "compare_d7b.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_d7b_output.txt").read_text().splitlines()
    produced = res.stdout.splitlines()
    assert [x for x in committed if not x.startswith("Source lines")] == [x for x in produced if not x.startswith("Source lines")]
    assert "28 of 28 rows equal." in res.stdout


# ---------------------------------------------------------------------------------------------- D8 part 2b

def test_committed_values_d8c():
    res = json.loads((W5 / "d8_vp_en_assembly.json").read_text())
    assert res["c_L"] == "-13/210"
    assert res["Y_L"] == "13/14"
    assert res["X_total_pole"] == "0"
    assert "127*Z**2/105" in res["X_total"]


def test_double_commutator_identity():
    assert d8c.double_commutator_check()


def test_d8c_script_reproduces_the_committed_json(tmp_path):
    for name in ("d8_vp_en_assembly.py", "d8_vp_lowenergy.json", "d8_vp_highenergy.json"):
        shutil.copy(W5 / name, tmp_path)
    subprocess.run([sys.executable, str(tmp_path / "d8_vp_en_assembly.py")], capture_output=True, text=True, check=True)
    assert json.loads((tmp_path / "d8_vp_en_assembly.json").read_text()) == json.loads((W5 / "d8_vp_en_assembly.json").read_text())


def test_comparison_d8c_is_reproduced():
    res = subprocess.run([sys.executable, str(W5 / "compare_d8c.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_d8c_output.txt").read_text().splitlines()
    produced = res.stdout.splitlines()
    assert [x for x in committed if not x.startswith("Source lines")] == [x for x in produced if not x.startswith("Source lines")]
    assert "7 of 7 rows equal." in res.stdout


# ---------------------------------------------------------------------------------------------- D3 part 2a

def test_committed_values_d3b():
    res = json.loads((W5 / "d3_ddim_r4.json").read_text())
    assert res["D_pole"] == "-2"
    assert res["X_L"]["2"] == "8"
    assert res["L_without_ln4pi_and_gamma"] == [2]
    assert res["E_sec_delta_coefficient_from_cX2"] == "-2*log(alpha) - 2 + 1/(2*epsilon)"
    assert res["pole_sum_with_E_H2"] == "0"
    assert res["scaling_check_on_d7"] is True


def test_d3b_script_reproduces_the_committed_json(tmp_path):
    for name in ("d3_ddim_r4.py", "d7_hydrogen_ops.json", "d8_vp_highenergy.json"):
        shutil.copy(W5 / name, tmp_path)
    subprocess.run([sys.executable, str(tmp_path / "d3_ddim_r4.py")], capture_output=True, text=True, check=True)
    assert json.loads((tmp_path / "d3_ddim_r4.json").read_text()) == json.loads((W5 / "d3_ddim_r4.json").read_text())


def test_comparison_d3b_is_reproduced():
    res = subprocess.run([sys.executable, str(W5 / "compare_d3b.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_d3b_output.txt").read_text().splitlines()
    produced = res.stdout.splitlines()
    assert [x for x in committed if not x.startswith("Source lines")] == [x for x in produced if not x.startswith("Source lines")]
    assert "6 of 6 rows equal." in res.stdout


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    import compare_d3b
    import compare_d7b
    import compare_d8b
    import compare_d8c
    assert compare_d3b.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d8b.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d7b.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d8c.check_sources(os.environ["W5_SOURCES"]) == []
