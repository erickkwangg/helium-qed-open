"""Tests of W5 run 7: stage D3 part 1, the second-order rewriting and the coefficients of S_HR
(helium/w5/d3_second_order.py), with its comparison (compare_d3.py)."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import d3_second_order as d3  # noqa: E402


def _quiet(_line):
    pass


def test_committed_values():
    res = json.loads((W5 / "d3_second_order.json").read_text())
    A, C, D = res["A_identities"], res["C_first_order_leftovers"], res["D_coefficients"]
    assert (A["Q"]["a"], A["Q"]["b"]) == ("-1/4", "1/2")
    assert (A["Qprime"]["a"], A["Qprime"]["b"]) == ("2", "0")
    assert A["pointwise_checks"]["negative_controls_failing"] == "5 of 5"
    assert C["X2"] == {"Z^2/r1^4 + Z^2/r2^4": "-1/4", "Z (r1/r1^3 - r2/r2^3).r/r^3": "1/2"}
    assert D["SHR_coefficient_VP_times_pi"] == "-2/15"
    assert D["SHR_coefficient_SE_times_pi"] == "5/9 + (2/3)*ln(alpha^-2/2)"
    assert D["I_eps_pole"] == "1/6"


def test_rewriting_on_another_exact_model():
    out = d3.part_b(_quiet, n=5, seed=11)
    assert out["exact_model_difference"] == "0"


def test_pointwise_check_is_not_vacuous():
    """A wrong H_R must fail the same exact pointwise test that the derived one passes."""
    pts = d3.exact_points()
    f = d3.f
    good = d3.H_R_form(f, sp.Rational(-1, 4), sp.Rational(1, 2))
    final = (-(d3.E0 - d3.V) ** 2 * f / 2 - (d3.Z / 4) * d3.radial_grad(f)
             + d3.lap(d3.lap(f, d3.C2), d3.C1) / 4 + d3.breit_ee(f))
    assert d3.vanishes_pointwise(good - final, pts)[0]
    assert not d3.vanishes_pointwise(good - final + d3.ee_grad(f) / 7, pts)[0]


def test_derivation_reproduces_the_committed_json():
    pts = d3.exact_points()
    res = {"stage": "D3 part 1", "A_identities": d3.part_a(pts, _quiet), "B_rewriting": d3.part_b(_quiet),
           "C_first_order_leftovers": d3.part_c(pts, _quiet), "D_coefficients": d3.part_d(_quiet)}
    assert json.loads(json.dumps(res)) == json.loads((W5 / "d3_second_order.json").read_text())


def test_comparison_is_reproduced():
    res = subprocess.run([sys.executable, str(W5 / "compare_d3.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_d3_output.txt").read_text().splitlines()
    # the committed output was made with --sources; that one line is the only difference allowed
    produced = res.stdout.splitlines()
    assert [x for x in committed if not x.startswith("Source lines")] == [x for x in produced if not x.startswith("Source lines")]
    assert "14 of 14 rows equal." in res.stdout


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    import compare_d3
    bad, _skipped = compare_d3.check_sources(os.environ["W5_SOURCES"])
    assert bad == []


# ------------------------------------------------------------------------------------------------
# stage D7 part 1: the one-electron limit of S_HR (helium/w5/d7_hydrogen_shr.py, compare_d7.py)

import d7_hydrogen_shr as d7  # noqa: E402


def test_d7_committed_values():
    res = json.loads((W5 / "d7_hydrogen_shr.json").read_text())
    assert res["reduction"] == {"a": "-1/4", "ap": "2"}
    assert res["states"]["1s"] == {"E0": "-Z**2/2", "E4": "-Z**4/8", "S_HR": "3*Z**6"}
    assert res["states"]["2s"] == {"E0": "-Z**2/8", "E4": "-5*Z**4/128", "S_HR": "27*Z**6/64"}
    # part 1b
    assert res["states"]["3s"] == {"E0": "-Z**2/18", "E4": "-Z**4/72", "S_HR": "85*Z**6/729"}
    assert res["states"]["4s"] == {"E0": "-Z**2/32", "E4": "-13*Z**4/2048", "S_HR": "191*Z**6/4096"}
    assert res["fit_n1_to_n4"] == {"1/n^3": "7/3", "1/n^4": "3", "1/n^5": "-4/3", "1/n^6": "-1"}
    # part 1c
    assert res["states"]["5s"] == {"E0": "-Z**2/50", "E4": "-17*Z**4/5000", "S_HR": "359*Z**6/15625"}
    assert res["fit_predicts_5s"]["equal"] is True


def test_d7_fit_reproduces_every_state():
    res = json.loads((W5 / "d7_hydrogen_shr.json").read_text())
    n = sp.Symbol("n")
    fit = sum(sp.Rational(v) / n**int(k.split("^")[1]) for k, v in res["fit_n1_to_n4"].items())
    for st, val in res["states"].items():
        assert sp.simplify(fit.subs(n, int(st[:-1])) * d7.Z**6 - sp.sympify(val["S_HR"], locals={"Z": d7.Z})) == 0


def test_d7_one_electron_reduction_and_dalgarno_lewis_1s():
    assert d7.part_a(_quiet) == {"a": "-1/4", "ap": "2"}
    Fp, S = d7.shr_dalgarno_lewis_1s()
    assert sp.simplify(Fp + d7.Z**2 / (2 * d7.r)) == 0
    assert sp.simplify(S - 3 * d7.Z**6) == 0


@pytest.mark.slow
def test_d7_ansatz_2s_and_3s_are_reproduced():
    res = d7.shr_ansatz(2)
    assert sp.simplify(res["S"] - sp.Rational(27, 64) * d7.Z**6) == 0
    res = d7.shr_ansatz(3, K=6)
    assert sp.simplify(res["S"] - sp.Rational(85, 729) * d7.Z**6) == 0


def test_d7_comparison_is_reproduced():
    res = subprocess.run([sys.executable, str(W5 / "compare_d7.py")], capture_output=True, text=True, check=True)
    committed = (W5 / "compare_d7_output.txt").read_text().splitlines()
    produced = res.stdout.splitlines()
    assert [x for x in committed if not x.startswith("Source lines")] == [x for x in produced if not x.startswith("Source lines")]
    assert "20 of 20 rows equal." in res.stdout


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_d7_cited_source_lines():
    import compare_d7
    assert compare_d7.check_sources(os.environ["W5_SOURCES"]) == []
