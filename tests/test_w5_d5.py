"""Tests of W5 run 16, stage D5 parts 1 and 1b: the middle-energy part H_M = H_M1 + H_M2 of E_SE
(helium/w5/d5_middle_energy.py), H_M1's constant exactly (helium/w5/d5_m1_exact.py) and their comparisons with PYP21r
(helium/w5/compare_d5.py, compare_d5b.py)."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import mpmath
import pytest
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import compare_d5  # noqa: E402
import compare_d5b  # noqa: E402
import d5_m1_exact as d5x  # noqa: E402
import d5_middle_energy as d5  # noqa: E402

R = sp.Rational


def test_stored_output_passes_its_checks():
    ours = json.loads((W5 / "d5_middle_energy.json").read_text())
    assert ours["all_checks_pass"]
    assert all(ours["checks"].values())
    assert len(ours["checks"]) == 25


def test_phases_of_the_triple_seagull():
    ph = d5.check_phases()
    assert ph["printed"] == [True, True, False]
    assert ph["printed_third_leftover"] == "-2*k3*r2"
    assert ph["third_with_reading"]


def test_triple_seagull_algebra():
    assert d5.bracket_from_resolvents()
    assert d5.check_perp_contraction()
    assert d5.partial_fractions_ok()
    assert d5.spheroidal_jacobian()
    assert d5.spheroidal_subtraction_check()


def test_radiative_photon_integrals_numerically():
    assert d5.check_radial_formula()
    assert d5.check_K3_numeric()
    assert d5.check_G_noninteger()


def test_K3_limit_and_asymptotics():
    ok, lim = d5.K3_limit_check()
    assert ok
    form_ok, at3 = d5.asymptotic_coefficient()
    assert form_ok
    assert sp.simplify(at3 * sp.Symbol("k", positive=True) ** 2 + 1 / sp.pi**2) == 0


def test_retardation_expansion_of_the_six_orderings():
    alg = d5.retardation_algebra()
    assert alg["middle_orderings_scaleless"]
    assert alg["zeroth_order_cancels"]
    assert alg["first_order_equals_double_commutator"]
    assert len(alg["first_order_words"]) == 3


def test_reduction_detects_a_wrong_target():
    """Negative control: a target with the wrong sign of one word does not match."""
    K = d5.K1s + d5.K2s
    red = d5._reduce({("A", "X", "B", "S"): -2 / (d5.K1s**2 * K)})
    assert red   # nonzero, survives the reduction
    bad = d5._reduce({("A", "X", "B", "S"): 2 / (d5.K1s**2 * K)})
    assert all(sp.simplify(red[w] + bad[w]) == 0 for w in red)
    # pure 1/k2 terms are dropped as scaleless
    assert d5._reduce({("A", "X", "B", "S"): 1 / (d5.K1s * d5.K2s**2)}) == {}


def test_e_m2_bookkeeping():
    assert d5.prefactor_M2()
    assert d5.nucleus_part_drops()
    assert d5.shift_projection()
    coef, terms = d5.k1_integral()
    assert sum(1 for t in terms if t[4]) == 3     # three terms are not scaleless


def test_low_precision_J_reproduces_stored_h1():
    ours = json.loads((W5 / "d5_middle_energy.json").read_text())
    J = d5.J_spheroidal(dps=15, extra=10)
    with mpmath.workdps(30):
        h1 = 4 * J / (3 * mpmath.pi**3)
        assert abs(h1 - mpmath.mpf(ours["H_M1"]["h1"])) < mpmath.mpf(10) ** (-12)


def test_stored_values_are_consistent():
    ours = json.loads((W5 / "d5_middle_energy.json").read_text())
    h2 = ours["H_M2"]
    assert sp.simplify(sp.sympify(h2["h_lnq"]) + 4 * sp.sympify(h2["h_pole"])) == 0
    ident = sp.sympify(ours["H_M1"]["h1_identified_exact"])
    with mpmath.workdps(30):
        assert abs(mpmath.mpf(sp.N(ident, 30)) - mpmath.mpf(ours["H_M1"]["h1"])) < mpmath.mpf(10) ** (-22)
    tot = sp.sympify(ours["H_M"]["finite"], locals={"ln2": sp.log(2)})
    assert sp.simplify(tot - ident - sp.sympify(h2["h_finite"])) == 0


def test_comparison_output():
    cmp = json.loads((W5 / "compare_d5.json").read_text())
    assert cmp["n_rows"] == 18
    assert cmp["n_equal"] == 17
    assert [r["row"] for r in cmp["rows"] if not r["equal"]] == ["E_M1 third ordering: phases as printed"]


def test_comparison_detects_a_changed_coefficient(tmp_path):
    work = tmp_path / "w5"
    work.mkdir()
    shutil.copy(W5 / "compare_d5.py", work)
    data = json.loads((W5 / "d5_middle_energy.json").read_text())
    data["H_M2"]["h_finite"] = "5/9"
    (work / "d5_middle_energy.json").write_text(json.dumps(data))
    out = subprocess.run([sys.executable, str(work / "compare_d5.py")], capture_output=True, text=True, cwd=tmp_path)
    assert "16 of 18 rows equal" in out.stdout


@pytest.mark.slow
def test_H_M2_exact_reproduces_stored_output():
    ours = json.loads((W5 / "d5_middle_energy.json").read_text())
    exact, terms, hm1, h0, ok = d5.H_M2_exact()
    assert ok
    assert str(hm1) == ours["H_M2"]["h_pole"]
    assert str(h0) == ours["H_M2"]["h_finite"]


@pytest.mark.slow
def test_double_commutator_pointwise():
    assert d5.double_commutator_pointwise()


def test_part1b_stored_output():
    ours = json.loads((W5 / "d5_m1_exact.json").read_text())
    assert ours["all_checks_pass"] and len(ours["checks"]) == 9
    assert sp.simplify(sp.sympify(ours["h1_exact"]) - (-R(1, 3) + R(4, 3) * sp.log(2))) == 0
    cmp = json.loads((W5 / "compare_d5b.json").read_text())
    assert cmp["n_equal"] == cmp["n_rows"] == 2


def test_part1b_steps():
    assert d5x.t_representation()
    assert d5x.check_bubble_numeric()
    assert d5x.frullani_check()
    t, Phi = d5x.Phi_closed()
    with mpmath.workdps(20):
        assert abs(mpmath.mpf(sp.N(Phi.subs(t, 1), 25)) - d5x.G_direct(1)) < mpmath.mpf(10) ** (-15)


def test_part1b_exact_J_reproduced():
    t, Phi = d5x.Phi_closed()
    J, integrand, rest, diff_ok = d5x.J_exact(Phi, t)
    assert diff_ok
    assert sp.simplify(sp.expand_log(J - sp.pi**3 * (4 * sp.log(2) - 1) / 4, force=True)) == 0


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d5.check_sources(os.environ["W5_SOURCES"]) == []
    assert compare_d5b.check_sources(os.environ["W5_SOURCES"]) == []
