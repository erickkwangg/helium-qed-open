"""Tests of W5 run 13, stage D2 part 3: the on-shell one-photon amplitude from Dirac spinors
(helium/w5/d2_onshell_photon.py) and its comparison with PYP21r's delta H_1 (helium/w5/compare_d2c.py)."""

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

import compare_d2c  # noqa: E402

KAP = compare_d2c.KAP


def _diff(d, key, order):
    ours = json.loads((W5 / "d2_onshell_photon.json").read_text())
    gens, p, q, eps, printed = compare_d2c.printed_amplitude(d)
    syms = {str(s): s for s in p + q + eps + [KAP]}
    om = compare_d2c.ours_matrix(gens, ours["coefficients"][str(d)][str(order)], syms)
    sub = {eps[d - 1]: -sum(eps[k] * q[k] for k in range(d - 1)) / q[d - 1]}
    return [sp.simplify(sp.together(x)) for x in (om - printed[key]).subs(sub)]


def test_committed_derivation_checks():
    ours = json.loads((W5 / "d2_onshell_photon.json").read_text())
    assert ours["all_checks_pass"] is True and all(ours["checks"].values())
    assert sorted(ours["coefficients"]) == ["3", "4"]


def test_hermitian_reading_equals_dirac_in_d3():
    assert all(x == 0 for x in _diff(3, 1, 1))
    assert all(x == 0 for x in _diff(3, "3h", 3))


def test_literal_reading_differs_only_in_kappa_in_d3():
    lit = _diff(3, 3, 3)
    assert any(x != 0 for x in lit)
    assert all(sp.expand(x).subs(KAP, 0) == 0 for x in lit)


def test_e4_is_the_same_with_either_reading_in_d3():
    same, differ = compare_d2c.e4_same_with_either_reading(3)
    assert same and differ


def test_committed_comparison_output():
    res = json.loads((W5 / "compare_d2c.json").read_text())
    assert res["n_equal"] == res["n_rows"] == 16
    assert all(r["result"] == "equal" for r in res["rows"])


@pytest.mark.skipif(not os.environ.get("W5_SOURCES"), reason="W5_SOURCES (the LaTeX sources) not set")
def test_cited_source_lines():
    assert compare_d2c.check_sources(os.environ["W5_SOURCES"]) == []


@pytest.mark.slow
def test_whole_script_rerun(tmp_path):
    for f in ("d2_onshell_photon.py", "d6_e9_e11.py", "d1_form_factors.json"):
        shutil.copy(W5 / f, tmp_path / f)
    r = subprocess.run([sys.executable, str(tmp_path / "d2_onshell_photon.py")], cwd=tmp_path, capture_output=True,
                       text=True, timeout=1800)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    new = json.loads((tmp_path / "d2_onshell_photon.json").read_text())
    old = json.loads((W5 / "d2_onshell_photon.json").read_text())
    assert new["coefficients"] == old["coefficients"]


def test_dirac_minus_literal_reading_is_the_stated_term_in_d3():
    """NOTES 22h: at d = 3 the Dirac amplitude minus the literal reading is (i kappa/8)(sigma.q) eps.(p x q)."""
    ours = json.loads((W5 / "d2_onshell_photon.json").read_text())
    gens, p, q, eps, printed = compare_d2c.printed_amplitude(3)
    syms = {str(s): s for s in p + q + eps + [KAP]}
    om = compare_d2c.ours_matrix(gens, ours["coefficients"]["3"]["3"], syms)
    sub = {eps[2]: -(eps[0] * q[0] + eps[1] * q[1]) / q[2]}
    cross = [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]]
    term = sp.I * KAP / 8 * sum(eps[k] * cross[k] for k in range(3)) * sum((gens[k] * q[k] for k in range(3)), sp.zeros(2))
    assert all(sp.simplify(sp.together(x)) == 0 for x in (om - printed[3] - term).subs(sub))
    assert any(sp.simplify(sp.together(x)) != 0 for x in (om - printed[3] + term).subs(sub))
