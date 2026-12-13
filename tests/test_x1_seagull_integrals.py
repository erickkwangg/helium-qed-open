"""Tests for X1 step-3 groundwork: integrals with the seagull denominator 1/(k1 + k2).

Exploratory (DEVIATIONS.md D-001). See helium/derivation/a7-nonradiative/x1/seagull_integrals.py.
"""

import importlib.util
import os
import sys

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
X1 = os.path.join(ROOT, "helium", "derivation", "a7-nonradiative", "x1")


def load(name):
    if X1 not in sys.path:
        sys.path.insert(0, X1)
    spec = importlib.util.spec_from_file_location("x1_" + name, os.path.join(X1, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


sg = load("seagull_integrals")


def test_split_identity():
    assert sg.split_identity_residual() == 0


def test_finite_remainder_exact_matches_quadrature():
    tr, qq = sg.finite_remainder()
    ntr, nqq = sg.finite_remainder_numeric(dps=15)
    assert abs(float(tr) - float(ntr)) < 1e-10
    assert abs(float(qq) - float(nqq)) < 1e-10
    # the exact values found (|q| = 1): (1 - 22 ln 2)/(15 pi^2) and (1 - 2 ln 2)/(5 pi^2)
    assert sp.simplify(tr - (1 - 22 * sp.log(2)) / (15 * sp.pi**2)) == 0
    assert sp.simplify(qq - (1 - 2 * sp.log(2)) / (5 * sp.pi**2)) == 0


def test_reduced_e43_matches_pyp20_and_output(tmp_path):
    res = sg.main(path=str(tmp_path / "out.txt"))
    for key in ("delta", "qq"):
        assert sp.simplify(res[key] - sg.PYP20_H43[key]) == 0
    fresh = (tmp_path / "out.txt").read_text(encoding="utf-8")
    with open(os.path.join(X1, "seagull_integrals_output.txt"), encoding="utf-8") as fh:
        assert fh.read() == fresh
