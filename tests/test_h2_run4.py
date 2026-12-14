"""Tests for task H2, run 4: S_HR from closed-form Dalgarno-Lewis functions (helium/derivation/c1-coefficient/).

Exact leading order S_HR_0, the DL functions, the two-electron integrals with logarithms, small-basis first-order
values, and the committed outputs (about 1 minute in total).
"""

import importlib.util
import pathlib
import subprocess
import sys
from fractions import Fraction

import mpmath as mp
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
H2 = ROOT / "helium" / "derivation" / "c1-coefficient"
sys.path.insert(0, str(H2))


def _load(name):
    spec = importlib.util.spec_from_file_location(name, H2 / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


dl = _load("s_hr_dl")
sf = _load("s_hr_first_order")


@pytest.mark.parametrize("state, exact", [("3S", sp.Rational(169379, 46656)), ("3P", sp.Rational(571, 192))])
def test_s0_exact(state, exact):
    s0, _ = dl.s0_exact(state)
    assert sp.simplify(s0 - exact) == 0


def test_dl_means_are_dirac_and_cusp_values():
    # <o_x> are the one-electron Dirac (Breit) energies; <h'>_x = x(0)^2/<x|x> for the unnormalized orbitals
    d = dl.dl_functions("3S")
    assert d[("hr", "1s")][1] == sp.Rational(-1, 8)
    assert d[("hr", "2s")][1] == sp.Rational(-5, 128)
    assert d[("hp", "1s")][1] == 4
    assert d[("hp", "2s")][1] == sp.Rational(1, 2)
    p = dl.dl_functions("3P")
    assert p[("hr", "2p")][1] == sp.Rational(-7, 384)
    assert p[("hp", "2p")][1] == 0


def test_dl_rejects_wrong_source():
    # the check can fail: a DL function for 1s used with the 2s orbital energy leaves a nonzero residual
    w, _ = dl.solve_dl("1s", dl.op_hprime)
    x, l, eps = dl.ORB["1s"]
    src = dl.add(dl.op_hprime(x), dl.scale(x, -4))
    res = dl.add(dl.scale(w, sp.Rational(-1, 8)), dl.scale(dl.h_radial(w, l), -1), dl.scale(src, -1))
    assert any(sp.simplify(c) != 0 for c in res.values())


def test_two_electron_integrals():
    mp.mp.dps = 30
    worst, logdiff = sf.selftest()
    mp.mp.dps = 40
    assert worst < mp.mpf(10) ** -25
    assert logdiff < mp.mpf(10) ** -20


def test_closed_form_parts_3S():
    cf = sf.closed_form_parts("3S")
    assert abs(cf["E1"] - mp.mpf(137) / 729) < mp.mpf(10) ** -30
    assert abs(cf["E40"] + mp.mpf(21) / 128) < mp.mpf(10) ** -30
    assert abs(cf["hp_mean"] - mp.mpf(9) / 2) < mp.mpf(10) ** -30
    assert abs(cf["S0"] - mp.mpf(169379) / 46656) < mp.mpf(10) ** -30
    assert max(abs(x) for x in cf["orth"]) < mp.mpf(10) ** -30
    assert abs(cf["T3"] - mp.mpf("-0.322815997614677")) < mp.mpf(10) ** -14
    assert abs(cf["T4a"] - mp.mpf("-0.121488473035643")) < mp.mpf(10) ** -14


def test_first_order_small_basis_3S():
    cf = sf.closed_form_parts("3S")
    p = sf.psi1_parts("3S", cf, 12, 12)
    s1 = p["T1"] + p["T2"] + cf["T3"] + cf["T4a"] + p["T4b"] + p["T4c"]
    assert abs(s1 - mp.mpf("-1.17311505538")) < mp.mpf(10) ** -10  # committed output, basis (12, 12)


def test_first_order_small_basis_3P():
    cf = sf.closed_form_parts("3P")
    p = sf.psi1_parts("3P", cf, 8, 8, 4)
    s1 = p["T1"] + p["T2"] + cf["T3"] + cf["T4a"] + p["T4b"] + p["T4c"]
    assert abs(s1 - mp.mpf("-0.23944514538")) < mp.mpf(10) ** -10  # committed output, basis (8, 8, 4)


def test_committed_outputs():
    out = subprocess.run([sys.executable, str(H2 / "s_hr_dl.py")], capture_output=True, text=True, check=True).stdout
    assert out == (H2 / "s_hr_dl_output.txt").read_text()
    out = subprocess.run([sys.executable, str(H2 / "c1_71_result.py")], capture_output=True, text=True,
                         check=True).stdout
    assert out == (H2 / "c1_71_result_output.txt").read_text()
    txt = (H2 / "s_hr_first_order_output.txt").read_text()
    assert "RESULT 3S S_HR_1 -1.17311833" in txt


def test_orbit_orbit_t3_3p_quadrature():
    # same pipeline: the exact norm 64 pi^2 and the exact leading-order <p1 K p2>_0 = -320/6561 (run 3), then the
    # 12-node value of <chi'|p1 K p2|psi0>/N from the committed run (reproducibility)
    import numpy as np
    oo = _load("oo_t3_3p")
    Fn, Fo, Ft = oo.integrand("norm"), oo.integrand("oo0"), oo.integrand("t3")
    nrm = oo.integrate(Fn, 12, oo.EDGES)
    assert abs(nrm / (64 * np.pi**2) - 1) < 1e-12
    assert abs(oo.integrate(Fo, 12, oo.EDGES) / nrm + 320 / 6561) < 2e-6
    assert abs(oo.integrate(Ft, 12, oo.EDGES) / nrm - 0.018060857886) < 1e-10
    txt = (H2 / "oo_t3_3p_output.txt").read_text()
    assert "RESULT 3P T3_OO -0.009034054840" in txt


def test_s1_formula_on_random_matrices_and_chi_equation():
    fc = _load("s1_formula_check")
    worst, wrong = fc.matrix_check()
    assert worst < 1e-7  # the formula of s_hr_first_order.py against finite differences of exact S(lambda)
    assert wrong > 1e-3  # a formula with one projector term dropped is caught
    mp.mp.dps = 40
    for state in ("3S", "3P"):
        for which in ("hp", "hr"):
            r, _n, o = fc.residual(state, which)
            assert r < mp.mpf(10) ** -35 and abs(o) < mp.mpf(10) ** -35


def test_fs_log_compare_committed_output():
    out = subprocess.run([sys.executable, str(H2 / "fs_log_compare.py")], capture_output=True, text=True,
                         check=True).stdout
    assert out == (H2 / "fs_log_compare_output.txt").read_text()
    fc = _load("fs_log_compare")
    # the leading-order identity behind run 3's centroid judgment: v02 = 3 v01 at Z -> infinity (to the printed digits)
    assert abs(fc.LOG_INF_EXACT["02"] - 3 * fc.LOG_INF_EXACT["01"]) < 2e-6
