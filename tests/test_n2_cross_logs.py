"""Tests for N2 run 2 (helium/derivation/n2/n2_cross_logs.py): the cross part of E_L's large-k constant D.

Exploratory (DEVIATIONS.md D-007). All checks are exact (SymPy).
"""

import pathlib
import sys

import sympy as sp
from sympy import Rational as R, pi

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))

import n2_cross_logs as cl  # noqa: E402


def test_operator_algebra_and_contact_term():
    ok_comm, ok_div = cl.check_commutator()
    assert ok_comm and ok_div
    val, reg = cl.check_contact_term()
    assert sp.simplify(val + 4 * pi / 3) == 0
    assert reg == 0


def test_two_body_current_cross_is_twice_ypp18_d2b():
    nuc_reg, ee_reg, trace_O, diff62 = cl.two_body_current_cross()
    assert diff62 == 0  # regular nuclear part = -(Z/2) Q62 operator of electron 2
    assert sp.simplify(trace_O - 4 / cl.r) == 0  # gives the -(2/3) Z Q3 contact term
    assert sp.simplify(ee_reg + 1 / cl.r**4) == 0
    S, Z = cl.S, cl.Zs
    d2b_nuclear = 2 * (-(Z / 2) * S["Q62"] - R(2, 3) * Z * S["Q3"])
    ypp18 = 2 * (Z / 4 * (-S["Q62"]) - R(1, 3) * Z * S["Q3"])  # bethe_rel_v4.tex lines 808-812
    assert sp.expand(d2b_nuclear - 2 * ypp18) == 0


def test_exch_implicit_lnz_is_twice_cL_except_contact():
    cL, left, hidden, ratio = cl.exch_log_pattern()
    for key in ("Q3*Z", "Q10", "Q18*Z", "Q62*Z"):
        c_l, c_h = ratio[key]
        assert c_l != 0
        assert sp.simplify(c_h - 2 * c_l) == 0, key
    c_l, c_h = ratio["Q6T"]
    assert sp.simplify(c_h - 2 * c_l) != 0
    assert sp.simplify(ratio["Q3*Z"][0] * pi + R(22, 45)) == 0


def test_three_body_log_share_and_l3_target():
    _, _, _, ratio = cl.exch_log_pattern()
    need_q3 = sp.nsimplify(3 * pi * ratio["Q3*Z"][0])
    assert need_q3 == R(-22, 15)
    assert R(-4, 3) / need_q3 == R(10, 11)  # RV1's 80/88
    assert need_q3 - R(-4, 3) == R(-2, 15)  # E_L3 cross target, vertex label
    assert sp.nsimplify(3 * pi * ratio["Q62*Z"][0]) - (-1) == R(4, 5)
    assert sp.nsimplify(3 * pi * ratio["Q18*Z"][0]) == R(2, 5)
