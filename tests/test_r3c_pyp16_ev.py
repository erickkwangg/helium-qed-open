"""R3c (blind checker), run 22: PYP16's E_v and E_vi as transcribed in helium/checks/r3c/pyp16_ev.py (NOTES.md 8ai).

- E_v's coefficient of each delta_M <Q_i> equals the coefficient of <Q_i> in P06's E_Q as coded in run 1 (run_eq.assemble, from
  P06 = arXiv:physics/0610122v3, eq. label `08`), with E^(4) held fixed: two papers, read separately, agree term by term.
- The operator sets agree: E_v has exactly the 27 operators of E_Q.
- The scaling degree k_i of every Q_i (momenta + 3 per delta^3 + the SymPy degree of the multiplicative factor) equals DEGREE.
No helium value is used.
"""
import os
import sys

import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ops  # noqa: E402
import pyp16_ev as pe  # noqa: E402
import run_eq  # noqa: E402


def _eq_value(Ev, E4v, key=None):
    ev = {k: 0.0 for k in ops.NAMES}
    d = {"Q1": 0.0, "Q3": 0.0, "Q4": 0.0, "Q6p": 0.0}
    ev["p1^4"] = -4.0 * E4v          # so that run_eq's E4 = -p1^4/4 + (Z/4) Q1 - OO/2 equals E4v
    if key is not None:
        (d if key in d else ev)[key] = 1.0
    return run_eq.assemble(Ev, ev, d)["EQ"]


def test_ev_coefficients_equal_p06_eq_coefficients():
    assert set(pe.EV) == set(pe.EQ_KEY)
    for Ev, E4v in ((-2.175, -2.16), (-1.3, 0.7)):
        base = _eq_value(Ev, E4v)
        ref = pe.ev_coeffs(2, Ev, E4v)
        for i, key in pe.EQ_KEY.items():
            c_eq = _eq_value(Ev, E4v, key) - base
            assert abs(c_eq - float(ref[i])) < 1e-12, (i, c_eq, float(ref[i]))


def test_a_wrong_coefficient_is_caught():
    # control: change one transcribed coefficient and the comparison must fail
    Ev, E4v = -2.175, -2.16
    base = _eq_value(Ev, E4v)
    c_eq = _eq_value(Ev, E4v, pe.EQ_KEY[23]) - base
    wrong = float((pe.EV[23] + sp.Rational(1, 8)).subs(pe.Z, 2))
    assert abs(c_eq - wrong) > 1e-3


def test_scaling_degrees():
    for i, (got, want) in pe.degree_check().items():
        assert got == want, (i, got, want)
    assert set(pe.DEGREE) == set(pe.FACTORS) == set(pe.EV) | set(pe.EVI) | {33}


def test_degree_finder_controls():
    # a non-homogeneous factor has no degree, and a known one is found
    assert pe.multiplicative_degree(1 / pe._n1 + 1 / pe._n1 ** 2) is None
    assert pe.multiplicative_degree(pe._r1.dot(pe._r2) / pe._n ** 5) == 3
