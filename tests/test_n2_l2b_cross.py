"""Tests for N2 run 2 (helium/derivation/n2/n2_l2b_cross.py): the two-body-current cross term of E_L2 at leading
order for 2^3S. Exploratory (DEVIATIONS.md D-007); the pseudo-state value is an ESTIMATE.
"""

import pathlib
import re
import sys

import mpmath as mp
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))

import n2_l2b_cross as lb  # noqa: E402


def test_tensor_identity_and_potentials():
    ok, lap = lb.check_identity()
    assert ok
    assert lap == 0
    _, _, w1s = lb.potentials(lb.R10, lb.R10)
    _, _, w2s = lb.potentials(lb.R20, lb.R20)
    _, _, wex = lb.potentials(lb.R10, lb.R20)
    r = lb.rs
    assert sp.limit(w1s, r, 0) == sp.Rational(4, 3)
    assert sp.limit(w2s, r, 0) == sp.Rational(1, 3)
    assert sp.simplify(sp.limit(wex, r, 0) - 16 * sp.sqrt(2) / 81) == 0
    assert sp.limit(w1s * r, r, sp.oo) == 2  # longitudinal part of O for a unit charge far away: 2/r
    assert sp.limit(wex * r, r, sp.oo) == 0  # orthogonal orbitals: no net exchange charge


def test_small_basis_sum_rule_and_value():
    """A small basis already gives the exact D to 2e-5 and E_L2,B to 1e-3 of the committed central value."""
    Ws = {}
    for name, (a, b) in (("1s", (lb.R10, lb.R10)), ("2s", (lb.R20, lb.R20)), ("ex", (lb.R10, lb.R20))):
        Ws[name] = sp.lambdify(lb.rs, lb.potentials(a, b)[2], "mpmath")
    EL, D, A, nb = lb.run(-2, 6, 2, Ws)
    d_exact = -sp.Rational(4, 3) * sp.Rational(49, 108) - lb.cp.leading_values()["S"][lb.e70.S["Q62"]]
    assert abs(D - mp.mpf(sp.N(d_exact, 30))) < 3e-5
    out = (ROOT / "helium" / "derivation" / "n2" / "n2_l2b_cross_output.txt").read_text()
    m = re.search(r"central \(sub = 3, range-extrapolated\): E_L2,B = ([0-9.]+), u = ([0-9.e-]+)", out)
    assert m, "committed output lacks the central value"
    central = float(m.group(1))
    assert 0.28 < central < 0.30
    assert abs(float(EL) - central) < 2e-3
