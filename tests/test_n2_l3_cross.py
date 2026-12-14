"""Tests for N2 run 3 (helium/derivation/n2/n2_l3_cross.py): the Z part of E_L3's cross constant D_3,cross.

Exploratory (DEVIATIONS.md D-007). All checks are exact (SymPy), apart from the structure check, which evaluates
operator identities at a numeric point to 40 digits.
"""

import pathlib
import sys

import sympy as sp
from sympy import Rational as R

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))

import n2_l3_cross as l3  # noqa: E402


def test_commutator_identity():
    assert l3.check_identity_fKg()


def test_contact_term_matches_ypp18():
    c_fun, c_coef = l3.t4_contact()
    assert sp.simplify(c_fun + R(2, 45) / l3.r2) == 0
    assert c_coef == R(-4, 45)
    assert c_coef == l3.ypp18_printed()[4]


def test_t2_t4_regular_parts_and_label_test():
    pts = l3.pythagorean_points(4)  # the script uses 7; 2 fit points and 2 exact residual checks here
    assert len(pts) == 4
    vals = l3.t2_t4_values(pts)
    t2_z, t2_ee, t4_z, t4_ee, _ = l3.ypp18_printed()
    for name, theirs in (("T2 Z", t2_z), ("T4 Z", t4_z), ("T2 ee", t2_ee), ("T4 ee", t4_ee)):
        assert all(sp.simplify(vals[name][n] - l3.at(theirs, p).subs(l3.Zs, 1)) == 0 for n, p in enumerate(pts))
    a2, b2, res2 = l3.fit_basis(vals["T2 Z"], pts)
    a4, b4, res4 = l3.fit_basis(vals["T4 Z"], pts)
    assert (a2, b2) == (R(2, 15), 0) and all(x == 0 for x in res2)
    assert (a4, b4) == (R(4, 5), R(8, 15)) and all(x == 0 for x in res4)
    # D_3,cross = (3/4)(T_2 + T_4), <op(1) + op(2)> = 2 <op(1)>
    d3 = R(3, 4) * 2 * R(-4, 45)
    d62 = R(3, 4) * 2 * (b2 + b4)
    d18 = R(3, 4) * 2 * (a2 + a4)
    assert (d3, d62, d18) == (R(-2, 15), R(4, 5), R(7, 5))
    # run 2's test: Z Q3 needs -22/15 in total; the two-body current gives -4/3 under the vertex label only
    assert R(-4, 3) + d3 == R(-22, 15)
    assert d3 != R(-22, 15)  # the momentum label would need E_L3 to carry all of it
    assert R(-1) + d62 == R(-1, 5)  # Z Q62 row, vertex label, raw form


def test_committed_output_result_lines():
    text = (ROOT / "helium" / "derivation" / "n2" / "n2_l3_cross_output.txt").read_text()
    assert "D_3,cross = -2/15 Z Q3 + 4/5 Z Q62 + 7/5 Z Q18" in text
    assert "T_4 contact = -4/45 [4 pi Z delta^3(r1)/r2 + (1<->2)];  YPP18 printed: -4/45  (agree: True)" in text
    assert text.count("ours - YPP18 = [0]") == 4
    assert text.count("residuals [0]") == 2


def test_z_free_terms_vanish():
    worst = l3.check_z_free_terms()
    assert max(worst.values()) < 1e-30
