"""Task N6c, step 3 (part, checker): the exact hydrogenic test of the low-excitation correction.

Fast checks: the closed form D3(2s vs 1s) = (1/3)(5/4 - 2 ln 2), the closed-form 2s -> np radial integrals, and the
committed result of n6c_lowenergy_test.py (the same difference from the two exact spectra).
"""

import json
import pathlib

import sympy as sp
from sympy.physics.hydrogen import R_nl

ROOT = pathlib.Path(__file__).resolve().parents[1]
D = ROOT / "helium" / "derivation" / "n6c"
r = sp.symbols("r", positive=True)


def test_closed_form():
    d3 = sp.Rational(1, 3) * sp.integrate(sp.expand(((1 - r / 2) ** 2 * sp.exp(-r) - sp.exp(-2 * r)) / r**2),
                                          (r, 0, sp.oo))
    assert sp.simplify(d3 - (sp.Rational(5, 12) - sp.Rational(2, 3) * sp.log(2))) == 0


def test_2s_radial_integrals():
    n = sp.symbols("n", positive=True, integer=True)
    r2 = 2**17 * n**7 * (n**2 - 1) * (n - 2) ** (2 * n - 6) / (n + 2) ** (2 * n + 6)
    for nv in (3, 4, 5):
        i_ = sp.integrate(R_nl(nv, 1, r, 1) * R_nl(2, 0, r, 1) * r**3, (r, 0, sp.oo))
        assert sp.simplify(i_**2 - r2.subs(n, nv)) == 0


def test_committed_spectral_value():
    res = json.loads((D / "n6c_lowenergy_test.json").read_text())
    assert abs(res["D3_spectra"] - (5 / 12 - 2 / 3 * 0.6931471805599453)) < 1e-14
    assert abs(res["D3_diff"]) < 1e-14


def test_committed_comparison_with_p065():
    cmp_ = json.loads((D / "n6c_compare_le.json").read_text())
    assert len(cmp_["rows"]) == 6 and all(r["agree"] for r in cmp_["rows"])
    assert abs(cmp_["partial_sums"]["10000000"][1] - 7552.03) < 0.01
