"""Task N6c, step 2 (checker): the quadrupole term of the core response.

Fast checks: the exact 1s quadrupole moments from commutators, the closed-form 1s -> nd strengths, the Mellin
values behind the alpha^5 and alpha^7 pieces and the far zone, and the committed results of n6c_quadrupole.py.
"""

import json
import pathlib

import sympy as sp
from sympy.physics.hydrogen import R_nl

ROOT = pathlib.Path(__file__).resolve().parents[1]
D = ROOT / "helium" / "derivation" / "n6c"
r, Z = sp.symbols("r Z", positive=True)
s = sp.symbols("s")
PQ = [90, 180, 162, 84, 27, 6, 1]


def L2(f):
    return sp.simplify(-(sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r - 6 * f / r**2) / 2 - Z * f / r + Z**2 * f / 2)


def inner(f, g):
    return sp.simplify(Z**3 / sp.pi * sp.Rational(4, 5) * sp.pi * sp.integrate(sp.expand(f * g * r**2), (r, 0, sp.oo)))


def test_moments_from_commutators():
    phi0 = r**2 * sp.exp(-Z * r)
    phi1 = L2(phi0)
    phi2 = L2(phi1)
    assert sp.simplify(phi1 - 2 * Z * r * sp.exp(-Z * r)) == 0
    assert sp.simplify(2 * inner(phi0, phi0) - 9 / Z**4) == 0
    assert sp.simplify(2 * inner(phi0, phi1) - 6 / Z**2) == 0
    assert sp.simplify(2 * inner(phi1, phi1) - sp.Rational(24, 5)) == 0
    assert sp.simplify(2 * inner(phi1, phi2) - sp.Rational(28, 5) * Z**2) == 0
    assert sp.simplify(2 * inner(phi2, phi2) - sp.Rational(104, 5) * Z**4) == 0
    # static quadrupole polarizability by Dalgarno-Lewis: F = r^2 (2 Z r + 3) e^{-Zr} / (6 Z^2)
    F = r**2 * (2 * Z * r + 3) * sp.exp(-Z * r) / (6 * Z**2)
    assert sp.simplify(L2(F) - phi0) == 0
    assert sp.simplify(2 * inner(phi0, F) - 15 / Z**6) == 0


def test_discrete_strengths_closed_form():
    n = sp.symbols("n", positive=True, integer=True)
    g = 4096 * n**7 * (n**2 - 4) * (n - 1) ** (2 * n - 6) / (5 * (n + 1) ** (2 * n + 6))
    for nv in (3, 4, 5):
        I = sp.integrate(R_nl(nv, 2, r, 1) * R_nl(1, 0, r, 1) * r**4, (r, 0, sp.oo))
        w = sp.Rational(1, 2) * (1 - sp.Rational(1, nv**2))
        assert sp.simplify(2 * w * I**2 / 5 - g.subs(n, nv)) == 0


def test_mellin_values():
    B = sum(c * sp.gamma(s + m) * 2 ** (-s - m) for m, c in enumerate(PQ))
    e = sp.symbols("e")

    def at(s0):
        ser = sp.expand(sp.simplify(sp.series(B.subs(s, s0 + e), e, 0, 1).removeO()))
        return sp.simplify(ser.coeff(e, -1)), sp.simplify(ser.coeff(e, 0))

    assert at(-1) == (0, sp.Rational(-273, 4))
    assert at(-3) == (0, sp.Rational(45, 4))
    assert at(-5) == (0, sp.Rational(-23, 10))
    assert sp.simplify(B.subs(s, 1) - sp.Rational(1593, 8)) == 0
    # far zone R^-7 coefficient: -(B(-1)/(12 pi)) alpha alpha_q = (91/(16 pi)) alpha alpha_q
    assert sp.simplify(-sp.Rational(-273, 4) / (12 * sp.pi) - sp.Rational(91, 16) / sp.pi) == 0
    # first remainder term: -(c6/(12 pi)) M(3) with c6 = -pi/2, M(3) = 104 Z^4/5 -> 13 Z^4/15
    assert sp.simplify(-(-sp.pi / 2) / (12 * sp.pi) * sp.Rational(104, 5) - sp.Rational(13, 15)) == 0


def test_committed_results():
    res = json.loads((D / "n6c_quadrupole.json").read_text())
    assert res["exact"]["B(-3)"] == "45/4" and res["exact"]["B(-5)"] == "-23/10"
    assert res["exact"]["pieces_hartree"]["alpha^8"] == "13*Z**4*alpha**6/(15*R**2)"
    for k, v in {-2: 15 / 64, -1: 9 / 16, 0: 1.5, 1: 4.8, 2: 22.4, 3: 332.8}.items():
        assert abs(res["moments_numeric_Z2"][str(k)] / v - 1) < 1e-10
    assert abs(res["2^3S"]["E_rem"] - 0.0052717) < 2e-7 and res["2^3S"]["u_Omega"] < 1e-6
    assert abs(res["2^3P"]["E_rem"] - 0.0055246) < 2e-7 and res["2^3P"]["u_Omega"] < 1e-6
    assert abs(res["hyd_2s"]["E_rem"] - 0.0182596) < 2e-7


def test_committed_comparison_with_p059():
    cmp_ = json.loads((D / "n6c_compare_q.json").read_text())
    rows = cmp_["rows"]
    assert len(rows) == 33 and sum(r["agree"] for r in rows) == 32
    differ = [r for r in rows if not r["agree"]]
    assert differ[0]["item"].startswith("(d) hydrogenic 2s")
    assert abs(cmp_["T_Q_at_R"]["1.0"] - 0.0642447) < 1e-6
    # the 2^3S and 2^3P averages get almost nothing from R < 0.5, unlike the hydrogenic 2s test
    diag = cmp_["post_diagnostic"]
    assert diag["2^3S"]["share_below_0.5"] < 0.01 and diag["hydrogenic 2s"]["share_below_0.5"] > 0.6
