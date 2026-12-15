"""Task N6c (blind checker): the per-excitation function from the printed potential, and its fold.

Fast checks: the exact Mellin-transform values behind the near zone, the alpha^7 constant and the far zone
(SymPy, from the checker's own transcription of arXiv:1007.1440v1 eq. ION-ALL), and the committed results of
n6c_kernel.py and n6c_fold.py.
"""

import json
import pathlib

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
D = ROOT / "helium" / "derivation" / "n6c"

s, y, eps = sp.symbols("s y epsilon")
SIN_TERMS = [(1, 2), (-5, 4), (3, 6)]
COS_TERMS = [(2, 3), (-6, 5)]


def mellin_I(sv):
    tot = 0
    for c, k in SIN_TERMS:
        tot += c * sp.gamma(sv - k) * sp.sin(sp.pi * (sv - k) / 2) * 2 ** (k - sv)
    for c, k in COS_TERMS:
        tot += c * sp.gamma(sv - k) * sp.cos(sp.pi * (sv - k) / 2) * 2 ** (k - sv)
    return tot


def laurent(s0):
    srs = sp.expand(sp.simplify(sp.series(mellin_I(s0 + eps), eps, 0, 1).removeO()))
    return sp.simplify(srs.coeff(eps, -1)), sp.simplify(srs.coeff(eps, 0))


def test_small_y_series_of_printed_I():
    I_expr = sum(c * sp.sin(2 * y) * y**-k for c, k in SIN_TERMS) + sum(c * sp.cos(2 * y) * y**-k for c, k in COS_TERMS)
    ser = sp.expand(sp.series(I_expr, y, 0, 4).removeO())
    assert ser.coeff(y, -1) == sp.Rational(22, 15)
    assert ser.coeff(y, 1) == sp.Rational(-92, 105)
    for p in (-6, -5, -4, -3, -2, 0, 2):
        assert ser.coeff(y, p) == 0


def test_near_zone_and_far_zone_coefficients():
    want = {2: sp.pi / 2, 3: sp.Rational(7, 6), 4: sp.pi / 2, 5: sp.Rational(11, 4), 6: 3 * sp.pi / 2,
            7: sp.Rational(23, 4)}
    for n, v in want.items():
        pole, fin = laurent(n)
        assert pole == 0
        assert sp.simplify(fin - v) == 0, (n, fin)


def test_alpha7_constant_is_minus_193_over_165():
    pole, fin = laurent(1)
    assert pole == sp.Rational(22, 15)
    c7 = -sp.Rational(15, 22) * fin
    assert sp.simplify(c7 - sp.log(2) - sp.EulerGamma + sp.Rational(193, 165)) == 0


def test_leading_beyond_alpha7_constant():
    pole, fin = laurent(0)
    assert pole == 0
    assert sp.simplify(fin + 2 * sp.pi / 3) == 0


def test_committed_kernel_and_fold_results():
    ker = json.loads((D / "n6c_kernel.json").read_text())
    assert ker["c7_minus_ln2_minus_gamma"] == "-193/165"
    assert ker["far_zone_exact"] == {"x^-5": "11/4", "x^-6": "-3*pi/2", "x^-7": "23/4"}
    fold = json.loads((D / "n6c_fold.json").read_text())
    assert abs(fold["hyd_2s"] + 3.0339638) < 2e-7
    assert abs(fold["hyd_2p"] + 3.2481425) < 2e-7
    assert abs(fold["hyd_3d"] + 1.9386451) < 2e-7
    s10, s8 = fold["2^3S_Omega10"]["E_rem"], fold["2^3S_Omega8"]["E_rem"]
    p10, p8 = fold["2^3P_Omega10"]["E_rem"], fold["2^3P_Omega8"]["E_rem"]
    assert abs(s10 + 3.6464865) < 2e-7 and abs(s10 - s8) < 3e-6
    assert abs(p10 + 3.4025500) < 2e-7 and abs(p10 - p8) < 1e-5
    for st, lo in (("2^3S", (0.0289, 0.1296, 0.4989)), ("2^3P", (0.0294, 0.1306, 0.4994))):
        sh = fold[f"{st}_split"]["shares"]
        for key, val in zip(("below_2Z2", "below_10Z2", "below_172Z2"), lo):
            assert abs(sh[key] - val) < 1e-4, (st, key, sh[key])


def test_committed_class_ct_and_comparison():
    ct = json.loads((D / "n6c_ct.json").read_text())
    x = sp.Symbol("x", positive=True)
    near = sp.sympify(ct["near_zone"]).subs(sp.Symbol("x"), x)
    want = sp.pi / (2 * x**4) - sp.Rational(2, 3) / x**3 + sp.pi / (8 * x**2) \
        + sp.Rational(2, 15) * (sp.log(x) + sp.EulerGamma - sp.Rational(23, 15)) / x
    assert sp.simplify(near - want) == 0
    assert sp.simplify(sp.sympify(ct["J_CT_rem_0"]) + sp.pi / 48) == 0
    assert abs(ct["results"]["2^3S_Omega10"] + 0.2206250) < 2e-7
    assert abs(ct["results"]["2^3P_Omega10"] + 0.2059822) < 2e-7
    cmp_ = json.loads((D / "n6c_compare.json").read_text())
    rows = cmp_["rows"]
    assert len(rows) == 50 and sum(r["agree"] for r in rows) == 36
    differ = {r["item"] for r in rows if not r["agree"]}
    # every difference is in a split by core excitation energy (shares or partial sums), none in a total
    assert all("share" in it or "half is reached" in it or "below" in it for it in differ)
    spl = ct["results"]["split"]
    assert abs(spl["2^3S"]["below"]["10"] + 0.0179115) < 2e-7 and abs(spl["2^3P"]["below"]["10"] + 0.0169314) < 2e-7


def test_quadrupole_kernel_committed():
    q = json.loads((D / "n6c_quadrupole_kernel.json").read_text())
    u = sp.Symbol("u", positive=True)
    poly = sp.sympify(q["poly"]).subs(sp.Symbol("u"), u)
    assert sp.expand(poly - (u**6 + 6 * u**5 + 27 * u**4 + 84 * u**3 + 162 * u**2 + 180 * u + 90)) == 0
    assert q["ratio_to_P059_poly"] == "1"
    assert q["far_integral"] == "-273/4"
