"""W3c run 123: section 138's scaled subtraction tested on section 43's 2³S rows (helium/checks/w3c/he_d1_scale.py) and
on hydrogen-like 2s at Z = 2 against 1s/8 (hyd_2s_pl1.py); NOTES.md section 139. The rows are stored (section 43's
he_el1_rows/d1_gap_half7.json and d1_gap_hep.json, and hyd_2s_pl1_rows.json), so every test reads them; one 2s row
is recomputed; hyd_2s_pl1_high_rows.json holds 2s and 1s to 1e10. About 7 s in all. No value of E_L1, no comparison with the lead or a published value."""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_d1_scale as S  # noqa: E402
import hyd_2s_pl1 as H  # noqa: E402

MAIN, SHORT = S.MAIN, S.SHORT


@pytest.fixture(scope="module")
def data():
    d = S.psi_data()
    mp.mp.dps = 30
    return d


@pytest.mark.parametrize("Z", [1, 2, 3])
def test_2s_dphi_exact(Z):
    """dphi(2s) solves (E - H) dphi = (H4 - E4) phi identically, is orthogonal to phi, has E4 = -5 Z^4/128 and the
    delta terms' 1/r coefficient Z/4 (phi(0) = 1)."""
    f, E, E4, N, h, res, ov, a = H.dphi_2s(Z)
    assert res == {} and ov == 0
    assert E4 == sp.Rational(-5, 128) * Z ** 4 and a == sp.Rational(Z, 4) and E == sp.Rational(-Z ** 2, 8)
    assert N == sp.Rational(2, Z ** 3) == sp.integrate(H.r ** 2 * f ** 2, (H.r, 0, sp.oo))


def test_2s_constants():
    """A1 exact, <p^2> = Z^2/4 (virial), B1 and C1 = 1s's / 8."""
    c = H.exact_constants_2s(2)
    assert c["A1"] == -7 and c["p2"] == 1
    assert c["B1"] == 4 * sp.sqrt(2) and c["C1"] == 8


def test_2s_rows_stored_and_one_recomputed():
    """The stored rows: L200 against L240 below 1e-14 at every k; k = 1000 on L200 recomputed equals the record."""
    a, b = H.rows_2s("L240"), H.rows_2s("L200")
    assert max(abs(a[k] - b[k]) for k in H.KS) < mp.mpf("1e-14")
    import json
    stored = json.load(open(H.ROWS))["rows"]["2s Z2 L200"]["1000"][0]
    R = H.Rows2s("2s", 2, H.t.LADDERS["L200"])
    v = R.kp("1000")
    with mp.workdps(60):
        assert abs(mp.mpf(v.mid().str(60, radius=False)) - mp.mpf(stored)) < mp.mpf("1e-50")


def test_2s_bias_against_density_scaling():
    """Section 139's one-electron finding: on the crude forms the 2s fits move with He+'s bias at about 1/8 (0.098 to
    0.182); on section 43's main form at a quarter of that (0.029 to 1e5); B1 and C1 hold on the rows."""
    out = H.fit(show=False, write=False)
    for form in ("D + E/sqrt(k)", "D + a k + E/sqrt(k)", "D + (E + F ln k)/sqrt(k)", "D + a k + (E + F ln k)/sqrt(k)"):
        for tag in ("to 1e4", "to 1e5"):
            assert 0.09 < out[(form, tag)]["mu"] < 0.19, (form, tag)
    assert 0.0 < out[(MAIN, "to 1e5")]["mu"] < 0.06
    d = out[(MAIN, "to 1e5")]["D"]
    assert max(d) - min(d) < 0.1 < max(out[(MAIN, "to 1e5")]["r8"]) - min(out[(MAIN, "to 1e5")]["r8"])
    b, c = out["free"]["2s"]
    assert abs(b) < 1e-3 and abs(c) < 0.05
    assert max(out[(f, "all")]["ladder"] for f in H.fm.FORMS) < 1e-13


def test_scale_reproduces_section43(data):
    """s = 1 gives section 43's printed direct-fit values and brackets back, all 168 entries; lambda = 1.0370."""
    res1 = {om: S.residuals(data, om, 1) for om in data}
    n, bad = S.agree_printed(data, res1)
    assert n == 168 and bad == []
    lam = S.lambdas(data)
    for om in data:
        assert abs(lam[om][0] - mp.mpf("1.0370")) < mp.mpf("1e-4")
        assert abs(lam[om][0] - lam[om][2]) < mp.mpf("1e-4") and abs(lam[om][0] - lam[om][1]) < mp.mpf("2e-4")


def test_scale_linear(data):
    """r(lambda) = r(1) - (lambda - 1) b on every form and window (the option is a linear shift)."""
    b1 = S.fm.part_bias(None)
    lam = S.lambdas(data)[7][0]
    r1, rl = S.residuals(data, 7, 1), S.residuals(data, 7, lam)
    assert max(abs(rl[key][1] - r1[key][1] + (lam - 1) * b1[key]) for key in r1) < mp.mpf("1e-25")


def test_scale_on_2s_rows(data):
    """Section 139's 2³S finding: on the main form the scaled residuals spread wider (0.143 against 0.092) and the
    line slope mu is near 0, not lambda - 1; on the crude forms mu follows the sum reading (lambda - 1) 8 mu'."""
    lam = S.lambdas(data)
    tab = S.scale_table(data, lam, MAIN, S.W5)
    t = tab[7]
    assert abs(t["spread1"] - mp.mpf("0.092")) < 0.001 and abs(t["spreadl"] - mp.mpf("0.1426")) < 0.001
    for om in data:
        assert abs(tab[om]["mu"]) < 0.01
    cmp_ = S.compare(show=False, write=False)
    for form in ("D + E/sqrt(k)", "D + a k + E/sqrt(k)", "D + a k + (E + F ln k)/sqrt(k)"):
        for tag in ("to 1e4", "to 1e5"):
            mu7, pred = cmp_[(form, tag)][2], cmp_[(form, tag)][4]
            assert abs(mu7 - pred) < 0.12 * pred, (form, tag)


def test_2s_direct_d1_and_bias():
    """2s's own D1 by a fit of its rows to 1e10 (the same fit gives 1s's exact D1 to 5e-5): -2.18375; with it, the 2s
    bias on the main form is -0.014 on (100, 3000) and +0.04 to +0.08 on the other windows to 1e5, not He+'s/8."""
    out = H.direct(show=False, write=False)
    assert abs(out["D1"] - mp.mpf("-2.183755")) < mp.mpf("2e-6") and out["u"] < mp.mpf("1e-4")
    b = out["bias"]
    assert -0.02 < b[(MAIN, ("100", "3000"))] < -0.01
    assert all(0.04 < b[(MAIN, w)] < 0.08 for w in S.W5 if w != ("100", "3000"))


def test_printed_d1_on_1s_and_2s():
    """Appendix A's printed D1 read for one electron (section 9's reading) gives section 9's 1s closed form exactly, and
    on 2s at Z = 2 (-41 + 56 ln 2 in the projected reading) the rows' own D1 to 1e-5; the plain reading is Z^6/16 off."""
    Z = sp.Integer(2)
    d1 = H.printed_d1_s("1s", 2)
    assert sp.simplify(d1["projected"] - Z ** 6 * (-sp.Rational(11, 2) + 7 * sp.log(2) - 2 * sp.log(Z))) == 0
    d2 = H.printed_d1_s("2s", 2)
    assert sp.simplify(d2["projected"] - (-41 + 56 * sp.log(2))) == 0
    assert sp.simplify(d2["plain"] - d2["projected"] - Z ** 6 / 16) == 0
    out = H.formula_check(show=False, write=False)
    assert abs(out["rows_minus_projected"]) < mp.mpf("1e-5")


def test_sum_subtraction(data):
    """Section 139 after the first push: subtracting the 2s electron's own bias (the sum reading) as well leaves the main
    form's six windows no flatter on S(5) to S(7) (spread 0.10 against 0.09), the second form's within 0.006 of r(1)'s."""
    out = S.sum_subtraction(show=False, write=False)
    for om in (5, 6, 7):
        a, b, _ = out[(MAIN, om)]
        assert 0.085 < a < 0.095 and 0.098 < b < 0.108 and b > a
        a, b, _ = out[(SHORT, om)]
        assert abs(a - b) < 0.006
