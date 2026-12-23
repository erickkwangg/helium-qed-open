"""W3c run 19: appendix C's final D3 on the 2³S trial function (helium/checks/w3c/he_d3.py) and the subtracted P_L3 of
hydrogen-like s states (hyd_s_pl3.py). NOTES.md section 29. About 12 s alone (18 s beside other jobs), most of it the quadrature test."""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

pytestmark = pytest.mark.slow

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "wavefunctions")))

import he_d3  # noqa: E402
import hyd_pl3  # noqa: E402
import hyd_s_pl3  # noqa: E402


@pytest.fixture(autouse=True)
def _restore_mp_dps():
    """These modules raise mpmath's precision; later tests in the same process must not inherit it (the cause of
    the CI failure fixed in cdeda00)."""
    old = mp.mp.dps
    yield
    mp.mp.dps = old


def test_final_d3_equals_low_plus_high_energy_parts():
    """Every non-delta coefficient of the printed final D3 follows from D3^L + D3^H and the printed identity."""
    table = he_d3.consistency()
    assert len(table) == 12
    for key, (low, final, ok) in table.items():
        assert ok, (key, low, final)


def test_exact_terms_on_small_psi():
    ex, basis, xs, E = he_d3.exact_terms(3)
    assert abs(ex["d0_profile"] - ex["d0"]) < mp.mpf(10) ** -30
    assert ex["psi_r_coal_sq"] == 0                    # psi_r(R, R, 0) vanishes for a triplet
    assert abs(ex["cusp"] - 2) < 0.02                  # Kato's Z, approximately
    assert 0.009 < ex["P1b"] < 0.011                   # reading (b)'s correlation term
    assert abs(ex["P1c"] - 4 * ex["d0"]) < 1.0         # the cusp part, about Z^2 d0
    stored = he_d3.stored_averages()[3]
    for key in ("d0", "d1", "dp"):
        assert abs(ex[key] - stored[key]) < 1e-12


def test_printed_d3_on_psi_omega5_and_the_identity():
    ex, basis, xs, E = he_d3.exact_terms(5)
    q = he_d3.quad_terms(basis, xs, E, n=12)
    st = he_d3.stored_averages()[5]
    parts = he_d3.d3_parts(E, st["X1"], ex["d0"], ex["d1"], ex["dp"], mp.mpf(q["Q62"]), mp.mpf(q["Q18"]),
                           mp.mpf(q["Q10"]), ex["Q6T"], mp.mpf(0))
    assert abs(sum(parts.values()) - mp.mpf("1175.0999")) < 1e-3          # reading (a)
    assert abs(mp.mpf(3) / 10 * 2 * ex["P1b"] - mp.mpf("0.0061280")) < 1e-6   # what reading (b) adds
    rhs = float(ex["Q6T"]) / 6 - q["Q10"] / 2 + q["Q18"]                   # (Z/2) Q18 with Z = 2
    assert abs(q["ident_lhs"] - rhs) < 5e-5
    assert abs(q["norm_ratio"] - 1) < 1e-12


def test_one_electron_constants():
    c1, c2 = hyd_s_pl3.constants("1s", 1), hyd_s_pl3.constants("2s", 1)
    assert sp.simplify(c1["D3"] - (-10 + 24 * sp.log(2))) == 0            # section 6's rows value for 1s
    assert c1["A3"] == -3 and c2["A3"] == sp.Rational(-33, 80)
    assert sp.simplify(c2["<r^-3>_reg"] + sp.Rational(3, 8)) == 0
    assert sp.simplify(c2["D3"] - (sp.Rational(21, 160) + sp.log(2))) == 0


def test_general_s_code_reproduces_hyd_pl3_on_1s():
    mp.mp.dps = 60
    lad = (24, "0.05", "1.8")
    old, new = hyd_pl3.Rows(1, lad), hyd_s_pl3.SRows("1s", 1, lad)
    for k in ("0", "3", "300"):
        assert abs(new.R(mp.mpf(k)) - old.R(mp.mpf(k))) < mp.mpf(10) ** -45


def test_own_d3_finite_parts_reproduce_printed_d3_on_2s_and_3s():
    """psi's own D3 as (1/10) FP[3 <a_X|(H - E)|a_X> - 2 <(H - E) a_Y|a_v>] + kappa Lam (r > eps), kappa fixed on 1s:
    exact on 2s and 3s; the ln eps coefficient Lam is -2 C3 on each state; the other ordering fails."""
    t = hyd_s_pl3.own_d3_table(1)
    assert sp.simplify(t["kappa2"] - (sp.Rational(4, 5) + sp.log(2) / 2 - sp.EulerGamma)) == 0
    for n in ("2s", "3s"):
        assert sp.simplify(t["pred2_" + n] - t["printed_" + n]) == 0
        assert sp.simplify(t["pred1_" + n] - t["printed_" + n]) != 0
    for n in ("1s", "2s", "3s"):
        assert sp.simplify(t["parts"][n]["Lam2"] + 2 * t["C3_" + n]) == 0


def test_own_constants_of_trial_functions():
    """psi's own A3, B3 = (5 sqrt 2/7) P1, C3 = -Lam/2 and D3 of the finite-part form: exact on 2s and 3s; on the trial
    function e^(-1.1 r) (Z = 1, not an eigenstate) B3 = 8 sqrt 2 zeta^5, C3 = -8 zeta^5, and D3 as stored in
    hyd_s_pl3_output.txt, where the rows (n = 96) meet it to 3e-5."""
    for n in ("2s", "3s"):
        oc, ex = hyd_s_pl3.own_constants(n, 1), hyd_s_pl3.constants(n, 1)
        for key in ("A3", "B3", "C3", "D3"):
            assert sp.simplify(oc[key] - ex[key]) == 0, (n, key)
    oc = hyd_s_pl3.own_constants("t1s:11/10", 1)
    z = sp.Rational(11, 10)
    assert sp.simplify(oc["B3"] - 8 * sp.sqrt(2) * z ** 5) == 0
    assert sp.simplify(oc["C3"] + 8 * z ** 5) == 0
    assert abs(float(sp.N(oc["D3"], 20)) - 8.33299064115) < 1e-10
