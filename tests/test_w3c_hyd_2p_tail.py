"""W3c run 66: exact one-electron rows of P_L3 for hydrogen-like 1s and 2p by a radial reduction, and rule HE-E3's tail
estimator on them (helium/checks/w3c/hyd_2p_tail.py; NOTES.md section 79). One electron only: no helium number."""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))
sys.path.insert(0, HERE)

import hyd_2p_tail as h  # noqa: E402
import he_el3  # noqa: E402
import hyd_pl3  # noqa: E402


@pytest.fixture(autouse=True)
def _restore_precision():
    """These tests raise mpmath's precision; restore it (and FLINT's) so later test files see their defaults."""
    import flint
    dps, prec = mp.mp.dps, flint.ctx.prec
    yield
    mp.mp.dps = dps
    flint.ctx.prec = prec


def test_angular_weights():
    assert h.weights() == {"X1": sp.Rational(20, 3), "X3": sp.Rational(2, 5), "H2": sp.Rational(2, 3), "D0": 3, "V1": 1}


@pytest.mark.parametrize("Z", [1, 2, 3])
def test_exact_constants(Z):
    c2 = h.exact_constants(h.state("2p", Z))
    assert c2["A3"] == sp.Rational(-7, 240) * Z ** 4
    assert c2["D3"] == sp.Rational(49, 480) * Z ** 6
    assert c2["B3"] == 0 and c2["C3"] == 0
    c1 = h.exact_constants(h.state("1s", Z))
    assert c1["A3"] == -3 * Z ** 4


def test_2p_constants_match_cartesian_quadrature():
    # hyd_2p_pl3.py (SymPy in Cartesian coordinates, numerical quadrature) prints A3 = -0.46667, D3 = 6.53333 at Z = 2
    c2 = h.exact_constants(h.state("2p", 2))
    assert abs(float(c2["A3"]) + 0.46667) < 1e-5 and abs(float(c2["D3"]) - 6.53333) < 1e-5
    assert h.p_delta_p(h.state("2p", 2)) == 4


def test_1s_rows_equal_hyd_pl3():
    mp.mp.dps = 60
    lad = (30, "0.01", "1.6")
    R = h.Rows(h.state("1s", 2), lad)
    H = hyd_pl3.Rows(2, lad)
    for k in (10, 1000, 10 ** 5):
        assert abs(h.to_mp(R.kr(k)) - mp.mpf(k) * H.R(k) / 10) < mp.mpf(10) ** -45


def test_2p_rows_large_k():
    mp.mp.dps = 40
    st = h.state("2p", 2)
    c = {k: mp.mpf(sp.N(v, 50)) for k, v in h.exact_constants(st).items()}
    R = h.Rows(st)                                  # L96
    for e, y_stored in ((4, "-33.96957111"), (6, "-37.09614296"), (8, "-37.62620858")):
        k = mp.mpf(10) ** e
        a = R.kr(10 ** e)
        assert mp.mpf(a.rad().str(5, radius=False)) < mp.mpf(10) ** -90
        y = k ** mp.mpf("1.5") * h.rs_of(h.to_mp(a), k, c)
        assert abs(y - mp.mpf(y_stored)) < mp.mpf("1e-7")


def test_2p_estimator_against_stored_truth():
    """EGHI on the P2 nodes misses the stored true tail (-0.711619575121, hyd_2p_tail_output.txt) by about 9.4e-5."""
    mp.mp.dps = 40
    st = h.state("2p", 2)
    c = {k: mp.mpf(sp.N(v, 50)) for k, v in h.exact_constants(st).items()}
    R = h.Rows(st)
    W = he_el3.weights()
    p2 = sorted((ks for ks, (pan, _) in W.items() if pan == "P2"), key=mp.mpf)
    pts = [(mp.mpf(ks), mp.mpf(ks) ** mp.mpf("1.5") * h.rs_of(h.to_mp(R.kr(ks)), mp.mpf(ks), c)) for ks in p2]
    sel = [q for q in pts if 300 <= q[0] <= 10000]
    sol, T, rms = he_el3.fit_tail(sel, "EGHI")
    err = T - mp.mpf("-0.711619575121")
    assert mp.mpf("9.3e-5") < err < mp.mpf("9.6e-5")


@pytest.mark.slow
def test_2p_truth():
    mp.mp.dps = 40
    st = h.state("2p", 2)
    c = {k: mp.mpf(sp.N(v, 50)) for k, v in h.exact_constants(st).items()}
    Tt, last, beyond = h.truth([h.Rows(st)], c)
    assert abs(Tt - mp.mpf("-0.711619575121")) < mp.mpf("1e-11")


def test_t_of_K_equals_rule_form_at_1e4():
    mp.mp.dps = 40
    sol = [mp.mpf("-4191.4"), mp.mpf("-4284.5"), mp.mpf("3000.4"), mp.mpf("13090.8")]
    assert abs(h.t_of_K(sol, 10 ** 4) - he_el3.t_of("EGHI", sol)) < mp.mpf(10) ** -35
    assert abs(h.t_of_K(sol[:3], 10 ** 4, "EGH") - he_el3.t_of("EGH", sol[:3])) < mp.mpf(10) ** -35


def test_3p_constants_and_rows():
    """3p (added after run 66's first push): exact A3, D3 and <p 4pi delta p>, and y at k = 1e6 on L96
    (hyd_2p_tail_pstates_output.txt)."""
    mp.mp.dps = 40
    st = h.state("3p", 2)
    cx = h.exact_constants(st)
    assert cx["A3"] == sp.Rational(-16, 81) and cx["D3"] == sp.Rational(7936, 3645)
    assert h.p_delta_p(st) == sp.Rational(1024, 729)
    c = {k: mp.mpf(sp.N(v, 50)) for k, v in cx.items()}
    k = mp.mpf(10) ** 6
    y = k ** mp.mpf("1.5") * h.rs_of(h.to_mp(h.Rows(st).kr(10 ** 6)), k, c)
    assert abs(y - mp.mpf("-13.02600385")) < mp.mpf("1e-7")
