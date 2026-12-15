"""Tests for N2 run 7: E_L1's one-body Breit cross term at first order (helium/derivation/n2/n2_l1b_cross.py).

Exploratory (DEVIATIONS.md D-007). Small bases only (each run() call takes seconds)."""

import pathlib
import re
import sys

import mpmath as mp
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "n2"))
import n2_l1b_cross as L  # noqa: E402

@pytest.fixture(autouse=True)
def _fifty_digits():
    """Every test here runs at 50 digits, whatever other modules set at import."""
    with mp.workdps(50):
        yield


def test_closed_form_radial_integrals_match_run4():
    """The finite-sum tri (110 digits) equals run 4's hypergeometric form, including lam << mu and lam >> mu."""
    cases = [([(mp.mpf(1), 0, mp.mpf("0.5"))], [(mp.mpf(1), 1, mp.mpf(257))]),
             ([(mp.mpf(1), 4, mp.mpf(300))], [(mp.mpf(1), 0, mp.mpf("0.75"))]),
             ([(mp.mpf(1), 2, mp.mpf(3))], [(mp.mpf(2), 3, mp.mpf("1.5")), (mp.mpf(-1), 0, mp.mpf(1))])]
    for A1, A2 in cases:
        a = L.kfun_fast(A1, A2)
        b = L.l1.kfun(A1, A2, L.MONO)
        assert abs(a - b) <= mp.mpf(10) ** -40 * abs(b)


def test_one_electron_relativistic_shifts():
    """<1s|b|1s> = -1/8, <2s|b|2s> = -5/128 (Dirac without spin-orbit), <2p|b_reg|2p> = -7/384 (both p forms);
    for b = 1/r: 1, 1/4 and 1/4."""
    bs = L.bl.channel_basis(0, -2, 6, 2)
    bp = L.l3f.basis("p", -2, 6, 2)
    tol = mp.mpf(10) ** -35
    sh, _, err, _, _ = L.s_perturbation(bs, "breit")
    assert abs(sh["1s"] + mp.mpf(1) / 8) < tol and abs(sh["2s"] + mp.mpf(5) / 128) < tol and err < tol
    for which in ("breit", "breit_g"):
        _, _, B = L.p_channel_mats(bp, which)
        assert abs(L.p_expect_2p(dict(bp=bp, Bp=B)) + mp.mpf(7) / 384) < tol
    sh = L.s_perturbation(bs, "coul")[0]
    assert abs(sh["1s"] - 1) < tol and abs(sh["2s"] - mp.mpf(1) / 4) < tol
    _, _, B = L.p_channel_mats(bp, "coul")
    assert abs(L.p_expect_2p(dict(bp=bp, Bp=B)) - mp.mpf(1) / 4) < tol


def test_z_scaling_check_and_alpha5_limit():
    """b = 1/r changes Z to 1 - lambda, so dI/dlambda = -3 I(0) and dA/dlambda = -A(0); D stays 0; lambda = 0 gives
    run 1's l1_cross."""
    r = L.run(-2, 8, 2, "coul")
    I0, A0, der = r["m0"]["I"], r["m0"]["A"], r["der"]
    assert abs(-I0 / (mp.mpf(9) / 4) - mp.mpf("1.7110415194e-4")) < mp.mpf(10) ** -11
    assert abs(der["I"] + 3 * I0) < mp.mpf(10) ** -7
    assert abs(der["A"] + A0) < mp.mpf(10) ** -6
    assert abs(der["D"]) < mp.mpf(10) ** -25 and abs(r["m0"]["D"]) < mp.mpf(10) ** -40


def test_breit_small_basis_value_and_tail():
    """The Breit derivative in the smallest committed basis, D_L1,cross = 0, and k R(k) falling at large k."""
    r = L.run(-2, 8, 2, "breit")
    E = 2 / (3 * mp.pi) * r["der"]["I"]
    assert abs(E - mp.mpf("-0.000243630365056")) < mp.mpf(10) ** -14
    assert abs(r["der"]["D"]) < mp.mpf(10) ** -25
    kR = r["der"]["kR"]
    assert abs(kR[14]) < abs(kR[10]) / 10 and abs(kR[10]) < abs(kR[6]) / 10


def test_regularised_s_channel_agrees():
    """Check (vii): b R = b'R + (h - eps)(qR) on every s basis function; the s channel with the singular -(q - <q>)R
    part exact gives the main method's value (spacing 2^(1/3): they differ by 5e-8 there), and Q = -1 radial integrals
    (Frullani form) match the 2F1 form."""
    for (P, la, Q, mu) in [(2, mp.mpf("0.75"), -1, mp.mpf(300)), (5, mp.mpf(200), -1, mp.mpf("0.5"))]:
        a, b = L.tri_closed(P, la, Q, mu), L.l1.tri(P, la, Q, mu)
        assert abs(a - b) <= mp.mpf(10) ** -40 * abs(b)
    r = L.run(-2, 8, 3, "breit_r")
    assert r["base"]["ident"] < mp.mpf(10) ** -35
    assert abs(r["base"]["shift"]["1s"] + mp.mpf(1) / 8) < mp.mpf(10) ** -35
    E = 2 / (3 * mp.pi) * r["der"]["I"]
    assert abs(E - mp.mpf("-0.0002501458128")) < mp.mpf(10) ** -12
    assert abs(E - mp.mpf("-0.000250191489143")) < mp.mpf(10) ** -7


def test_committed_output():
    text = (ROOT / "helium" / "derivation" / "n2" / "n2_l1b_cross_output.txt").read_text()
    assert "dI/dlambda + 3 I(0)" in text
    m = re.search(r"G\. Result \(ESTIMATE\): E_L1,1b,cross = (\S+) \(u (\S+)\)", text)
    assert m, "result line missing"
    val, u = mp.mpf(m.group(1)), mp.mpf(m.group(2))
    assert -0.0003 < val < -0.0002 and 0 < u < 0.0001
