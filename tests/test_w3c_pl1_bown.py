"""W3c run 31: psi's own B_1 of P_L1 in the one-nucleus model with a free slope at the nucleus (he_pl1_bown.py), and the
model tested off Kato's point on one-electron trial functions e^(-zeta r) (hyd_pl1_trial.py); NOTES.md section 42.

Fast: the SymPy model (Kato's point gives section 40's 2 and -1; the sum is 1 - (psi1 + Z psi0)^2/(Z psi0)^2) and its
C_1 part (3x - 2x^2), the exact nuclear averages on psi = S(5) and S(7), the trial function's k = 0 values and A_A at
zeta = Z, and the stored outputs. Slow (marked): fits of B_Q, B_ver (zeta/Z = 1.1) and C_A (0.9) on trial rows.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_pl1_bown as B  # noqa: E402
import hyd_pl1_trial as T  # noqa: E402


@pytest.fixture(autouse=True, scope="module")
def _restore_precision():
    dps = mp.mp.dps
    yield
    mp.mp.dps = dps


def test_model():
    import sympy as sp
    iQ, iV, bq, bv = B.model()            # asserts Kato's point and the identity itself
    sym = {x.name: x for x in (bq + bv).free_symbols}
    Z, psi0, psi1 = sym["Z"], sym["psi0"], sym["psi1"]
    assert sp.simplify(bq.subs(psi1, -Z * psi0) - 2) == 0 and sp.simplify(bv.subs(psi1, -Z * psi0) + 1) == 0
    assert sp.simplify(bq.subs(psi1, -sp.Rational(11, 10) * Z * psi0) - sp.Rational(11, 5)) == 0     # zeta/Z = 1.1
    assert sp.simplify(bv.subs(psi1, -sp.Rational(11, 10) * Z * psi0) + sp.Rational(121, 100)) == 0
    assert "sqrt(k)" in str(iQ) and "sqrt(k)" in str(iV)


def test_nuclear_averages_on_psi():
    """S(7): rho = he_d2.own_b_ratio (1.06e-5, section 39) and B_1(psi)/B_1 - 1 = -1.49e-8, second order in the cusp."""
    import he_d2
    Z = he_d2.Z
    for om, rho_ref, dev_ref in ((5, "0.000184075", "-3.00899e-6"), (7, "1.05873e-5", "-1.4935e-8")):
        m00, m01, m11, E = B.moments(om)
        rho = m11 / (Z ** 2 * m00) - 1
        dev = -(m11 + 2 * Z * m01 + Z ** 2 * m00) / (Z ** 2 * m00)
        assert abs(rho / mp.mpf(rho_ref) - 1) < mp.mpf("1e-5")
        assert abs(dev / mp.mpf(dev_ref) - 1) < mp.mpf("1e-5")
        c = -m01 / m00
        assert abs(dev - (2 * (c / Z - 1) - rho)) < mp.mpf("1e-25")      # the identity, term by term


def test_c_model():
    import sympy as sp
    cA, cQ, tot = B.c_model()            # asserts L = -Z^2/2 at Kato's point and the two forms itself
    x = [v for v in tot.free_symbols if v.name == "x"][0]
    assert sp.simplify(tot.subs(x, 1) - 1) == 0                           # Kato: 2 C_1 - C_1 + 0 = C_1 (section 40)
    assert sp.simplify(cA.subs(x, sp.Rational(9, 10)) - sp.Rational(99, 50)) == 0     # 1.98 at zeta/Z = 0.9


def test_trial_ta_at_kato_point():
    """At zeta = Z the s-wave bordered solve gives section 40's A_A = -Z^4 and T_A(0) = -1/2 (P_pwf(0) = -3/4 with T_Q(0))."""
    mp.mp.dps = 60
    t = T.TrialA(1, 1)
    assert abs(t.A_A + 1) < mp.mpf("1e-9")
    assert abs(t.ta(0) + mp.mpf(1) / 2) < mp.mpf("1e-9")
    assert abs(t.parts(0)[0] + t.ta(0) + mp.mpf(3) / 4) < mp.mpf("1e-9")


@pytest.mark.slow
def test_trial_ta_c_off_kato():
    """zeta/Z = 0.9: C_A/C_1 = 1.98 (2 x (2 - x)) to 1e-3; the log following psi0 alone (1.8) or psi1 alone (1.62) is excluded."""
    mp.mp.dps = 60
    r = T.run_a(1, mp.mpf("0.9"))
    assert abs(r["C"] - mp.mpf("1.98")) < mp.mpf("1e-3")
    assert abs(r["B"]) < mp.mpf("1e-6")


def test_trial_k0_at_kato_point():
    mp.mp.dps = 60
    t = T.Trial(1, 1)
    tq, pv = t.parts(0)
    assert abs(pv + mp.mpf(1) / 2) < mp.mpf("1e-9")                      # run 3: P_L1's second term at k = 0 is -Z^2/2
    assert abs(t.A_Q + 1) == 0 and abs(t.H4 + mp.mpf(1) / 8) == 0          # A_Q = -Z^4 (section 40), <H4> = -Z^4/8


@pytest.mark.slow
def test_trial_b_off_kato():
    """zeta/Z = 1.1: B_Q/B_1 = 2.2 and B_ver/B_1 = -1.21 (the model) to 1e-6; the reading -1 for P_ver is excluded."""
    mp.mp.dps = 60
    r = T.run(1, mp.mpf("1.1"))
    assert abs(r["BQ"] - mp.mpf("2.2")) < mp.mpf("1e-6")
    assert abs(r["Bver"] + mp.mpf("1.21")) < mp.mpf("1e-6")


def test_stored_outputs():
    a = open(os.path.join(HERE, "he_pl1_bown_output.txt"), encoding="utf-8").read()
    assert "B_1(psi)/B_1 - 1 = -<d (psi1 + Z psi)^2>/(Z^2 <d psi^2>) = -1.4935e-8" in a
    b = open(os.path.join(HERE, "hyd_pl1_trial_output.txt"), encoding="utf-8").read()
    assert "zeta/Z = 0.9: B_Q/B_1 = 1.79999995" in b and "B_ver/B_1 = -0.809999913" in b
    assert "zeta/Z = 1.1: B_Q/B_1 = 2.19999985" in b and "C_Q/C_1 = -1.099635" in b
    assert "C_A/C_1 = 1.980041" in b and "C_A/C_1 = 1.98045" in b and "C_A/C_1 = 2.000266" in b
    assert "C_1(psi)/C_1 - 1 = 3 (c/Z - 1) - 2 rho = -5.31605e-6" in a
