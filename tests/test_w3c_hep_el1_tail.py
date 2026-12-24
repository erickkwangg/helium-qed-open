"""W3c run 31: the tail of E_L1's integrand beyond K = 10^4, calibrated on He⁺ (helium/checks/w3c/hep_el1_tail.py;
NOTES.md section 42). One electron only; no helium number.

Fast: three stored rows recomputed on hyd_el1's L96; the two routes to the true tail beyond 10^4 agree; the F = 0 form
of rules HE-E2 and HE-E3 misses that tail by more than 5 % while the forms with F ln k come within 0.5 %; F/Z^7 from the
high rows; how the estimator answers errors in the subtracted constants (exactly -1 in A1 with the offset term); the
stored output holds the numbers the tests recompute.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import hep_el1_tail as T  # noqa: E402

OUT = os.path.join(HERE, "hep_el1_tail_output.txt")


@pytest.fixture(autouse=True, scope="module")
def _restore_precision():
    dps = mp.mp.dps
    yield
    mp.mp.dps = dps


@pytest.fixture(scope="module")
def data():
    R = T.rows()                    # reads he_el1_rows/hep_z2_pl1.json (sets 60 digits)
    mp.mp.dps = 40
    return R, T.constants()


def test_stored_rows_recompute(data):
    """A P0 node, a P2 node and a high node, recomputed on L96 at 60 digits, equal the stored rows (both p^4 forms)."""
    R, _ = data
    ks = list(T.he_el2.weights())
    pick = [ks[0], ks[-1], T.high_nodes()[40][0]]
    with mp.workdps(60):
        rows = T.hyd_el1.Rows(T.Z, T.hyd_el1.L96)
        for k in pick:
            a, b = rows.kp(mp.mpf(k))
            assert abs(a - R[k][0]) < mp.mpf(10) ** -40 * max(1, abs(a))
            assert abs(b - R[k][1]) < mp.mpf(10) ** -40 * max(1, abs(b))


def test_true_tail_two_routes(data):
    """law - Q0 - Q12 (rule H-E1's Z = 1 value carried by rule HI-E's law) equals the direct integral of the rows beyond
    10^4 plus rule H-E1's own model beyond 10^6 Z^2: only the quadratures differ between the two."""
    R, c = data
    Q0, Q12, _ = T.grid_parts(R, c)
    Ta = T.reference() - Q0 - Q12
    Tb, mid, beyond = T.true_tail_direct(R, c)
    assert abs(Ta - Tb) < mp.mpf("1e-9")
    assert abs(Tb - mp.mpf("-51.5696911541")) < mp.mpf("1e-9")
    assert abs(beyond / Z6() - mp.mpf("-0.0748025")) < mp.mpf("1e-6")     # rule H-E1's T (Z = 1) times Z^6


def Z6():
    return mp.mpf(T.Z) ** 6


def test_F_term_is_needed(data):
    """On the 8 P2 nodes with k >= 300: EGHI (F = 0) misses the true tail by more than 5 %; EFGHI and EFGH (F free)
    and EGHI with F fixed at the high rows' value come within 0.5 %."""
    R, c = data
    Tt = T.true_tail_direct(R, c)[0]
    win = (300, 10000)
    assert abs(T.estimate(R, c, "EGHI", win)["T"] - Tt) > mp.mpf("0.05") * abs(Tt)
    for form in ("EFGHI", "EFGH"):
        e = T.estimate(R, c, form, win)
        assert e["n"] == 8
        assert abs(e["T"] - Tt) < mp.mpf("0.005") * abs(Tt)
    F = T.high_fit(R, c, "EFGHI", 1e5, T.TOP)[0][0][1]
    assert abs(T.estimate_fixedF(R, c, "EGHI", win, F)["T"] - Tt) < mp.mpf("0.005") * abs(Tt)
    assert abs(T.estimate(R, c, "EFGHI", win)["T"] - Tt - mp.mpf("-0.0872")) < mp.mpf("5e-4")


def test_F_over_Z7(data):
    """F of y = k^1.5 R from the high rows (k = 1e4 .. 4e6 = 10^6 Z^2) is -2.83 to -2.86 times Z^7 in every form."""
    R, c = data
    for form in ("EFGH", "EFGHI", "EFGHJI", "EFGHIK"):
        (sol, _), n = T.high_fit(R, c, form, 1e4, T.TOP)
        assert n == 83
        assert mp.mpf("-2.86") < sol[1] / T.Z ** 7 < mp.mpf("-2.825")


def test_sensitivity_to_the_constants(data):
    """dI1/dX is linear in X; with the offset term the A1 answer is exactly -1 (the offset absorbs the rest); without
    it, the fit multiplies the explicit -K many times."""
    R, c = data
    win = (300, 10000)
    for form in ("EFGHI", "EFGHI+d"):
        base = T.estimate(R, c, form, win)["I1"]
        d = {}
        for h in (1, 2):
            c2 = dict(c)
            c2["A1"] = c["A1"] + mp.mpf(h) / 1000
            d[h] = T.estimate(R, c2, form, win)["I1"] - base
        assert abs(d[2] - 2 * d[1]) < mp.mpf("1e-15") * max(1, abs(d[1]))
        if form == "EFGHI+d":
            assert abs(d[1] * 1000 + 1) < mp.mpf("1e-15")
        else:
            assert d[1] * 1000 < -10 * T.K
    c2 = dict(c)
    c2["D1"] = c["D1"] + 1
    dD = T.estimate(R, c2, "EFGHI", win)["I1"] - T.estimate(R, c, "EFGHI", win)["I1"]
    assert mp.mpf(-16) < dD < -mp.log(T.K)


def test_output_holds_the_numbers():
    text = open(OUT, encoding="utf-8").read()
    for s in ("(b) direct -51.5696911541", "(a) - (b) 6.52e-13", "EGHI    (300, 10000)   n  8",
              "EFGHI   [1e+05, 4e6] n 45", "EFGHI   d/dA1 -165383.0", "EFGHI+d d/dA1 -1.0"):
        assert s in text, s


def test_fitting_d1_with_the_tail_costs_more(data):
    """A sqrt k term for D1's error, fitted on the P2 nodes with EFGHI, recovers dD = 0 only to 0.088 here and costs
    1.36 in I1, 15 times EFGHI's bias with D1 fixed; the result does not depend on the subtracted D1 (it is absorbed)."""
    R, c = data
    Tt = T.true_tail_direct(R, c)[0]
    Q0, Q12, _ = T.grid_parts(R, c)
    e = T.estimate_fitD(R, c, "EFGHI+D", (300, 10000))
    assert abs(e["dD"] - mp.mpf("0.08802")) < mp.mpf("1e-4")
    assert abs(e["I1"] - (Q0 + Q12 + Tt)) > 1
    c2 = dict(c)
    c2["D1"] = c["D1"] + 1
    assert abs(T.estimate_fitD(R, c2, "EFGHI+D", (300, 10000))["I1"] - e["I1"]) < mp.mpf("1e-20")
