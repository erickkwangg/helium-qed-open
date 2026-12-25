"""W3c run 62: he_el3p_pole.py, the poles of the subtracted form's rows of P_L3 for 2³P in the k integral of E_L3
(NOTES.md section 75). (S1) SymPy: the principal-value closed form (P1) for a pole inside [0, K] and the plain integral
for one below 0, the own level's term tending to 0 with k_p (P2), and the row identity (P3), each residual exactly 0.
(M1) On the one-electron model the estimator (deflate, (P1) for the pole, Gauss-Legendre on rule HE2P-E2's panels)
meets the pseudostate sum, and the plain rows integrated through the pole do not; (M2) the subtracted residue is k0^2
times the direct one. (R) The reach reading parses the stored omega 3 rows into the steps of section 74 item 6.
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_el3p_pole as P  # noqa: E402


def test_sympy_residuals_are_zero():
    out = P.sympy_checks()
    assert set(out) == {"P1, 0 < k0 < K", "P1, k0 < 0", "P1, d/dK", "P2, k_p -> 0+", "P2, k_p -> 0-", "P3"}
    for name, val in out.items():
        assert val == 0, (name, val)


def test_pole_closed_form_against_mpmath_pv():
    # (P1) at k0 = 0.042, K = 1000 against mpmath's integral with the pole excised symmetrically, extrapolated to
    # eps = 0 from two widths: -k A/(k0 - k) = A + A k0/(k - k0), and the excised interval takes the constant's 2 A eps
    # (the pole part's symmetric integral is 0), so the excised integral is linear in eps
    with mp.workdps(30):
        A, k0, K = mp.mpf("0.0002"), mp.mpf("0.042"), mp.mpf(1000)
        f = lambda k: -k * A / (k0 - k)  # noqa: E731
        eps = (mp.mpf("1e-6"), mp.mpf("1e-7"))
        vals = [mp.quad(f, [0, k0 - e]) + mp.quad(f, [k0 + e, 1, 100, K]) for e in eps]
        pv = (eps[0] * vals[1] - eps[1] * vals[0]) / (eps[0] - eps[1])
        closed = P.pole_closed(A, k0, K)
        assert abs(vals[1] - closed) > mp.mpf("1e-11")  # the excision's 2 A eps = 4e-11 is seen
        assert abs(pv - closed) < mp.mpf("1e-18")
        # a pole below 0: the plain integral
        k0n = mp.mpf("-0.07")
        assert abs(mp.quad(lambda k: -k * A / (k0n - k), [0, 1, 100, K]) - P.pole_closed(A, k0n, K)) < mp.mpf("1e-20")
        assert P.pole_closed(0, k0, K) == 0


def test_model_estimator_meets_pseudostates():
    res = P.model_test(ns=(12,), dps=40)
    s, p = res["S"], res["P"]
    # the ³S analog: one level below E at k0 = 0.055; the own-level analog: a level within 1e-8 of E
    assert abs(s["k0"] - mp.mpf("0.055")) < mp.mpf("1e-6")
    assert 0 < abs(p["k0"]) < mp.mpf("1e-8")
    for r in (s, p):
        assert abs(r[12]["IB"] - r["IA"]) < mp.mpf("1e-12") * abs(r["IA"])
        assert abs(r["ratio"][0] - 1) < mp.mpf("1e-25") and abs(r["ratio"][1] - 1) < mp.mpf("1e-25")
    # the pole carries a sizeable share of the ³S analog's integral, and the plain rows through it miss
    assert s[12]["pole"] > mp.mpf("0.2") * s["IA"]
    assert abs(s[12]["plain"] - s["IA"]) > mp.mpf("1e-9")
    # the own level's term is k0^2-small
    assert abs(p[12]["pole"]) < mp.mpf("1e-15")


def test_reach_reading_matches_section_74():
    rows = P.reach()
    st = rows["10000"]["steps"]
    for got, want in zip(st, ("-3.63e-4", "-6.06e-5", "-1.12e-5", "-2.09e-6")):
        assert abs(got / mp.mpf(want) - 1) < mp.mpf("0.005"), (got, want)
    for key in P.BIG_K:
        r = rows[key]
        assert all(mp.mpf("0.15") < x < mp.mpf("0.2") for x in r["ratios"][1:])
        assert 8 < r["twice_top"] / r["geo_top"] < 10
    assert 3 < rows["A3_N"]["twice_top"] / rows["A3_N"]["geo_top"] < 3.5
