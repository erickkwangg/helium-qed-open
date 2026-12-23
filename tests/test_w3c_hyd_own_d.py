"""W3c run 8: tests of helium/checks/w3c/hyd_own_d.py, the large-k constant D of P_L2 for a one-electron trial function
(NOTES.md section 16). No helium number.

  * the finite-part rules for int_eps^inf r^n exp(-s r) dr (n = -1, -2) against SymPy's own expansion;
  * the divergences of FP <a|(H - E)|c> are exactly the ones that make the B and C terms (asserted inside parts());
  * the free-resolvent part, exactly: the p integral for one exponential, expanded at large k, against step 2's formula;
  * the momentum-space finite part of <p^6> equals the coordinate-space FP of int |grad lap psi|^2 (two exponentials);
  * gamma from the exact 1s state is gamma_E - (3/2) ln 2 for every Z, and D(psi) for exp(-c r) in closed form;
  * the slope of D(psi) - D_f at the exact state, 2 Z^6 (7 - ln(32 Z^2)), which run 7 read off its rows as "about 7 rho"
    (Z = 1) and "about 275 rho" (Z = 2);
  * the test proper: on all 12 trial functions of run 7 (hyd_cusp_d_output.txt), rows - D(psi) is the same number as at
    the exact state of the same Z (the fits' own offset), to 1e-5 at Z = 1 and 2e-5 at Z = 2, while rows - D_f is up to 2.1.
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import hyd_own_d as H  # noqa: E402


def test_finite_part_rules_match_sympys_expansion():
    assert H.fp_rules_check() == [0, 0]


def test_laurent_fp_on_a_known_case():
    # int_eps^inf (1/r^2 + 1/r + 1) exp(-2 r) dr: 1/eps, ln eps coefficient 2 - 1 = 1, finite 2(gamma + ln 2 - 1) - gamma
    # - ln 2 + 1/2
    s = sp.Integer(2)
    fin, inv, lg = H.laurent_fp(1 / H.r ** 2 + 1 / H.r + 1, s)
    assert inv == 1 and lg == 1
    assert sp.simplify(fin - (2 * (sp.EulerGamma + sp.log(2) - 1) - sp.EulerGamma - sp.log(2) + sp.Rational(1, 2))) == 0


def test_divergences_are_the_b_and_c_ones_for_two_exponentials():
    # parts() asserts: 1/eps of int |grad lap psi|^2 is 16 pi g^2 (B's), no ln eps there; ln eps of int V a.c is
    # -4 pi Z g^2 (C's); int a.c converges
    t = H.parts([1, sp.Rational(-3, 7)], [sp.Rational(5, 3), sp.Rational(2, 5)], 2)
    assert t["g"] == sp.Rational(5, 3) - sp.Rational(3, 7) * sp.Rational(2, 5)


def test_free_part_exact_expansion_matches_the_formula():
    ex, fo = H.free_part_check()
    assert all(sp.simplify(a - b) == 0 for a, b in zip(ex, fo))
    ex2, fo2 = H.free_part_check(c=sp.Rational(7, 10), E=sp.Rational(1, 3))
    assert all(sp.simplify(a - b) == 0 for a, b in zip(ex2, fo2))


def test_momentum_and_coordinate_finite_parts_of_p6_agree():
    mom, coord = H.momentum_fp_check([1, sp.Rational(1, 2)], [sp.Rational(6, 5), sp.Rational(3, 5)])
    assert sp.simplify(mom - coord) == 0
    assert mom == -sp.Rational(1721, 20) * sp.pi


def test_gamma_from_the_exact_state():
    assert sp.simplify(H.gamma_from_exact_state() - (sp.EulerGamma - sp.Rational(3, 2) * sp.log(2))) == 0


def test_d_own_for_one_exponential_in_closed_form():
    c, Z = sp.symbols("c Z", positive=True)
    expected = 10 * c ** 6 - Z * c ** 5 - 4 * Z * c ** 5 * sp.log(c) - 10 * Z * c ** 5 * sp.log(2)
    assert sp.simplify(sp.expand_log(H.d_own_one_exponential() - expected, force=True)) == 0
    # at c = Z it is appendix B's Z^6 (9 - 10 ln 2 - 4 ln Z)
    at = sp.expand_log(expected.subs(c, Z), force=True)
    assert sp.simplify(at - Z ** 6 * (9 - 10 * sp.log(2) - 4 * sp.log(Z))) == 0


def test_d_f_one_exponential_matches_run_7s_code():
    import hyd_cusp_d
    c, Z = sp.symbols("c Z", positive=True)
    f = H.d_f_one_exponential()
    for cv, Zv in (("1.01", "1"), ("2.0004", "2"), ("0.95", "1")):
        val = sp.N(f.subs({c: sp.Rational(cv), Z: sp.Rational(Zv)}), 30)
        assert abs(mp.mpf(str(val)) - hyd_cusp_d.d_formula(cv, Zv)) < mp.mpf("1e-25")


def test_slope_at_the_exact_state():
    Z = sp.symbols("Z", positive=True)
    sl = H.slope_at_exact_state()
    assert sp.simplify(sp.expand_log(sl - 2 * Z ** 6 * (7 - sp.log(32 * Z ** 2)), force=True)) == 0
    assert abs(float(sl.subs(Z, 1)) - 7.0685282) < 1e-6
    assert abs(float(sl.subs(Z, 2)) - 274.94013) < 1e-4


def test_rows_follow_psis_own_d_and_not_appendix_bs():
    rows = H.table()
    assert len(rows) == 12
    offset = {r["Z"]: r["Drows"] - r["Down"] for r in rows if r["cs"] == [r["Z"]] and r["ls"] == ["1"]}
    assert set(offset) == {"1", "2"}
    assert abs(offset["1"]) < mp.mpf("1e-5") and abs(offset["2"] - mp.mpf("0.0034")) < mp.mpf("1e-4")
    worst = {"1": 0, "2": 0}
    for r in rows:
        res = r["Drows"] - r["Down"] - offset[r["Z"]]
        worst[r["Z"]] = max(worst[r["Z"]], abs(res))
    assert worst["1"] < mp.mpf("1e-5") and worst["2"] < mp.mpf("2e-5")
    # appendix B's formula on the same psi misses by far more, also when Kato's cusp holds exactly
    cusp_exact = [r for r in rows if len(r["cs"]) == 2 and r["cusp"] == 1]
    assert len(cusp_exact) == 2
    assert all(abs(r["Drows"] - r["Df_"]) > mp.mpf("0.4") for r in cusp_exact)
    assert max(abs(r["Drows"] - r["Df_"]) for r in rows) > 2


def test_residual_split_planned_for_two_electrons():
    # (H - E) c = -grad R + (grad V) psi, pointwise and in the r > eps finite part, for a two-exponential trial
    for ls, cs, Z in (((1, sp.Rational(1, 2)), (sp.Rational(6, 5), sp.Rational(3, 5)), 1),
                      ((1, sp.Rational(-2, 3)), (sp.Rational(5, 2), sp.Rational(4, 5)), 2)):
        pointwise, fp = H.residual_split_check(ls, cs, Z)
        assert pointwise == 0 and fp == 0


def test_inventory_of_run_5s_route_is_stubbed_and_leaves_no_state():
    import he_fp_inventory as inv
    import he_pl2 as P
    real, before = P.integral, dict(P.PSI_FN)
    out = inv.inventory(3)
    assert P.integral is real and P.PSI_FN == before
    for cnt in out.values():
        new = [key for key in cnt if inv.classify(*key) == "NEW"]
        assert any(min(i, j) == -4 for i, j, k, e in new)          # r1^-4 classes appear on both vectors
    assert inv.classify(-1, 0, -1, 0) == "table" and inv.classify(-3, 0, 0, 0).startswith("radial")
