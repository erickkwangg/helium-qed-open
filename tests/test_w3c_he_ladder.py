"""W3c run 7: tests of helium/checks/w3c/he_pl2_ladder.py (steep ³Pᵒ bases for P_L2 of helium 2³S) and the derivation of
the large-k constant B of P_L2 for a trial function whose cusp is not Kato's (NOTES.md section 15).

  * B from the tail of the trial function, in SymPy: for psi = sum_i l_i exp(-c_i r) (one electron, free resolvent),
    k P_L2 = A + B/sqrt(k) + O(1/k) with B = -4 sqrt(2) pi g^2 (before division by <psi|psi>), g = -psi'(0) = sum_i l_i c_i.
    So B is set by psi's own slope at the nucleus, -sqrt(2) 4 pi [(d psi/dr)^2]_0 / <psi|psi>, which is appendix B's
    -sqrt(2) Z^2 <4 pi delta> only when psi meets Kato's cusp (psi'(0) = -Z psi(0)). Run 6 found this numerically for
    one electron (hyd_cusp.py, to 2e-7, with the potential in the resolvent).
  * the basis builder: 'std', degree omega - 1, a <= 1, c <= 1 is R3c's T1; the 'x' pairs are R3c's T1x/T1dx pairs.
  * the constants of run 6 are read from he_d2_output.txt as printed there.
  * the stored output (he_pl2_ladder_output.txt): T1's rows are run 5's; the dense ladder follows the large-k form from
    k = 1e4 to 1e6 and T1 does not; at omega_psi = 3 the fitted B is psi's own, not appendix B's.
  * hyd_cusp_d.d_formula (appendix B's D2 for one electron on a trial exp(-c r)) at c = Z and written out at c != Z.
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import he_pl2_ladder  # noqa: E402
import lk_he  # noqa: E402


def test_b_follows_the_trial_functions_own_slope_at_the_nucleus():
    """psi = l1 exp(-c1 r) + l2 exp(-c2 r). In momentum space (FT of exp(-c r): 8 pi c/(p^2 + c^2)^2), with c = -grad psi
    and a = -(1/2) grad lap psi, a~* . c~ = -(1/2) p^4 psi~^2, so with the free resolvent -(k + p^2/2)^-1,
        k P0(k) = (1/4 pi^2) Int_0^inf f(p) k/(k + p^2/2) dp,   f = p^6 psi~^2,
              = (1/4 pi^2) [Int f dp - Int f (p^2/2)/(k + p^2/2) dp].
    f = F2/(p^2 + mu^2) + h with F2 = lim p^2 f and h = O(p^-4), regular at 0: the h part of the second integral is
    O(1/k) (|.| <= (1/k) Int |h| p^2/2 dp), so the k^-1/2 term comes from F2 alone, exactly."""
    p, k, r, mu = sp.symbols("p k r mu", positive=True)
    c1, c2 = sp.symbols("c1 c2", positive=True)
    l1, l2 = sp.symbols("l1 l2", real=True)
    ft = sp.simplify(4 * sp.pi / p * sp.integrate(r * sp.sin(p * r) * sp.exp(-c1 * r), (r, 0, sp.oo)))
    assert sp.simplify(ft - 8 * sp.pi * c1 / (p ** 2 + c1 ** 2) ** 2) == 0
    psit = l1 * 8 * sp.pi * c1 / (p ** 2 + c1 ** 2) ** 2 + l2 * 8 * sp.pi * c2 / (p ** 2 + c2 ** 2) ** 2
    f = p ** 6 * psit ** 2
    g = l1 * c1 + l2 * c2                                   # -psi'(0)
    F2 = sp.limit(sp.together(p ** 2 * f), p, sp.oo)
    assert sp.simplify(F2 - 64 * sp.pi ** 2 * g ** 2) == 0
    h = sp.together(f - F2 / (p ** 2 + mu ** 2))
    assert sp.limit(p ** 4 * h, p, sp.oo).is_finite            # h = O(p^-4)
    assert sp.simplify(sp.limit(h, p, 0) + F2 / mu ** 2) == 0   # and regular at p = 0 (f(0) = 0)
    J = sp.integrate(F2 / (p ** 2 + mu ** 2) * (p ** 2 / 2) / (k + p ** 2 / 2), (p, 0, sp.oo))
    B = sp.simplify(-sp.limit(sp.sqrt(k) * J, k, sp.oo) / (4 * sp.pi ** 2))
    assert sp.simplify(B + 4 * sp.sqrt(2) * sp.pi * g ** 2) == 0
    # one exponential l1 = 1: B / <psi|psi> = -4 sqrt(2) c^5 (<psi|psi> = pi/c^3), run 6's -sqrt(2) c^2 <4 pi delta>
    one = sp.simplify(B.subs(l2, 0).subs(l1, 1) / (sp.pi / c1 ** 3))
    assert sp.simplify(one + 4 * sp.sqrt(2) * c1 ** 5) == 0


def _key(f):
    return (f.a, f.b, f.c, str(f.alpha), str(f.beta))


def test_std_ladder_is_r3c_t1():
    assert [_key(f) for f in he_pl2_ladder.basis(5, "std", 4, 1, 1)] == [_key(f) for f in lk_he.basis_lk(5, "T1")]


def test_x_pairs_are_r3c_t1dx_pairs():
    ours = sorted(_key(f) for f in he_pl2_ladder.basis(5, "dense", 4, 1, 1, 1))
    r3c = sorted(_key(f) for f in lk_he.basis_lk(5, "T1dx"))
    assert ours == r3c


def test_constants_of_run_6():
    c = he_pl2_ladder.constants(5)
    assert c["A2"] == mp.mpf("42.6942414374626")
    assert abs(c["D2"] - mp.mpf("-53.778")) < 1e-3
    assert abs(c["B2"] / c["C2"] + mp.sqrt(2)) < 1e-12           # B2 = -sqrt(2) Z^2 X, C2 = (Z^3/2) X, Z = 2


OUT = os.path.join(HERE, "..", "helium", "checks", "w3c", "he_pl2_ladder_output.txt")


def _block(text, head):
    return text.split(head)[1].split("total seconds")[0]


def test_stored_t1_rows_are_run_5s():
    import re
    old = dict(re.findall(r"k (\d+)\s+kP (\S+)", open(os.path.join(os.path.dirname(OUT), "he_pl2_steep_output.txt")).read()))
    new = dict(re.findall(r"k\s+(\d+)\s+kP (\S+)", _block(open(OUT).read(), "ladder std steep degree 4")))
    assert len(old) == 10 and all(new[k] == v for k, v in old.items())


def test_stored_dense_rows_follow_the_large_k_form_and_t1_does_not():
    """psi at omega 5: on the dense ladder |delta_own| < 3e-4 for k = 1e4 to 1e6 (the basis's own limit is 0.0125 below
    A2(psi)); on T1, delta is below -0.016 there and A_N is 0.131 below."""
    import re
    text = open(OUT).read()
    dense = _block(text, "ladder dense steep degree 4 max_a 1 max_c 1 xb -1: N 432; psi omega 5")
    own = {int(k): float(v) for k, v in re.findall(r"k\s+(\d+)\s+kP \S+\s+rad \S+\s+delta \S+\s+delta_own (\S+)", dense)}
    assert all(abs(own[k]) < 3e-4 for k in (10000, 30000, 100000, 300000, 1000000))
    t1 = _block(text, "ladder std steep degree 4")
    d = {int(k): float(v) for k, v in re.findall(r"k\s+(\d+)\s+kP \S+\s+rad \S+\s+delta (\S+)", t1)}
    assert all(d[k] < -0.016 for k in (10000, 30000, 100000, 300000, 1000000))


def test_stored_fits_follow_psis_own_b():
    """psi at omega 3 (cusp 0.64 % off Kato's): with C(psi), the fitted B is within 1e-4 of B(psi) in every window and
    1.3 % from appendix B's B2."""
    import re
    blk = _block(open(OUT).read(), "N 432; psi omega 3")
    fits = re.findall(r"with C\(psi\): B \S+\s+B/B2 - 1 (\S+)\s+B/B\(psi\) - 1 (\S+)", blk)
    assert len(fits) == 3
    for to_b2, to_own in fits:
        assert abs(float(to_own)) < 1e-4 and float(to_b2) > 0.013


def test_one_electron_d_formula_on_the_trial_function():
    """hyd_cusp_d.d_formula, appendix B's D2 read for one electron (hyd_d2.py) on psi = exp(-c r): at c = Z it is
    Z^6 (9 - 10 ln 2 - 4 ln Z) (run 1); at c = 1.1, Z = 1 it is the same formula with psi's own averages, written out."""
    import hyd_cusp_d
    mp.mp.dps = 30
    for Z in (1, 2, 3):
        Zm = mp.mpf(Z)
        assert abs(hyd_cusp_d.d_formula(Z, Z) - Zm ** 6 * (9 - 10 * mp.log(2) - 4 * mp.log(Zm))) < mp.mpf(10) ** -25
    c, Z = mp.mpf("1.1"), mp.mpf(1)
    E = c ** 2 / 2 - Z * c
    delta4, inv_r2, inv_r3 = 4 * c ** 3, 2 * c ** 2, -4 * c ** 3 * mp.log(2 * c)     # <4 pi delta>, <r^-2>, <r^-3>_reg
    p_r2_p = Z ** 2 * c ** 2 * inv_r2                                                  # <p (Z^2/r^2) p>, |grad psi|^2 = c^2 psi^2
    by_hand = (-(E / 2 - Z ** 2 * (5 - 3 * mp.log(2)) / 2) * Z * delta4 + Z ** 2 * E * inv_r2 + Z ** 3 * inv_r3
               - p_r2_p / 2)
    assert abs(hyd_cusp_d.d_formula(c, Z) - by_hand) < mp.mpf(10) ** -25


def test_two_exponential_trial_reduces_to_one():
    """hyd_cusp_d.mixed with one exponential gives one exponential's A = 5c^4/2, B = -4 sqrt(2) c^5, C = 2 Z c^5 and D_f
    (no fit); and a two-exponential psi with l2 = (c1 - Z)/(Z - c2) has Kato's cusp exactly."""
    import hyd_cusp_d
    mp.mp.dps = 30
    c = mp.mpf("1.1")
    o = hyd_cusp_d.mixed(["1.1"], ["1"], 1, fit=False)
    assert abs(o["A"] - 5 * c ** 4 / 2) < 1e-25 and abs(o["B"] + 4 * mp.sqrt(2) * c ** 5) < 1e-25
    assert abs(o["C"] - 2 * c ** 5) < 1e-25 and abs(o["Df"] - hyd_cusp_d.d_formula(c, 1)) < 1e-25
    o = hyd_cusp_d.mixed(["1.5", "0.8"], ["1", "2.5"], 1, fit=False)
    assert abs(o["cusp"] - 1) < 1e-25 and abs(o["E"] + mp.mpf(1) / 2) > 1e-3


def test_second_order_coefficient_of_an_s_state_at_the_nucleus():
    """For an s state R = 1 - Z r + a2 r^2 + a3 r^3 + ... of -(1/2)(R'' + 2R'/r) - Z R/r = E R, the r^0 terms give
    a2 = (Z^2 - E)/3 (NOTES.md section 15: the error e2 of a trial's r^2 coefficient against this)."""
    r, Z, E, a2, a3 = sp.symbols("r Z E a2 a3")
    R = 1 - Z * r + a2 * r ** 2 + a3 * r ** 3
    lhs = sp.expand(-(sp.diff(R, r, 2) + 2 * sp.diff(R, r) / r) / 2 - Z * R / r - E * R)
    assert sp.simplify(lhs.coeff(r, -1)) == 0                      # the cusp: the 1/r terms cancel for slope -Z
    assert sp.solve(lhs.coeff(r, 0), a2) == [(Z ** 2 - E) / 3]


def test_stored_half_ladder_d_fits_agree_across_windows():
    """On the half ladder, psi's own D (A2(psi), B(psi), C(psi) fixed) agrees across the three windows to 0.6 at
    omega_psi = 3, 4, 5, and D - D2 changes sign with rho between omega_psi = 3 and 4."""
    import re
    text = open(OUT).read()
    means = {}
    for om in (3, 4, 5):
        blk = _block(text, f"ladder half steep degree 4 max_a 1 max_c 1 xb -1: N 720; psi omega {om} ")
        dd = [float(x) for x in re.findall(r"D fit k \S+ with A2\(psi\), B\(psi\), C\(psi\): D \S+\s+D - D2 (\S+)", blk)]
        assert len(dd) == 3 and max(dd) - min(dd) < 0.6
        means[om] = sum(dd) / 3
    assert means[3] > 12 and -2.5 < means[4] < -1.5 and 0 < means[5] < 1
