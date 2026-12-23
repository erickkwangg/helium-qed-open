"""W3c run 3: tests of helium/checks/w3c/hyd_pl1.py and hyd_el1.py, P_L1(k) and E_L1 of a hydrogen-like 1s state.

Every exact piece of hyd_pl1.py's docstring is derived here in SymPy, so no step rests on hand algebra: the action of
H4 and of {H - E, Q} on 1s (regular parts and the delta-function parts, the latter from the 1/r behaviour at the
nucleus); the closed form of the perturbed function and its orthogonality; the source vector y and the p^4 matrix;
the zero-energy values of both terms of P_L1; A_1; and YPP18 appendix A's D_1 read for one electron, in both readings.
The numerical tests check the solves against these values.
"""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import hyd_pl1 as h  # noqa: E402

Z, r, s, a, b = sp.symbols("Z r s a b", positive=True)
E = -Z ** 2 / 2
E4 = -Z ** 4 / 8
PHI = sp.exp(-Z * r)            # radial 1s without N; <f> = 4 Z^3 int r^2 e^(-2 Z r) f dr
G = sp.EulerGamma


def lap(f):
    """Laplacian of a radial function, for r > 0."""
    return sp.diff(f, r, 2) + 2 / r * sp.diff(f, r)


def delta_coeff(f):
    """The coefficient c of 4 pi delta^3(r) in lap(f) for f ~ -c/r at the nucleus: c = -lim r f (Gauss)."""
    return -sp.limit(r * f, r, 0)


def avg(f):
    return sp.simplify(4 * Z ** 3 * sp.integrate(r ** 2 * sp.exp(-2 * Z * r) * f, (r, 0, sp.oo)))


def g_full():
    c0 = -Z ** 2 / 4 + Z ** 2 / 2 * (sp.Rational(3, 2) - G - sp.log(2 * Z))
    return Z / (4 * r) - Z ** 2 / 2 * sp.log(r) + c0, c0


def test_h4_and_q_on_1s():
    """H4 phi and {H - E, Q} phi = (H - E)(Q phi), regular parts and delta parts; H_A phi has no delta part."""
    V = -Z / r
    # p^4 phi = lap(lap(phi)): regular part for r > 0, and its delta part from lap(phi) ~ -2Z/r phi(0)
    lphi = sp.simplify(lap(PHI))
    reg_p4 = sp.simplify(lap(lphi) / PHI)
    assert sp.simplify(reg_p4 - (-4 * Z ** 2 / r ** 2 + 4 * (E - V) ** 2)) == 0
    d_p4 = delta_coeff(lphi)                     # lap(lphi) has 4 pi d_p4 delta (phi(0) = 1)
    assert sp.simplify(d_p4 - 2 * Z) == 0       # p^4 phi has 8 pi Z delta
    # H4 phi = -p^4 phi/8 + (Z pi/2) delta phi: delta coefficient -(8 pi Z)/8 + pi Z/2 = -pi Z/2
    h4_delta = -4 * sp.pi * d_p4 / 8 + sp.pi * Z / 2
    assert sp.simplify(h4_delta + sp.pi * Z / 2) == 0
    h4_reg = -reg_p4 / 8
    # (H - E)(Q phi) with Q = -Z/(4r): -(1/2) lap(Q phi) + (V - E) Q phi
    Q = -Z / (4 * r)
    hq_reg = sp.simplify((-lap(Q * PHI) / 2 + (V - E) * Q * PHI) / PHI)
    assert sp.simplify(hq_reg - Z ** 2 / (4 * r ** 2)) == 0
    hq_delta = -4 * sp.pi * delta_coeff(Q * PHI) / 2
    assert sp.simplify(hq_delta + sp.pi * Z / 2) == 0
    # H_A phi = H4 phi - (H - E) Q phi: no delta, and the regular part is Z^2/(4 r^2) - (E - V)^2/2
    assert sp.simplify(h4_delta - hq_delta) == 0
    ha = sp.simplify(h4_reg - hq_reg)
    assert sp.simplify(ha - (Z ** 2 / (4 * r ** 2) - (E - V) ** 2 / 2)) == 0
    # YPP18's H_A for one electron: -(E - V)^2/2 - (Z/4)(r/r^3).grad, on 1s
    ypp = sp.simplify(-(E - V) ** 2 / 2 - Z / (4 * r ** 2) * sp.diff(PHI, r) / PHI)
    assert sp.simplify(ha - ypp) == 0
    assert sp.simplify(avg(ha) - E4) == 0


def test_perturbed_function():
    """dphi = g phi solves (E - H) dphi = (H4 - E4) phi: the ln r part solves the H_A equation, the 1/r part is -(Q - <Q>)."""
    V = -Z / r
    gA = -Z ** 2 / 2 * sp.log(r)
    lhs = sp.simplify((lap(gA * PHI) / 2 - (V - E) * gA * PHI) / PHI)       # (E - H)(gA phi)/phi
    rhs = Z ** 2 / (4 * r ** 2) - (E - V) ** 2 / 2 - E4
    assert sp.simplify(lhs - rhs) == 0
    g, c0 = g_full()
    assert sp.simplify(avg(g)) == 0              # <phi|dphi> = 0
    assert sp.simplify(avg(Z / (4 * r)) - Z ** 2 / 4) == 0
    # the numbers in hyd_pl1.c0
    mp.mp.dps = 30
    assert abs(h.c0(1) - mp.mpf(sp.N(c0.subs(Z, 1), 30))) < mp.mpf("1e-25")
    assert abs(h.c0(2) - mp.mpf(sp.N(c0.subs(Z, 2), 30))) < mp.mpf("1e-25")


def test_source_vector_and_p4_matrix():
    g, c0 = g_full()
    dr = sp.simplify(sp.diff(g * PHI, r) / PHI)       # (g phi)'/phi
    assert sp.simplify(dr - (-Z / (4 * r ** 2) - 3 * Z ** 2 / (4 * r) + Z ** 3 / 2 * sp.log(r) - Z * c0)) == 0
    y = sp.integrate(r ** 3 * dr * sp.exp(-s * r), (r, 0, sp.oo), conds="none")
    y_doc = (-Z / (4 * s ** 2) - 3 * Z ** 2 / (2 * s ** 3)
             + 3 * Z ** 3 / s ** 4 * (sp.Rational(11, 6) - G - sp.log(s)) - 6 * Z * c0 / s ** 4)
    assert sp.simplify(sp.expand_log(y - y_doc, force=True)) == 0
    # p^2 (x e^(-a r)) = x (4a/r - a^2) e^(-a r), and <p^2 chi_a|p^2 chi_b> without 4 pi/3
    lap_chi = sp.simplify(lap(r * sp.exp(-a * r)) - 2 * sp.exp(-a * r) / r)   # radial part of lap(r Y_1 e^-ar)
    assert sp.simplify(-lap_chi / (r * sp.exp(-a * r)) - (4 * a / r - a ** 2)) == 0
    p4 = sp.integrate(r ** 4 * (4 * a / r - a ** 2) * (4 * b / r - b ** 2) * sp.exp(-(a + b) * r), (r, 0, sp.oo))
    assert sp.simplify(p4 - (8 * a * b / (a + b) ** 3 + 24 * a ** 2 * b ** 2 / (a + b) ** 5)) == 0


def test_zero_energy_and_a1():
    """At k = 0, (E - H)^-1 p phi = -i r phi: term 1 = 2Z <dphi r phi> = -3Z^2/4, term 2 = -Z^2/2; A_1 = -2Z^4."""
    g, _ = g_full()
    t1 = 2 * Z * avg(g * r)
    assert sp.simplify(t1 + 3 * Z ** 2 / 4) == 0
    # |p^2 (x phi)|^2 summed over the components = <r^2 (Z^2 - 4Z/r)^2>
    lx = sp.simplify(lap(r * PHI) - 2 * PHI / r)
    assert sp.simplify(lx / (r * PHI) - (Z ** 2 - 4 * Z / r)) == 0
    p4 = avg(r ** 2 * (Z ** 2 - 4 * Z / r) ** 2)
    assert sp.simplify(p4 - 7 * Z ** 2) == 0
    t2 = -p4 / 8 - E4 * avg(r ** 2)
    assert sp.simplify(t2 + Z ** 2 / 2) == 0
    p2 = avg(2 * (E + Z / r))
    assert sp.simplify(p2 - Z ** 2) == 0
    assert sp.simplify(t1 + t2 + sp.Rational(5, 4) * p2) == 0
    # A_1 = -2 <dphi|p^2 phi> = -4 <g (E - V)>
    A1 = -4 * avg(g * (E + Z / r))
    assert sp.simplify(A1 + 2 * Z ** 4) == 0


def test_d1_one_electron_reading():
    """YPP18 appendix A's final D_1 with every term of electron 2 or r_12 dropped, term by term (NOTES.md section 9)."""
    gA = -Z ** 2 / 2 * (sp.log(r) - avg(sp.log(r)))
    term1 = 2 * Z ** 2 * avg(gA / r ** 2)          # -2Z <H_A (E - H)'^-1 (r/r^3).grad>, (r/r^3).grad phi = -(Z/r^2) phi
    assert sp.simplify(term1 - 3 * Z ** 6) == 0
    term2 = E4 * (-4 * E)
    # the regularized <1/r^3> of YPP18 (appendix A) on 1s: -4 Z^3 ln(2Z) (E_1 written out; the limit a -> 0)
    aa = sp.symbols("a_cut", positive=True)
    inv_r3 = 4 * Z ** 3 * sp.expint(1, 2 * Z * aa) + 4 * Z ** 3 * (G + sp.log(aa))
    inv_r3 = sp.limit(inv_r3, aa, 0)
    assert sp.simplify(inv_r3 + 4 * Z ** 3 * sp.log(2 * Z)) == 0
    zr_ev2 = Z * (E ** 2 * avg(1 / r) + 2 * E * Z * avg(1 / r ** 2) + Z ** 2 * inv_r3)   # <(Z/r)(E - V)^2>
    X1 = Z ** 2 * (E * avg(1 / r ** 2) + Z * inv_r3) - Z ** 2 * Z ** 2 * avg(1 / r ** 2) / 2
    delta_br = (E + Z ** 2 * (-7 + 9 * sp.log(2))) * Z * Z ** 3       # [...] pi Z delta, <pi delta> = Z^3
    pdp = Z / 2 * Z ** 5                                              # (Z/2) <p pi delta p>, |grad phi(0)|^2 = Z^5/pi
    projected = term1 + term2 + zr_ev2 - X1 / 2 + delta_br
    plain = projected + pdp
    assert sp.simplify(sp.expand_log(projected - Z ** 6 * (-sp.Rational(11, 2) + 7 * sp.log(2) - 2 * sp.log(Z)),
                                     force=True)) == 0
    assert sp.simplify(sp.expand_log(plain - Z ** 6 * (-5 + 7 * sp.log(2) - 2 * sp.log(Z)), force=True)) == 0
    mp.mp.dps = 30
    ex = h.exact(1)
    assert abs(ex["D1_projected"] - mp.mpf(sp.N(projected.subs(Z, 1), 30))) < mp.mpf("1e-25")
    assert abs(ex["D1_plain"] - mp.mpf(sp.N(plain.subs(Z, 1), 30))) < mp.mpf("1e-25")


def test_numerical_zero_energy_and_forms():
    """On the 72-function ladder: P_L1(0) = -5/4, its two terms, and the eom form of the p^4 term at k = 0."""
    mp.mp.dps = h.DPS
    rows = h.Rows(1, (72, "0.02", "1.3"))
    t1, t2 = rows.parts(0)
    assert abs(t1 + mp.mpf(3) / 4) < mp.mpf("1e-9")
    assert abs(t2 + mp.mpf(1) / 2) < mp.mpf("2e-6")         # the direct p^4 term converges slowly on this ladder
    assert abs(rows.eom_second(0) + mp.mpf(1) / 2) < mp.mpf("1e-9")
    direct, eom = rows.both(10)
    assert abs(direct - eom) < mp.mpf("1e-8")


def test_el1_tail_closed_form():
    """The closed form of the tail integral in hyd_el1.tail, by differentiation (SymPy's integral comes back as a
    conditional expression): d/dK of the closed form is minus the integrand at K, and the closed form vanishes as
    K -> infinity."""
    K, e, f, g, hh = sp.symbols("K e f g h", positive=True)
    integrand = (e * sp.log(K) + f) * K ** sp.Rational(-3, 2) + (g * sp.log(K) + hh) / K ** 2
    doc = 2 / sp.sqrt(K) * (e * (sp.log(K) + 2) + f) + (g * (sp.log(K) + 1) + hh) / K
    assert sp.simplify(sp.diff(doc, K) + integrand) == 0
    assert sp.limit(doc, K, sp.oo) == 0


@pytest.mark.slow                       # about 30 s: one 96-function ladder at a few k
def test_numerical_large_k_on_96():
    """On L96: P_L1(0) to 1e-9, A_1, and the fitted D_1 near the projected reading, far from the plain one."""
    mp.mp.dps = h.DPS
    rows = h.Rows(1, (96, "0.01", "1.22"))
    ex = h.exact(1)
    assert abs(rows.pl1(0) - ex["P_L1(0)"]) < mp.mpf("1e-9")
    k = mp.mpf(10) ** 7
    assert abs(k * rows.pl1(k) - ex["A1"]) < mp.mpf("1e-3")
    d1 = h.fit_d1(rows, 16, 26)[0]
    assert abs(d1 - ex["D1_projected"]) < mp.mpf("1e-4")
    assert abs(d1 - ex["D1_plain"]) > mp.mpf("0.4")


def test_el1_rule_output_and_comparison_stored():
    """Rule H-E1's stored output reports a value with all guards passing; the stored comparison has four rows."""
    d = os.path.join(HERE, "..", "helium", "checks", "w3c")
    out = open(os.path.join(d, "hyd_el1_output.txt"), encoding="utf-8").read()
    assert "E_L1(1s, Z = 1) = " in out and "a guard failed" not in out
    assert out.count("True") == 4
    comp = open(os.path.join(d, "compare_hyd_output.txt"), encoding="utf-8").read().splitlines()
    rows = [line for line in comp if line.split() and line.split()[0] in ("E_L1", "E_L2", "E_L3", "E_L")]
    assert len(rows) == 4
    assert all("agree" in line for line in rows)
