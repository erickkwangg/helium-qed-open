"""W3c run 2: tests of helium/checks/w3c/hyd_pl3.py and hyd_d3.py, P_L3(k) of a hydrogen-like 1s state.

Every exact piece of hyd_pl3.py's docstring (the action of T+, W+ and p on 1s and of H - E on the results, the
radial integrals behind the matrices and source vectors, the norms and pairings that give G_3, F_3, A_3 and R(0),
and the exact zero-energy solutions) is derived here in SymPy, so no step rests on hand algebra. The numerical tests
check the solves against these exact values and against YPP18 appendix C's B_3 for one electron.
"""
import os
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import hyd_d3  # noqa: E402
import hyd_pl3 as h  # noqa: E402

x, y, z = sp.symbols("x y z", real=True)
Z, s, zi, zj, r = sp.symbols("Z s zeta_i zeta_j r", positive=True)
RR = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
N = sp.sqrt(Z ** 3 / sp.pi)
PHI = N * sp.exp(-Z * RR)
X = (x, y, z)
E = -Z ** 2 / 2


def lap(f):
    return sum(sp.diff(f, q, 2) for q in X)


def p(f, a):
    return -sp.I * sp.diff(f, X[a])


def h_minus_e(f):
    """(H - E) f with H = p^2/2 - Z/r."""
    return -lap(f) / 2 - Z / RR * f - E * f


def at_point(expr):
    pt = {x: sp.Rational(3, 7), y: sp.Rational(-2, 5), z: sp.Rational(5, 3)}
    return sp.simplify(expr.subs(pt))


def tdag(i, j):
    """(r^j p^i)^(2) phi, the symmetric traceless part (T+ of the docstring)."""
    def rp(a, b):
        return X[b] * p(PHI, a)
    sym = (rp(i, j) + rp(j, i)) / 2
    tr = sum(rp(a, a) for a in range(3)) / 3 if i == j else 0
    return sym - tr


def wdag(a):
    """W+^a phi = (2 delta^ia r^2 - r^i r^a) p^i phi."""
    r2 = RR ** 2
    return sum((2 * (1 if i == a else 0) * r2 - X[i] * X[a]) * p(PHI, i) for i in range(3))


def y2(i, j):
    """The solid harmonic (r^i r^j)^(2)."""
    return X[i] * X[j] - (RR ** 2 / 3 if i == j else 0)


def test_operator_actions_on_1s():
    ex = sp.exp(-Z * RR)
    for (i, j) in [(0, 1), (2, 2), (0, 0)]:
        assert at_point(tdag(i, j) - sp.I * Z * N * y2(i, j) * ex / RR) == 0
        hm = h_minus_e(sp.I * Z * N * y2(i, j) * ex / RR)
        assert at_point(hm - sp.I * N * y2(i, j) * ex * (2 * Z / RR ** 3 + Z ** 2 / RR ** 2)) == 0
    for a in range(3):
        assert at_point(wdag(a) - sp.I * Z * N * RR * X[a] * ex) == 0
        assert at_point(p(PHI, a) - sp.I * Z * N * X[a] / RR * ex) == 0
        assert at_point(h_minus_e(sp.I * Z * N * RR * X[a] * ex) - sp.I * Z * N * X[a] * ex * (2 * Z - 2 / RR)) == 0
        assert at_point(h_minus_e(sp.I * Z * N * X[a] / RR * ex) - sp.I * Z * N * X[a] * ex / RR ** 3) == 0


def test_exact_zero_energy_solutions():
    ex = sp.exp(-Z * RR)
    # (E - H)^-1 T+ phi = -(i N/2) (r^i r^j)^(2) e^-Zr   and   (E - H)^-1 p phi = -i r phi
    for (i, j) in [(0, 1), (1, 1)]:
        psi = -sp.I * N / 2 * y2(i, j) * ex
        assert at_point(-h_minus_e(psi) - sp.I * Z * N * y2(i, j) * ex / RR) == 0
    for a in range(3):
        psi = -sp.I * X[a] * PHI
        assert at_point(-h_minus_e(psi) - p(PHI, a)) == 0


def _radial(fn, l):
    """int_0^inf r^(2l+2) fn dr (the radial part of a pairing of two functions Y_l g with a common Y_l)."""
    return sp.integrate(r ** (2 * l + 2) * fn, (r, 0, sp.oo), conds="none")


def test_matrices_and_sources():
    e = sp.exp(-s * r)
    # l = 2: overlap, kinetic (from lap(Y_l f) = Y_l (f'' + 2(l+1) f'/r)), potential
    l = 2
    fi, fj = sp.exp(-zi * r), sp.exp(-zj * r)
    kin = -sp.Rational(1, 2) * fi * (sp.diff(fj, r, 2) + 2 * (l + 1) * sp.diff(fj, r) / r)
    sub = {zj: s - zi}
    assert sp.simplify(_radial(fi * fj, 2).subs(sub) - 720 / s ** 7) == 0
    assert sp.simplify(_radial(kin, 2).subs(sub) - 360 * zi * (s - zi) / s ** 7) == 0
    assert sp.simplify(_radial(-Z / r * fi * fj, 2).subs(sub) + 120 * Z / s ** 6) == 0
    # l = 2 sources: b for T+ phi (factor i Z N), c for (H - E) T+ phi (factor i N)
    assert sp.simplify(_radial(e / r, 2) - 120 / s ** 6) == 0
    assert sp.simplify(_radial(e * (2 * Z / r ** 3 + Z ** 2 / r ** 2), 2) - (12 * Z / s ** 4 + 24 * Z ** 2 / s ** 5)) == 0
    # l = 1 sources (factor i Z N): v (p phi), y (W+ phi), d ((H - E) W+ phi), e ((H - E) p phi)
    assert sp.simplify(_radial(e / r, 1) - 6 / s ** 4) == 0
    assert sp.simplify(_radial(e * r, 1) - 120 / s ** 6) == 0
    assert sp.simplify(_radial(e * (2 * Z - 2 / r), 1) - (48 * Z / s ** 5 - 12 / s ** 4)) == 0
    assert sp.simplify(_radial(e / r ** 3, 1) - 1 / s ** 2) == 0


def test_angular_factors_and_assembly():
    th, ph = sp.symbols("theta phi", real=True)
    u = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th))

    def sph(f):
        return sp.integrate(sp.integrate(f * sp.sin(th), (th, 0, sp.pi)), (ph, 0, 2 * sp.pi))
    # one x y component carries 4 pi/15; the sum of (Y^ij)^2 over the tensor is (2/3) r^4, i.e. 10 times as much
    assert sp.simplify(sph((u[0] * u[1]) ** 2) - 4 * sp.pi / 15) == 0
    tot = sum((u[i] * u[j] - (sp.Rational(1, 3) if i == j else 0)) ** 2 for i in range(3) for j in range(3))
    assert sp.simplify(sph(tot) - 10 * 4 * sp.pi / 15) == 0
    # the angular average used for A_3 (route a): (1/4pi) int khat^m khat^n (d^ij - khat^i khat^j), two components
    assert sp.simplify(sph(u[0] ** 2 * (1 - u[0] ** 2)) / (4 * sp.pi) - sp.Rational(2, 15)) == 0
    assert sp.simplify(sph(u[1] ** 2 * (1 - u[0] ** 2)) / (4 * sp.pi) - sp.Rational(4, 15)) == 0
    # prefactors: 3 * 10 * Z^2 N^2 (4 pi/15) = 8 Z^5, 2 * 3 * Z^2 N^2 (4 pi/3) = 8 Z^5, 3 * 10 * N^2 (4 pi/15) = 8 Z^3
    assert sp.simplify(3 * 10 * Z ** 2 * N ** 2 * 4 * sp.pi / 15 - 8 * Z ** 5) == 0
    assert sp.simplify(2 * 3 * Z ** 2 * N ** 2 * 4 * sp.pi / 3 - 8 * Z ** 5) == 0
    assert sp.simplify(3 * 10 * N ** 2 * 4 * sp.pi / 15 - 8 * Z ** 3) == 0


def _pair(f, g, l):
    """<Y_l f | Y_l g> summed over the components of the tensor (l = 2) or vector (l = 1), f, g radial."""
    ang = {1: 4 * sp.pi, 2: 10 * 4 * sp.pi / 15}[l]       # sum_a int (r^a)^2 dOmega / r^2 = 4 pi; l = 2 above
    return ang * _radial(sp.conjugate(f) * g, l)


def test_large_k_coefficients_and_zero_energy_values():
    ex = sp.exp(-Z * r)
    tp = sp.I * Z * N * ex / r                               # T+ phi = Y2 * tp
    htp = sp.I * N * ex * (2 * Z / r ** 3 + Z ** 2 / r ** 2)  # (H - E) T+ phi = Y2 * htp
    wp = sp.I * Z * N * r * ex                               # W+ phi = r^a * wp
    hwp = sp.I * Z * N * ex * (2 * Z - 2 / r)
    pp = sp.I * Z * N * ex / r                               # p phi = r^a * pp
    hpp = sp.I * Z * N * ex / r ** 3
    # G_3 = 0: 3 <T T+> = 2 <W . p> = 6
    assert sp.simplify(3 * _pair(tp, tp, 2)) == 6
    assert sp.simplify(2 * _pair(wp, pp, 1)) == 6
    # F_3 = Z^2/2: (1/10)[3 <T (H-E) T+> - 2 <W (H-E) p>] with <T (H-E) T+> = 7 Z^2/3 and <W (H-E) p> = Z^2
    t1 = sp.simplify(_pair(tp, htp, 2))
    w1 = sp.simplify(_pair(wp, hpp, 1))
    assert sp.simplify(t1 - 7 * Z ** 2 / 3) == 0 and sp.simplify(w1 - Z ** 2) == 0
    assert sp.simplify((3 * t1 - 2 * w1) / 10 - Z ** 2 / 2) == 0
    # A_3 = -(1/10)[3 ||(H-E) T+ phi||^2 - 2 <(H-E) W+ phi|(H-E) p phi>] = -(1/10)(26 + 4) Z^4 = -3 Z^4
    t2 = sp.simplify(_pair(htp, htp, 2))
    w2 = sp.simplify(_pair(hwp, hpp, 1))
    assert sp.simplify(t2 - 26 * Z ** 4 / 3) == 0 and sp.simplify(w2 + 2 * Z ** 4) == 0
    assert sp.simplify(-(3 * t2 - 2 * w2) / 10 + 3 * Z ** 4) == 0
    # route (a) of hyd_d3 gives the same, and the printed formula read for one electron a tenth of it
    a, printed, ev = hyd_d3.a3_routes()
    assert sp.simplify(a + 3 * Z ** 4) == 0 and sp.simplify(printed + 3 * Z ** 4 / 10) == 0
    assert sp.simplify(ev - 5 * Z ** 4 / 4) == 0
    # k = 0: R(0) = 3 <T (E-H) T+> - 2 <W (E-H) p> = -7 Z^2 + 2 Z^2 = -5 Z^2 (so P_L3(0) = Z^2/2 + R(0)/10 = 0)
    assert sp.simplify(-3 * t1 + 2 * w1 + 5 * Z ** 2) == 0
    # direct form at k = 0: 3 <T (E-H)^-1 T+> = -15/(2 Z^2), -2 <W (E-H)^-1 p> = 15/Z^2
    sol_t = -sp.I * N / 2 * ex                               # (E - H)^-1 T+ phi = Y2 * sol_t
    sol_p = -sp.I * N * ex                                   # (E - H)^-1 p phi = r^a * sol_p
    assert sp.simplify(3 * _pair(tp, sol_t, 2) + sp.Rational(15, 2) / Z ** 2) == 0
    assert sp.simplify(-2 * _pair(wp, sol_p, 1) - 15 / Z ** 2) == 0


def test_d3_reading_exact():
    d3, X1 = hyd_d3.one_electron_d3()
    Zs = hyd_d3.Z
    target = Zs ** 6 * (-sp.Rational(47, 5) + 24 * sp.log(2) + 16 * sp.log(Zs))
    assert sp.simplify(sp.expand_log(d3 - target, force=True)) == 0
    assert sp.simplify(sp.expand_log(X1 - (-2 * Zs ** 6 - 4 * Zs ** 6 * sp.log(2 * Zs)), force=True)) == 0
    # the ln Z of D_3 cancels 2 C_3 ln Z (C_3 = -8 Z^6): D_3 + 2 C_3 ln Z has no ln Z
    assert sp.simplify(sp.diff((d3 + 2 * (-8 * Zs ** 6) * sp.log(Zs)) / Zs ** 6, Zs)) == 0
    assert abs(float(d3.subs(Zs, 1)) - float(h.exact(1)["D3"])) < 1e-12


def test_numerical_zero_energy_and_forms():
    mp.mp.dps = h.DPS
    rows = h.Rows(1, (48, "0.03", "1.5"))
    a0, b0 = rows.R_parts(0)
    assert abs(a0 + 7) < 1e-6 and abs(b0 - 2) < 1e-5
    d2, d1 = rows.direct_parts(0)
    assert abs(d2 + mp.mpf(15) / 2) < 1e-4 and abs(d1 - 15) < 1e-4
    rows2 = h.Rows(2, (48, "0.03", "1.5"))
    a0, b0 = rows2.R_parts(0)
    assert abs(a0 + b0 + 20) < 1e-5                         # R(0) = -5 Z^2
    for k in ["0.3", "3"]:
        assert abs(rows.pl3(k) - rows.pl3_direct(k)) < 1e-6


@pytest.mark.slow                       # about 25 s: one 96-function ladder at a few k
def test_numerical_large_k_a3_b3_on_96():
    mp.mp.dps = h.DPS
    rows = h.Rows(1, (96, "0.01", "1.22"))
    a0, b0 = rows.R_parts(0)
    assert abs(a0 + b0 + 5) < 1e-12
    for k in ["0.3", "3", "30"]:
        assert abs(rows.pl3(k) - rows.pl3_direct(k)) < 1e-14
    # k P_L3 - F_3 k -> A_3 = -3 (not the printed -0.3), and (that - A_3) sqrt(k) -> B_3 = 8 sqrt(2)
    t6 = h.tail_a(rows, mp.mpf(10) ** 6)
    assert abs(t6 + 3) < 0.012
    b3 = (h.tail_a(rows, mp.mpf(10) ** 7) + 3) * mp.sqrt(mp.mpf(10) ** 7)
    assert abs(b3 - 8 * mp.sqrt(2)) < 0.05


def test_jcp05_typing_consistency():
    from fractions import Fraction as F
    import jcp05_values as j
    for n, row in j.TABLE1.items():
        b = sum(F(row[k][0]) for k in ("beta1", "beta2", "beta3"))
        assert abs(b - F(row["L"][0])) <= F(15, 10 ** 9)         # rounding of three printed values
        assert F(row["L"][0]) + F(row["H"][0]) == F(row["A60"][0])
    v, u = j.value(1, "beta2")
    assert v == mp.mpf("-40.64702669") and u == mp.mpf("1e-8")


def test_el3_tail_closed_form():
    k, K, e, f, g, hh = sp.symbols("k K e f g h", positive=True)
    integrand = (e * sp.log(k) + f) * k ** sp.Rational(-3, 2) + (g * sp.log(k) + hh) * k ** -2
    closed = 2 / sp.sqrt(K) * (e * (sp.log(K) + 2) + f) + (g * (sp.log(K) + 1) + hh) / K
    # int_K^inf F dk = closed(K) because d closed/dK = -F(K) and closed -> 0 as K -> infinity
    assert sp.simplify(sp.diff(closed, K) + integrand.subs(k, K)) == 0
    assert sp.limit(closed, K, sp.oo) == 0


def test_el3_rule_output_and_comparison_stored():
    w3c = os.path.join(HERE, "..", "helium", "checks", "w3c")
    out = open(os.path.join(w3c, "hyd_el3_output.txt"), encoding="utf-8").read()
    assert "guards: R(0) = " in out and out.count("True") == 4 and "E_L3(1s, Z = 1) = -12.9383509787" in out
    import compare_hyd
    o2, o3 = compare_hyd.ours("hyd_el2_output.txt", "E_L2"), compare_hyd.ours("hyd_el3_output.txt", "E_L3")
    import jcp05_values as j
    for (val, u), key in ((o2, "beta3"), (o3, "beta2")):
        ref, uref = j.value(1, key)
        assert compare_hyd.verdict(val - ref / mp.pi, u + uref / mp.pi) == "agree"
    cmp_out = open(os.path.join(w3c, "compare_hyd_output.txt"), encoding="utf-8").read()
    # run 3 added the rows E_L1 and E_L (the total) to the stored table; the rows of run 2 are checked by name
    rows = {line.split()[0]: line for line in cmp_out.splitlines() if line.split()}
    assert " agree " in rows["E_L2"] and " agree " in rows["E_L3"]


def test_d3_projected_reading():
    # the p 4 pi Z delta p term projected onto L = 0 is zero on 1s: D_3 = plain reading - (1/5)(3/4)(4 Z^6)
    import hyd_el3
    d3, _ = hyd_d3.one_electron_d3()
    Zs = hyd_d3.Z
    proj = Zs ** 6 * (-10 + 24 * sp.log(2) + 16 * sp.log(Zs))
    assert sp.simplify(sp.expand_log(d3 - sp.Rational(3, 5) * Zs ** 6 - proj, force=True)) == 0
    mp.mp.dps = 30
    assert abs(hyd_el3.constants(1)["D3"] - (-10 + 24 * mp.log(2))) < mp.mpf("1e-25")
    assert abs(hyd_el3.constants(2)["D3"] - 64 * (-10 + 24 * mp.log(2) + 16 * mp.log(2))) < mp.mpf("1e-22")
