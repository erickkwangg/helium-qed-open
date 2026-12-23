"""W3c run 22: YPP18's printed P_ver on hydrogen 1s (hyd_pl1_ver.py; NOTES.md section 33). The new matrix elements in
SymPy, P_ver against run 3's direct second term of P_L1 on the n = 96 ladder, with the sign-flip control, and the exact
k = 0 closed forms of both regularized forms."""
import os
import sys

import mpmath as mp
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import hyd_pl1  # noqa: E402
import hyd_pl1_ver  # noqa: E402


def test_matrix_elements_sympy():
    """For chi^a = x^a e^(-zeta r) (one component, summed over the derivative index b), per 4 pi/3:
    <chi_i|1/r|chi_j> = 6/s^4, <chi_i|p (1/r) p|chi_j> = 1/s^2 + 6 zi zj/s^4, and the source pairings
    <(x/r) e^(-Z r)|chi_i> = 6/(zi + Z)^4, <(x/r) e^(-Z r)|1/r|chi_i> = 2/(zi + Z)^3."""
    x, y, z = sp.symbols("x y z", real=True)
    r, th, ph = sp.symbols("r theta phi", positive=True)
    zi, zj, Z = sp.symbols("zi zj Z", positive=True)
    rr = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
    ci = x * sp.exp(-zi * rr)
    cj = x * sp.exp(-zj * rr)
    sph = {x: r * sp.sin(th) * sp.cos(ph), y: r * sp.sin(th) * sp.sin(ph), z: r * sp.cos(th)}

    def integ(expr):
        e = sp.simplify(expr.subs(sph, simultaneous=True)) * r ** 2 * sp.sin(th)
        e = sp.integrate(e, (ph, 0, 2 * sp.pi))
        e = sp.integrate(e, (th, 0, sp.pi))
        return sp.simplify(sp.integrate(e, (r, 0, sp.oo)) / (4 * sp.pi / 3))
    s = zi + zj
    assert sp.simplify(integ(ci * cj / rr) - 6 / s ** 4) == 0
    prp = sum(sp.diff(ci, c) * sp.diff(cj, c) for c in (x, y, z)) / rr
    assert sp.simplify(integ(prp) - (1 / s ** 2 + 6 * zi * zj / s ** 4)) == 0
    src = x / rr * sp.exp(-Z * rr)
    assert sp.simplify(integ(src * ci) - 6 / (zi + Z) ** 4) == 0
    assert sp.simplify(integ(src * ci / rr) - 2 / (zi + Z) ** 3) == 0


def test_ver_matches_direct_second_term():
    """On n = 96, k (P_ver - second term) stays below 1e-10 at k = 0.1, 10, 1e4 and P_ver(0) = -Z^2/2 to 1e-12;
    the control (sign of -2 k Q_B flipped) misses by more than 1e-3."""
    with mp.workdps(hyd_pl1.DPS):
        v = hyd_pl1_ver.Ver(1, hyd_pl1.LADDERS[2])
        assert abs(v.ver(0) + mp.mpf(1) / 2) < mp.mpf("1e-12")
        for k in ("0.1", "10", "1e4"):
            k = mp.mpf(k)
            t2, pv, ctl = v.compare(k)
            assert abs(k * (pv - t2)) < mp.mpf("1e-10")
            assert abs(k * (ctl - t2)) > mp.mpf("1e-3")


def test_k0_split_exact():
    """P_pwf(0) = -3 Z^2/4 and P_ver(0) = -Z^2/2 from the closed forms (run 3's two terms at k = 0, sum -5 Z^2/4);
    <dphi_A|r.grad phi> = (1/2) <(H_A - <H_A>) phi|r^2 phi>; <H_A> = <H_B> = -Z^4/8."""
    o = hyd_pl1_ver.k0_split()
    Z = sp.Symbol("Z", positive=True)
    assert sp.simplify(o["lhs"] - o["rhs"]) == 0
    assert sp.simplify(o["HA"] + Z ** 4 / 8) == 0 and sp.simplify(o["HB"] + Z ** 4 / 8) == 0
    assert sp.simplify(o["Ppwf0"] + 3 * Z ** 2 / 4) == 0
    assert sp.simplify(o["Pver0"] + Z ** 2 / 2) == 0
