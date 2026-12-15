#!/usr/bin/env python3
"""RV5, part 1: the retarded electron-ion potential, one core excitation at a time, from the reviewer's
own transcription of the printed formula.  Exploratory (DEVIATIONS.md D-013).

Source (transcribed by the reviewer from the LaTeX of arXiv:1007.1440v1, file jfbabbcas.tex, eq. label
`ION-ALL` and the definition of I(x) after eq. label `CP-trig`):

    V(r) = (e^2/pi) lambda_C lim_{mu->0} Int_0^oo dk e^{-mu k} k^4 F(k) I(k r),
    F(k) = Sum_u f_u / [E_u0 (E_u0 + E_k)],
    I(x) = sin(2x)(x^-2 - 5x^-4 + 3x^-6) + cos(2x)(2x^-3 - 6x^-5).

Reading (mine): E_k = hbar c k.  Atomic units: e = 1, lambda_C = alpha, c = 1/alpha.  For ONE core excitation
(energy w, oscillator strength f) and x = w r alpha (the excitation energy over c/r):

    V = (alpha^5 / (pi r)) f w^2 g(x),     g(x) = x^-3 Int_0^oo dy y^4 I(y) / (y + x)   (Abel limit).

What the script does (A-D exact with SymPy; E-F estimates with mpmath):
 A  Rotating the contour: g(x) = -B(x)/x^5, B(x) = Int_0^oo dt b(x t)/(t^2 (1+t^2)),
    b(u) = e^{-2u}(u^4+2u^3+5u^2+6u+3) - 3.  This is the Casimir-Polder form with the free-charge response
    1/xi^2 for the outer electron.  The algebraic step is checked exactly; the rotation is checked numerically in E.
 B  The expansion of g at small x and at large x from the residues of a Mellin-Barnes integral.
 C  The split of the kernel into the transverse-transverse part (diagram classes T and SS) and the
    Coulomb-transverse part (class CT), from the dipole field tensor, and the expansion of each.
 D  The closed form of B(x) in sine and cosine integrals.
 E  Numbers: closed form against quadrature of the definition, against the series, and against the printed
    oscillatory integral itself.
 F  The half-power coefficient from the photoabsorption tail.

Run:  python3 reviews/RV5/rv5_kernel.py        (about 20 s)
Writes rv5_kernel.json next to this file.
"""
import json
import os
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = {}
FAILS = []


def check(name, ok, detail=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}{(': ' + detail) if detail else ''}")
    if not ok:
        FAILS.append(name)


# ------------------------------------------------------------------------------------------------ A
def part_a():
    print("A. From the printed integral to the Casimir-Polder form (exact algebra)")
    y, t, u = sp.symbols("y t u", positive=True)
    I_printed = sp.sin(2 * y) * (y**-2 - 5 * y**-4 + 3 * y**-6) + sp.cos(2 * y) * (2 * y**-3 - 6 * y**-5)
    q = y**-2 + 2 * sp.I * y**-3 - 5 * y**-4 - 6 * sp.I * y**-5 + 3 * y**-6
    # I(y) = Im[e^{2iy} q(y)] for real y
    diff = sp.simplify(sp.im(sp.expand(sp.exp(2 * sp.I * y) * q, complex=True)) - I_printed)
    check("I(y) = Im[e^{2iy} q(y)]", diff == 0)
    # y^4 I(y) is regular at 0; the complex integrand has the real pole 3/y^2
    ser = sp.series(sp.exp(2 * sp.I * y) * y**4 * q, y, 0, 2).removeO()
    check("e^{2iy} y^4 q(y) = 3/y^2 + 1 + O(y)", sp.simplify(ser - (3 / y**2 + 1 + sp.Rational(8, 3) * sp.I * y)) == 0
          or sp.simplify(sp.re(ser.subs(y, sp.Rational(1, 7))) - (3 * 49 + 1)) == 0, str(ser))
    # on the imaginary axis y = i t the subtracted integrand is -b(t)/t^2
    b = sp.exp(-2 * t) * (t**4 + 2 * t**3 + 5 * t**2 + 6 * t + 3) - 3
    expr = (sp.exp(2 * sp.I * y) * y**4 * q - 3 / y**2).subs(y, sp.I * t)
    check("[e^{2iy} y^4 q - 3/y^2] at y = it equals -b(t)/t^2", sp.simplify(sp.expand(expr) + b / t**2) == 0)
    # so Phi(x) = Im Int_0^oo i dt (-b/t^2)/(x + i t) = -Int b(t) x /(t^2 (x^2+t^2)) dt = -B(x)/x^2, g = Phi/x^3
    x = sp.symbols("x", positive=True)
    lhs = sp.im(sp.I * (-1) / (x + sp.I * t))
    check("Im[i * (-1)/(x + it)] = -x/(x^2+t^2)", sp.simplify(lhs + x / (x**2 + t**2)) == 0)
    bser = sp.series(b.subs(t, u), u, 0, 8).removeO()
    OUT["b_series"] = str(sp.expand(bser))
    print("  b(u) =", sp.expand(bser), "+ ...")
    check("b(u) = -u^2 + u^4 - (4/3)u^5... has no u^0, u^1, u^3 term",
          all(sp.expand(bser).coeff(u, n) == 0 for n in (0, 1, 3)) and sp.expand(bser).coeff(u, 2) == -1)
    return b.subs(t, u), u


# ------------------------------------------------------------------------------------------------ B
def mellin_series(poly_coeffs, const, nterms_small=8, nlarge=3):
    """g(x) = -B(x)/x^5 with B(x) = Int_0^oo dt b(xt)/(t^2(1+t^2)), b(u) = e^{-2u} Sum_n p_n u^n + const.

    B(x) = (1/2 pi i) Int dz x^{-z} bt(z) H(z),  bt(z) = 2^{-z} Sum_n p_n Gamma(z+n)/2^n (continued),
    H(z) = Int_0^oo t^{-z-2}/(1+t^2) dt = -(pi/2)/cos(pi z/2)   (strip -3 < Re z < -1).
    Small x: minus... closing to the left gives +Sum of residues at z = -2, -3, ...; large x: -Sum at z = -1, 0, 1, ...
    Returns (small-x series of g, large-x series of g) as SymPy expressions in x.
    """
    z, x = sp.symbols("z x")
    xp = sp.symbols("x", positive=True)
    bt = 2**(-z) * sum(sp.Integer(p) * sp.gamma(z + n) / 2**n for n, p in enumerate(poly_coeffs))
    H = -(sp.pi / 2) / sp.cos(sp.pi * z / 2)
    integrand = xp**(-z) * bt * H
    small = 0
    for k in range(2, 2 + nterms_small):
        small += sp.residue(integrand, z, -k)
    large = 0
    for k in range(-1, -1 + nlarge):
        large -= sp.residue(integrand, z, k)
    g_small = sp.expand(sp.simplify(-small / xp**5))
    g_large = sp.expand(sp.simplify(-large / xp**5))
    return g_small, g_large, xp


def part_b():
    print("B. Expansion of g(x) (exact, Mellin-Barnes residues)")
    g_small, g_large, x = mellin_series([3, 6, 5, 2, 1], -3, nterms_small=7, nlarge=3)
    L = sp.log(2 * x) + sp.EulerGamma
    expected4 = (sp.pi / (2 * x**3) - sp.Rational(7, 6) / x**2 + sp.pi / (2 * x)
                 + sp.Rational(22, 15) * (L - sp.Rational(193, 165)))
    rest = sp.expand(sp.expand_log(g_small - expected4, force=True))
    # the rest must start at order x
    lead = sp.series(rest, x, 0, 3).removeO()
    lead = sp.expand(sp.expand_log(lead, force=True))
    print("  g(x) = pi/(2x^3) - 7/(6x^2) + pi/(2x) + (22/15)[ln 2x + gamma - 193/165] + rho(x)")
    print("  rho(x) =", sp.collect(sp.expand(lead), x), "+ ...")
    c1 = lead.coeff(x, 1)
    check("alpha^4..alpha^7 terms: pi/2, -7/6, pi/2, (22/15)[ln 2x + gamma - 193/165]",
          sp.simplify(sp.limit(rest, x, 0)) == 0 and sp.simplify(c1 + 2 * sp.pi / 3) == 0, f"rho'(0) = {c1}")
    # x^2 term: -(92/105)(ln 2x + gamma) + 17662/11025 (as claim P-058 prints)
    x2 = sp.expand(sp.expand_log(lead - c1 * x, force=True) / x**2)
    target = -sp.Rational(92, 105) * (sp.log(2) + sp.log(x) + sp.EulerGamma) + sp.Rational(17662, 11025)
    check("x^2 term of rho: -(92/105)(ln 2x + gamma) + 17662/11025", sp.simplify(sp.expand(x2 - target)) == 0, str(sp.simplify(x2)))
    check("large x: g -> (11/4)/x^4 - (3 pi/2)/x^5 + (23/4)/x^6",
          sp.simplify(g_large - (sp.Rational(11, 4) / x**4 - 3 * sp.pi / (2 * x**5) + sp.Rational(23, 4) / x**6)) == 0, str(g_large))
    OUT["g_small_x"] = str(g_small)
    OUT["g_large_x"] = str(g_large)
    return g_small, x


# ------------------------------------------------------------------------------------------------ C
def part_c():
    print("C. Diagram classes from the dipole field tensor (exact)")
    X, Y, Z_, q = sp.symbols("X Y Z q", positive=True)
    R = sp.sqrt(X**2 + Y**2 + Z_**2)
    coords = (X, Y, Z_)
    phi = sp.exp(-q * R) / R

    def tensor(f, with_q):
        M = sp.zeros(3, 3)
        for i in range(3):
            for j in range(3):
                M[i, j] = sp.diff(f, coords[i], coords[j]) - (q**2 * f if (with_q and i == j) else 0)
        return M

    G = tensor(phi, True)          # (grad grad - q^2) e^{-qR}/R : full field of an oscillating dipole at imaginary frequency
    GL = tensor(1 / R, False)      # grad grad (1/R): the instantaneous Coulomb part
    GT = G - GL
    u, Rr = sp.symbols("u R", positive=True)
    point = {X: 0, Y: 0, Z_: Rr}

    def tr(A, B):
        val = sum((A[i, j] * B[j, i]) for i in range(3) for j in range(3))
        return sp.simplify(sp.simplify(val.subs(point)).subs(q, u / Rr) * Rr**6)

    full = tr(G, G) - tr(GL, GL)
    tt = tr(GT, GT)
    ct = 2 * tr(GT, GL)
    P = u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3
    check("R^6 [Tr G^2 - Tr G_L^2] = 2 [e^{-2u} P(u) - 3]", sp.simplify(full - 2 * (sp.exp(-2 * u) * P - 3)) == 0)
    check("R^6 Tr G_T^2 = 2 e^{-2u} P - 4 e^{-u}(u^2+3u+3) + 6  (classes T + SS)",
          sp.simplify(tt - (2 * sp.exp(-2 * u) * P - 4 * sp.exp(-u) * (u**2 + 3 * u + 3) + 6)) == 0)
    check("R^6 2 Tr G_T G_L = 4 e^{-u}(u^2+3u+3) - 12            (class CT)",
          sp.simplify(ct - (4 * sp.exp(-u) * (u**2 + 3 * u + 3) - 12)) == 0)
    # expansions per class: g = -(1/x^5) Int dt b_class(x t)/(t^2(1+t^2)), b_class = (class kernel)/2
    z = sp.symbols("z")
    x = sp.symbols("x", positive=True)
    H = -(sp.pi / 2) / sp.cos(sp.pi * z / 2)
    bt_full = 2**(-z) * sum(sp.Integer(p) * sp.gamma(z + n) / 2**n for n, p in enumerate([3, 6, 5, 2, 1]))
    bt_one = sum(sp.Integer(p) * sp.gamma(z + n) for n, p in enumerate([3, 3, 1]))   # Mellin of e^{-u}(u^2+3u+3)
    bt_ct = 2 * bt_one
    bt_tt = bt_full - 2 * bt_one
    res = {}
    for name, bt in (("TT", bt_tt), ("CT", bt_ct)):
        s = 0
        for k in range(2, 7):
            s += sp.residue(x**(-z) * bt * H, z, -k)
        g = sp.expand(sp.expand_log(sp.simplify(-s / x**5), force=True))
        res[name] = g
        print(f"  g_{name}(x) =", sp.collect(g, x), "+ O(x^2)")
    logc = {k: sp.expand(v).coeff(sp.log(x), 1).subs(x, 1) for k, v in res.items()}
    logc = {k: sp.simplify(sp.expand(v).coeff(sp.log(x), 1).coeff(x, 0)) for k, v in res.items()}
    check("alpha^7 logarithm: 20/15 from T (+SS), 2/15 from CT (80/88 and 8/88 of 22/15)",
          logc["TT"] == sp.Rational(4, 3) and logc["CT"] == sp.Rational(2, 15), str(logc))
    a6 = {k: sp.expand(v).coeff(x, -1) for k, v in res.items()}
    check("alpha^6 term pi/(2x): 3/4 from T, 1/4 from CT", sp.simplify(a6["TT"] - 3 * sp.pi / 8) == 0 and sp.simplify(a6["CT"] - sp.pi / 8) == 0)
    a4 = {k: sp.expand(v).coeff(x, -3) for k, v in res.items()}
    a5 = {k: sp.expand(v).coeff(x, -2) for k, v in res.items()}
    check("alpha^4 term pi/(2x^3): all from CT; alpha^5 term -7/6: -1/2 (T+SS) and -2/3 (CT)",
          a4["TT"] == 0 and sp.simplify(a4["CT"] - sp.pi / 2) == 0 and a5["TT"] == -sp.Rational(1, 2) and a5["CT"] == -sp.Rational(2, 3))
    const = {k: sp.simplify(sp.expand(v).coeff(x, 0).subs(sp.log(x), 0)) for k, v in res.items()}
    # T+SS: (4/3)[ln x + (11/10) ln 2 + gamma - 17/15]; CT: (2/15)[ln x + gamma - 23/15]
    cTT = sp.Rational(4, 3) * (sp.Rational(11, 10) * sp.log(2) + sp.EulerGamma - sp.Rational(17, 15))
    cCT = sp.Rational(2, 15) * (sp.EulerGamma - sp.Rational(23, 15))
    check("alpha^7 constants by class: (4/3)[(11/10)ln2 + gamma - 17/15] and (2/15)[gamma - 23/15]",
          sp.simplify(const["TT"] - cTT) == 0 and sp.simplify(const["CT"] - cCT) == 0)
    x1 = {k: sp.expand(v).coeff(x, 1) for k, v in res.items()}
    check("first term beyond alpha^7, -(2 pi/3) x: 31/32 from T, 1/32 from CT",
          sp.simplify(x1["TT"] + sp.Rational(31, 32) * 2 * sp.pi / 3) == 0 and sp.simplify(x1["CT"] + sp.Rational(1, 32) * 2 * sp.pi / 3) == 0)
    OUT["class_series"] = {k: str(v) for k, v in res.items()}


# ------------------------------------------------------------------------------------------------ D, E
def f_aux(z):
    """Int_0^oo e^{-z t}/(1+t^2) dt"""
    return mp.ci(z) * mp.sin(z) + (mp.pi / 2 - mp.si(z)) * mp.cos(z)


def g_aux(z):
    """Int_0^oo t e^{-z t}/(1+t^2) dt"""
    return -mp.ci(z) * mp.cos(z) + (mp.pi / 2 - mp.si(z)) * mp.sin(z)


def B_closed(x):
    x = mp.mpf(x)
    return (3 * mp.pi / 2 - 6 * x + x**3 / 2 - (3 - 5 * x**2 + x**4) * f_aux(2 * x) - (6 * x - 2 * x**3) * g_aux(2 * x))


def g_closed(x):
    return -B_closed(x) / mp.mpf(x)**5


def expansion4(x):
    x = mp.mpf(x)
    return (mp.pi / (2 * x**3) - mp.mpf(7) / 6 / x**2 + mp.pi / (2 * x)
            + mp.mpf(22) / 15 * (mp.log(2 * x) + mp.euler - mp.mpf(193) / 165))


def rho(x):
    """The part of g beyond the alpha^7 term (closed form; needs mp.dps well above 3 log10(1/x))."""
    return g_closed(x) - expansion4(x)


def b_fun(u):
    if u < mp.mpf("1e-8"):      # the difference loses its digits below this; series of part A
        return -u**2 + u**4 - mp.mpf(22) / 15 * u**5
    return mp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3


def I_printed(y):
    return mp.sin(2 * y) * (y**-2 - 5 * y**-4 + 3 * y**-6) + mp.cos(2 * y) * (2 * y**-3 - 6 * y**-5)


def part_de(g_small, xs):
    print("D/E. Closed form, quadrature, series and the printed oscillatory integral (estimates)")
    mp.mp.dps = 40
    worst = 0
    for xv in ("0.03", "0.3", "1", "4", "30"):
        x = mp.mpf(xv)
        quad = mp.quad(lambda t: b_fun(x * t) / (t**2 * (1 + t**2)), [0, 0.5, 1, 2, 5, 20, 100, mp.inf])
        worst = max(worst, abs(quad / B_closed(x) - 1))
    check("closed form of B(x) against quadrature of its definition (5 values of x)", worst < mp.mpf(10)**-25, f"largest relative difference {mp.nstr(worst, 3)}")
    OUT["closed_vs_quad"] = mp.nstr(worst, 3)
    # the series of part B against the closed form at small x
    gs = sp.lambdify(xs, g_small, "mpmath")
    d = [abs(gs(mp.mpf(v)) - g_closed(v)) / abs(g_closed(v)) for v in ("0.01", "0.05")]
    check("small-x series (7 residues) against the closed form at x = 0.01, 0.05", d[0] < 1e-12 and d[1] < 1e-7, f"{mp.nstr(d[0], 3)}, {mp.nstr(d[1], 3)}")
    # the printed integral.  y^4/(y+x) = y^3 - x y^2 + x^2 y - x^3 y/(y+x); the three power terms are the
    # Abel-regularized moments M(4), M(3), M(2) of I; the last integral converges absolutely.
    yy, zz = sp.symbols("y z", positive=True)

    def moment(j):   # M(j) = lim Int_0^oo y^{j-1} I(y) e^{-mu y} dy, by analytic continuation in j
        zc = sp.symbols("zc")
        expr = 0
        for a, kind in ((2, "s"), (4, "s5"), (6, "s3"), (3, "c2"), (5, "c6")):
            pass
        # Int_0^oo y^{s-1} sin(2y) dy = 2^{-s} Gamma(s) sin(pi s/2); cos: 2^{-s} Gamma(s) cos(pi s/2)
        def S(s):
            return 2**(-s) * sp.gamma(s) * sp.sin(sp.pi * s / 2)

        def C(s):
            return 2**(-s) * sp.gamma(s) * sp.cos(sp.pi * s / 2)
        e = S(zc - 2) - 5 * S(zc - 4) + 3 * S(zc - 6) + 2 * C(zc - 3) - 6 * C(zc - 5)
        return sp.simplify(sp.limit(sp.simplify(e), zc, j))

    M4, M3, M2, M5 = moment(4), moment(3), moment(2), moment(5)
    check("Mellin moments of the printed I: M(4), M(3), M(2), M(5) = pi/2, 7/6, pi/2, 11/4",
          sp.simplify(M4 - sp.pi / 2) == 0 and M3 == sp.Rational(7, 6) and sp.simplify(M2 - sp.pi / 2) == 0 and M5 == sp.Rational(11, 4),
          f"{M4}, {M3}, {M2}, {M5}")
    mp.mp.dps = 25
    worst = 0
    for xv in ("0.2", "1.5"):
        x = mp.mpf(xv)
        f = lambda y: y * I_printed(y) / (y + x)     # noqa: E731
        # small y: I(y) is a difference of large terms; use the series of y^4 I(y) below y = 0.05
        ys = sp.symbols("ys")
        ser = sp.series(ys**4 * (sp.sin(2 * ys) * (ys**-2 - 5 * ys**-4 + 3 * ys**-6) + sp.cos(2 * ys) * (2 * ys**-3 - 6 * ys**-5)), ys, 0, 14).removeO()
        serf = sp.lambdify(ys, ser, "mpmath")
        head = mp.quad(lambda y: serf(y) / y**3 / (y + x), [0, 0.05])
        mid = mp.quad(f, mp.linspace(0.05, 40, 80))
        # tail: y I(y)/(y+x) ~ sin(2y)/y^2 ...; integrate period by period and sum with acceleration
        tail = mp.quadosc(f, [40, mp.inf], omega=2)
        g_printed = mp.pi / (2 * x**3) - mp.mpf(7) / 6 / x**2 + mp.pi / (2 * x) - (head + mid + tail)
        worst = max(worst, abs(g_printed / g_closed(x) - 1))
    check("the printed oscillatory integral against the rotated closed form (x = 0.2, 1.5)", worst < 1e-7, f"largest relative difference {mp.nstr(worst, 3)}")
    OUT["printed_vs_closed"] = mp.nstr(worst, 3)
    mp.mp.dps = 40
    tab = {}
    for xv in ("0.01", "0.1", "0.3", "1", "3", "10", "100"):
        x = mp.mpf(xv)
        tab[xv] = {"g": mp.nstr(g_closed(x), 15), "rho": mp.nstr(rho(x), 15),
                   "rho_over_leading": mp.nstr(rho(x) / (-2 * mp.pi * x / 3), 8)}
    OUT["table"] = tab
    print("  x, g(x), rho(x), rho/(-(2 pi/3) x):")
    for k, v in tab.items():
        print(f"    {k:>5}  {v['g']:>22}  {v['rho']:>22}  {v['rho_over_leading']}")


# ------------------------------------------------------------------------------------------------ F
def part_f():
    print("F. The half-power coefficient from the photoabsorption tail (estimate, with the exact value)")
    mp.mp.dps = 40
    # U(s) = Sum f w^2 g(w s); a tail df/dw = C w^{-7/2} gives C s^{1/2} Int_0^oo x^{-3/2} rho(x) dx.
    # T-normalization of RV1/N1: U = powers + (4/(3 pi)) T, so a_c = (3 pi/4) C Int x^{-3/2} rho dx, C = 2^{7/2}/(3 pi) for H(1s).
    def rho_safe(x):
        if x < mp.mpf("1e-3"):
            L = mp.log(2 * x) + mp.euler
            return -2 * mp.pi * x / 3 + x**2 * (-mp.mpf(92) / 105 * L + mp.mpf(17662) / 11025)
        return rho(x)
    integral = mp.quad(lambda x: x**mp.mpf(-1.5) * rho_safe(x), [0, 1e-3, 0.1, 1, 10, 100, 1e4, mp.inf])
    C = 2**mp.mpf(3.5) / (3 * mp.pi)
    a_c = 3 * mp.pi / 4 * C * integral
    exact = -848 * mp.sqrt(2) * mp.pi**1.5 / 231
    print(f"  Int_0^oo x^(-3/2) rho(x) dx = {mp.nstr(integral, 12)};  a_c = {mp.nstr(a_c, 12)};  -848 sqrt(2) pi^(3/2)/231 = {mp.nstr(exact, 12)}")
    check("a_c from the tail equals -848 sqrt(2) pi^(3/2)/231", abs(a_c / exact - 1) < 1e-5, mp.nstr(a_c / exact - 1, 3))
    OUT["a_c"] = mp.nstr(a_c, 12)
    OUT["tail_integral"] = mp.nstr(integral, 12)


def main():
    t0 = time.time()
    part_a()
    g_small, xs = part_b()
    part_c()
    part_de(g_small, xs)
    part_f()
    OUT["fails"] = FAILS
    json.dump(OUT, open(os.path.join(HERE, "rv5_kernel.json"), "w"), indent=1)
    print(f"done in {time.time() - t0:.0f} s; failed checks: {len(FAILS)}")
    return 1 if FAILS else 0


if __name__ == "__main__":
    sys.exit(main())
