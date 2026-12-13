"""C4a: definitions of the regularized operators of PYP21 Table 4, re-derived from the
d-dimensional (momentum-space) expressions they come from.

Task C4a in helium/TASKS.md (setup), following A2 section 7, row C4 (the definitions half only).
Operators: Q51, Q54-Q58, Q62, Q63 and the "ln r + gamma" forms (Q52, Q54, Q58, Q63) of PYP21
Table 4 (arXiv:2103.01037v2, lines 818-832).  Q60 and Q64 are noted as extras.

What this script does (exact SymPy throughout; no expectation value is evaluated, nothing is
compared with Table 4):

  [D1] The d = 3 Fourier transforms behind the "ln r + gamma" forms, derived from PYP20's
       d-dimensional master formula (line 1799): each printed transform (PYP20 lines 1806-1822,
       repeated in PYP21r appendix G) is re-derived for r != 0, ln q terms by differentiating the
       master formula in the power m.  gamma and ln r enter every result only as (gamma + ln r).
       The traceless tensor transform (line 1814) is shown to need no delta term when the
       singular point is integrated with a spherical (angles-first) cutoff.
  [D2] PYP20's four regularized distributions (1/r^3)_eps, (1/r^4)_eps, (ln r/r^4)_eps and
       (1/r^5)_eps (lines 1836-1905): their Fourier transforms are re-derived exactly from the
       cutoff integral plus the printed counterterms (Mellin continuation in the power of r),
       and agree with the master formula away from r = 0.  PYP21r's appendix E definitions
       (lines 2749-2767) are checked to be finite for a general angular average f(r).
  [D3] The form each electron-electron operator takes on triplet states, where the spatial
       wave function is odd in r = r1 - r2: which counterterms survive (only the
       grad^2 delta term of (1/r^5)_eps, which becomes (Q6T/3)(gamma + ln a)).
  [D4] The electron-nucleus operators Q56 = 1/r1^3 and Q57 = 1/r1^4: the d-dimensional
       operators [Z/r1]^3_eps and [Z^2/r1^4]_eps = [grad(Z/r1)]^2_eps (YPP18 lines 697-699,
       PYP21r line 608) are related exactly to the cutoff definitions of PYP21r appendix E and
       YPP18 line 760.  Pole (as C1 found) and finite constant, with and without the factor
       [(4 pi)^eps Gamma(1 + eps)] per loop that PYP21r lines 341-342 pull out.  The 3D
       identity Z^2/r1^4 = -2 Z^3/r1^3 - 2 Y1 - 12 Z^3 pi delta (PYP21r line 2697) follows
       from the d-dimensional identity (line 636) with no convention dependence.
  [D5] Q51 = 4 pi p1 delta^3(r1) p1: in d dimensions the gradient of the s-wave cusp vanishes
       at the nucleus, which is the "L = 0 projection" rule of YPP18 lines 1119-1122 and
       PYP21r line 2786.
  [D6] Bookkeeping: each "ln r + gamma" operator of PYP20's eq:H7exch and PYP21r's eq:SE:coord
       maps onto PYP21's Q52, Q54, Q58, Q62, Q63 (and Q55) coefficients with exactly the printed
       coefficients (operator coefficients only; no expectation value).

Usage: python helium/checks/c4a/c4a_definitions.py [--sources DIR] > helium/checks/c4a/c4a_definitions_output.txt
DIR holds the arXiv LaTeX sources in ypp18/, pyp20/, pyp21r/, pyp21/ (as for C1).
"""
import argparse
import os
import sys

import sympy as sp

R = sp.Rational
pi = sp.pi
EG = sp.EulerGamma
I = sp.I

FILES = {
    "YPP18": os.path.join("ypp18", "bethe_rel_v4.tex"),
    "PYP20": os.path.join("pyp20", "heliuma7v13.tex"),
    "PYP21r": os.path.join("pyp21r", "hela7rad_corrected2.tex"),
    "PYP21": os.path.join("pyp21", "hea7lamb_v2.tex"),
}

CITES = []


def cite(key, line, fragment):
    CITES.append((key, line, fragment))


def check_provenance(srcdir):
    """Every cited line must contain its fragment (spaces ignored).  Returns (found, total, missing)."""
    texts = {}
    for key, rel in FILES.items():
        with open(os.path.join(srcdir, rel), encoding="utf-8", errors="replace") as fh:
            texts[key] = fh.read().split("\n")
    found, missing = 0, []
    for key, line, frag in CITES:
        if frag.replace(" ", "") in texts[key][line - 1].replace(" ", ""):
            found += 1
        else:
            missing.append((key, line, frag))
    return found, len(CITES), missing


# Table 4 of PYP21 (the operators of this task)
cite("PYP21", 818, r"$Q_{51} $ & $4 \pi\,\vec p_1\,\delta^3(r_1)\,\vec p_1 $")
cite("PYP21", 819, r"$Q_{52} $ & $4 \pi \delta^3(r_1)/r_2\,(\ln r_2+\gamma)$")
cite("PYP21", 821, r"$Q_{54}$ & $1/r^4 (\ln r+\gamma)$")
cite("PYP21", 822, r"$Q_{55}$ & $1/r^5$")
cite("PYP21", 823, r"$Q_{56}$ & $1/r_1^3$")
cite("PYP21", 824, r"$Q_{57}$ & $1/r_1^4$")
cite("PYP21", 825, r"$Q_{58}$ & $(\vec{r}_1\cdot\vec r)/(r_1^3 r^3)(\ln r+\gamma)$")
cite("PYP21", 827, r"$Q_{60}$ & $\vec p\,/r^3\, \vec p$")
cite("PYP21", 829, r"$Q_{62}$ & $r^i r^j(\delta^{ij}r_1^2-3r_1^i r_1^j)/(r_1^5 r^3)$")
cite("PYP21", 830, r"$Q_{63}$ & $r^i r^j(\delta^{ij}r_1^2-3r_1^i r_1^j)/(r_1^5 r^3) (\ln r+\gamma)$")
cite("PYP21", 832, r"$Q_{64}$ & $p^i (\delta^{ij}r^2-3r^i r^j)/r^5 p^j$")
cite("PYP21", 629, r"we encounter operators involving $\ln")
cite("PYP21", 630, r"r+\gamma$, where $\gamma$ stands for the Euler's gamma constant")

# --------------------------------------------------------------------------------------------
# [D1] d = 3 Fourier transforms from the d-dimensional master formula (PYP20 lines 1799-1822)
# --------------------------------------------------------------------------------------------
cite("PYP20", 1799, r"\int\frac{d^dq}{(2\pi)^d}\,q^m\,e^{i\vec{q}\cdot\vec{r}} &=&")
cite("PYP20", 1800, r"\frac{\pi ^{-d/2} 2^m \left(r^2\right)^{\frac{1}{2} (-d-m)} \Gamma")
cite("PYP20", 1801, r"\left(\frac{d+m}{2}\right)}{\Gamma \left(-\frac{m}{2}\right)}")
cite("PYP20", 1807, r"=&\,\frac{1}{r}\,,\\")
cite("PYP20", 1808, r"e^{i\vec q\cdot\vec r}\,\frac{4\pi}{q^2}\,\ln q")
cite("PYP20", 1809, r"=&\,-\frac{\gamma+\ln r}{r}\,,\\")
cite("PYP20", 1811, r"=&\,i\frac{r^i}{r^3}\,,\\")
cite("PYP20", 1812, r"e^{i\vec q\cdot\vec r}\,4\pi\frac{q^i}{q^2}\,\ln q")
cite("PYP20", 1813, r"=&\,i\frac{r^i}{r^3}(1-\gamma-\ln r)\,,\\")
cite("PYP20", 1814, r"e^{i\vec q\cdot\vec r}\,4\pi \frac{q^i q^j-\frac{\delta^{ij}}{3}q^2}{q^2}")
cite("PYP20", 1815, r"=&\,\frac{\delta^{ij}r^2-3r^i r^j}{r^5}\,,\\")
cite("PYP20", 1816, r"e^{i\vec q\cdot\vec r}\,4\pi\,\frac{q^i q^j}{q^4}")
cite("PYP20", 1817, r"=&\,\frac{1}{2r^3}\big(\delta^{ij}r^2-r^ir^j\big)\,,\\")
cite("PYP20", 1818, r"e^{i\vec q\cdot\vec r}\,4\pi\,\frac{q^i q^j}{q^4}\,\ln q")
cite("PYP20", 1820, r"\bigg[\frac{r}{4}\big(-3+2\gamma+2\ln r\big)\bigg]")
cite("PYP20", 1821, r"=&\,\frac14\bigg[\frac{\delta^{ij}r^2-3r^i r^j}{r^3}-\frac{\big(\delta^{ij} r^2-r^i r^j\big)}{r^3}")
cite("PYP20", 1822, r"\big(2\gamma+2\ln r\big)\bigg]\,.")

x, y, z = sp.symbols("x y z", real=True)
X = (x, y, z)
rr = sp.sqrt(x ** 2 + y ** 2 + z ** 2)
r = sp.Symbol("r", positive=True)
m_ = sp.Symbol("m")


def master(m, d=3):
    """int d^d q/(2 pi)^d q^m e^{iq.r} (PYP20 line 1799), as a function of r = |r| (r != 0)."""
    m = sp.sympify(m)
    return pi ** (-sp.Rational(d, 2)) * 2 ** m * r ** (-(d + m)) * sp.gamma(sp.Rational(d, 2) + m / 2) / sp.gamma(-m / 2)


def master_ln(m0, d=3):
    """Transform of q^m ln q at m = m0 (r != 0): d/dm of the master formula.  If 1/Gamma(-m/2)
    vanishes at m0 (m0 = 0, 2, 4, ...: a polynomial in q, local in r), the limit is taken."""
    if m0 >= 0 and m0 % 2 == 0:
        # 1/Gamma(z) = sin(pi z) Gamma(1 - z)/pi (reflection formula, exact), z = -m/2: no pole left
        zz = -m_ / 2
        regular = pi ** (-sp.Rational(d, 2)) * 2 ** m_ * r ** (-(d + m_)) * sp.gamma(sp.Rational(d, 2) + m_ / 2)
        expr = sp.diff(regular * sp.sin(pi * zz) * sp.gamma(1 - zz) / pi, m_)
        val = expr.subs(m_, m0)
    else:
        val = sp.diff(master(m_, d), m_).subs(m_, m0)
    return sp.simplify(sp.expand_func(val))


def on_xyz(f):
    return f.subs(r, rr)


def grad(f):
    return [sp.diff(f, v) for v in X]


def hess(f):
    return [[sp.diff(f, a, b) for b in X] for a in X]


def is_zero(e):
    return sp.simplify(sp.expand(e)) == 0


# Points with integer |r| (Pythagorean quadruples): vector identities are checked exactly there,
# as C1 did; log(|r|) stays exact (log 3, log 7, log 9).
POINTS = ((1, 2, 2), (2, 3, 6), (1, 4, 8))


def zero_at_points(e):
    """e (a function of x, y, z) vanishes exactly at all POINTS."""
    for pt in POINTS:
        v = sp.nsimplify(e.subs(dict(zip(X, pt))))
        if sp.simplify(sp.expand_log(sp.expand(v), force=True)) != 0:
            return False
    return True


def only_gamma_plus_ln_r(expr):
    """True if gamma and ln r enter expr only through (gamma + ln r): substitute ln r = L - gamma."""
    L, g = sp.symbols("L g")
    e = sp.expand(sp.expand_log(expr, force=True)).subs(EG, g).subs(sp.log(r), L - g)
    return sp.simplify(sp.diff(e, g)) == 0


def d1_transforms():
    """Re-derive PYP20 lines 1806-1822 for r != 0.  FT^-1[q^i g(q)] = -i d_i FT^-1[g],
    FT^-1[q^i q^j g(q)] = -d_i d_j FT^-1[g].  Returns a list of (label, ok, detail)."""
    out = []
    T2 = sp.simplify(4 * pi * master(-2))                       # 4 pi / q^2
    out.append(("4pi/q^2 -> 1/r (line 1807)", T2 == 1 / r, T2))
    T2l = sp.simplify(4 * pi * master_ln(-2))                   # 4 pi ln q / q^2
    out.append(("4pi ln q/q^2 -> -(gamma + ln r)/r (line 1809)", is_zero(T2l + (EG + sp.log(r)) / r), T2l))
    out.append(("  ... gamma and ln r only as (gamma + ln r)", only_gamma_plus_ln_r(T2l), None))
    # vector transforms
    vec = [-I * g for g in grad(on_xyz(T2))]
    ok = all(zero_at_points(vec[k] - I * X[k] / rr ** 3) for k in range(3))
    out.append(("4pi q^i/q^2 -> i r^i/r^3 (line 1811)", ok, None))
    vecl = [-I * g for g in grad(on_xyz(T2l))]
    ok = all(zero_at_points(vecl[k] - I * X[k] / rr ** 3 * (1 - EG - sp.log(rr))) for k in range(3))
    out.append(("4pi q^i ln q/q^2 -> i r^i/r^3 (1 - gamma - ln r) (line 1813)", ok, None))
    # traceless tensor (line 1815): -d_i d_j (1/r) for r != 0; the (4 pi/3) delta^ij delta^3(r)
    # from d_i d_j (1/r) cancels the transform of 4 pi delta^ij/3 (see tensor_delta_term)
    H = hess(on_xyz(T2))
    ok = all(zero_at_points(-H[i][j] - (sp.KroneckerDelta(i, j) * rr ** 2 - 3 * X[i] * X[j]) / rr ** 5)
             for i in range(3) for j in range(3))
    out.append(("4pi (q^i q^j - delta^ij q^2/3)/q^2 -> (delta^ij r^2 - 3 r^i r^j)/r^5, r != 0 (line 1815)", ok, None))
    # q^i q^j / q^4 (line 1817)
    T4 = sp.simplify(4 * pi * master(-4))
    out.append(("4pi/q^4 -> -r/2 (up to terms local in q)", is_zero(T4 + r / 2), T4))
    H4 = hess(on_xyz(T4))
    ok = all(zero_at_points(-H4[i][j] - (sp.KroneckerDelta(i, j) * rr ** 2 - X[i] * X[j]) / (2 * rr ** 3))
             for i in range(3) for j in range(3))
    out.append(("4pi q^i q^j/q^4 -> (delta^ij r^2 - r^i r^j)/(2 r^3) (line 1817)", ok, None))
    # q^i q^j ln q / q^4 (lines 1818-1822)
    T4l = sp.simplify(4 * pi * master_ln(-4))
    printed_scalar = r / 4 * (-3 + 2 * EG + 2 * sp.log(r))
    out.append(("4pi ln q/q^4 -> (r/4)(-3 + 2 gamma + 2 ln r) (line 1820)", is_zero(T4l - printed_scalar), T4l))
    out.append(("  ... gamma and ln r only as (gamma + ln r)", only_gamma_plus_ln_r(T4l), None))
    H4l = hess(on_xyz(T4l))
    ok = all(zero_at_points(-H4l[i][j] - R(1, 4) * ((sp.KroneckerDelta(i, j) * rr ** 2 - 3 * X[i] * X[j]) / rr ** 3
                                               - (sp.KroneckerDelta(i, j) * rr ** 2 - X[i] * X[j]) / rr ** 3
                                               * (2 * EG + 2 * sp.log(rr))))
             for i in range(3) for j in range(3))
    out.append(("4pi q^i q^j ln q/q^4 -> printed expanded form (lines 1821-1822)", ok, None))
    # kernels of the four regularized distributions, r != 0 (cross-check of [D2])
    k4 = sp.simplify(-pi ** 2 * master(1))
    out.append(("-pi^2 q -> 1/r^4, r != 0", is_zero(k4 - 1 / r ** 4), k4))
    k4l = sp.simplify(pi ** 2 * (master_ln(1) + (EG - R(3, 2)) * master(1)))
    out.append(("pi^2 (-3/2 + gamma + ln q) q -> ln r/r^4, r != 0", is_zero(k4l - sp.log(r) / r ** 4), k4l))
    k5 = sp.simplify(pi * R(2, 3) * master_ln(2))
    out.append(("pi (-11/9 + (2/3) ln q) q^2 -> 1/r^5, r != 0 (q^2 alone is local)", is_zero(k5 - 1 / r ** 5), k5))
    k3 = sp.simplify(-4 * pi * master_ln(0))
    out.append(("4 pi (1 - ln q) -> 1/r^3, r != 0 (1 alone is local)", is_zero(k3 - 1 / r ** 3), k3))
    return out


def tensor_delta_term():
    """The traceless kernel K^ij = (delta^ij r^2 - 3 r^i r^j)/r^5 has zero average over every
    sphere, so int_{r<a} K^ij f(r) d^3r -> 0 for smooth f: no delta term with a spherical cutoff.
    The trace part of d_i d_j (1/r) is all in -(4 pi/3) delta^ij delta^3(r): Gauss's theorem on
    a sphere gives int_{r<a} d_i d_j (1/r) d^3r = -(4 pi/3) delta^ij.  Returns (angular integrals
    of K^ij r^3 over the unit sphere, Gauss surface integrals)."""
    th, ph = sp.symbols("theta phi", real=True)
    n = (sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th))
    ang = [[sp.simplify(sp.integrate(sp.integrate((sp.KroneckerDelta(i, j) - 3 * n[i] * n[j]) * sp.sin(th),
                                                  (ph, 0, 2 * pi)), (th, 0, pi))) for j in range(3)] for i in range(3)]
    # surface term: oint n_j d_i (1/r) dS on |r| = a; d_i(1/r) = -n_i/a^2, dS = a^2 dOmega
    gauss = [[sp.simplify(sp.integrate(sp.integrate(-n[i] * n[j] * sp.sin(th), (ph, 0, 2 * pi)), (th, 0, pi)))
              for j in range(3)] for i in range(3)]
    return ang, gauss


# --------------------------------------------------------------------------------------------
# [D2] PYP20's regularized distributions and their Fourier transforms (lines 1836-1905)
# --------------------------------------------------------------------------------------------
cite("PYP20", 1838, r"\int d^3r\,f(\vec r)\,\bigg[\frac{1}{r^3}\theta(r-\varepsilon)+")
cite("PYP20", 1839, r"4\pi \delta^3(r)(\gamma+\ln\varepsilon)\bigg]\,.")
cite("PYP20", 1842, r"operator is assumed to be sandwiched between two momenta operators")
cite("PYP20", 1852, r"= 4\pi(1-\ln q)\,.")
cite("PYP20", 1858, r"\int d^3r\,f(\vec r)\,\bigg[\frac{1}{r^4}\theta(r-\varepsilon)-")
cite("PYP20", 1859, r"4\pi \delta^3(r)\,\frac{1}{\varepsilon}\bigg]\,.")
cite("PYP20", 1870, r"=-\pi^2\,q\,.")
cite("PYP20", 1876, r"\int d^3r\,f(\vec r)\,\bigg[\frac{\ln r}{r^4}\theta(r-\varepsilon)-")
cite("PYP20", 1877, r"4\pi \delta^3(r)\,\frac{1+\ln\varepsilon}{\varepsilon}\bigg]\,.")
cite("PYP20", 1888, r"= \pi^2\bigg(-\frac32+\gamma+\ln q\bigg)\,q\,.")
cite("PYP20", 1894, r"\int d^3r\,f(\vec r)\, \bigg[\frac{1}{r^5}\,\theta(r-\varepsilon)-")
cite("PYP20", 1895, r"2\pi \delta^3(r)\,\frac{1}{\varepsilon^2}")
cite("PYP20", 1896, r"+\frac23\pi \nabla^2\delta^3(r)\,(\gamma+\ln\varepsilon)\bigg]\,,")
cite("PYP20", 1905, r"-\frac23\pi\big(\gamma+\ln\varepsilon)\,q^2")
cite("PYP21r", 2823, r"The transformation of singular operators $1/r^4$ and $\ln r/r^4$ is more complicated")
cite("PYP21r", 2824, r"present results valid for triplet states")
cite("PYP21r", 2847, r"\pi^2\bigg(-\frac32+\gamma+\ln q\bigg)\,q\,.")

q = sp.Symbol("q", positive=True)
ve = sp.Symbol("varepsilon", positive=True)      # PYP20's coordinate cutoff (a in PYP21r)
t = sp.Symbol("t")


def cutoff_ft(n, k, jmax=4):
    """F(q) = int d^3r e^{iq.r} theta(r - ve) (ln r)^k / r^n = (4 pi/q) d^k/ds^k J(s; ve) at
    s = 1 - n, with J(s; ve) = int_ve^oo r^s sin(qr) dr = J_oo(s) - int_0^ve r^s sin(qr) dr, both
    terms continued analytically in s (J_oo(s) = Gamma(1+s) sin(pi(1+s)/2) / q^(1+s)).  The
    continuation is exact; poles in s cancel between the two terms (checked).  Returns F(q) as a
    Laurent expression in ve, with terms that vanish as ve -> 0 dropped."""
    s0 = 1 - n
    s = s0 + t
    Joo = sp.gamma(1 + s) * sp.sin(pi * (1 + s) / 2) * q ** (-1 - s)
    S = sum((-1) ** j * q ** (2 * j + 1) * ve ** (s + 2 * j + 2) / (sp.factorial(2 * j + 1) * (s + 2 * j + 2))
            for j in range(jmax))
    ser = sp.expand(sp.series(Joo - S, t, 0, k + 1).removeO())
    assert sp.simplify(ser.coeff(t, -1)) == 0 and sp.simplify(ser.coeff(t, -2)) == 0
    F = sp.expand(sp.expand_log(4 * pi / q * sp.factorial(k) * ser.coeff(t, k), force=True))
    # drop terms that vanish as ve -> 0 (positive powers of ve, possibly times powers of ln ve)
    Lv = sp.Symbol("Lv")
    keep = 0
    for term in sp.Add.make_args(F.subs(sp.log(ve), Lv)):
        if term.as_powers_dict().get(ve, 0) > 0:
            continue
        keep += term
    return sp.expand(keep.subs(Lv, sp.log(ve)))


def d2_regularized():
    """Fourier transforms of PYP20's four regularized operators: cutoff integral plus the printed
    counterterms (4 pi delta^3 -> 4 pi; grad^2 delta^3 -> -q^2), limit ve -> 0.
    Returns dict name -> (derived, printed, agree)."""
    cases = {
        "(1/r^3)_eps": (3, 0, 4 * pi * (EG + sp.log(ve)), 4 * pi * (1 - sp.log(q))),
        "(1/r^4)_eps": (4, 0, -4 * pi / ve, -pi ** 2 * q),
        "(ln r/r^4)_eps": (4, 1, -4 * pi * (1 + sp.log(ve)) / ve, pi ** 2 * (-R(3, 2) + EG + sp.log(q)) * q),
        "(1/r^5)_eps": (5, 0, -2 * pi / ve ** 2 + R(2, 3) * pi * (EG + sp.log(ve)) * (-q ** 2),
                        pi * (-R(11, 9) + R(2, 3) * sp.log(q)) * q ** 2),
    }
    out = {}
    for name, (n, k, ct, printed) in cases.items():
        F = sp.expand(sp.expand_log(cutoff_ft(n, k) + ct, force=True))
        assert not F.has(ve), (name, F)          # every ve-dependent term cancels the counterterms
        F = sp.simplify(F)
        out[name] = (F, printed, is_zero(sp.expand_log(F - printed, force=True)))
    return out


cite("PYP21r", 2749, r"and $\ln r/r^4$ are defined by the following limits")
cite("PYP21r", 2754, r"4\,\pi\,\delta^3(r)(\gamma+\ln a)\bigg]\nonumber\\")
cite("PYP21r", 2755, r"=& \lim_{a\rightarrow0}\int_a^\infty d r \, \frac{f(r)}{r} + f(0)\,(\gamma+\ln a)\,,")
cite("PYP21r", 2760, r"\equiv& \lim_{a\rightarrow0}\int_a^\infty d r \, \frac{f(r)}{r^2} -\frac{f(0)}{a}+ f'(0)\,(\gamma+\ln a)\,,")
cite("PYP21r", 2765, r"\equiv& \lim_{a\rightarrow0}\int_a^\infty d r \, \frac{f(r)\,\ln r}{r^2} - f(0)\,\frac{(1+\ln a)}{a}")
cite("PYP21r", 2766, r"\nonumber \\ &\ + f'(0)\,\frac{\ln^2 a}{2}\,,\label{eq:E3}")

f0, f1, f2, f3 = sp.symbols("f0 f1 f2 f3")


def _finite(v):
    """No infinity (oo, -oo, zoo) and no nan anywhere in the expression."""
    return not any(v.has(bad) for bad in (sp.oo, -sp.oo, sp.zoo, sp.nan))
aa = sp.Symbol("a", positive=True)


def appendix_e_finite():
    """PYP21r appendix E (lines 2749-2767), for f(r) = f0 + f1 r + f2 r^2 + f3 r^3 on [a, 1]: the
    a -> 0 limit of (integral + counterterms) must exist.  Also the same with PYP20's
    counterterms (no f'(0) term).  Returns dict name -> (finite with appendix E, finite with PYP20)."""
    fr = f0 + f1 * r + f2 * r ** 2 + f3 * r ** 3
    defs = {
        "1/r^3": (sp.integrate(fr / r, (r, aa, 1)), f0 * (EG + sp.log(aa)), f0 * (EG + sp.log(aa))),
        "1/r^4": (sp.integrate(fr / r ** 2, (r, aa, 1)), -f0 / aa + f1 * (EG + sp.log(aa)), -f0 / aa),
        "ln r/r^4": (sp.integrate(fr * sp.log(r) / r ** 2, (r, aa, 1)),
                     -f0 * (1 + sp.log(aa)) / aa + f1 * sp.log(aa) ** 2 / 2, -f0 * (1 + sp.log(aa)) / aa),
    }
    out = {}
    for name, (integral, ct_e, ct_20) in defs.items():
        lim_e = sp.limit(sp.expand(integral + ct_e), aa, 0)
        lim_20 = sp.limit(sp.expand(integral + ct_20), aa, 0)
        out[name] = (_finite(lim_e), _finite(lim_20), sp.simplify(lim_e))
    # PYP20's 1/r^4 and ln r/r^4 counterterms leave f1 * ln a and f1 * ln^2 a / 2: finite only for f1 = 0
    return out


# --------------------------------------------------------------------------------------------
# [D3] Electron-electron operators on triplet states
# --------------------------------------------------------------------------------------------
cite("PYP20", 1827, r"antisymmetric wave function, which satisfies the condition $\phi(\vec r_1,\vec r_2) = -\phi(\vec")
cite("PYP20", 1828, r"r_2,\vec r_1)$. Therefore, the wave function behaves as $\phi(\vec r) \sim \vec r\cdot(\vec")


def sphere_average_quadratic():
    """For F(r) = c + b.r + (1/2) r.A.r (A symmetric), the average over the sphere |r| = rho is
    c + rho^2 tr(A)/6, and grad^2 F(0) = tr(A).  So f(rho) = int dOmega F = 4 pi c + (2 pi/3) rho^2 grad^2 F(0).
    Returns (average - expected) (must be 0)."""
    th, ph, rho = sp.symbols("theta phi rho", positive=True)
    c = sp.Symbol("c")
    b = sp.symbols("b1:4")
    A = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"A{min(i, j)}{max(i, j)}"))
    n = sp.Matrix([sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)])
    vec = rho * n
    F = c + sum(b[i] * vec[i] for i in range(3)) + (vec.T * A * vec)[0] / 2
    avg = sp.integrate(sp.integrate(F * sp.sin(th), (ph, 0, 2 * pi)), (th, 0, pi)) / (4 * pi)
    return sp.simplify(avg - (c + rho ** 2 * A.trace() / 6))


def sphere_f2(F):
    """F a polynomial in x, y, z.  Returns f2, the rho^2 coefficient of f(rho) = int dOmega F on
    the sphere |r| = rho (computed by integrating over the angles)."""
    th, ph, rho = sp.symbols("theta phi rho", positive=True)
    sub = {x: rho * sp.sin(th) * sp.cos(ph), y: rho * sp.sin(th) * sp.sin(ph), z: rho * sp.cos(th)}
    f = sp.integrate(sp.integrate(sp.expand(F.subs(sub)) * sp.sin(th), (ph, 0, 2 * pi)), (th, 0, pi))
    return sp.expand(f).coeff(rho, 2)


def triplet_forms():
    """Triplet states: the spatial wave function is odd in r (PYP20 lines 1827-1829), so for the
    electron-electron operators f(r) = f2 r^2 + f3 r^3 + ... (f0 = f1 = 0; f3 from the e-e cusp).
    Q6T = <4 pi p delta^3(r) p> = 4 pi int |A|^2 for psi ~ r.A, and grad^2 F(0) = 2 int |A|^2,
    so (with sphere_average_quadratic) f2 = (2 pi/3) grad^2 F(0) = Q6T / 3.
    Returns a dict of statements checked exactly:
      Q54: every counterterm of (ln r/r^4)_eps + gamma (1/r^4)_eps is proportional to f0 or f1,
           and int_0^1 f (ln r + gamma)/r^2 converges: Q54 is the plain integral.
      Q55: (1/r^5)_eps keeps only (2/3) pi grad^2 delta^3 (gamma + ln a) = f2 (gamma + ln a);
           lim [int_a^1 f/r^3 + f2 (gamma + ln a)] exists.  The term with gamma is
           f2 gamma = (gamma/3) Q6T."""
    out = {}
    fr = f2 * r ** 2 + f3 * r ** 3
    q54 = sp.integrate(fr * (sp.log(r) + EG) / r ** 2, (r, 0, 1))
    out["Q54 plain integral converges"] = _finite(q54)
    # appendix E counterterms of <ln r/r^4> + gamma <1/r^4>, limit taken for a general f (f0, f1
    # kept): it must be finite; then at f0 = f1 = 0 it must equal the plain integral from 0
    ct54 = (-f0 * (1 + sp.log(aa)) / aa + f1 * sp.log(aa) ** 2 / 2
            + EG * (-f0 / aa + f1 * (EG + sp.log(aa))))
    lim54 = sp.limit(sp.expand(sp.integrate((f0 + f1 * r + fr) * (sp.log(r) + EG) / r ** 2, (r, aa, 1)) + ct54),
                     aa, 0)
    out["Q54: regularized limit finite for general f"] = _finite(lim54)
    out["Q54: at f0 = f1 = 0 it equals the plain integral"] = sp.simplify(lim54.subs({f0: 0, f1: 0}) - q54) == 0
    lim55 = sp.limit(sp.expand(sp.integrate(fr / r ** 3, (r, aa, 1)) + f2 * (EG + sp.log(aa))), aa, 0)
    out["Q55 finite with f2 (gamma + ln a)"] = _finite(lim55)
    out["sphere average of a quadratic F is c + rho^2 tr(A)/6"] = sphere_average_quadratic() == 0
    # (2/3) pi grad^2 F(0) = f2, with f2 from the sphere average of a general quadratic F
    c_ = sp.Symbol("c")
    bv = sp.symbols("b1:4")
    Am = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"A{min(i, j)}{max(i, j)}"))
    xv = sp.Matrix(X)
    Fq = c_ + sum(bv[i] * X[i] for i in range(3)) + (xv.T * Am * xv)[0] / 2
    lapF0 = sum(sp.diff(Fq, v, 2) for v in X)
    out["Q55 counterterm: (2/3) pi grad^2 F(0) = f2 (general quadratic F)"] = (
        sp.simplify(R(2, 3) * pi * lapF0 - sphere_f2(Fq)) == 0)
    # f2 = Q6T/3 for psi = r.(u + i w) near r = 0, with Q6T = 4 pi |grad psi|^2 at r = 0
    u = sp.symbols("u1:4", real=True)
    w = sp.symbols("w1:4", real=True)
    Fpsi = sum(u[i] * X[i] for i in range(3)) ** 2 + sum(w[i] * X[i] for i in range(3)) ** 2   # |psi|^2
    Q6T = 4 * pi * sum(u[i] ** 2 + w[i] ** 2 for i in range(3))
    out["f2 = Q6T/3 for psi = r.(u + i w)"] = sp.simplify(sphere_f2(Fpsi) - Q6T / 3) == 0
    lim_nogamma = sp.limit(sp.expand(sp.integrate(fr / r ** 3, (r, aa, 1)) + f2 * sp.log(aa)), aa, 0)
    out["Q55: dropping gamma changes it by -f2 gamma = -(gamma/3) Q6T"] = sp.simplify(lim_nogamma - lim55 + f2 * EG) == 0
    return out


# --------------------------------------------------------------------------------------------
# [D4] Electron-nucleus operators: [Z/r1]^3_eps, [Z^2/r1^4]_eps and the cutoff definitions
# --------------------------------------------------------------------------------------------
cite("YPP18", 697, r"Here, $[Z/r_1]_\epsilon$ is the $d$-dimensional form of the Coulomb potential")
cite("YPP18", 699, r"$[(Z/r_1)^3]_\epsilon$ and $[Z^2/r_1^4]_\epsilon$ contain singularities")
cite("YPP18", 757, r"\biggl\langle\biggl[\frac{Z^3}{r_1^3}\biggr]_\epsilon\biggr\rangle = &\ ")
cite("YPP18", 758, r"\biggl\langle \frac{1}{r_1^3}\biggr\rangle + Z^3\langle\pi\delta^d(r_1)\rangle\,")
cite("YPP18", 759, r"\biggl(\frac{1}{\epsilon}+2\biggr)\,,\\")
cite("YPP18", 762, r"\biggl\langle\frac{\Theta(r_1-a)}{r_1^3} + 4\,\pi\,\delta^3(r_1)\,")
cite("YPP18", 763, r"(\gamma+\ln a)\biggr\rangle\,,\\")
cite("PYP21r", 341, r"We follow throughout this work the convention of Ref. \cite{jentschura:05:sese}, that a common factor of")
cite("PYP21r", 342, r"\Gamma(1+\epsilon)\big]$} for each loop integration is pulled out from all matrix elements.")
cite("PYP21r", 608, r"where $[(Z\,\alpha)^2/r_1^4]_\epsilon = [\nabla (Z\,\alpha/r_1)]^2_\epsilon$")
cite("PYP21r", 635, r"\left\langle\bigg[\frac{(Z\alpha)^2}{r_1^4}\bigg]_\epsilon\right\rangle")
cite("PYP21r", 636, r"&=&\left\langle-2 \bigg[\frac{Z\alpha}{r_1}\bigg]^3_\epsilon-2\,Y_1\right\rangle")
cite("PYP21r", 2697, r"\frac{Z^2}{r_1^4} = -2\frac{Z^3}{r_1^3} -2 Y_1 - 12 Z^3\pi\,\delta^d(r_1)\,,")

eps = sp.Symbol("epsilon", positive=True)
Z, rho0, Rc, b2 = sp.symbols("Z rho0 R b2", positive=True)


def d_dim_constants():
    """d = 3 - 2 eps.  [1/r]_eps = c_d r^(2-d) (master formula at m = -2); s-wave cusp
    psi = psi0 (1 + a r^(4-d)), a = -Z c_d/(4 - d) (Kato at d = 3); Omega_d = 2 pi^(d/2)/Gamma(d/2)."""
    d = 3 - 2 * eps
    c_d = 4 * pi * pi ** (-d / 2) * R(1, 4) * sp.gamma(d / 2 - 1)
    a = -Z * c_d / (4 - d)
    Om = 2 * pi ** (d / 2) / sp.gamma(d / 2)
    return d, c_d, a, Om


def check_cusp():
    """The cusp exponent and coefficient: -(1/2)(psi'' + (d-1) psi'/r) - Z c_d r^(2-d) psi has no
    r^(2-d) term for psi = 1 + a r^(4-d).  Returns the leftover coefficient (must be 0)."""
    d, c_d, a, _ = d_dim_constants()
    rv = sp.Symbol("rv", positive=True)
    psi = 1 + a * rv ** (4 - d)
    expr = -R(1, 2) * (sp.diff(psi, rv, 2) + (d - 1) / rv * sp.diff(psi, rv)) - Z * c_d * rv ** (2 - d)
    return sp.simplify(sp.expand(expr / rv ** (2 - d)))


def inner_d(power):
    """d-dimensional integral over r < R (radius R of a small ball around the nucleus) of the
    operator times the angular-averaged density rho0 (1 + 2 a r^(4-d) + b2 r^2): the terms that
    can be singular or R-dependent.  Angular terms linear in r average to zero; terms of higher
    order vanish as R -> 0 in both schemes alike.  power = 3: [Z/r]^3 = Z^3 c_d^3 r^(3(2-d));
    power = 4: [grad Z/r]^2 = Z^2 c_d^2 (2-d)^2 r^(2(1-d)).  Each int_0^R r^(e-1) dr = R^e/e
    (dimensional regularization continues power divergences)."""
    d, c_d, a, Om = d_dim_constants()
    if power == 3:
        coef, s = Z ** 3 * c_d ** 3, 3 * (d - 2)
    else:
        coef, s = Z ** 2 * c_d ** 2 * (2 - d) ** 2, 2 * (d - 1)
    tot = 0
    for dens, extra in ((1, 0), (2 * a, 4 - d), (b2, 2)):
        e = d - s + extra
        tot += Om * coef * rho0 * dens * Rc ** e / e
    return tot


def inner_cutoff(power):
    """The same region in d = 3 with the cutoff definitions (YPP18 line 760 = PYP21r line 2755 for
    1/r^3; PYP21r line 2760 for 1/r^4), f(r) = 4 pi rho0 (1 - 2 Z r + b2 r^2):
      1/r^3: int_a^R f/r + f(0)(gamma + ln a);
      1/r^4: int_a^R f/r^2 - f(0)/a + f'(0)(gamma + ln a);  limit a -> 0, times Z^3 or Z^2."""
    fr = 4 * pi * rho0 * (1 - 2 * Z * r + b2 * r ** 2)
    f0_, f1_ = fr.subs(r, 0), sp.diff(fr, r).subs(r, 0)
    if power == 3:
        val = sp.integrate(fr / r, (r, aa, Rc)) + f0_ * (EG + sp.log(aa))
        return Z ** 3 * sp.limit(sp.expand(val), aa, 0)
    val = sp.integrate(fr / r ** 2, (r, aa, Rc)) - f0_ / aa + f1_ * (EG + sp.log(aa))
    return Z ** 2 * sp.limit(sp.expand(val), aa, 0)


def d_minus_cutoff(power):
    """<[O]_eps> - <O>_cutoff in units of Z^3 pi rho0 = Z^3 <pi delta^d(r1)>, as P/eps + C + O(eps).
    Must not depend on R.  Returns (P, C)."""
    diff = (inner_d(power) - inner_cutoff(power)) / (Z ** 3 * pi * rho0)
    ser = sp.expand(sp.series(diff, eps, 0, 1).removeO())
    P = sp.simplify(ser.coeff(eps, -1))
    C = sp.simplify(sp.expand(sp.expand_log(ser.coeff(eps, 0), force=True)))
    assert not C.has(Rc) and not P.has(Rc), (P, C)
    return P, C


def loop_factor_constant(P, C, n):
    """Write P/eps + C = [(4 pi)^eps Gamma(1 + eps)]^n (P/eps + C') + O(eps): returns C'."""
    Xn = ((4 * pi) ** eps * sp.gamma(1 + eps)) ** n
    Cp = sp.Symbol("Cp")
    ser = sp.expand(sp.series(Xn * (P / eps + Cp), eps, 0, 1).removeO())
    sol = sp.solve(sp.Eq(sp.expand_log(ser.coeff(eps, 0), force=True), C), Cp)[0]
    return sp.simplify(sp.expand_log(sol, force=True))


def identity_3d_constant():
    """PYP21r line 636 (d dimensions): <[Z^2/r1^4]_eps> = <-2 [Z/r1]^3_eps - 2 Y1>, Y1 finite.
    With <[O]_eps> = <O>_cutoff + Z^3 pi delta (P/eps + C) for both operators, the 3D identity
    reads Z^2/r1^4 = -2 Z^3/r1^3 - 2 Y1 + K Z^3 pi delta with K = -2 C3 - C4 (and the poles must
    satisfy P4 = -2 P3).  Returns (P3, P4, K); PYP21r line 2697 prints K = -12."""
    P3, C3 = d_minus_cutoff(3)
    P4, C4 = d_minus_cutoff(4)
    return P3, P4, sp.simplify(-2 * C3 - C4)


def gamma_sensitivity_of_identity():
    """If 1/r1^4 were defined without gamma in f'(0)(gamma + ln a), the identity constant would
    change by +8 gamma (f'(0) = -2 Z f(0), f(0) = 4 pi rho0).  Returns the shift."""
    shift_def = -(-2 * Z * 4 * pi * rho0) * EG * Z ** 2          # change of Z^2 <1/r1^4>
    return sp.simplify(shift_def / (Z ** 3 * pi * rho0))


# --------------------------------------------------------------------------------------------
# [D5] Q51 = 4 pi p1 delta^3(r1) p1
# --------------------------------------------------------------------------------------------
cite("YPP18", 1119, r"The operator $\vec{p}_1\,4\pi Z\,\delta^{(3)}(r_1)\,\vec{p}_1$ requires some clarifications,")
cite("YPP18", 1120, r"because its expectation value is conditionally converging.")
cite("YPP18", 1121, r"It should be calculated with the implicit projection into the $L=0$ state between $\vec{p}_1$ operators")
cite("YPP18", 1122, r"and this requirement comes from the dimensional regularization.")
cite("PYP21r", 2786, r"&\vec p\,\pi Z\delta^d(r)\,\vec p =0\,,\\")


def q51_cusp_gradient():
    """Gradient of the s-wave cusp term a r^(4-d) r_hat: |grad|^2 = a^2 (4-d)^2 r^(2(3-d)) = a^2 (1+2eps)^2 r^(4 eps).
    Returns (limit r -> 0 for eps > 0, value at d = 3)."""
    d, c_d, a, _ = d_dim_constants()
    rv = sp.Symbol("rv", positive=True)
    g2 = (a * (4 - d)) ** 2 * rv ** (2 * (3 - d))
    return sp.limit(g2, rv, 0), sp.simplify(g2.subs(eps, 0))


# --------------------------------------------------------------------------------------------
# [D6] Bookkeeping: the "ln r + gamma" operators of the derivation papers -> PYP21's Q coefficients
# --------------------------------------------------------------------------------------------
cite("PYP20", 1918, r"-\frac{33}{10\pi\,r^5}")
cite("PYP20", 1924, r"&&+\frac{8}{15\pi\, r^4}\bigg(-\frac{19}{120}")
cite("PYP20", 1925, r"-\frac32\ln2+\ln(2\lambda)+\ln\alpha+\gamma+\ln r\bigg)")
cite("PYP20", 1926, r"&&+\bigg\{-\frac{2\,Z}{15\pi}\frac{\vec r_1\cdot\vec r}{r_1^3r^3}")
cite("PYP20", 1927, r"\bigg(-\frac{47}{60}")
cite("PYP20", 1928, r"-3\ln2+\ln(2\lambda)+\ln\alpha+\gamma+\ln r\bigg)")
cite("PYP20", 1929, r"&&+\frac{Z}{15\pi}\frac{\big(\delta^{ij}r_1^2-3r_1^ir_1^j\big)r^i r^j}{ r_1^5r^3}")
cite("PYP20", 1930, r"\bigg(\frac{7}{15}")
cite("PYP20", 1931, r"+\ln(2\lambda)+\ln\alpha+\gamma+\ln r\bigg)")
cite("PYP20", 1932, r"&&+\frac{88}{45}Z\,\delta^{(3)}(r_1)\frac{1}{r}")
cite("PYP20", 1934, r"+\ln(2\lambda)+\ln\alpha+\gamma+\ln r\bigg)")
cite("PYP20", 1935, r"+(1\leftrightarrow2)\bigg\}\,,")
cite("PYP21r", 2029, r"&&+\frac{1}{3\pi\,r^4}\bigg(\frac{203}{15}+6\ln\frac{\alpha^{-2}}{2}-2\ln2-4\gamma-4\ln r")
cite("PYP21", 248, r"- \frac{1}{15}Z\,Q_{62}\bigg)")
cite("PYP21", 253, r"+ \frac{44}{45}Z\,Q_{52}")
cite("PYP21", 255, r"&&+\frac{8}{15} Q_{54} - \frac{33}{10} Q_{55}")
cite("PYP21", 256, r"- \frac{4}{15} Z\, Q_{58}")
cite("PYP21", 257, r"+ \bigg(\frac{14}{225}+\frac{1}{15}\ln2\bigg)  Z\,Q_{62} + \frac{2}{15} Z\, Q_{63}\bigg\}")
cite("PYP21", 313, r"-\frac43 Q_{54}\nonumber\\")


def d6_bookkeeping():
    """Operator coefficients only.  PYP21 writes E = (1/pi){...}; a term c * O in the derivation
    papers becomes pi * c * (normalization) * Q in the braces.  "+(1<->2)" on a one-electron-label
    operator doubles it (symmetric states); 4 pi delta^3(r1) is Q's normalization for Q52.
    lambda -> 1 and ln(alpha) = -(1/2)(ln(alpha^-2/2) + ln 2), as PYP21 writes the logs.
    Returns rows (label, derived braces coefficient, printed PYP21 coefficient, agree)."""
    La, l2 = sp.symbols("Lhalf ln2")          # Lhalf = ln(alpha^-2 / 2), ln2 = ln 2
    ln_alpha = -(La + l2) / 2
    rows = []

    def row(label, derived, printed):
        derived = sp.expand(derived)
        rows.append((label, derived, printed, sp.simplify(derived - printed) == 0))

    # PYP20 eq:H7exch, lines 1924-1925: (8/(15 pi r^4))(... + gamma + ln r): Q54 coefficient
    row("E_exch: 8/(15 pi r^4)(gamma + ln r) -> Q54 (PYP21 line 255)", pi * R(8, 15) / pi, R(8, 15))
    # line 1918: -33/(10 pi r^5) -> Q55
    row("E_exch: -33/(10 pi r^5) -> Q55 (line 255)", pi * R(-33, 10) / pi, R(-33, 10))
    # lines 1926-1928, with (1<->2): -(2Z/(15 pi)) (r1.r)/(r1^3 r^3)(gamma + ln r) -> Q58
    row("E_exch: -(2Z/15pi)(r1.r)/(r1^3 r^3)(gamma + ln r) + (1<->2) -> Z Q58 (line 256)",
        pi * 2 * R(-2, 15) / pi, R(-4, 15))
    # lines 1929-1931, with (1<->2): (Z/(15 pi)) T (7/15 + ln 2 + ln alpha + gamma + ln r) -> Z Q62, Z Q63
    c62 = pi * 2 * R(1, 15) / pi * (R(7, 15) + l2 + ln_alpha)
    row("E_exch: (Z/15pi) T (gamma + ln r) + (1<->2) -> Z Q63 (line 257)", pi * 2 * R(1, 15) / pi, R(2, 15))
    row("E_exch: (Z/15pi) T (7/15 + ln 2lambda + ln alpha) + (1<->2) -> Z Q62, constant + ln 2 (line 257)",
        c62.subs(La, 0), R(14, 225) + R(1, 15) * l2)
    row("E_exch: same, ln(alpha^-2/2) part -> Z Q62 (line 248)", sp.expand(c62).coeff(La), R(-1, 15))
    # lines 1932-1935, with (1<->2): (88/45) Z delta^3(r1) (1/r)(gamma + ln r) -> Z Q52 = <4 pi delta^3(r1)(...)>
    row("E_exch: (88/45) Z delta^3(r1)(gamma + ln r)/r + (1<->2) -> Z Q52 (line 253)",
        pi * 2 * R(88, 45) / (4 * pi), R(44, 45))
    # PYP21r eq:SE:coord, line 2029: (1/(3 pi r^4))(... - 4 gamma - 4 ln r) -> Q54
    row("E_SE: (1/(3 pi r^4))(-4 gamma - 4 ln r) -> Q54 (PYP21 line 313)", pi * R(-4, 3) / pi, R(-4, 3))
    return rows


# --------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--sources", help="directory with ypp18/, pyp20/, pyp21r/, pyp21/ LaTeX sources")
    args = ap.parse_args(argv)
    p = print
    p("C4a: definitions of the regularized operators of PYP21 Table 4 (exact SymPy)")
    p(f"SymPy {sp.__version__}")
    p()
    if args.sources:
        found, total, missing = check_provenance(args.sources)
        p(f"[0] Provenance: {found} of {total} cited lines contain their LaTeX fragment")
        for item in missing:
            p("    MISSING:", item)
    else:
        p(f"[0] Provenance: not checked (no --sources); {len(CITES)} cites recorded")
    p()
    p("[D1] Fourier transforms from the d-dimensional master formula (PYP20 line 1799), r != 0")
    for label, ok, detail in d1_transforms():
        p(f"    {'OK ' if ok else 'BAD'} {label}" + (f"   [{detail}]" if detail is not None else ""))
    ang, gauss = tensor_delta_term()
    p(f"    angular integral of (delta^ij - 3 n^i n^j) over the unit sphere: {ang}")
    p(f"    Gauss: int_(r<a) d_i d_j (1/r) d^3r = {gauss}  (= -(4 pi/3) delta^ij)")
    p()
    p("[D2] PYP20's regularized distributions: cutoff integral + printed counterterms, eps -> 0")
    for name, (F, printed, ok) in d2_regularized().items():
        p(f"    {'OK ' if ok else 'BAD'} FT {name} = {F}   (printed: {printed})")
    p("    PYP21r appendix E (f = f0 + f1 r + f2 r^2 + f3 r^3): finite with its counterterms? with PYP20's?")
    for name, (fin_e, fin_20, val) in appendix_e_finite().items():
        p(f"      <{name}>: appendix E finite: {fin_e}; PYP20 counterterms only: finite for all f: {fin_20}")
    p()
    p("[D3] Electron-electron operators on triplet states (f(0) = f'(0) = 0)")
    p(f"    sphere average of a quadratic F minus (c + rho^2 tr A/6): {sphere_average_quadratic()}")
    for k, v in triplet_forms().items():
        p(f"    {'OK ' if v else 'BAD'} {k}")
    p()
    p("[D4] Electron-nucleus operators: d-dimensional operator minus cutoff definition")
    p(f"    cusp check (leftover r^(2-d) coefficient): {check_cusp()}")
    for power, name in ((3, "[Z/r1]^3_eps - Z^3 <1/r1^3>"), (4, "[Z^2/r1^4]_eps - Z^2 <1/r1^4>")):
        P, C = d_minus_cutoff(power)
        p(f"    {name} = Z^3 <pi delta^d(r1)> ({P}/eps + {C})")
        for n in (0, 1, 2):
            p(f"        with [(4pi)^eps Gamma(1+eps)]^{n} pulled out: constant {loop_factor_constant(P, C, n)}")
    P3, P4, K = identity_3d_constant()
    p(f"    poles: [Z/r]^3 {P3}, [Z^2/r^4] {P4} (C1: +1, -2); identity needs P4 = -2 P3: {sp.simplify(P4 + 2 * P3) == 0}")
    p(f"    3D identity constant K = -2 C3 - C4 = {K}  (PYP21r line 2697: -12)  -> {'OK' if K == -12 else 'BAD'}")
    p(f"    if gamma were dropped from 1/r1^4's f'(0)(gamma + ln a): K would shift by {gamma_sensitivity_of_identity()}")
    p()
    p("[D5] Q51: gradient of the s-wave cusp at the nucleus")
    lim0, at3 = q51_cusp_gradient()
    p(f"    |grad(a r^(4-d))|^2 as r -> 0: {lim0} for eps > 0;  at d = 3: {at3} (= Z^2)")
    p()
    p("[D6] Bookkeeping: ln r + gamma operators -> PYP21 coefficients (braces of (1/pi){...})")
    for label, der, prn, ok in d6_bookkeeping():
        p(f"    {'OK ' if ok else 'BAD'} {label}: derived {der}, printed {prn}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
