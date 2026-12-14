"""R1c (blind checker): derivations behind r1c_integrals.py and the argument, done in code.

Usage: python r1c_derivations.py > r1c_derivations_output.txt

D1  Angular integral: int_{-1}^{1} (r1^2 + r2^2 - 2 r1 r2 x)^(C/2) dx
        = [(r1 + r2)^(C+2) - |r1 - r2|^(C+2)] / ((C+2) r1 r2)     for C = -1..9 (SymPy, both orderings).
D2  Base integral J(A, B, C; a, b) against direct numerical quadrature of
        int r1^(A+2) r2^(B+2) (r1^2 + r2^2 - 2 r1 r2 x)^(C/2) e^(-a r1 - b r2) dr1 dr2 dx
    (tensor Gauss-Laguerre / Gauss-Legendre rules in float64, the x integral done numerically,
    not with D1's closed form) - this checks the angular formula and the region split together.
D3  Laplacian in (r1, r2, r12): the monomial rules lap1_rule / lap2_rule against SymPy's
    Cartesian Laplacian, and the gradient-route factor 2 r1hat.grad_1 r12, at random points.
D4  Scaling: for psi_eta(x) = psi(eta x), the exact integrals scale as S eta^-6,
    T eta^-4, V and W eta^-5 (checked exactly with r1c_integrals on a small function);
    and the margin identity used for monotonicity in Z (SymPy).
D5  Units: Teschl's HVZ threshold (eq. 11.19, H0 = -Delta) converted to hartree units is -Z^2/2.
"""

import os
import random
import sys
from fractions import Fraction

import flint
import numpy as np
from numpy.polynomial.laguerre import laggauss
from numpy.polynomial.legendre import leggauss
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r1c_integrals as ri  # noqa: E402

ok_all = True


def report(name, ok, detail=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


# ------------------------------------------------------------------ D1
def d1():
    x = sp.symbols("x", real=True)
    r, s = sp.symbols("r s", positive=True)
    for C in range(-1, 10):
        # case r1 < r2: r1 = r, r2 = r + s
        for r1, r2, absdiff in ((r, r + s, s), (r + s, r, s)):
            lhs = sp.integrate((r1**2 + r2**2 - 2 * r1 * r2 * x) ** sp.Rational(C, 2), (x, -1, 1))
            rhs = ((r1 + r2) ** (C + 2) - absdiff ** (C + 2)) / ((C + 2) * r1 * r2)
            diff = sp.simplify(sp.expand(sp.simplify(lhs - rhs)))
            if diff != 0:  # fall back to numerical spot checks if SymPy cannot close it
                vals = [abs(sp.N((lhs - rhs).subs({r: sp.Rational(p, 7), s: sp.Rational(qq, 5)}), 40))
                        for p, qq in ((1, 1), (3, 2), (11, 9))]
                good = max(vals) < sp.Float("1e-35")
            else:
                good = True
            report(f"D1 angular formula C={C}", good)


# ------------------------------------------------------------------ D2
def J_num(A, B, C, a, b, nr=80, nv=80, nu=400):
    """(1/8pi^2) int r1^A r2^B r12^C e^(-a r1 - b r2) d^3r1 d^3r2 by tensor Gauss rules.
    = int_0^oo int_0^oo dr1 dr2 r1^(A+2) r2^(B+2) e^(...) int_{-1}^1 (r1^2+r2^2-2 r1 r2 x)^(C/2) dx.
    x = 1 - 2u^2 (u in [0,1]) removes the endpoint singularity of C = -1.
    Radial plane split at r1 = r2: region r2 < r1 with r2 = r1 v (v in [0,1]); region r2 > r1 with r2 = r1 + s."""
    a, b = float(a), float(b)
    xl, wl = laggauss(nr)
    xv, wv = leggauss(nv); xv = (xv + 1) / 2; wv = wv / 2
    xu, wu = leggauss(nu); xu = (xu + 1) / 2; wu = wu / 2

    def ang(r1, r2):
        d2 = (r1 - r2) ** 2
        val = (d2[..., None] + 4 * (r1 * r2)[..., None] * xu**2) ** (C / 2) * 4 * xu
        return val @ wu

    # region r2 < r1: r1 Laguerre with rate a (weight e^{-a r1}), r2 = r1 v
    r1 = xl / a
    R1, V = np.meshgrid(r1, xv, indexing="ij")
    R2 = R1 * V
    f = R1 ** (A + 2) * R2 ** (B + 2) * np.exp(-b * R2) * ang(R1, R2) * R1  # dr2 = r1 dv
    I1 = np.einsum("i,j,ij->", wl / a, wv, f)
    # region r2 > r1: r1 Laguerre with rate a+b, s Laguerre with rate b
    r1 = xl / (a + b); s = xl / b
    R1, S = np.meshgrid(r1, s, indexing="ij")
    R2 = R1 + S
    f = R1 ** (A + 2) * R2 ** (B + 2) * ang(R1, R2)
    I2 = np.einsum("i,j,ij->", wl / (a + b), wl / b, f)
    return I1 + I2


def d2():
    cases = [(0, 0, -1, Fraction(2), Fraction(2)), (1, 0, 1, Fraction(19, 20), Fraction(1, 2)),
             (-1, 2, 3, Fraction(3, 2), Fraction(1, 5)), (2, -1, -1, Fraction(7, 3), Fraction(1, 12)),
             (-1, -1, 2, Fraction(1), Fraction(5, 4)), (3, 1, 5, Fraction(2), Fraction(19, 20)),
             (0, 4, 0, Fraction(10), Fraction(1, 30)), (6, 6, -1, Fraction(19, 10), Fraction(1, 15)),
             (1, 6, 7, Fraction(19, 10), Fraction(2, 5))]
    for A, B, C, a, b in cases:
        exact = ri.J(A, B, C, a, b)
        ex = int(exact.p) / int(exact.q)
        num = J_num(A, B, C, a, b)
        rel = abs(num - ex) / abs(ex)
        report(f"D2 J{(A, B, C, str(a), str(b))}", rel < 1e-10, f"exact={ex:.15e} quadrature={num:.15e} rel={rel:.1e}")


# ------------------------------------------------------------------ D3
def d3():
    x1, y1, z1, x2, y2, z2 = X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    R1 = sp.sqrt(x1**2 + y1**2 + z1**2)
    R2 = sp.sqrt(x2**2 + y2**2 + z2**2)
    R12 = sp.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
    rng = random.Random(20261214)
    pts = [{v: sp.Rational(rng.randint(-30, 30), rng.randint(5, 17)) for v in X} for _ in range(3)]
    al, be = sp.Rational(19, 20), sp.Rational(1, 12)

    def laurent_value(rule_out, pt):
        r1v, r2v, r12v = (sp.N(e.subs(pt), 50) for e in (R1, R2, R12))
        return sum(sp.N(sp.Rational(cf.numerator, cf.denominator), 50) * r1v**dp * r2v**dq * r12v**dr
                   for cf, (dp, dq, dr) in rule_out)

    count, worst = 0, 0
    for (a, b, c) in [(0, 0, 0), (1, 0, 0), (0, 2, 1), (2, 1, 1), (3, 0, 2), (1, 3, 3), (0, 0, 4), (2, 2, 0)]:
        f = R1**a * R2**b * R12**c * sp.exp(-al * R1 - be * R2)
        lap1 = sum(sp.diff(f, v, 2) for v in (x1, y1, z1))
        lap2 = sum(sp.diff(f, v, 2) for v in (x2, y2, z2))
        for lap, rule in ((lap1, ri.lap1_rule), (lap2, ri.lap2_rule)):
            rule_out = rule(a, b, c, Fraction(19, 20), Fraction(1, 12))
            for pt in pts:
                cart = sp.N((lap / f).subs(pt), 50)
                mine = laurent_value(rule_out, pt)
                err = abs(cart - mine) / max(1, abs(cart))
                worst = max(worst, err)
                count += 1
    report("D3 Laplacian rules vs Cartesian Laplacian", worst < 1e-40, f"({count} comparisons, worst rel. diff {sp.N(worst, 3)})")

    # gradient route: grad_1 f . grad_1 g = f1 g1 + f3 g3 + (f1 g3 + f3 g1) * (r1^2 - r2^2 + r12^2)/(2 r1 r12)
    u, v, w = sp.symbols("u v w", positive=True)
    F = sp.Function("F")(u, v, w)
    G = sp.Function("G")(u, v, w)
    sub = {u: R1, v: R2, w: R12}
    worst = 0
    for pt in pts:
        Fc = R1**2 * R12 * sp.exp(-R1) * R2  # concrete pair of test functions
        Gc = R1 * R12**3 * sp.exp(-2 * R2)
        lhs = sum(sp.diff(Fc, t) * sp.diff(Gc, t) for t in (x1, y1, z1))
        Fh = u**2 * w * sp.exp(-u) * v
        Gh = u * w**3 * sp.exp(-2 * v)
        rhs = (sp.diff(Fh, u) * sp.diff(Gh, u) + sp.diff(Fh, w) * sp.diff(Gh, w)
               + (sp.diff(Fh, u) * sp.diff(Gh, w) + sp.diff(Fh, w) * sp.diff(Gh, u)) * (u**2 - v**2 + w**2) / (2 * u * w))
        err = abs(sp.N(lhs.subs(pt), 50) - sp.N(rhs.subs(sub).subs(pt), 50))
        worst = max(worst, err)
    report("D3 gradient-route cross factor (electron 1)", worst < 1e-40, f"(worst abs diff {sp.N(worst, 3)})")
    # the Laurent polynomial CROSS1 equals 2 * (r1^2 - r2^2 + r12^2)/(2 r1 r12)
    expr = sum(sp.Rational(int(cf.p), int(cf.q)) * u**p * v**qq * w**r for (p, qq, r), cf in ri.CROSS1.items())
    report("D3 CROSS1 == (r1^2 - r2^2 + r12^2)/(r1 r12)", sp.simplify(expr - (u**2 - v**2 + w**2) / (u * w)) == 0)
    expr = sum(sp.Rational(int(cf.p), int(cf.q)) * u**p * v**qq * w**r for (p, qq, r), cf in ri.CROSS2.items())
    report("D3 CROSS2 == (r2^2 - r1^2 + r12^2)/(r2 r12)", sp.simplify(expr - (v**2 - u**2 + w**2) / (v * w)) == 0)


# ------------------------------------------------------------------ D4
def d4():
    # exact dilation check on a small symmetric function
    eta = Fraction(3, 2)
    base = [((0, 0, 0), Fraction(2), Fraction(1, 2), "1"), ((1, 0, 1), Fraction(19, 20), Fraction(1, 5), "-1/3"),
            ((0, 2, 1), Fraction(5), Fraction(5), "2/7")]
    psi, psi_eta = {}, {}
    for (a, b, c), al, be, cf in base:
        cq = ri.q(cf)
        for P, scale in ((psi, Fraction(1)), (psi_eta, eta)):
            k = ri.q(scale ** (a + b + c))
            ri.add_term(P, al * scale, be * scale, (a, b, c), cq * k)
            ri.add_term(P, be * scale, al * scale, (b, a, c), cq * k)
    e0, e1 = ri.expectation_values(psi), ri.expectation_values(psi_eta)
    E = ri.q(eta)
    good = (e1["S"] == e0["S"] / E**6 and e1["T_grad"] == e0["T_grad"] / E**4 and e1["T_lap"] == e0["T_lap"] / E**4
            and e1["V1"] == e0["V1"] / E**5 and e1["W"] == e0["W"] / E**5)
    report("D4 exact dilation laws S~eta^-6, T~eta^-4, V,W~eta^-5", good)
    report("D4 T_lap == T_grad on the test function", e0["T_lap"] == e0["T_grad"])

    # margin identity: with t, v, w the per-norm values of psi, the dilated psi_eta (eta = Z/Z*)
    # has R = eta^2 t - Z eta v + eta w. Then -Z^2/2 - R = (Z/Z*)^2 [m* + w (1 - Z*/Z)],
    # where m* = -Z*^2/2 - (t - Z* v + w).
    t, v, w, Z, Zs = sp.symbols("t v w Z Zs", positive=True)
    eta = Z / Zs
    R = eta**2 * t - Z * eta * v + eta * w
    mstar = -Zs**2 / 2 - (t - Zs * v + w)
    ident = sp.simplify(-Z**2 / 2 - R - (Z / Zs) ** 2 * (mstar + w * (1 - Zs / Z)))
    report("D4 margin identity for Z >= Z*", ident == 0)


# ------------------------------------------------------------------ D5
def d5():
    # Teschl (GSM 99, 2009) writes H = -sum Delta_j - sum gamma_ne/|x_j| + gamma_ee/|x_1 - x_2| (eq. 11.6-11.7)
    # and, for N = 2, sigma_ess = [-gamma_ne^2/4, oo) (eq. 11.19). Our H(Z) in hartree units is
    # -(1/2) sum Delta_j - Z sum 1/r_j + 1/r12 = (1/2) * Teschl's H with gamma_ne = 2Z, gamma_ee = 2.
    Z, r = sp.symbols("Z r", positive=True)
    g_ne = 2 * Z
    threshold = sp.Rational(1, 2) * (-g_ne**2 / 4)
    report("D5 Teschl eq. 11.19 in hartree units: threshold = -Z^2/2", sp.simplify(threshold + Z**2 / 2) == 0)
    # and lambda_1 = min sigma(-Delta - gamma/|x|) = -gamma^2/4: e^(-gamma r/2) is an eigenfunction
    # (radial Laplacian of an s-wave: u'' + 2u'/r); the ground state of the hydrogen-like ion.
    g = sp.symbols("gamma", positive=True)
    u = sp.exp(-g * r / 2)
    lhs = -(sp.diff(u, r, 2) + 2 * sp.diff(u, r) / r) - g / r * u
    report("D5 -Delta - gamma/r on e^(-gamma r/2) gives -gamma^2/4", sp.simplify(lhs / u + g**2 / 4) == 0)


if __name__ == "__main__":
    flint.ctx.dps = 50
    d1()
    d3()
    d4()
    d5()
    d2()
    print(f"ALL PASS: {ok_all}")
    sys.exit(0 if ok_all else 1)
