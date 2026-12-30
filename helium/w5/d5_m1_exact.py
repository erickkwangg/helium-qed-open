#!/usr/bin/env python3
"""W5 stage D5, part 1b: the constant of H_M1 (the triple seagull of E_SE's middle-energy part) exactly.

Task W5 (helium/TASKS.md); NOTES section 25h records this part. Part 1 (d5_middle_energy.py, eea4092) reduced H_M1 to
    H_M1 = (4/(3 pi^2)) alpha^3 q J,   J = int d^3k [(1 + c^2) ln(k2/k1)/(k1^2 - k2^2) + 1/k^2]   (q = 1),
k1 = |q/2 - k|, k2 = |q/2 + k|, c = khat_1.khat_2 of the photon momenta k_1 = q/2 - k, k_2 = q/2 + k (so
k_1.k_2 = (1 - k1^2 - k2^2)/2), with J computed by quadrature only (two routes, 30 digits) and its value identified by
PSLQ. Here J is computed exactly. Pushed before its comparison with the printed value.

    python helium/w5/d5_m1_exact.py      # writes d5_m1_exact.json and d5_m1_exact_output.txt (seconds)

Route (each step checked in code):
  1. ln(k2/k1)/(k1^2 - k2^2) = -(1/2) int_0^inf dt /((t + k1^2)(t + k2^2)) and 1/k^2 = int_0^inf dt/(k^2 + t)^2
     (SymPy, symbolic a, b). So J = int_0^inf dt Phi(t), Phi(t) = int d^3k G(t, k),
       G = -(1/2)(1 + c^2)/((t + k1^2)(t + k2^2)) + 1/(k^2 + t)^2.
     At fixed t this k integral converges absolutely. The exchange of the t and k integrals is justified after the
     angular average (the angle-averaged G is absolutely integrable over t and |k|); it is also checked numerically:
     the exact J below equals part 1's two quadratures, which integrate in the original order, to 1e-25.
  2. c^2 (t + k1^2)^-1 (t + k2^2)^-1 = (1 - K1 - K2)^2/(4 K1 K2 (K1 + t)(K2 + t)), K_i = k_i^2, split by partial
     fractions into products f(K1) g(K2) with f, g in {1, 1/K, 1/(K + t)}. Each product is a 3D one-loop integral:
     the bubble int d^3k/((k1^2 + m1^2)(k2^2 + m2^2)) = 2 pi^2 atan(1/(m1 + m2)) (q = 1; checked by numerical
     Feynman-parameter integration for (0, 0), (0, m), (m, m)), the tadpole int d^3k/(k^2 + m^2) = -2 pi^2 m
     (dimensional regularization, from pi^(d/2) Gamma(1 - d/2) m^(d-2) at d = 3), int d^3k = 0, and
     int d^3k/(k^2 + t)^2 = pi^2/sqrt(t). The pieces' linear divergences are set to their dimensional-regularization
     values; their sum converges, and Phi(t) is checked against a direct numerical integral of G at t = 1 and 1/10.
  3. With t = s^2: J = int_0^inf ds 2s Phi(s^2). Its 1/s terms, 2(atan(1/s) - atan(1/(2s)))/s, give
     pi^2 * (pi/2) ln 2 * 2 by Frullani's theorem (f(s) = atan(1/s): f(0) = pi/2, f(inf) = 0; checked numerically);
     the rest has an elementary antiderivative (SymPy; checked by differentiation), with finite limits at 0 and inf.
"""

import json
import pathlib
import time

import mpmath
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent


def t_representation():
    """Step 1: the two t-integrals, symbolic, by an antiderivative checked by differentiation and its limits."""
    t, a, b, k = sp.symbols("t a b k", positive=True)
    F = sp.log((t + a) / (t + b)) / (b - a)
    ok_d = sp.simplify(sp.diff(F, t) - 1 / ((t + a) * (t + b))) == 0
    i1 = sp.limit(F, t, sp.oo) - F.subs(t, 0)
    ok1 = sp.simplify(sp.expand_log(i1 - sp.log(a / b) / (a - b), force=True)) == 0
    # k1 = sqrt(a), k2 = sqrt(b): ln(k2/k1)/(k1^2 - k2^2) = -(1/2) i1
    ok1b = sp.simplify(sp.expand_log(sp.log(sp.sqrt(b) / sp.sqrt(a)) / (a - b) + i1 / 2, force=True)) == 0
    i2 = sp.integrate(1 / (k**2 + t) ** 2, (t, 0, sp.oo))
    return ok_d and ok1 and ok1b and sp.simplify(i2 - 1 / k**2) == 0


def bubble(m1, m2):
    """int d^3k 1/((k1^2 + m1^2)(k2^2 + m2^2)) with k1 + k2 = q, |q| = 1."""
    return sp.pi**3 if m1 + m2 == 0 else 2 * sp.pi**2 * sp.atan(1 / (m1 + m2))


def tadpole(m):
    """int d^3k 1/(k^2 + m^2) in dimensional regularization at d = 3."""
    d = sp.Symbol("d")
    return sp.limit(sp.pi ** (d / 2) * sp.gamma(1 - d / 2) * m ** (d - 2), d, 3) if m != 0 else sp.Integer(0)


def check_bubble_numeric():
    """Feynman parameters: int d^3k/((l^2 + m1^2)((q-l)^2 + m2^2)) = pi^2 int_0^1 dx/sqrt(x m1^2 + (1-x) m2^2 + x(1-x))."""
    ok = True
    with mpmath.workdps(30):
        for m1, m2 in ((0, 0), (0, mpmath.mpf(7) / 10), (mpmath.mpf(3) / 10, mpmath.mpf(3) / 10)):
            # x = sin^2(th) removes the endpoint powers (1-x)^(-1/2), x^(-1/2) when a mass vanishes
            g = lambda th: (2 * mpmath.sin(th) * mpmath.cos(th)  # noqa: E731
                            / mpmath.sqrt(mpmath.sin(th)**2 * m1**2 + mpmath.cos(th)**2 * m2**2
                                          + mpmath.sin(th)**2 * mpmath.cos(th)**2))
            num = mpmath.pi**2 * mpmath.quad(g, [0, mpmath.pi / 4, mpmath.pi / 2])
            ex = bubble(sp.nsimplify(m1), sp.nsimplify(m2))
            ok = ok and abs(num - mpmath.mpf(sp.N(ex, 30))) < mpmath.mpf(10) ** (-20)
    return ok


def Phi_closed():
    """Step 2: Phi(t) in closed form."""
    t = sp.Symbol("t", positive=True)
    K1, K2, Kx = sp.symbols("K1 K2 Kx", positive=True)
    num = sp.expand((1 - K1 - K2) ** 2)

    def split(n):
        expr = sp.apart(Kx**n / (Kx * (Kx + t)), Kx)
        out = []
        for term in sp.Add.make_args(sp.expand(expr)):
            if not term.has(Kx):
                out.append((term, "const"))
            elif not sp.simplify(term * Kx).has(Kx):
                out.append((sp.simplify(term * Kx), "1/K"))
            else:
                c = sp.simplify(term * (Kx + t))
                assert not c.has(Kx), term
                out.append((c, "1/(K+t)"))
        return out

    m = sp.sqrt(t)
    P2 = 0
    for term in sp.Add.make_args(num):
        c = term.subs({K1: 1, K2: 1})
        for c1, f in split(sp.degree(term, K1)):
            for c2, g in split(sp.degree(term, K2)):
                if f == "const" and g == "const":
                    val = 0
                elif f == "const" or g == "const":
                    other = g if f == "const" else f
                    val = tadpole(0) if other == "1/K" else tadpole(m)
                else:
                    val = bubble(0 if f == "1/K" else m, 0 if g == "1/K" else m)
                P2 += c * c1 * c2 * val / 4
    P1 = bubble(m, m)
    P3 = sp.pi**2 / m
    return t, sp.simplify(-(P1 + P2) / 2 + P3)


def G_direct(t, dps=20):
    """Phi(t) by direct numerical integration of G (spherical coordinates about the midpoint, even in cos)."""
    with mpmath.workdps(dps):
        t = mpmath.mpf(t)

        def G(k, c):
            a2 = k * k + mpmath.mpf(1) / 4 - k * c
            b2 = k * k + mpmath.mpf(1) / 4 + k * c
            cc2 = (mpmath.mpf(1) / 4 - k * k) ** 2 / (a2 * b2)
            return -(1 + cc2) / (2 * (t + a2) * (t + b2)) + 1 / (k * k + t) ** 2
        inner = lambda k: 2 * mpmath.pi * k * k * 2 * mpmath.quad(lambda c: G(k, c), [0, 1])  # noqa: E731
        return mpmath.quad(inner, [0, mpmath.mpf(1) / 2, 1, 10, mpmath.inf])


def frullani_check():
    """int_0^inf (atan(1/s) - atan(1/(2s)))/s ds = (pi/2) ln 2, numerically (series-free: the integrand is smooth)."""
    with mpmath.workdps(30):
        f = lambda s: (mpmath.atan(1 / s) - mpmath.atan(1 / (2 * s))) / s  # noqa: E731
        num = mpmath.quad(f, [0, 1, 10, mpmath.inf])
        return abs(num - mpmath.pi / 2 * mpmath.log(2)) < mpmath.mpf(10) ** (-20)


def J_exact(Phi, t):
    s = sp.Symbol("s", positive=True)
    integrand = sp.expand(sp.simplify(Phi.subs(t, s**2) * 2 * s))
    A, B = sp.atan(1 / (2 * s)), sp.atan(1 / s)
    frul = 2 * sp.pi**2 * (B - A) / s                       # the 1/s terms
    rest = sp.simplify(integrand - frul)
    F = sp.integrate(rest, s)
    diff_ok = sp.simplify(sp.diff(F, s) - rest) == 0
    lo, hi = sp.limit(F, s, 0, "+"), sp.limit(F, s, sp.oo)
    J = sp.simplify(hi - lo + 2 * sp.pi**2 * (sp.pi / 2) * sp.log(2))
    return J, str(integrand), str(rest), diff_ok


def main():
    t0 = time.time()
    lines = []

    def out(x=""):
        print(x)
        lines.append(x)

    checks = {}
    out("W5 stage D5 part 1b: H_M1's constant exactly (d5_m1_exact.py)")
    checks["1_t_representation"] = t_representation()
    checks["2_tadpole_dimreg_is_-2pi^2m"] = sp.simplify(tadpole(sp.Symbol("m", positive=True))
                                                        + 2 * sp.pi**2 * sp.Symbol("m", positive=True)) == 0
    checks["2_bubble_numeric"] = check_bubble_numeric()
    t, Phi = Phi_closed()
    out(f"  Phi(t) = {Phi}")
    for tv in (1, sp.Rational(1, 10)):
        with mpmath.workdps(20):
            ex = mpmath.mpf(sp.N(Phi.subs(t, tv), 25))
            dr = G_direct(tv)
            checks[f"2_Phi_direct_t={tv}"] = abs(ex - dr) < mpmath.mpf(10) ** (-15)
            out(f"  Phi({tv}): closed {mpmath.nstr(ex, 18)}, direct {mpmath.nstr(dr, 18)}")
    checks["3_frullani_numeric"] = frullani_check()
    J, integrand, rest, diff_ok = J_exact(Phi, t)
    checks["3_antiderivative_by_differentiation"] = diff_ok
    out(f"  2s Phi(s^2) = {integrand}")
    out(f"  J = {J} = {sp.N(J, 30)}")
    stored = json.loads((HERE / "d5_middle_energy.json").read_text())["H_M1"]
    with mpmath.workdps(35):
        dJ1 = abs(mpmath.mpf(sp.N(J, 35)) - mpmath.mpf(stored["J_spheroidal"]))
        dJ2 = abs(mpmath.mpf(sp.N(J, 35)) - mpmath.mpf(stored["J_spherical"]))
    checks["4_equals_part1_quadratures_1e-25"] = dJ1 < mpmath.mpf(10) ** (-25) and dJ2 < mpmath.mpf(10) ** (-25)
    h1 = sp.simplify(sp.expand_log(4 * J / (3 * sp.pi**3), force=True))
    out(f"  |J - part 1's quadratures| = {mpmath.nstr(dJ1, 3)}, {mpmath.nstr(dJ2, 3)}")
    out(f"  h1 = 4 J/(3 pi^3) = {h1}, so H_M1 = pi alpha^3 ({h1}) q (exact)")
    ident = sp.sympify(stored["h1_identified_exact"])
    checks["4_equals_part1_PSLQ_identification"] = sp.simplify(h1 - ident) == 0
    for k, v in checks.items():
        out(f"  {k}: {v}")
    allok = all(checks.values())
    out(f"all checks pass: {allok}   ({time.time() - t0:.0f} s)")
    res = {"stage": "D5 part 1b", "J_exact": str(J), "J_numeric": str(sp.N(J, 30)), "h1_exact": str(h1),
           "Phi_t": str(Phi), "checks": checks, "all_checks_pass": allok}
    (HERE / "d5_m1_exact.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    (HERE / "d5_m1_exact_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
