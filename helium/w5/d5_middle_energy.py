#!/usr/bin/env python3
"""W5 stage D5, part 1: the middle-energy part E_M = E_M1 + E_M2 of E_SE, as momentum-space operators H_M1 and H_M2.

Task W5 (helium/TASKS.md), plan in helium/w5/NOTES.md (section 3, stage D5; section 25 records this part). Pushed
before any comparison with a printed result. Inputs: the two definitions of PYP21r (arXiv:2012.00503v2,
hela7rad_corrected2.tex), the triple-seagull matrix element E_M1 (lines 1092-1104) and the single-seagull matrix element
with retardation E_M2 (lines 1145-1159, with j^l(k) = p^l + (i/2) sigma^{kl} k^k, line 1163); the one-loop integrals
G(a, b) of stage D4 part 1b (d4_l2c.py). Nothing printed after those definitions is used.

    python helium/w5/d5_middle_energy.py      # writes d5_middle_energy.json and d5_middle_energy_output.txt (~1 min)

m = 1, e^2 = 4 pi alpha, d = 3 - 2 eps; one loop factor (4 pi)^eps Gamma(1 + eps) per loop integration is pulled out
(PYP21r line 341). An electron-electron operator is its momentum-space kernel H(q), with <H> = int d^dq/(2pi)^d H(q)
<e^{i q.r}>, r = r_1 - r_2; "q" stands for |q|. Photon momenta: k_1, k_2, k_3; k_i = |k_i|.

Part A, E_M1 (three seagulls; k_3 radiative). X = H_0 - E_0 is dropped in the resolvents (the nonretardation limit);
then each resolvent is -1/(sum of photon energies) and the exponentials commute. Checked in code:
  A1. the phases of the time orderings add up to (k_1 + k_2).(r_1 - r_2): in the first two as printed; in the third
      as printed the radiative photon's phases do not cancel (-2 k_3.r_2 is left), and they do with its first factor
      read as e^{-i(k_1 - k_3).r_2} (k_3 created in one vertex and absorbed in the other, as in the first two);
  A2. the three products of resolvents, -1/(k_1+k_2) etc., give the bracket
        b(k_1, k_2, k_3) = 1/((k_1+k_2)(k_2+k_3)) + 1/((k_1+k_3)(k_1+k_2)) + 1/((k_1+k_3)(k_2+k_3));
  A3. the angular average of delta_perp^{ij}(k_3) is ((d-1)/d) delta^{ij} (explicit in d = 3 and 4, stage D4 part 1),
      so delta_perp^{ik}(k_1) delta_perp^{jk}(k_2) delta_perp^{ij}(k_3) -> ((d-1)/d) delta_perp^{ik}(k_1) delta_perp^{ik}(k_2),
      and delta_perp^{ik}(a) delta_perp^{ik}(b) = d - 2 + (a.b)^2/(a^2 b^2) (explicit vectors in d = 3, 4, 5);
  A4. with q = k_1 + k_2, k_1 = q/2 - k, k_2 = q/2 + k (Jacobian 1) and the three 1/(2k_i):
        H_M1(q) = 2 (4 pi alpha)^3 ((d-1)/(8d)) int d^dk/(2pi)^d int d^dk_3/(2pi)^d
                  [d - 2 + c^2]/(k_1 k_2 k_3) b(k_1, k_2, k_3),   c = khat_1.khat_2,
      the 2 from (1<->2) (the kernel depends on |q| only).
  A5. The k_3 integral, exactly in d: partial fractions (symbolic) and
        int d^dk/(2pi)^d 1/(k (a + k)) = C_d a^(d-2),  C_d = Omega_d Gamma(d-1) Gamma(2-d)/(2pi)^d
      (checked by numerical integration at d = 3/2, where it converges), give
        K_3 = C_d B_d,  B_d = (k_1^(d-2) + k_2^(d-2))/(k_1 + k_2) + (k_1^(d-2) - k_2^(d-2))/(k_2 - k_1),
      also checked whole by numerical integration at d = 3/2. At d = 3, B_d = 0 and C_d has a simple pole; the limit is
        K_3 -> Btil/(2 pi^2),  Btil = (k_1 ln k_1 + k_2 ln k_2)/(k_1 + k_2) - (k_1 ln k_1 - k_2 ln k_2)/(k_1 - k_2)
      (series in code). Btil is homogeneous of degree 0.
  A6. The k integral. At large k the integrand tends to (d-1) C_d (3-d) k^(d-5), a scaleless term (zero in dimensional
      regularization). Subtracting it leaves an integral that converges at d = 3 (large k: k^-4; the 1/k^3 term is odd
      in k), so eps -> 0 can be taken under the integral:
        H_M1 = (4/(3 pi^2)) alpha^3 q  J,   J = int d^3k [(1 + c^2) Btil/(2 k_1 k_2) + 1/k^2]  at q = 1.
      J is computed numerically (mpmath, 30 digits, the integrands at 45) by two routes: spheroidal coordinates
      xi = k_1 + k_2, eta = k_1 - k_2 (Jacobian derived here in SymPy; the subtracted term's eta integral in closed form)
      and spherical coordinates about the midpoint. H_M1 is finite, so the loop factors
      do not matter. Its constant is then an estimate (quadrature), identified by PSLQ in the basis
      {1, ln 2, pi^2, ln^2 2, zeta(3)}; the identification is labelled as such.

Part B, E_M2 (one seagull, one transverse photon exchanged, one radiative photon). The six time orderings of the
definition are written as words in the operators A = j_1^n(k_1) e^{i k_1.r_1}, B = j_2^m(k_2) e^{i k_2.r_2},
S = e^{-i(k_1+k_2).r_2} and the resolvents; in three of them k_1 is radiative, and those are relabelled (k_1, n) <->
(k_2, m). Checked in code:
  B1. the retardation expansion R(K) = 1/(E_0 - H_0 - K) = -1/K + X/K^2 + O(X^2) of each word, through first order in X;
      the two orderings with the seagull in the middle have no denominator that mixes k_1 and k_2 and vanish (scaleless
      k_2 integral; e^{i k_2.r_2} and e^{-i k_2.r_2} appear once each, so after the shift p_2 -> p_2 -/+ k_2 every
      numerator is polynomial in k_2);
  B2. partial fractions in k_2 (sympy.apart) and dropping the terms with only powers of 1/k_2 (scaleless); the
      words are reduced with [A, B] = [A, S] = 0, <X ...> = <... X> = 0 and the reversal of a word (Hermitian
      conjugation, with k -> -k under the integral; A^+ = A(-k) under delta_perp), i.e. real parts: the zeroth order
      cancels, and the first order equals -2 Re<[[A, X], B] S>/(k_1^2 (k_1 + k_2));
  B3. pointwise on test functions (d = 3, a generic potential V(r_1, r_2), spin terms as constants):
        [[A, H_0 - E_0], B] S = (d_1^n d_2^m V) e^{i k_1.r}   (spin terms drop out);
  B4. the angular average over the radiative k_2 and the prefactors (e^4/(4 k_1 k_2)): E_M2 =
      -(e^4/2) ((d-1)/d) int int 1/(k_1^3 k_2 (k_1 + k_2)) delta_perp^{mn}(k_1) <e^{i k_1.r} d_1^m d_2^n V> + (1<->2);
  B5. only the electron-electron part of V survives d_1 d_2 (symbolic); its transform with the shift by e^{i k_1.r}:
      delta_perp^{mn}(k_1)(q - k_1)^m (q - k_1)^n = delta_perp^{mn}(k_1) q^m q^n (explicit components), so
        H_M2(q) = -2 (4 pi alpha)^3 ((d-1)/(2d)) int d^dk_1/(2pi)^d int d^dk_2/(2pi)^d
                  [q^2 - (q.k_1)^2/k_1^2]/(k_1^3 |q - k_1|^2 k_2 (k_1 + k_2)),
      the first 2 from (1<->2);
  B6. the k_2 integral is A5's C_d k_1^(d-2); the k_1 integral is reduced to G(a, b) with q.k = (q^2 + k^2 - l^2)/2,
      exactly in d (terms with l^0 or l^2 are scaleless); G at non-integer a is checked against a direct numerical
      integral in d = 3;
  B7. the result, exact in d, is expanded at d = 3 - 2 eps after pulling out [(4 pi)^eps Gamma(1 + eps)]^2:
        H_M2 = pi alpha^3 q^(1 - 4 eps) (h_{-1}/eps + h_0 + O(eps)).
Part C: H_M = H_M1 + H_M2 through eps^0, with q^(-4 eps) = 1 - 4 eps ln q.

Not derived here: that E_M1 and E_M2 are the whole middle-energy region (the paper says it checked this with a
scattering amplitude); the definitions themselves (their vertices and time orderings) are inputs.
"""

import itertools
import json
import pathlib
import random
import time

import mpmath
import sympy as sp

import d4_l2c as d4b
import d4_low_energy as d4

HERE = pathlib.Path(__file__).resolve().parent
EPS, D = d4.EPS, d4.D
R = sp.Rational


# ---------------------------------------------------------------------------------------------------------------
# Part A: E_M1
# ---------------------------------------------------------------------------------------------------------------

def check_phases():
    """A1: the phases of the three printed time orderings (lines 1098-1100), as linear forms in k_i.r_j. In the third,
    as printed, e^{-i(k_1+k_3).r_2} R e^{i(k_1+k_2).r_1} R e^{-i(k_2+k_3).r_2}, the radiative photon's phases do not
    cancel (-2 k_3.r_2 is left); the reading e^{-i(k_1-k_3).r_2} for its first factor (k_3 created in one vertex and
    absorbed in the other, as in the first two orderings) gives (k_1 + k_2).r. Returns the three printed checks and
    the check of that reading."""
    k1, k2, k3, r1, r2 = sp.symbols("k1 k2 k3 r1 r2")   # stand-ins for the vectors: k_i.r_j -> k_i*r_j
    target = (k1 + k2) * (r1 - r2)
    printed = [(k1 + k2) * r1 + (k3 - k1) * r2 - (k2 + k3) * r2,
               -(k1 + k3) * r2 - (k2 - k3) * r2 + (k1 + k2) * r1,
               -(k1 + k3) * r2 + (k1 + k2) * r1 - (k2 + k3) * r2]
    reading_third = -(k1 - k3) * r2 + (k1 + k2) * r1 - (k2 + k3) * r2
    ok = [sp.expand(t - target) == 0 for t in printed]
    return {"printed": ok, "printed_third_leftover": str(sp.expand(printed[2] - target)),
            "third_with_reading": sp.expand(reading_third - target) == 0}


def bracket_from_resolvents():
    """A2: the three orderings' resolvent products with X = 0."""
    k1, k2, k3 = sp.symbols("k1 k2 k3", positive=True)
    res = lambda K: -1 / K  # noqa: E731
    prods = res(k1 + k2) * res(k2 + k3) + res(k1 + k3) * res(k1 + k2) + res(k1 + k3) * res(k2 + k3)
    b = 1 / ((k1 + k2) * (k2 + k3)) + 1 / ((k1 + k3) * (k1 + k2)) + 1 / ((k1 + k3) * (k2 + k3))
    return sp.simplify(prods - b) == 0


def check_perp_contraction():
    """A3: delta_perp^{ik}(a) delta_perp^{ik}(b) = d - 2 + (a.b)^2/(a^2 b^2) with explicit rational vectors."""
    rng = random.Random(5)
    ok = True
    for d in (3, 4, 5):
        for _ in range(3):
            a = sp.Matrix([R(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(d)])
            b = sp.Matrix([R(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(d)])
            Pa = sp.eye(d) - a * a.T / (a.T * a)[0]
            Pb = sp.eye(d) - b * b.T / (b.T * b)[0]
            lhs = sum(Pa[i, k] * Pb[i, k] for i in range(d) for k in range(d))
            rhs = d - 2 + (a.T * b)[0] ** 2 / ((a.T * a)[0] * (b.T * b)[0])
            ok = ok and sp.simplify(lhs - rhs) == 0
    return ok


def quad_0_inf(f, inner=()):
    """int_0^inf f by int_0^1 f(k) dk + int_0^1 f(1/u)/u^2 du, u = t^5 (the plain [1, inf] rule does not cope with
    slow algebraic decay). inner: extra break points in (0, 1)."""
    pts = [0] + list(inner) + [1]
    # the tail with u = t^5, which removes an endpoint power u^(-4/5) or milder at u = 0
    return mpmath.quad(f, pts) + mpmath.quad(lambda t: 5 * t**4 * f(1 / t**5) / t**10, [0, 1])


def Omega(d):
    return 2 * sp.pi ** (d / 2) / sp.gamma(d / 2)


def C_d(d=D):
    """int d^dk/(2pi)^d 1/(k (a + k)) = C_d a^(d-2)."""
    return Omega(d) * sp.gamma(d - 1) * sp.gamma(2 - d) / (2 * sp.pi) ** d


def check_radial_formula():
    """A5: C_d a^(d-2) against numerical integration at d = 3/2, a = 7/10."""
    d, a = mpmath.mpf(3) / 2, mpmath.mpf(7) / 10
    with mpmath.workdps(30):
        num = (2 * mpmath.pi ** (d / 2) / mpmath.gamma(d / 2)) / (2 * mpmath.pi) ** d * quad_0_inf(
            lambda k: k ** (d - 1) / (k * (a + k)))
    exact = sp.N((C_d(sp.Rational(3, 2)) * sp.Rational(7, 10) ** (sp.Rational(3, 2) - 2)), 30)
    return abs(sp.Float(mpmath.nstr(num, 30), 30) - exact) < 1e-15


def partial_fractions_ok():
    k1, k2, k3 = sp.symbols("k1 k2 k3", positive=True)
    b = 1 / ((k1 + k2) * (k2 + k3)) + 1 / ((k1 + k3) * (k1 + k2)) + 1 / ((k1 + k3) * (k2 + k3))
    pf = 1 / ((k1 + k2) * (k2 + k3)) + 1 / ((k1 + k3) * (k1 + k2)) + (1 / (k1 + k3) - 1 / (k2 + k3)) / (k2 - k1)
    return sp.simplify(b - pf) == 0


def K3_closed(k1, k2, d=D):
    return C_d(d) * ((k1 ** (d - 2) + k2 ** (d - 2)) / (k1 + k2) + (k1 ** (d - 2) - k2 ** (d - 2)) / (k2 - k1))


def check_K3_numeric():
    """A5: the whole k_3 integral of the bracket at d = 3/2 (it converges there), k_1 = 3/10, k_2 = 11/10."""
    d, a, b = mpmath.mpf(3) / 2, mpmath.mpf(3) / 10, mpmath.mpf(11) / 10
    with mpmath.workdps(30):
        br = lambda k: 1 / ((a + b) * (b + k)) + 1 / ((a + k) * (a + b)) + 1 / ((a + k) * (b + k))  # noqa: E731
        num = (2 * mpmath.pi ** (d / 2) / mpmath.gamma(d / 2)) / (2 * mpmath.pi) ** d * quad_0_inf(
            lambda k: k ** (d - 1) / k * br(k))
    exact = sp.N(K3_closed(sp.Rational(3, 10), sp.Rational(11, 10), sp.Rational(3, 2)), 30)
    return abs(sp.Float(mpmath.nstr(num, 30), 30) - exact) < 1e-15


def K3_limit_check():
    """A5: K_3 at d = 3 - 2 eps -> Btil/(2 pi^2) as eps -> 0, for symbolic k_1, k_2 > 0."""
    k1, k2 = sp.symbols("k1 k2", positive=True)
    resid = sp.limit(EPS * C_d(3 - 2 * EPS), EPS, 0)          # C_d = resid/eps + O(1)
    Bd = K3_closed(k1, k2, 3 - 2 * EPS) / C_d(3 - 2 * EPS)
    zero_at_3 = sp.simplify(Bd.subs(EPS, 0)) == 0
    lim = resid * sp.diff(Bd, EPS).subs(EPS, 0)
    Bt = (k1 * sp.log(k1) + k2 * sp.log(k2)) / (k1 + k2) - (k1 * sp.log(k1) - k2 * sp.log(k2)) / (k1 - k2)
    return zero_at_3 and sp.simplify(sp.expand_log(lim - Bt / (2 * sp.pi**2), force=True)) == 0, str(sp.simplify(lim))


def asymptotic_coefficient():
    """A6: large-k limit of (d - 2 + c^2)/(k1 k2) K_3 is (d-1) C_d (3-d) k^(d-5); at d -> 3 it is -1/(pi^2 k^2)."""
    k = sp.Symbol("k", positive=True)
    # B_d at k1 = k2 = k (the limit of the second term is the derivative of k^(d-2)):
    Bd = (2 * k ** (D - 2)) / (2 * k) - sp.diff(k ** (D - 2), k)   # (f(k+t) - f(k-t))/(-2t) -> -f'(k)
    lead = sp.simplify((D - 1) * C_d() * Bd / k**2)
    ok_form = sp.simplify(lead - (D - 1) * C_d() * (3 - D) * k ** (D - 5)) == 0
    at3 = sp.limit(lead.subs(D, 3 - 2 * EPS), EPS, 0)
    return ok_form, sp.simplify(at3)


def spheroidal_jacobian():
    """A6: d^3k = (pi/4)(xi^2 - eta^2) dxi deta at q = 1, from rho^2 = (xi^2-1)(1-eta^2)/4, z = xi eta/2."""
    xi, eta = sp.symbols("xi eta", positive=True)
    rho = sp.sqrt((xi**2 - 1) * (1 - eta**2)) / 2
    z = xi * eta / 2
    J = sp.Matrix([[sp.diff(rho, xi), sp.diff(rho, eta)], [sp.diff(z, xi), sp.diff(z, eta)]]).det()
    jac = sp.simplify(2 * sp.pi * rho * J)            # J > 0 for xi > 1 > eta > 0 (checked at a point below)
    positive = J.subs({xi: R(7, 3), eta: R(1, 5)}) > 0
    # distances from the foci at z = -/+ 1/2:
    r1 = sp.sqrt(rho**2 + (z + sp.Rational(1, 2)) ** 2)
    r2 = sp.sqrt(rho**2 + (z - sp.Rational(1, 2)) ** 2)
    foci_ok = (sp.simplify(r1.subs({xi: R(7, 3), eta: R(1, 5)}) - (R(7, 3) + R(1, 5)) / 2) == 0
               and sp.simplify(r2.subs({xi: R(7, 3), eta: R(1, 5)}) - (R(7, 3) - R(1, 5)) / 2) == 0)
    return sp.simplify(jac - sp.pi / 4 * (xi**2 - eta**2)) == 0 and foci_ok and bool(positive)


def _Btil(a, b):
    """Btil(k1, k2) in mpmath, with the k1 -> k2 limit of the second term by its series."""
    h = (a - b) / 2
    m = (a + b) / 2
    first = (a * mpmath.log(a) + b * mpmath.log(b)) / (a + b)
    if abs(h) < mpmath.mpf(10) ** (-8) * m:
        second = mpmath.log(m) + 1 - h**2 / (6 * m**2)
    else:
        second = (a * mpmath.log(a) - b * mpmath.log(b)) / (a - b)
    return first - second


def J_spheroidal(dps=30, extra=15):
    """J at q = 1 in spheroidal coordinates; the integrand is even in eta. The subtracted term's eta integral is done
    in closed form, int_0^1 4(xi^2 - eta^2)/(xi^2 + eta^2 - 1) deta = 4[-1 + (2xi^2 - 1) atan(1/s)/s], s^2 = xi^2 - 1
    (checked in spheroidal_subtraction_check); xi in [1, 2] as xi = 1 + t^2 (s = t sqrt(2 + t^2)), xi in [2, inf) as
    xi = 2/u with Gauss-Legendre in u; the integrand at dps + extra digits (the large-xi cancellation)."""
    with mpmath.workdps(dps):
        def inner(xi, s):
            with mpmath.workdps(dps + extra):
                def f(eta):
                    a, b = (xi + eta) / 2, (xi - eta) / 2
                    c = (2 - xi**2 - eta**2) / (xi**2 - eta**2)
                    return 2 * (1 + c**2) * _Btil(a, b)
                sub = 4 * (-1 + (2 * xi**2 - 1) * mpmath.atan(1 / s) / s)
                return mpmath.pi / 2 * (mpmath.quad(f, [0, 1]) + sub)

        def gA(t):
            with mpmath.workdps(dps + extra):
                t = mpmath.mpf(t)
                return 2 * t * inner(1 + t**2, t * mpmath.sqrt(2 + t**2))

        def gB(u):
            with mpmath.workdps(dps + extra):
                xi = 2 / mpmath.mpf(u)
                return 2 / u**2 * inner(xi, mpmath.sqrt(xi**2 - 1))
        return mpmath.quad(gA, [0, 1]) + mpmath.quad(gB, [0, 1], method="gauss-legendre")


def spheroidal_subtraction_check():
    """The closed form used in J_spheroidal, by sympy at xi = 5/3 against numerical integration."""
    xi, eta = sp.Rational(5, 3), sp.Symbol("eta", positive=True)
    s = sp.sqrt(xi**2 - 1)
    closed = 4 * (-1 + (2 * xi**2 - 1) * sp.atan(1 / s) / s)
    num = sp.Integral(4 * (xi**2 - eta**2) / (xi**2 + eta**2 - 1), (eta, 0, 1)).evalf(30)
    return abs(sp.N(closed, 30) - num) < 1e-25


def J_spherical(dps=30, extra=15):
    """J at q = 1 in spherical coordinates about the midpoint: k1 = |k - q/2|, k2 = |k + q/2|; even in t = cos;
    k in [1, inf) as k = 1/u with Gauss-Legendre in u."""
    with mpmath.workdps(dps):
        def inner(k):
            with mpmath.workdps(dps + extra):
                k = mpmath.mpf(k)

                def f(t):
                    a = mpmath.sqrt(k**2 + mpmath.mpf(1) / 4 - k * t)
                    b = mpmath.sqrt(k**2 + mpmath.mpf(1) / 4 + k * t)
                    c = (mpmath.mpf(1) / 4 - k**2) / (a * b)
                    return 2 * mpmath.pi * (k**2 * (1 + c**2) * _Btil(a, b) / (2 * a * b) + 1)
                return 2 * mpmath.quad(f, [0, 1])
        return (mpmath.quad(inner, [0, mpmath.mpf(1) / 2, 1])
                + mpmath.quad(lambda u: inner(1 / mpmath.mpf(u)) / u**2, [0, 1], method="gauss-legendre"))


# ---------------------------------------------------------------------------------------------------------------
# Part B: E_M2
# ---------------------------------------------------------------------------------------------------------------

K1s, K2s = sp.symbols("k1 k2", positive=True)


def _expand_word(word):
    """A word is a list of operator letters and resolvent tokens ('R', K). Returns {(letters...): coeff} through
    first order in X, with R(K) = -1/K + X/K^2."""
    out = {}
    slots = [i for i, w in enumerate(word) if isinstance(w, tuple)]
    for choice in itertools.product((0, 1), repeat=len(slots)):
        if sum(choice) > 1:
            continue
        coeff = sp.Integer(1)
        letters = []
        for i, w in enumerate(word):
            if isinstance(w, tuple):
                K = w[1]
                o = choice[slots.index(i)]
                if o == 0:
                    coeff *= -1 / K
                else:
                    coeff *= 1 / K**2
                    letters.append("X")
            else:
                letters.append(w)
        key = tuple(letters)
        out[key] = out.get(key, 0) + coeff
    return out


def _canon(word):
    """Canonical representative of a word under [A, B] = [A, S] = 0 (adjacent swaps) and reversal (real part);
    None if it starts or ends with X (zero on the eigenstate)."""
    seen, todo = set(), [tuple(word)]
    while todo:
        w = todo.pop()
        if w in seen:
            continue
        seen.add(w)
        for i in range(len(w) - 1):
            if {w[i], w[i + 1]} in ({"A", "B"}, {"A", "S"}):
                todo.append(w[:i] + (w[i + 1], w[i]) + w[i + 2:])
        todo.append(tuple(reversed(w)))
    if any(w[0] == "X" or w[-1] == "X" for w in seen):
        return None
    return min(seen)


def _reduce(terms):
    """Partial fractions in k_2, drop pure powers of 1/k_2 (scaleless), canonicalize words."""
    out = {}
    for word, coeff in terms.items():
        cw = _canon(word)
        if cw is None:
            continue
        pf = sp.apart(sp.together(coeff), K2s)
        kept = 0
        for t in sp.Add.make_args(pf):
            if t.has(K1s + K2s):
                kept += t
            else:   # c(k_1) k_2^n: scaleless in the k_2 integral
                dep = t.as_independent(K2s)[1]
                assert dep == 1 or dep == K2s or (dep.is_Pow and dep.base == K2s), t
        if kept != 0:
            out[cw] = sp.simplify(out.get(cw, 0) + kept)
    return {k: v for k, v in out.items() if sp.simplify(v) != 0}


def retardation_algebra():
    """B1-B2: the six orderings of lines 1153-1158, three relabelled so that k_2 is radiative."""
    K = K1s + K2s
    R_ = lambda k: ("R", k)  # noqa: E731
    # as printed (A = j_1^n(k_1) e^{ik_1 r_1}, B = j_2^m(k_2) e^{ik_2 r_2}, S the seagull); k_2 radiative:
    t1 = ["A", R_(K1s), "S", R_(K2s), "B"]
    t3 = ["A", R_(K1s), "B", R_(K), "S"]
    t5 = ["S", R_(K), "A", R_(K2s), "B"]
    # k_1 radiative in the printed terms 2, 4, 6: j_2^n(k_1) e^{ik_1 r_2} = B after (k_1, n) <-> (k_2, m), and
    # j_1^m(k_2) e^{ik_2 r_1} = A; R(k_1) <-> R(k_2); R(k_1 + k_2) and S unchanged:
    t2 = ["B", R_(K2s), "S", R_(K1s), "A"]
    t4 = ["B", R_(K2s), "A", R_(K), "S"]
    t6 = ["S", R_(K), "B", R_(K1s), "A"]
    # B1: the orderings with the seagull in the middle have no mixed denominator at any order in X
    middle_scaleless = all(not any(isinstance(w, tuple) and w[1] == K for w in t) for t in (t1, t2))
    total0, total1 = {}, {}
    for t in (t3, t5, t2, t4, t6, t1):
        for word, c in _expand_word(t).items():
            tgt = total1 if "X" in word else total0
            tgt[word] = tgt.get(word, 0) + c
    red0 = _reduce(total0)
    red1 = _reduce(total1)
    # target: -2 [[A, X], B] S / (k1^2 (k1 + k2)) as words
    target = {}
    for word, c in ((("A", "X", "B", "S"), 1), (("X", "A", "B", "S"), -1), (("B", "A", "X", "S"), -1),
                    (("B", "X", "A", "S"), 1)):
        target[word] = -2 * c / (K1s**2 * K)
    redt = _reduce(target)
    diff = set(red1) | set(redt)
    agree = all(sp.simplify(red1.get(w, 0) - redt.get(w, 0)) == 0 for w in diff)
    return {"middle_orderings_scaleless": middle_scaleless, "zeroth_order_cancels": red0 == {},
            "first_order_equals_double_commutator": agree,
            "first_order_words": {"".join(w): str(c) for w, c in red1.items()}}


def double_commutator_pointwise():
    """B3: [[A, H0 - E0], B] S psi = (d_1^n d_2^m V) e^{i k_1.r} psi, d = 3, generic V and psi, spin terms s1, s2."""
    x = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    r1, r2 = x[:3], x[3:]
    V = sp.Function("V")(*x)
    psi = sp.Function("psi")(*x)
    E0 = sp.Symbol("E0")
    k1 = sp.symbols("a1 a2 a3", real=True)
    k2 = sp.symbols("b1 b2 b3", real=True)
    s1, s2 = sp.symbols("s1 s2")
    e1 = sp.exp(sp.I * sum(k1[i] * r1[i] for i in range(3)))
    e2 = sp.exp(sp.I * sum(k2[i] * r2[i] for i in range(3)))
    S = sp.exp(-sp.I * sum((k1[i] + k2[i]) * r2[i] for i in range(3)))
    p = lambda f, v: -sp.I * sp.diff(f, v)  # noqa: E731
    H = lambda f: (-sum(sp.diff(f, v, 2) for v in x) / 2 + V * f - E0 * f)  # noqa: E731
    results = []
    for n, m in ((0, 1), (2, 2)):
        A = lambda f: p(e1 * f, r1[n]) + s1 * e1 * f  # noqa: E731
        B = lambda f: p(e2 * f, r2[m]) + s2 * e2 * f  # noqa: E731
        C = lambda f: A(H(f)) - H(A(f))  # noqa: E731   [A, H0 - E0]
        lhs = C(B(S * psi)) - B(C(S * psi))
        rhs = sp.diff(V, r1[n], r2[m]) * sp.exp(sp.I * sum(k1[i] * (r1[i] - r2[i]) for i in range(3))) * psi
        results.append(sp.simplify(sp.expand(lhs - rhs)) == 0)
    return all(results)


def nucleus_part_drops():
    """B5: d_1^m d_2^n of the electron-nucleus potential vanishes."""
    x = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    Zs = sp.Symbol("Z")
    Vn = -Zs / sp.sqrt(x[0]**2 + x[1]**2 + x[2]**2) - Zs / sp.sqrt(x[3]**2 + x[4]**2 + x[5]**2)
    return all(sp.simplify(sp.diff(Vn, x[i], x[3 + j])) == 0 for i in range(3) for j in range(3))


def shift_projection():
    """B5: delta_perp^{mn}(k)(q - k)^m (q - k)^n = delta_perp^{mn}(k) q^m q^n, explicit components in d = 3 and 4."""
    ok = True
    for d in (3, 4):
        k = sp.Matrix(sp.symbols(f"k0:{d}", real=True))
        q = sp.Matrix(sp.symbols(f"q0:{d}", real=True))
        P = sp.eye(d) - k * k.T / (k.T * k)[0]
        ok = ok and sp.simplify(((q - k).T * P * (q - k))[0] - (q.T * P * q)[0]) == 0
    return ok


def prefactor_M2():
    """B4: -2 e^4 (1/(2k_1))(1/(2k_2)) (1/k_1^2)(d-1)/d = -(e^4/2)((d-1)/d)/k_1^3 (per 1/(k_2 (k_1+k_2)))."""
    e2 = 4 * sp.pi * sp.Symbol("alpha")
    k1, k2 = sp.symbols("k1 k2", positive=True)
    lhs = -2 * e2**2 / (2 * k1 * 2 * k2) / (k1**2 * (k1 + k2)) * (D - 1) / D
    rhs = -(e2**2 / 2) * (D - 1) / D / (k1**3 * k2 * (k1 + k2))
    return sp.simplify(lhs - rhs) == 0


def k1_integral():
    """B6: int d^dk/(2pi)^d [q^2 - (q.k)^2/k^2] k^(d-5)/l^2 = q^(2d-5) * coefficient, via G(a, b)."""
    K2, L2, Q2 = sp.symbols("K2 L2 Q2", positive=True)
    qk = (Q2 + K2 - L2) / 2
    integrand = sp.expand((Q2 - qk**2 / K2) * K2 ** ((D - 5) / 2) / L2)
    total = 0
    terms = []
    for term in sp.Add.make_args(integrand):
        pw = term.as_powers_dict()
        ek, el, eq = pw.get(K2, 0), pw.get(L2, 0), pw.get(Q2, 0)
        c = sp.simplify(term / (K2**ek * L2**el * Q2**eq))
        g = d4b.G(-ek, -el)
        if g != 0:
            assert sp.simplify(2 * eq + D + 2 * ek + 2 * el - (2 * D - 5)) == 0, term
        total += c * g
        terms.append((str(c), str(-ek), str(-el), str(eq), g != 0))
    return sp.simplify(total), terms


def check_G_noninteger():
    """B6: G(a, 1) at d = 3, a = 3/5 against int d^3k/(2pi)^3 k^(-2a)/|q - k|^2 at q = 1 (angular part analytic)."""
    a = mpmath.mpf(3) / 5
    with mpmath.workdps(30):
        # angular integral (1/k) ln|(1 + k)/(1 - k)|, written with log1p so that it keeps its digits near k = 0, inf
        L = lambda k: mpmath.log1p(2 * k / (1 - k)) if k < 1 else mpmath.log1p(2 / (k - 1))  # noqa: E731
        f = lambda k: k ** (2 - 2 * a) * L(k) / k  # noqa: E731
        num = 2 * mpmath.pi * quad_0_inf(f) / (2 * mpmath.pi) ** 3
    exact = sp.N(d4b.G(sp.Rational(3, 5), 1, 3), 30)
    return abs(sp.Float(mpmath.nstr(num, 30), 30) - exact) < 1e-15


def series_factorwise(f, n=3):
    """Laurent series in eps through eps^(n-1), factor by factor (a direct sympy.series of the whole product is slow);
    each product is truncated after each factor at eps^(n-1); the poles of the factors are at most 1/eps each, and
    n = 3 leaves the eps^0 term exact here (checked numerically in H_M2_exact)."""
    if f.is_Add:
        return sp.expand(sum(series_factorwise(a, n) for a in f.args))
    if f.is_Mul:
        r = sp.Integer(1)
        for a in f.args:
            r = sp.expand(r * series_factorwise(a, n))
            r = sum(r.coeff(EPS, k) * EPS**k for k in range(-4, n))
        return sp.expand(r)
    if not f.has(EPS):
        return f
    return sp.expand(sp.series(f, EPS, 0, n).removeO())


def H_M2_exact():
    """B5-B7: H_M2/(alpha^3 q^(2d-5)) exactly in d, and its Laurent coefficients after the loop factors."""
    coef, terms = k1_integral()
    exact = -2 * (4 * sp.pi) ** 3 * (D - 1) / (2 * D) * C_d() * coef
    loopfac = ((4 * sp.pi) ** EPS * sp.gamma(1 + EPS)) ** 2
    e = sp.expand(exact.subs(D, 3 - 2 * EPS) / loopfac / sp.pi)
    ser = series_factorwise(e, 3)
    ser = sp.expand(sp.expand_log(sp.simplify(ser), force=True))
    hm1 = sp.nsimplify(sp.simplify(ser.coeff(EPS, -1)))
    h0 = sp.nsimplify(sp.simplify(ser.coeff(EPS, 0)))
    # numerical check of both coefficients from the exact expression at eps = 1e-12 (40 digits)
    with mpmath.workdps(40):
        f = sp.lambdify(EPS, e, "mpmath")
        x = mpmath.mpf(10) ** (-12)
        ok = (abs(x * f(x) - mpmath.mpf(sp.N(hm1, 40))) < mpmath.mpf(10) ** (-10)
              and abs(f(x) - mpmath.mpf(sp.N(hm1, 40)) / x - mpmath.mpf(sp.N(h0, 40))) < mpmath.mpf(10) ** (-10))
    return sp.simplify(exact), terms, hm1, h0, ok


def main():
    t0 = time.time()
    lines = []

    def out(s=""):
        print(s)
        lines.append(s)

    res = {"stage": "D5 part 1", "conventions": "m = 1, e^2 = 4 pi alpha, d = 3 - 2 eps, (4 pi)^eps Gamma(1 + eps) "
           "pulled out per loop (PYP21r line 341); kernels H(q) with <H> = int d^dq/(2pi)^d H(q) <e^{iq.r}>"}
    checks = {}
    out("W5 stage D5 part 1: the middle-energy part H_M = H_M1 + H_M2 (d5_middle_energy.py)")
    out()
    out("Part A, E_M1 (triple seagull)")
    ph = check_phases()
    checks["A1_phases_orderings_1_2_as_printed"] = ph["printed"][0] and ph["printed"][1]
    checks["A1_phase_ordering_3_as_printed_fails"] = ph["printed"][2] is False
    checks["A1_phase_ordering_3_with_reading"] = ph["third_with_reading"]
    res["A1_phases"] = ph
    out(f"  A1 phases of the orderings equal (k1+k2).r as printed: {ph['printed']}; the third leaves "
        f"{ph['printed_third_leftover']}; with the reading e^{{-i(k1-k3).r2}}: {ph['third_with_reading']}")
    checks["A2_bracket"] = bracket_from_resolvents()
    a3 = d4.angular_average_d3(), d4.angular_average_d4()
    checks["A3_angular_average_d3_d4"] = (a3[0] == (R(2, 3), 0)) and a3[1] == R(3, 4)
    checks["A3_perp_contraction"] = check_perp_contraction()
    checks["A5_partial_fractions"] = partial_fractions_ok()
    checks["A5_radial_formula_d3/2"] = check_radial_formula()
    checks["A5_K3_numeric_d3/2"] = check_K3_numeric()
    lim_ok, lim = K3_limit_check()
    checks["A5_K3_limit_d3"] = lim_ok
    out(f"  A5 K_3 at d -> 3: {lim}")
    form_ok, at3 = asymptotic_coefficient()
    checks["A6_asymptotic_form"] = form_ok
    checks["A6_asymptotic_d3_is_-1/(pi^2 k^2)"] = sp.simplify(at3 * sp.Symbol("k", positive=True) ** 2 + 1 / sp.pi**2) == 0
    checks["A6_spheroidal_jacobian"] = spheroidal_jacobian()
    checks["A6_spheroidal_subtraction_closed_form"] = spheroidal_subtraction_check()
    out("  A6 J = int d^3k [(1 + c^2) Btil/(2 k1 k2) + 1/k^2] at q = 1, two routes (mpmath, 30 digits):")
    J1 = J_spheroidal()
    out(f"     spheroidal: {mpmath.nstr(J1, 25)}")
    J2 = J_spherical()
    out(f"     spherical:  {mpmath.nstr(J2, 25)}")
    dJ = abs(J1 - J2)
    checks["A6_two_routes_agree_1e-24"] = dJ < mpmath.mpf(10) ** (-24)
    with mpmath.workdps(30):
        h1 = 4 * J1 / (3 * mpmath.pi**3)
        basis = [h1, mpmath.mpf(1), mpmath.log(2), mpmath.pi**2, mpmath.log(2) ** 2, mpmath.zeta(3)]
        rel = mpmath.pslq(basis, maxcoeff=1000, maxsteps=100000, tol=mpmath.mpf(10) ** (-22))
    out(f"  H_M1 = pi alpha^3 h1 q, h1 = 4 J/(3 pi^3) = {mpmath.nstr(h1, 22)} (estimate; routes differ by "
        f"{mpmath.nstr(dJ, 3)} in J)")
    ident = None
    if rel and rel[0] != 0:
        names = ["1", "ln2", "pi^2", "ln^2 2", "zeta3"]
        ident = sp.Add(*[sp.Rational(-rel[i + 1], rel[0]) * sp.Symbol(names[i]) for i in range(5)])
    out(f"  PSLQ in {{1, ln2, pi^2, ln^2 2, zeta3}} (tol 1e-22, coefficients up to 1000): relation {rel} -> h1 = {ident}")
    res["H_M1"] = {"J_spheroidal": mpmath.nstr(J1, 28), "J_spherical": mpmath.nstr(J2, 28),
                   "h1": mpmath.nstr(h1, 25), "route_difference_J": mpmath.nstr(dJ, 3),
                   "pslq_relation": [int(v) for v in rel] if rel else None,
                   "pslq_identification": str(ident), "label": "estimate (quadrature); PSLQ identification, not a proof"}
    if ident is not None:
        val = ident.subs({sp.Symbol("1"): 1, sp.Symbol("ln2"): sp.log(2), sp.Symbol("pi^2"): sp.pi**2,
                          sp.Symbol("ln^2 2"): sp.log(2) ** 2, sp.Symbol("zeta3"): sp.zeta(3)})
        res["H_M1"]["h1_identified_exact"] = str(val)
        checks["A6_identified_value_matches_quadrature_1e-24"] = abs(sp.N(val, 30) - sp.Float(mpmath.nstr(h1, 30), 30)) < 1e-24
    out()
    out("Part B, E_M2 (single seagull with retardation)")
    alg = retardation_algebra()
    checks["B1_middle_orderings_scaleless"] = alg["middle_orderings_scaleless"]
    checks["B2_zeroth_order_cancels"] = alg["zeroth_order_cancels"]
    checks["B2_first_order_is_-2[[A,X],B]S/(k1^2(k1+k2))"] = alg["first_order_equals_double_commutator"]
    out(f"  B2 first-order words after reduction: {alg['first_order_words']}")
    checks["B3_double_commutator_pointwise"] = double_commutator_pointwise()
    checks["B4_prefactor"] = prefactor_M2()
    checks["B5_nucleus_part_drops"] = nucleus_part_drops()
    checks["B5_shift_projection"] = shift_projection()
    checks["B6_G_noninteger_numeric"] = check_G_noninteger()
    exact, terms, hm1, h0, ser_ok = H_M2_exact()
    checks["B7_laurent_coefficients_numeric"] = ser_ok
    out(f"  B6 k_1 integral terms (coefficient, a, b, power of q^2, nonzero): {terms}")
    out(f"  H_M2/(alpha^3 q^(2d-5)), exact in d: {exact}")
    out(f"  H_M2 = pi alpha^3 q^(1-4eps) (h_-1/eps + h_0), loop factors pulled out: h_-1 = {hm1}, h_0 = {h0}")
    lnq_coef = sp.simplify(-4 * hm1)
    out(f"  so H_M2 = pi alpha^3 ({h0} + ({hm1})/eps + ({lnq_coef}) ln q) q + O(eps)")
    res["H_M2"] = {"exact_in_d_over_alpha3_q^(2d-5)": str(exact), "h_pole": str(hm1), "h_finite": str(h0),
                   "h_lnq": str(lnq_coef), "k1_terms": terms}
    out()
    out("Part C, H_M = H_M1 + H_M2 through eps^0")
    tot = {}
    if ident is not None:
        tot = {"finite": str(sp.nsimplify(sp.expand(val + h0))), "pole": str(hm1), "lnq": str(lnq_coef)}
        out(f"  H_M = pi alpha^3 ({tot['finite']} + ({hm1})/eps + ({lnq_coef}) ln q) q   (H_M1's constant by PSLQ)")
    res["H_M"] = tot
    out()
    out("Checks:")
    for k, v in checks.items():
        out(f"  {k}: {v}")
    res["checks"] = checks
    res["all_checks_pass"] = all(checks.values())
    out(f"all checks pass: {res['all_checks_pass']}   ({time.time() - t0:.0f} s)")
    (HERE / "d5_middle_energy.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    (HERE / "d5_middle_energy_output.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
