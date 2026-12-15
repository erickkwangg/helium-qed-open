#!/usr/bin/env python3
"""RV2 item 2, part 1 (exact, SymPy): the kernel of the complete long-range retardation potential.

Source of the potential (not derived here): the retarded interaction of an electron with a
polarizable ion core, Au, Feinberg and Sucher, PRL 53, 1145 (1984), in the compact form of
Babb and Spruch, PRA 36, 456 (1987), as printed in J. F. Babb's review arXiv:1007.1440v1,
eq. (ION-ALL) [LaTeX label] and the lines after it:

    V_IonEl(r) = (e^2/pi) lambdabar_C  lim_{mu->0} Int_0^inf dk e^{-mu k} k^4 F(k) I(k r),
    F(k) = Sum_u f_u / [E_u0 (E_u0 + E_k)],          E_k = hbar c k,
    I(x) = sin(2x) (x^-2 - 5 x^-4 + 3 x^-6) + cos(2x) (2 x^-3 - 6 x^-5).

In atomic units (lambdabar_C = alpha, E_k = k/alpha), for a hydrogenic 1s core of charge Z,
with kappa = k/(alpha Z^2) and s = Z^2 alpha r:

    V_IonEl(r) = (Z^4/(pi r)) U(s)   [alpha^7 m],   U(s) = s Int_0^inf dkappa kappa^4 G(kappa) I(s kappa),
    G(kappa) = Sum_u f_u / [eps_u (eps_u + kappa)]   (Z = 1 oscillator strengths, energies in hartree).

Large-kappa expansion  G = S(-1)/kappa - S(0)/kappa^2 + S(1)/kappa^3 - Sum_u f_u eps_u^2/(kappa^3 (eps_u + kappa)),
S(n) = Sum f eps^n = 2, 1, 2/3 for n = -1, 0, 1.  Term by term (M(j) = Int_0^inf x^(j-1) I(x) dx):

    U(s) = 2 M(4)/s^3 - M(3)/s^2 + (2/3) M(2)/s + (4/(3 pi)) T_c(s),
    T_c(s) = Int_0^inf W1(t) f_c(s t) dt,   f_c(x) = -(pi/2) x I(x),
    W1(t) = (3/2) Sum_u f_u eps_u^2/(eps_u + t) = t P(t) + 1    (RV1's W1).

So everything beyond the order-alpha^6 term has exactly the form of RV1's model,
(4 Z^4/(3 pi^2 rho)) T(s), with the model's kernel f replaced by f_c.  This script derives, exactly:
  (a) the moments M(2..6) and what they mean (the three orders the published 3D theory contains,
      and the far zone);
  (b) f_c(0) and the constant of the alpha^7 term;
  (c) the same numbers for RV1's kernel f, for comparison.
  (d) the coefficient of the first term beyond alpha^7, a half-integer power (exact), with one
      numerical cross-check of the Mellin continuation (mpmath, 30 digits; the only non-exact step).
Exploratory (DEVIATIONS.md D-008).  Exact arithmetic throughout this file, except that cross-check.

Run:  python3 reviews/RV2/rv2_kernel_exact.py     (about 3 minutes, nearly all in the cross-check)
"""
import sympy as sp

x, s, eps = sp.symbols("x s epsilon", positive=True)
out = []


def w(line=""):
    out.append(line)
    print(line)


I = sp.sin(2 * x) * (x**-2 - 5 * x**-4 + 3 * x**-6) + sp.cos(2 * x) * (2 * x**-3 - 6 * x**-5)

w("RV2 item 2, part 1: the kernel of the complete long-range retardation potential (exact, SymPy)")
w("=" * 96)

# ---- 0. The reduction of the printed potential to RV1's form, step by step in code (no hand algebra)
k_, r_, al, Zs, ep, ka, f_ = sp.symbols("k r alpha Z varepsilon kappa f", positive=True)
Ifun = sp.Function("I")
# one oscillator of a hydrogenic core: excitation energy Z^2 eps (hartree), strength f; photon energy E_k = k/alpha
dV_dk = (al / sp.pi) * k_**4 * f_ / (Zs**2 * ep * (Zs**2 * ep + k_ / al)) * Ifun(k_ * r_)
lhs = (dV_dk.subs(k_, al * Zs**2 * ka) * al * Zs**2).subs(r_, s / (Zs**2 * al))          # dk = alpha Z^2 dkappa, r = s/(Z^2 alpha)
rhs = (al**5 * Zs**4 / (sp.pi * r_) * s * ka**4 * f_ / (ep * (ep + ka)) * Ifun(s * ka)).subs(r_, s / (Zs**2 * al))
assert sp.simplify(lhs - rhs) == 0
w("0a. units: V_IonEl(r) = alpha^5 (Z^4/(pi r)) U(s) hartree, U(s) = s Int dkappa kappa^4 G(kappa) I(s kappa), s = Z^2 alpha r   [checked]")
dec = ka**3 / ep - ka**2 + ep * ka - ep**2 * ka / (ep + ka)
assert sp.simplify(ka**4 / (ep * (ep + ka)) - dec) == 0
w("0b. kappa^4/(eps (eps + kappa)) = kappa^3/eps - kappa^2 + eps kappa - eps^2 kappa/(eps + kappa)   [checked]")
w("    so kappa^4 G = S(-1) kappa^3 - S(0) kappa^2 + S(1) kappa - (2/3) kappa W1(kappa),  W1 = (3/2) Sum f eps^2/(eps + kappa)")
# s Int dkappa kappa^j I(s kappa) = M(j+1)/s^j (substitution x = s kappa), and the last term in RV1's form
jj = sp.symbols("j", positive=True)
assert sp.simplify(s * (x / s)**jj / s - x**jj / s**jj) == 0                              # s kappa^j dkappa -> x^j dx / s^j
fc_sym = -sp.pi / 2 * x * Ifun(x)
assert sp.simplify(-sp.Rational(2, 3) * x * Ifun(x) - sp.Rational(4, 3) / sp.pi * fc_sym) == 0
w("0c. U(s) = S(-1) M(4)/s^3 - S(0) M(3)/s^2 + S(1) M(2)/s + (4/(3 pi)) Int dkappa W1(kappa) f_c(s kappa),  f_c(x) = -(pi/2) x I(x)   [checked]")
w("    => everything beyond the three power terms is alpha^5 (4 Z^4/(3 pi^2 r)) T_c(s): RV1's formula with the kernel f replaced by f_c")
# the three sum rules used, for H(1s) in hartree: S(-1) = (2/3)<r^2>, S(0) = 1, S(1) = (2/3)<p^2>
rr = sp.symbols("rr", positive=True)
psi2 = 4 * sp.exp(-2 * rr)                                                                 # |R_1s|^2
Sm1 = sp.Rational(2, 3) * sp.integrate(psi2 * rr**4, (rr, 0, sp.oo))
S1 = sp.Rational(2, 3) * sp.integrate((sp.diff(2 * sp.exp(-rr), rr))**2 * rr**2, (rr, 0, sp.oo))
assert Sm1 == 2 and S1 == sp.Rational(2, 3)
w(f"0d. sum rules of H(1s): S(-1) = (2/3)<r^2> = {Sm1}, S(0) = 1 (Thomas-Reiche-Kuhn), S(1) = (2/3)<p^2> = {S1}   [checked]")
w()
ser = sp.series(I, x, 0, 4).removeO()
w(f"I(x) near 0: {sp.simplify(ser)}")
lead = sp.limit(x * I, x, 0)
w(f"  x I(x) -> {lead} as x -> 0, so f_c(0) = -(pi/2) * {lead} = {-sp.pi/2*lead};  RV1's f(0) = -2 pi/3;"
  f" ratio = {sp.nsimplify((-sp.pi/2*lead)/(-2*sp.pi/3))} (= 88/80)")
assert lead == sp.Rational(22, 15)

# Mellin transforms of sin(2x) and cos(2x), analytically continued in the exponent:
#   Int_0^inf x^(z-1) sin(2x) dx = Gamma(z) sin(pi z/2) / 2^z,   Int_0^inf x^(z-1) cos(2x) dx = Gamma(z) cos(pi z/2)/2^z.
# The combination I(x) is O(1/x) at 0 and O(x^-2) at infinity, so M(z) = Int x^(z-1) I(x) dx is
# analytic for 1 < Re z < 3 and continued from there (Abel summation at infinity).
z = sp.symbols("z")
Ms = lambda a: sp.gamma(a) * sp.sin(sp.pi * a / 2) / 2**a
Mc = lambda a: sp.gamma(a) * sp.cos(sp.pi * a / 2) / 2**a
M = Ms(z - 2) - 5 * Ms(z - 4) + 3 * Ms(z - 6) + 2 * Mc(z - 3) - 6 * Mc(z - 5)


def moment(j):
    return sp.simplify(sp.limit(M, z, j))


mom = {j: moment(j) for j in (2, 3, 4, 5, 6)}
w()
w("Moments M(j) = Int_0^inf x^(j-1) I(x) dx (analytic continuation of the Mellin transform):")
for j in (2, 3, 4, 5, 6):
    w(f"  M({j}) = {mom[j]}")
assert mom[2] == sp.pi / 2 and mom[3] == sp.Rational(7, 6) and mom[4] == sp.pi / 2
assert mom[5] == sp.Rational(11, 4) and mom[6] == 3 * sp.pi / 2

w()
w("What the moments say (hydrogenic 1s core, sums S(-1) = 2/Z^2, S(0) = 1, S(1) = 2 Z^2/3, alpha_d = 9/(2 Z^4)):")
w(f"  order alpha^4 m: V = 2 M(4)/(pi) * alpha^2/(Z^2 r^4) = {sp.simplify(2*mom[4]/sp.pi)} * alpha^2/(Z^2 r^4)"
  "      [Babb's eq. KSBT-short prints (alpha^2/Z^2) r^-4]")
w(f"  order alpha^5 m: V = -M(3)/pi * alpha^3/r^3 = -{mom[3]}/pi * alpha^3/r^3"
  "            [the Araki-Sucher tail, -(7/(6 pi)) alpha^3 <1/r12^3>]")
w(f"  order alpha^6 m: V = (2/3) M(2)/pi * Z^2 alpha^4/r^2 = {sp.simplify(sp.Rational(2,3)*mom[2]/sp.pi)} * Z^2 alpha^4/r^2"
  "   [RV1's model: 1/4; ratio 4/3]")
w(f"  far zone:        V -> M(5)/pi * alpha alpha_d/r^5 = {mom[5]}/pi * alpha alpha_d/r^5 = (11/(4 pi)) alpha alpha_d/r^5"
  "   [Kelsey and Spruch]")
w(f"  next far-zone term: -(2/3)(3/2) S(-3) M(6)/pi ... = -3 beta/r^6 with beta = S(-3)/2 (the nonadiabatic term is cancelled); M(6) = {mom[6]}")

# the constant of the alpha^7 term: y3 = finite part of M(z) at z = 1
lau = sp.series(M.subs(z, 1 + eps), eps, 0, 1).removeO()
pole = sp.simplify(lau.coeff(eps, -1))
y3 = sp.simplify(lau.coeff(eps, 0))
w()
w(f"Laurent expansion at z = 1: M(1 + e) = ({pole})/e + y3,  y3 = {y3} = {sp.N(y3, 20)}")
assert pole == sp.Rational(22, 15)
c_complete = sp.simplify(-sp.Rational(15, 22) * y3)
c_model = sp.Rational(11, 10) * sp.log(2) + sp.EulerGamma - sp.Rational(17, 15)
w("alpha^7 term for a distant electron (energy in alpha^7 m, rho in a.u., s = Z^2 alpha rho, k0 = 1s Bethe-log energy in Z^2 Ry):")
w(f"  complete: (88 Z^4/(45 pi rho)) [ln s + ln(k0/2) + c],  c = -(15/22) y3 = {sp.simplify(sp.expand(c_complete))} = {sp.N(c_complete, 15)}")
w(f"  RV1 model: (80 Z^4/(45 pi rho)) [ln s + ln(k0/2) + c_m], c_m = (11/10) ln 2 + gamma - 17/15 = {sp.N(c_model, 15)}")
gam = sp.EulerGamma
# compare with the published three-body operator of E_exch: (88/45) Z delta^3(r1)/r [ln(2 alpha r) + gamma - 193/165]
part_exch = sp.log(2) - 2 * sp.log(sp.Symbol('Z', positive=True)) + gam - sp.Rational(193, 165)
w("  Published E_exch three-body term for a frozen core: (88 Z^4/(45 pi rho)) [ln(2 alpha rho) + gamma - 193/165]")
w("  => the partner implied in E_L (cross terms):       (88 Z^4/(45 pi rho)) [ln(Z^2 k0/4) + c - gamma + 193/165]")
rest = sp.simplify(sp.expand(c_complete - gam + sp.Rational(193, 165)))
w(f"     c - gamma + 193/165 = {rest} = {sp.N(rest, 15)}")
w("     (so E_L's implied partner is (88/45)(Z^4/(pi rho)) [ln(Z^2 k0/4) + that]; a target N2/N1 can test.)")

# C_f for both kernels, in RV1's convention Phi_7 = -2 f(0) [ln s + ln(k0/2)] + 2 C_f
Cfc = sp.simplify(-sp.pi / 2 * y3)
w()
w(f"In RV1's convention Phi_7(s) = -2 f(0) [ln s + ln(k0/2)] + 2 C_f:  complete kernel f_c(0) = -11 pi/15, C_fc = -(pi/2) y3 = {sp.N(Cfc, 15)}")
w(f"   RV1's kernel: f(0) = -2 pi/3, C_f = (2 pi/3) c_m = {sp.N(2*sp.pi/3*c_model, 15)}")

# far-zone series of T(s) from the small-t expansion of W1(t) = 1 - (3/2) t + 3 t^2 - (27/4) t^3 + (129/8) t^4 ...
w()
w("Far-zone series of T_c(s) = Sum_j w_j s^(-j-1) Int x^j f_c(x) dx, with W1(t) = 1 - (3/2) t + 3 t^2 - (27/4) t^3 + ...")
wj = [1, -sp.Rational(3, 2), 3, -sp.Rational(27, 4)]
terms = [sp.simplify(wj[j] * (-sp.pi / 2) * mom[j + 2]) for j in range(4)]
w("  T_c(s) -> " + " + ".join(f"({t})/s^{j+1}" for j, t in enumerate(terms)))
w("  RV1 model (FINDINGS 3.2): T_ex(s) -> -(3 pi^2/16)/s + (3 pi/8)/s^2 + 0/s^3 - (135 pi/32)/s^4")
w("  In energy the complete series removes, at large distance, exactly the three terms the alpha expansion keeps")
w("  (alpha^2/(Z^2 r^4), -7 alpha^3/(6 pi r^3), Z^2 alpha^4/(3 r^2)) and leaves +(11/(4 pi)) alpha alpha_d/r^5.")
w("  RV1's kernel removes its own alpha^6 term (Z^2 alpha^4/(4 r^2)) and leaves alpha^3/(2 pi r^3) - (5/(4 pi)) alpha alpha_d/r^5.")

# ---- the first term beyond alpha^7: a half-integer power
# High-energy tail of the 1s oscillator strength (Bethe-Salpeter closed form, eps = (1 + k^2)/2 hartree):
kk, tt, ee = sp.symbols("k t e", positive=True)
dfde = sp.Rational(256, 3) * sp.exp(-4 * sp.atan(kk) / kk) / ((1 + kk**2)**4 * (1 - sp.exp(-2 * sp.pi / kk)))
Ctail = sp.limit(dfde * ((1 + kk**2) / 2)**sp.Rational(7, 2), kk, sp.oo)
assert sp.simplify(Ctail - 8 * sp.sqrt(2) / (3 * sp.pi)) == 0
# W1(t) - 2/t = -(3/2)(1/t) Int df eps^3/(eps + t)  ->  -(3/2) Ctail (1/t) Int_0^inf e^(-1/2)/(e + t) de  at large t
tail_int = sp.integrate(ee**sp.Rational(-1, 2) / (ee + tt), (ee, 0, sp.oo))
w3 = sp.simplify(-sp.Rational(3, 2) * Ctail * tail_int / tt * tt**sp.Rational(3, 2))
assert sp.simplify(w3 + 4 * sp.sqrt(2)) == 0
# remainder at small s: Int dt (w3 t^(-3/2)) [f_c(s t) - f_c(0)] = sqrt(s) * w3 * (-(pi/2)) * M(1/2)
Mhalf = sp.simplify(M.subs(z, sp.Rational(1, 2)))
a_c = sp.simplify(w3 * (-sp.pi / 2) * Mhalf)
import mpmath as _mp
_mp.mp.dps = 30
_xI = lambda xx: _mp.sin(2 * xx) * (1 / xx - 5 / xx**3 + 3 / xx**5) + _mp.cos(2 * xx) * (2 / xx**2 - 6 / xx**4)
_ser = lambda xx: sum(_mp.mpf(sp.Rational(str(c)).p) / sp.Rational(str(c)).q * xx**(2 * i) for i, c in enumerate(
    [sp.nsimplify(sp.series(x * I, x, 0, 22).removeO().coeff(x, 2 * i)) for i in range(11)]))
_num = (_mp.quad(lambda xx: xx**-1.5 * (_ser(xx) - _mp.mpf(22) / 15), [0, 0.25, 0.5])
        + _mp.quad(lambda xx: xx**-1.5 * (_xI(xx) - _mp.mpf(22) / 15), _mp.linspace(0.5, 40, 80))
        - (_mp.mpf(22) / 15) * 2 / _mp.sqrt(40)
        + _mp.quadosc(lambda xx: xx**-1.5 * _mp.sin(2 * xx) * (1 / xx - 5 / xx**3 + 3 / xx**5), [40, _mp.inf], omega=2)
        + _mp.quadosc(lambda xx: xx**-1.5 * _mp.cos(2 * xx) * (2 / xx**2 - 6 / xx**4), [40, _mp.inf], omega=2))
assert abs(_num - _mp.mpf(sp.N(Mhalf, 30))) < _mp.mpf(10)**-12, (_num, sp.N(Mhalf, 20))
w()
w("The first term beyond alpha^7 is a half-integer power (exact):")
w(f"  df/d(eps) -> ({Ctail}) eps^(-7/2) at high energy, so W1(t) = 2/t - 4 sqrt(2) t^(-3/2) + ...   [checked: {w3}]")
w(f"  M(1/2) = {Mhalf} = {sp.N(Mhalf, 15)}   (direct numerical integral of x^(-3/2) [x I(x) - 22/15]: {_mp.nstr(_num, 15)})")
w(f"  T_c(s) - Phi_7(s) -> a_c sqrt(s),  a_c = 2 sqrt(2) pi M(1/2) = {a_c} = {sp.N(a_c, 12)}")
w("  (rv2_complete_potential.py finds (T_c - Phi_7)/sqrt(s) = -27.80, -26.31, -23.37 at s = 1e-4, 1e-3, 1e-2, approaching it;")
w("   RV1's kernel: -27.4, FINDINGS 3.3.)  In energy: (4 Z^5 a_c/(3 pi^2)) alpha^(1/2) rho^(-1/2) alpha^7 m, an order m alpha^7.5 term.")

# series coefficients of x I(x) for the numerical code (part 2)
ser2 = sp.series(x * I, x, 0, 22).removeO()
coeffs = [sp.nsimplify(ser2.coeff(x, 2 * k)) for k in range(0, 11)]
w()
w("Series of x I(x) = Sum c_k x^(2k):  " + ", ".join(str(c) for c in coeffs[:6]) + ", ...")

import json, os
here = os.path.dirname(os.path.abspath(__file__))
json.dump({"xI_series_even_coeffs": [str(c) for c in coeffs], "y3": str(sp.N(y3, 30)), "c_complete": str(sp.N(c_complete, 30)),
           "a_c_half_power": str(sp.N(a_c, 30)), "M_half": str(sp.N(Mhalf, 30)),
           "c_model": str(sp.N(c_model, 30)), "moments": {str(k): str(v) for k, v in mom.items()}},
          open(os.path.join(here, "rv2_kernel_exact.json"), "w"), indent=1)
open(os.path.join(here, "rv2_kernel_exact_output.txt"), "w").write("\n".join(out) + "\n")
