"""N3 (blind checker): exact derivation of the retardation model's ingredients.

Written from section 3.1 of RV1's FINDINGS.md (the model statement) only:
frozen hydrogenic 1s core (charge Z) with dipole (p.A) coupling to transverse
photons; the outer electron is a free, static Thomson (seagull, e^2 A^2/2m)
scatterer at distance rho; Coulomb gauge; third-order perturbation theory.

Derivation (every step below is checked in code):

  dE = (e^4/m^3) sum_n sum_{k,k'} [(p_0n.e')(e'.e)(e.p_n0)] / (4 V^2 k k')
         x [time-ordering bracket]                                  (1)

  three time orderings (seagull last, middle, first) give the bracket
      1/((w+k)(w+k')) + 1/((k+k')(w+k')) + 1/((w+k)(k+k'))
    = 2 (w+k+k') / ((w+k)(w+k')(k+k'))                              (2)
  and  (w+k+k')/((w+k)(w+k')(k+k'))
    = (2/pi) int_0^oo dxi w k k' / ((w^2+xi^2)(k^2+xi^2)(k'^2+xi^2))  (3)
  polarization sums: sum (e.e')^2 = T_ij(k) T_ij(k') = 1 + (k.k')^2   (4)

  With e^2 = 4 pi alpha (Heaviside-Lorentz, hbar = c = 1) this gives
      dE = (16 pi alpha^2 / (3 m^3)) int_0^oo dxi S(xi) Tr[D(xi,rho)^2]  (5)
  S(xi) = sum_n |p_n0|^2 w_n/(w_n^2+xi^2) (velocity-form dipole response),
  D_ij(xi, rho) = FT[(delta_ij - k_i k_j/k^2)/(k^2+xi^2)]
               = delta_ij Y + d_i d_j F,  Y = e^{-xi r}/(4 pi r),
                 F = (1 - e^{-xi r})/(4 pi xi^2 r).                  (6)
  tau(x) = 64 pi^2 rho^2 Tr D^2 at x = xi rho.

  In atomic units, with t = photon (imaginary) energy in units of Z^2 hartree
  and s = Z^2 alpha rho:
      dE - dE^(6) = (4 Z^4/(3 pi^2 rho)) T_ex(s)  [alpha^7 m],
      T_ex(s) = int_0^oo W(t) f(s t) dt,
      W(t) = t S1(t)   (S1 = S for hydrogen, Z = 1, atomic units),
      f(x) = (pi/16) (tau(x) - 6)/x.
  dE^(6) = alpha^2 <p^2>/(4 m^3 rho^2) (the Breit seagull operator).

Run: python helium/derivation/n3/n3_derive.py  (about 1 minute)
Output: n3_derive_output.txt next to this file.
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []


def say(*a):
    s = " ".join(str(v) for v in a)
    print(s)
    OUT.append(s)


x, u, z, eps = sp.symbols("x u z epsilon")
xi, r = sp.symbols("xi r", positive=True)
w, k, kp, X = sp.symbols("w k kp X", positive=True)


# ---------------------------------------------------------------- (4)
def check_polarization_sum():
    th1, ph1, th2, ph2 = sp.symbols("th1 ph1 th2 ph2", real=True)
    n1 = sp.Matrix([sp.sin(th1) * sp.cos(ph1), sp.sin(th1) * sp.sin(ph1), sp.cos(th1)])
    n2 = sp.Matrix([sp.sin(th2) * sp.cos(ph2), sp.sin(th2) * sp.sin(ph2), sp.cos(th2)])
    T1 = sp.eye(3) - n1 * n1.T
    T2 = sp.eye(3) - n2 * n2.T
    s = sum(T1[i, j] * T2[i, j] for i in range(3) for j in range(3))
    d = sp.simplify(sp.expand_trig(s - (1 + n1.dot(n2) ** 2)))
    say("(4) sum_ij T_ij(k)T_ij(k') - (1+(k.k')^2) =", d)
    return d == 0


# ---------------------------------------------------------------- (2), (3)
def check_time_orderings():
    a, b, c = w + k, w + kp, k + kp
    br = 1 / (a * b) + 1 / (c * b) + 1 / (a * c)
    d2 = sp.simplify(br - 2 * (w + k + kp) / (a * b * c))
    say("(2) bracket - 2(w+k+k')/((w+k)(w+k')(k+k')) =", d2)
    # (3): partial fractions in X = xi^2, then int_0^oo dxi/(a^2+xi^2) = pi/(2a)
    integrand = w * k * kp / ((w**2 + X) * (k**2 + X) * (kp**2 + X))
    pf = sp.apart(integrand, X)
    total = 0
    for term in sp.Add.make_args(pf):
        num, den = sp.fraction(sp.factor(term))
        # den = (a^2 + X) times constants
        poly = sp.Poly(den, X)
        assert poly.degree() == 1
        c1, c0 = poly.all_coeffs()
        a2 = c0 / c1
        total += (num / c1) * sp.pi / (2 * sp.sqrt(a2))
    lhs = sp.simplify(2 / sp.pi * total)
    d3 = sp.simplify(lhs - (w + k + kp) / ((w + k) * (w + kp) * (k + kp)))
    say("(3) (2/pi) int dxi wkk'/(...) - (w+k+k')/(...) =", d3)
    return d2 == 0 and d3 == 0


# ---------------------------------------------------------------- (6)
def propagator():
    Y = sp.exp(-xi * r) / (4 * sp.pi * r)
    F = (1 - sp.exp(-xi * r)) / (4 * sp.pi * xi**2 * r)
    Fp = sp.diff(F, r)
    Fpp = sp.diff(F, r, 2)
    Diso = sp.simplify(Y + Fp / r)       # coefficient of delta_ij
    Drr = sp.simplify(Fpp - Fp / r)      # coefficient of rhohat_i rhohat_j
    return Y, F, Diso, Drr


def check_fourier_pairs():
    """Radial forms of the two Fourier transforms used in (6)."""
    kk = sp.symbols("kk", positive=True)
    # FT[1/(k^2+xi^2)](r) = (1/(2 pi^2 r)) int_0^oo k sin(kr)/(k^2+xi^2) dk
    I1 = sp.integrate(kk * sp.sin(kk * r) / (kk**2 + xi**2), (kk, 0, sp.oo))
    d1 = sp.simplify(I1 / (2 * sp.pi**2 * r) - sp.exp(-xi * r) / (4 * sp.pi * r))
    say("FT[1/(k^2+xi^2)] - e^{-xi r}/(4 pi r) =", d1)
    # 1/(k^2(k^2+xi^2)) = (1/xi^2)(1/k^2 - 1/(k^2+xi^2)); FT[1/k^2] = 1/(4 pi r)
    d2 = sp.simplify(sp.apart(1 / (kk**2 * (kk**2 + xi**2)), kk)
                     - (1 / kk**2 - 1 / (kk**2 + xi**2)) / xi**2)
    say("partial fractions of 1/(k^2(k^2+xi^2)) residual =", d2)
    return d1 == 0 and d2 == 0


def check_propagator_numerically(Diso, Drr):
    """D_zz and D_xx for rho along z, from the k-integral directly (mpmath)."""
    mp.mp.dps = 30
    ok = True
    for xv, rv in [(mp.mpf("0.7"), mp.mpf("1.3")), (mp.mpf("2.5"), mp.mpf("0.4"))]:
        # angular integrals: int_{-1}^{1} (1-mu^2) e^{i a mu} dmu = 4 j1(a)/a
        #                    int_{-1}^{1} (1+mu^2)/2 e^{i a mu} dmu = 2 j0(a) - 2 j1(a)/a
        j0 = lambda a: mp.sin(a) / a
        j1 = lambda a: mp.sin(a) / a**2 - mp.cos(a) / a
        fzz = lambda kk: kk**2 / (kk**2 + xv**2) * 4 * j1(kk * rv) / (kk * rv) / (4 * mp.pi**2)
        fxx = lambda kk: kk**2 / (kk**2 + xv**2) * (2 * j0(kk * rv) - 2 * j1(kk * rv) / (kk * rv)) / (4 * mp.pi**2)
        Dzz = mp.quadosc(fzz, [0, mp.inf], omega=rv)
        Dxx = mp.quadosc(fxx, [0, mp.inf], omega=rv)
        iso = sp.N(Diso.subs({xi: sp.Float(str(xv), 30), r: sp.Float(str(rv), 30)}), 25)
        rr = sp.N(Drr.subs({xi: sp.Float(str(xv), 30), r: sp.Float(str(rv), 30)}), 25)
        e1 = abs(Dzz - mp.mpf(str(iso + rr)))
        e2 = abs(Dxx - mp.mpf(str(iso)))
        say(f"  xi={xv}, rho={rv}: D_zz quad {mp.nstr(Dzz, 15)} vs closed {sp.N(iso + rr, 15)} (diff {mp.nstr(e1, 3)});"
            f" D_xx quad {mp.nstr(Dxx, 15)} vs closed {sp.N(iso, 15)} (diff {mp.nstr(e2, 3)})")
        ok = ok and e1 < 1e-12 and e2 < 1e-12
    return ok


def tau_function(Diso, Drr):
    tr = 3 * Diso**2 + 2 * Diso * Drr + Drr**2
    tau = sp.simplify(sp.expand(64 * sp.pi**2 * r**2 * tr).subs(xi, x / r))
    tau = sp.simplify(tau)
    return tau


def mellin_phi(phi_expr):
    """Mellin transform M(z) = int_0^oo u^{z-1} phi(u) du, continued: exponential
    terms give Gamma functions, pure powers give zero (checked numerically)."""
    expr = sp.expand(phi_expr.subs(x, u))
    M = 0
    for term in sp.Add.make_args(expr):
        coeff, rest = term.as_independent(u)
        # rest = u^p * exp(-a u) or u^p
        p = sp.Integer(0)
        a = sp.Integer(0)
        for fac in sp.Mul.make_args(rest):
            if fac.func == sp.exp:
                a += -sp.Poly(fac.args[0], u).coeff_monomial(u)
            elif fac == u:
                p += 1
            elif fac.is_Pow and fac.base == u:
                p += fac.exp
            elif fac == 1:
                pass
            else:
                raise ValueError(fac)
        if a == 0:
            continue  # pure power: zero in the continued sense
        # int u^{z-1+p} e^{-a u} du = Gamma(z+p) a^{-(z+p)}
        M += coeff * sp.gamma(z + p) * a ** (-(z + p))
    return M


def main():
    ok = True
    say("N3 derivation output (sympy", sp.__version__, ", mpmath", mp.__version__, ")")
    say("")
    say("== Photon algebra ==")
    ok &= check_polarization_sum()
    ok &= check_time_orderings()
    ok &= check_fourier_pairs()
    Y, F, Diso, Drr = propagator()
    say("D_iso (coefficient of delta_ij) =", Diso)
    say("D_rr  (coefficient of rhohat rhohat) =", Drr)
    say("numerical check of D against the k-integral (quadosc):")
    ok &= check_propagator_numerically(Diso, Drr)
    tau = tau_function(Diso, Drr)
    say("tau(x) = 64 pi^2 rho^2 Tr D^2 =", tau)
    ser = sp.series(tau, x, 0, 4).removeO()
    say("tau small x:", ser)
    tau0 = sp.limit(tau, x, 0)
    tau1 = sp.limit(sp.diff(tau, x), x, 0)
    tinf = sp.limit(tau * x**4, x, sp.oo)
    say("tau(0) =", tau0, "; tau'(0) =", tau1, "; lim x^4 tau =", tinf)
    ok &= (tau0 == 6) and (tau1 == sp.Rational(-32, 3)) and (tinf == 24)

    # alpha^6 limit: dE6 = (16 pi a^2/3) * (tau(0)/(64 pi^2 rho^2)) * int S = (pi/2)<p^2>
    al, rho, p2 = sp.symbols("alpha rho p2", positive=True)
    dE6 = 16 * sp.pi * al**2 / 3 * tau0 / (64 * sp.pi**2 * rho**2) * sp.pi / 2 * p2
    say("dE^(6) from (5) =", sp.simplify(dE6))
    # Breit seagull operator: e^2 A_1(rho)^2/(2m), A_1 = -(e/(8 pi m rho))(delta + rr) p1
    #  -> (alpha^2/(8 rho^2)) p1 (delta + 3 rr) p1; spherical core: <p_i p_j> = delta_ij p2/3
    M = sp.eye(3) + sp.diag(0, 0, 1)  # delta + rhohat rhohat with rhohat = z
    seag = (4 * sp.pi * al) * (4 * sp.pi * al) / (2 * 64 * sp.pi**2 * rho**2) * (M * M).trace() * p2 / 3
    say("Breit seagull operator, spherical core:", sp.simplify(seag))
    ok &= sp.simplify(dE6 - seag) == 0
    ok &= sp.simplify(dE6 - al**2 * p2 / (4 * rho**2)) == 0

    # prefactor: dE - dE6 = (Z^2 alpha^6/(12 pi rho_B^2)) int dt S1(t) (tau(st)-6)
    #   = (Z^4 alpha^7/(12 pi rho_B)) int dt t S1(t) phi(st),   phi = (tau-6)/x
    #   = (4 Z^4/(3 pi^2 rho_B)) * (pi/16) int dt t S1(t) phi(st)
    Zs, rB = sp.symbols("Z rho_B", positive=True)
    pref = Zs**4 / (12 * sp.pi * rB)
    ratio = sp.simplify(pref / (4 * Zs**4 / (3 * sp.pi**2 * rB)))
    say("ratio of (Z^4/(12 pi rho)) to the model's (4 Z^4/(3 pi^2 rho)):", ratio, "(so f = (pi/16)(tau-6)/x)")
    ok &= ratio == sp.pi / 16

    phi = sp.simplify((tau - 6) / x)
    f = sp.pi / 16 * phi
    say("f(x) = (pi/16)(tau(x)-6)/x =", sp.simplify(f))
    f0 = sp.limit(f, x, 0)
    say("f(0) =", f0, "; large x: f ~ -(3 pi/8)/x + (3 pi/2)/x^5 + exponentially small")

    # small-s constant: T_ex -> (pi/16) * 2 * [ -phi(0)(ln s + L) + C_phi ]
    say("")
    say("== Mellin transform of phi = (tau-6)/x ==")
    Mphi = mellin_phi(phi)
    say("M_phi(z) =", Mphi)
    lau = sp.series(Mphi, z, 0, 1).removeO()
    res0 = sp.simplify(lau.coeff(z, -1))
    Cphi = sp.simplify(sp.expand(lau.coeff(z, 0)))
    say("residue at z=0 (must equal phi(0) = -32/3):", res0)
    say("C_phi (finite part at z=0) =", Cphi, "=", sp.N(Cphi, 20))
    ok &= sp.simplify(res0 + sp.Rational(32, 3)) == 0
    const = sp.simplify(sp.Rational(3, 32) * Cphi)
    target = sp.Rational(11, 10) * sp.log(2) + sp.EulerGamma - sp.Rational(17, 15)
    say("(3/32) C_phi =", const, "=", sp.N(const, 20))
    say("model's 0.2063 = (11/10) ln 2 + gamma - 17/15 =", sp.N(target, 20))
    dconst = sp.simplify(sp.expand(const - target))
    say("difference (exact):", dconst)
    ok &= dconst == 0
    # numerical check of C_phi by direct quadrature
    mp.mp.dps = 40
    # robust numerics: closed form of tau for x >= 0.1 (no cancellation there; at large x
    # tau is evaluated directly, not as phi*x + 6), Taylor series (exact rationals) below
    taun = sp.lambdify(x, tau, "mpmath")
    tau_ser = sp.lambdify(x, sp.series(tau, x, 0, 45).removeO(), "mpmath")
    phi_ser = sp.lambdify(x, sp.series(phi, x, 0, 45).removeO(), "mpmath")
    TAU = lambda t: tau_ser(t) if t < mp.mpf("0.1") else taun(t)
    PH = lambda t: phi_ser(t) if t < mp.mpf("0.1") else (taun(t) - 6) / t
    c_num = mp.quad(lambda t: (PH(t) + mp.mpf(32) / 3) / t, [0, 0.1, 1]) + mp.quad(lambda t: PH(t) / t, [1, 10, mp.inf])
    say("C_phi by quadrature:", mp.nstr(c_num, 25), " difference:", mp.nstr(c_num - mp.mpf(str(sp.N(Cphi, 40))), 3))
    ok &= abs(c_num - mp.mpf(str(sp.N(Cphi, 40)))) < mp.mpf("1e-25")

    # Mellin values used in the small-s and large-s series
    vals = {}
    for zz, label, numint in [
        (sp.Rational(-1, 2), "M_phi(-1/2) = int u^{-3/2}(phi - phi(0)) du",
         lambda: mp.quad(lambda t: (PH(t) + mp.mpf(32) / 3) * t ** mp.mpf(-1.5), [0, 0.1, 1, 10, mp.inf])),
        (sp.Integer(2), "M_phi(2) = int tau du",
         lambda: mp.quad(lambda t: TAU(t), [0, 0.1, 1, 10, mp.inf])),
        (sp.Integer(4), "M_phi(4) = int u^2 tau du",
         lambda: mp.quad(lambda t: TAU(t) * t**2, [0, 0.1, 1, 10, mp.inf])),
        (sp.Integer(6), "M_phi(6) = int (u^4 tau - 24) du",
         lambda: mp.quad(lambda t: TAU(t) * t**4 - 24, [0, 0.1, 1, 10, 60, 200])),  # tail < e^-200
    ]:
        v = sp.simplify(sp.limit(Mphi, z, zz)) if zz.is_integer else sp.simplify(Mphi.subs(z, zz))
        n = numint()
        say(f"{label}: exact {v} = {sp.N(v, 20)}; quadrature {mp.nstr(n, 20)}; diff {mp.nstr(n - mp.mpf(str(sp.N(v, 40))), 3)}")
        ok &= abs(n - mp.mpf(str(sp.N(v, 40)))) < mp.mpf("1e-20")
        vals[str(zz)] = v

    say("")
    say("== Large-k tail of the 1s velocity response (Born term, exact tail of psi(p)) ==")
    # J0(k) = (32/pi) int_0^oo p^4 (1+p^2)^-4 (p^2/2 + k)^-1 dp.  Non-analytic term from
    # the p^-4 tail: int_0^oo p^-4/(p^2/2+k) dp (continued) = (2k)^{-3/2} k^{-1} int q^-4/(1+q^2) dq
    q, aa = sp.symbols("q a", positive=True)
    mel = sp.pi / 2 / sp.sin(sp.pi * aa / 2)    # int_0^oo q^{a-1}/(1+q^2) dq, 0<a<2
    chk = sp.integrate(q ** (sp.Rational(1, 2) - 1) / (1 + q**2), (q, 0, sp.oo))
    say("check of the Mellin formula at a=1/2:", sp.simplify(chk - mel.subs(aa, sp.Rational(1, 2))))
    cont = mel.subs(aa, -3)
    b52 = sp.simplify(sp.Rational(32, 1) / sp.pi * cont * 2 ** sp.Rational(-3, 2))
    say("coefficient b of k^{-5/2} in J(k):", b52, "=", sp.N(b52))
    a32 = sp.simplify(b52 * sp.cos(sp.Rational(5, 4) * sp.pi))
    say("W(t) = t Re J(it) -> 2/t + a t^{-3/2}, a = b cos(5 pi/4) =", a32)
    ok &= a32 == -4
    c12 = sp.simplify(sp.pi / 16 * a32 * vals["-1/2"])
    say("small-s: T_ex - Phi_7 -> c s^{1/2}, c = (pi/16) a M_phi(-1/2) =", c12, "=", sp.N(c12, 20))

    say("")
    say("ALL CHECKS PASS" if ok else "SOME CHECK FAILED")
    with open(os.path.join(HERE, "n3_derive_output.txt"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
