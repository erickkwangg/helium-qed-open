#!/usr/bin/env python3
"""Task N6c (blind checker), step 1a: the energy of one core excitation, from the printed potential alone.

Source (transcribed by this checker from the LaTeX source of arXiv:1007.1440v1, J. F. Babb,
"Casimir effects in atomic, molecular, and optical physics"; equation labelled `ION-ALL`, with the
definitions of F(k) right after it and of I(x) after the label `CP-trig`):

    V_IonEl(r) = (e^2/pi) lambda_C lim_{mu->0} int_0^oo dk e^{-mu k} k^4 F(k) I(kr),
    F(k)       = sum_u f_u / [E_u0 (E_u0 + E_k)],
    I(x)       = sin(2x)(x^-2 - 5x^-4 + 3x^-6) + cos(2x)(2x^-3 - 6x^-5).

Atomic units (e = hbar = m = 1, c = 1/alpha, so lambda_C = hbar/(m c) = alpha and E_k = c k = k/alpha).
For one excitation (energy w, oscillator strength f) the substitution k = w alpha t gives

    V_w(R) = (f w^3 alpha^6 / pi) J(x),   x = w R / c = w alpha R,
    J(x)   = lim_{mu->0} int_0^oo dt e^{-mu t} t^4 I(x t) / (1 + t).

Method (all exact steps in SymPy):
  1. Mellin transform of I: Itil(s) = int_0^oo y^(s-1) I(y) dy, term by term from
     int y^(s-1) sin(2y) dy = Gamma(s) sin(pi s/2) / 2^s and the cos analogue. I(y) = (22/15)/y + O(y)
     at small y and ~ sin(2y)/y^2 at large y, so the integral converges for 1 < Re s < 3; the Abel limit
     (mu -> 0) of the moments int y^n e^{-mu y} I(y) dy is the analytic continuation Itil(n + 1).
  2. t^4/(1+t) = t^3 - t^2 + t - t/(1+t), so
        J(x) = M3/x^4 - M2/x^3 + M1/x^2 - L(x),  M_n = Itil(n+1),  L(x) = int_0^oo t I(xt)/(1+t) dt,
     and L converges absolutely; its Mellin transform is Ltil(s) = Itil(s) pi / sin(pi(2 - s)), 1 < Re s < 2.
  3. Small x: residues of x^-s Ltil(s) at s = 1, 0, -1, ... (double poles where Itil has a pole: s odd).
     Large x: residues at s = 2, 3, ...; the far zone of J is sum_{n>=5} (-1)^(n+1) Itil(n) x^-n.
  4. The alpha^7 term summed over the spectrum: S(2) = sum f w^2 = 4 Z^4/3 (computed in n6c_fold.py from the
     oscillator strengths) and ln k0 = sum f w^2 ln w / S(2); the constant is compared with
     ln 2 + gamma - 193/165 (the value the task quotes).
Checks (numerical, mpmath): Itil against direct quadrature in its strip; J from the series against the
far-zone series where both converge; J against the printed k-integral itself with the Abel factor
(several mu, extrapolated to 0); J against the imaginary-frequency form quoted in claim P-054(a).

Output: n6c_kernel_output.txt and n6c_kernel.json (exact coefficients as strings, series data).
Exploratory (DEVIATIONS.md D-010). Numbers from quadrature are estimates; the series coefficients are exact.
"""

import json
import pathlib
import sys

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


s, y, x, t, eps = sp.symbols("s y x t epsilon")

# ---------------------------------------------------------------------------------------------
# 0. The printed I(x) (transcription) and the per-excitation substitution
# ---------------------------------------------------------------------------------------------
SIN_TERMS = [(1, 2), (-5, 4), (3, 6)]   # sin(2y) * c * y^-k
COS_TERMS = [(2, 3), (-6, 5)]           # cos(2y) * c * y^-k
I_expr = sum(c * sp.sin(2 * y) * y**-k for c, k in SIN_TERMS) + sum(c * sp.cos(2 * y) * y**-k for c, k in COS_TERMS)

say("N6c step 1a: per-excitation function from arXiv:1007.1440v1 eq. ION-ALL (checker's transcription)")
say("I(y) =", I_expr)

# substitution k = w alpha t in (alpha/pi) k^4 f/(w (w + k/alpha)) I(kR) dk
w, al, R, f, k = sp.symbols("w alpha R f k", positive=True)
integrand_k = (al / sp.pi) * k**4 * f / (w * (w + k / al))
integrand_t = sp.simplify(integrand_k.subs(k, w * al * t) * w * al)  # dk = w alpha dt
target = f * w**3 * al**6 / sp.pi * t**4 / (1 + t)
assert sp.simplify(integrand_t - target) == 0
say("Substitution k = w*alpha*t: (alpha/pi) k^4 f/(w(w+k/alpha)) dk = (f w^3 alpha^6/pi) t^4/(1+t) dt  [SymPy: exact]")
say("and kR = (w alpha R) t = x t, so V_w(R) = (f w^3 alpha^6/pi) J(x), J(x) = Abel-lim int t^4 I(xt)/(1+t) dt")

# small-y expansion of I
ser = sp.series(I_expr, y, 0, 8).removeO()
ser = sp.expand(ser)
say("I(y) small-y series:", ser)
res_I_at_1 = ser.coeff(y, -1)
assert res_I_at_1 == sp.Rational(22, 15)
for p in range(-6, 0):
    if p != -1:
        assert ser.coeff(y, p) == 0
say("  -> I(y) = (22/15)/y + odd powers of y: Itil(s) has simple poles at s = 1, -1, -3, ... only")

# ---------------------------------------------------------------------------------------------
# 1. Mellin transform of I
# ---------------------------------------------------------------------------------------------
def mellin_I(sv):
    tot = 0
    for c, kk in SIN_TERMS:
        tot += c * sp.gamma(sv - kk) * sp.sin(sp.pi * (sv - kk) / 2) * 2 ** (kk - sv)
    for c, kk in COS_TERMS:
        tot += c * sp.gamma(sv - kk) * sp.cos(sp.pi * (sv - kk) / 2) * 2 ** (kk - sv)
    return tot


Itil = mellin_I(s)
# reduce to Gamma(s-6) * 2^-s * [P1 sin(pi s/2) + P2 cos(pi s/2)]
Itil_red = sp.simplify(sp.expand_func(sp.gammasimp(Itil / sp.gamma(s - 6))))
Itil_red = sp.expand(sp.expand_trig(sp.simplify(Itil_red * 2**s)))
say("Itil(s) = Gamma(s-6) 2^-s * [", sp.collect(Itil_red, [sp.sin(sp.pi * s / 2), sp.cos(sp.pi * s / 2)]), "]")


def Itil_limit(s0):
    """Exact value (finite part if pole) of Itil at an integer s0, via Laurent series."""
    e = Itil.subs(s, s0 + eps)
    srs = sp.series(e, eps, 0, 2).removeO()
    srs = sp.expand(sp.simplify(srs))
    pole = sp.simplify(srs.coeff(eps, -1))
    fin = sp.simplify(srs.coeff(eps, 0))
    return sp.nsimplify(pole) if pole.is_Rational else pole, sp.simplify(fin)


exact = {}
for n_ in (2, 3, 4, 5, 6, 7):
    pole, fin = Itil_limit(n_)
    assert pole == 0, (n_, pole)
    exact[n_] = fin
    say(f"Itil({n_}) = {fin}  = {sp.N(fin, 20)}")

M1, M2, M3 = exact[2], exact[3], exact[4]
assert sp.simplify(M3 - sp.pi / 2) == 0 and sp.simplify(M2 - sp.Rational(7, 6)) == 0 and sp.simplify(M1 - sp.pi / 2) == 0
say("Near zone (exact): J(x) = (pi/2)/x^4 - (7/6)/x^3 + (pi/2)/x^2 - L(x)")
say("  alpha^4 term: V = (f w^3 a^6/pi)(pi/2)/x^4 = f alpha^2/(2 w R^4); summed with S(-1) = 2/Z^2: alpha^2/(Z^2 R^4)")
say("  alpha^5 term: -(7/6)(f/pi) alpha^3/R^3; summed with S(0) = 1: -(7/(6 pi)) alpha^3/R^3")
say("  alpha^6 term: (f w alpha^4)/(2 R^2); summed with S(1) = 2Z^2/3: Z^2 alpha^4/(3 R^2)")

# Laurent of Itil at s = 1
pole1, fin1 = Itil_limit(1)
assert pole1 == sp.Rational(22, 15)
say(f"Itil(s) near s = 1: (22/15)/(s-1) + {sp.simplify(fin1)} + O(s-1)")
# alpha^7 term: J ⊃ x^-1 [(22/15) ln x - fin1]
const = sp.simplify(-sp.Rational(15, 22) * fin1)
say("alpha^7 term per excitation: J ⊃ [(22/15) ln x - Itil_reg(1)]/x, i.e.")
say("  V_w ⊃ (22/15) (f w^2 alpha^5/(pi R)) [ln(w alpha R) + c7],  c7 = -(15/22) Itil_reg(1) =", const)
c7_minus = sp.nsimplify(sp.simplify(const - sp.log(2) - sp.EulerGamma))
say("  c7 - ln 2 - gamma =", c7_minus, " (task quotes -193/165)")
assert sp.simplify(const - sp.log(2) - sp.EulerGamma + sp.Rational(193, 165)) == 0
say("  -> after the sum over the spectrum: (88 Z^4/(45 pi R)) [ln(2 alpha R) + gamma - 193/165 + ln k0] alpha^7 m")
say("     with S(2) = 4Z^4/3 and ln k0 = sum f w^2 ln w / S(2) (w in hartree). [exact; S(2) checked in n6c_fold.py]")

# far zone: J ~ sum_{n>=5} (-1)^(n+1) Itil(n) x^-n
far = {5: exact[5], 6: -exact[6], 7: exact[7]}
say("Far zone (exact): J(x) ~ " + " ".join(f"+ ({sp.simplify(far[n_])})/x^{n_}" for n_ in (5, 6, 7)))
say("  V_w far zone: (f alpha/(pi w^2 R^5)) Itil(5) - (f/(pi w^3 R^6)) Itil(6) + (f/(pi alpha w^4 R^7)) Itil(7)")
say("   = ", sp.simplify(exact[5] / sp.pi), "alpha f/(w^2 R^5)",
    sp.simplify(-exact[6] / sp.pi), "f/(w^3 R^6)", "+", sp.simplify(exact[7] / sp.pi), "f c/(w^4 R^7)")
assert sp.simplify(exact[5] / sp.pi - sp.Rational(11, 4) / sp.pi) == 0
say("  first term: (11/(4 pi)) alpha alpha_d/R^5 per excitation (alpha_d = f/w^2), as printed (label ION-LONG)")

# ---------------------------------------------------------------------------------------------
# 2. numerics: series coefficients of the beyond-alpha^7 part J_rem(x) = J(x) - (alpha^4..alpha^7 terms)
# ---------------------------------------------------------------------------------------------
mp.mp.dps = 60
TERMS_SIN = SIN_TERMS
TERMS_COS = COS_TERMS


def Itil_mp(sv):
    sv = mp.mpf(sv) if not isinstance(sv, mp.mpc) else sv
    tot = 0
    for c, kk in TERMS_SIN:
        tot += c * mp.gamma(sv - kk) * mp.sin(mp.pi * (sv - kk) / 2) * mp.power(2, kk - sv)
    for c, kk in TERMS_COS:
        tot += c * mp.gamma(sv - kk) * mp.cos(mp.pi * (sv - kk) / 2) * mp.power(2, kk - sv)
    return tot


def Itil_fin(s0, h=mp.mpf("1e-40")):
    """Finite part at s0 (symmetric average kills the simple pole)."""
    with mp.workdps(200):
        return (Itil_mp(mp.mpf(s0) + h) + Itil_mp(mp.mpf(s0) - h)) / 2


def Itil_res(s0, h=mp.mpf("1e-40")):
    with mp.workdps(200):
        return (Itil_mp(mp.mpf(s0) + h) - Itil_mp(mp.mpf(s0) - h)) * h / 2


# I(y) series coefficients a_m (y^m, m odd >= 1) from SymPy, as residues of Itil at s = -m (check)
NSER = 140
ser_big = sp.expand(sp.series(I_expr, y, 0, NSER + 2).removeO())

P_coef, Q_coef = [], []   # J_rem(x) = sum_m x^m (P_m + Q_m ln x)
for m_ in range(0, NSER + 1):
    s0 = -m_
    if m_ % 2 == 0:
        val = Itil_fin(s0)          # Itil analytic at even s0 (no y^even terms)
        # residue of x^-s Ltil at s0: sigma = -(-1)^s0 = -1 -> -x^m Itil(s0); J_rem = -sum residues
        P_coef.append(+val)
        Q_coef.append(mp.mpf(0))
    else:
        a_m = mp.mpf(sp.Rational(ser_big.coeff(y, m_)))
        fin = Itil_fin(s0)
        # sigma = +1: residue x^m [fin - a_m ln x]; J_rem gets minus that
        P_coef.append(-fin)
        Q_coef.append(+a_m)
# check residues of Itil at the first odd negative points equal the y-series coefficients
for m_ in (1, 3, 5):
    a_m = mp.mpf(sp.Rational(ser_big.coeff(y, m_)))
    assert abs(Itil_res(-m_) - a_m) < mp.mpf("1e-40") * (1 + abs(a_m)), m_

fin1_mp = Itil_fin(1)
assert abs(fin1_mp - mp.mpf(sp.N(fin1, 80))) < mp.mpf("1e-50")


def J_rem_series(xv):
    xv = mp.mpf(xv)
    lx = mp.log(xv)
    tot = mp.mpf(0)
    xp = mp.mpf(1)
    for m_ in range(NSER + 1):
        tot += xp * (P_coef[m_] + Q_coef[m_] * lx)
        xp *= xv
    return tot


def alpha47_terms(xv):
    xv = mp.mpf(xv)
    return (mp.pi / 2) / xv**4 - mp.mpf(7) / 6 / xv**3 + (mp.pi / 2) / xv**2 + (mp.mpf(22) / 15 * mp.log(xv) - fin1_mp) / xv


ITIL_INT = {}


def J_far(xv, nmax=None):
    """Far-zone (asymptotic) series of J, truncated at the smallest term.

    Itil(n) = 0 exactly for even n >= 8 (sin(pi n/2) = 0, Gamma finite), so only nonzero terms are
    compared when deciding where to stop (a first version stopped at the zero n = 8 term: bug, fixed).
    """
    xv = mp.mpf(xv)
    tot = mp.mpf(0)
    prev = None
    for n_ in range(5, 400):
        if n_ not in ITIL_INT:
            ITIL_INT[n_] = Itil_fin(n_)
            if n_ >= 8 and n_ % 2 == 0:
                assert abs(ITIL_INT[n_]) < mp.mpf("1e-60") * mp.gamma(n_ - 6) * n_**4  # exact zero, see docstring
                ITIL_INT[n_] = mp.mpf(0)
        if ITIL_INT[n_] == 0:
            continue
        term = (-1) ** (n_ + 1) * ITIL_INT[n_] / xv**n_
        if prev is not None and abs(term) > abs(prev):
            break
        tot += term
        prev = term
        if abs(term) < mp.mpf(10) ** (-45) * abs(tot):
            break
    return tot


def J_full(xv):
    xv = mp.mpf(xv)
    if xv <= 16:
        return J_rem_series(xv) + alpha47_terms(xv)
    return J_far(xv)


def J_rem(xv):
    xv = mp.mpf(xv)
    if xv <= 16:
        return J_rem_series(xv)
    return J_far(xv) - alpha47_terms(xv)


say("")
say("Beyond-alpha^7 part per excitation, J_rem(x) = sum_m x^m (P_m + Q_m ln x), small x:")
for m_ in range(0, 4):
    say(f"  m = {m_}: P = {mp.nstr(P_coef[m_], 20)}, Q = {mp.nstr(Q_coef[m_], 20)}")
c0_exact = sp.simplify(Itil_limit(0)[1])
say("  leading constant P_0 = Itil(0) =", c0_exact, "=", sp.N(c0_exact, 20))
assert abs(mp.mpf(sp.N(c0_exact, 70)) - P_coef[0]) < mp.mpf("1e-45")
a1 = sp.Rational(ser_big.coeff(y, 1))
say("  x ln x coefficient Q_1 = a_1 (coefficient of y in I(y)) =", a1)

# check: series and far zone agree in the overlap
say("")
say("Check: small-x series against far-zone series (both at 60 digits)")
for xv in (12, 15, 20):
    with mp.workdps(90):
        a = J_rem_series(xv) + alpha47_terms(xv)
        b = J_far(xv)
    say(f"  x = {xv}: series {mp.nstr(a, 25)}  far {mp.nstr(b, 25)}  diff {mp.nstr(a - b, 3)}")
    # the far-zone series is asymptotic: its error at x = 12 is about its smallest term (~1e-13); J_rem is O(0.1-1)
    assert abs(a - b) < mp.mpf("2e-13")

# check: Itil against direct quadrature in its strip
say("Check: Itil(s) against direct quadrature of int y^(s-1) I(y) dy")


def I_mp(yv):
    yv = mp.mpf(yv)
    if yv < mp.mpf("0.5"):
        # series (avoid cancellation)
        return sum(mp.mpf(sp.Rational(ser_big.coeff(y, p))) * yv**p for p in range(-1, 40, 2))
    s2, c2 = mp.sin(2 * yv), mp.cos(2 * yv)
    return s2 * (yv**-2 - 5 * yv**-4 + 3 * yv**-6) + c2 * (2 * yv**-3 - 6 * yv**-5)


with mp.workdps(30):
    for sv in (mp.mpf("1.5"), mp.mpf("2.25")):
        direct = mp.quad(lambda yy: yy ** (sv - 1) * I_mp(yy), [0, 0.5, 2]) + \
            mp.quadosc(lambda yy: yy ** (sv - 1) * I_mp(yy), [2, mp.inf], period=mp.pi)
        say(f"  s = {sv}: Mellin {mp.nstr(Itil_mp(sv), 15)}  quadrature {mp.nstr(direct, 15)}")
        assert abs(direct - Itil_mp(sv)) < mp.mpf("1e-10")

# check: J against the printed k-integral with the Abel factor (mu -> 0 by extrapolation)
say("Check: J(x) against the printed integral int_0^oo e^{-mu t} t^4 I(xt)/(1+t) dt, mu -> 0")


def J_abel(xv, mu):
    xv, mu = mp.mpf(xv), mp.mpf(mu)
    T = 55 / mu
    per = mp.pi / xv
    pts = [0] + [per * (j + 1) for j in range(int(T / per))]
    pts = [p for p in pts if p < T] + [T]
    # integrate panel by panel
    tot = mp.mpf(0)
    g = lambda tt: mp.exp(-mu * tt) * tt**4 * I_mp(xv * tt) / (1 + tt)
    for a_, b_ in zip(pts[:-1], pts[1:]):
        tot += mp.quad(g, [a_, b_])
    return tot


with mp.workdps(20):
    for xv in (mp.mpf("0.5"), mp.mpf(2)):
        mus = [mp.mpf("0.08"), mp.mpf("0.04"), mp.mpf("0.02"), mp.mpf("0.01")]
        vals = [J_abel(xv, mu) for mu in mus]
        # values are smooth in mu on the scale 2x: cubic (4-point Lagrange) extrapolation to mu = 0
        ext = mp.polyfit if False else None
        # Lagrange extrapolation to 0
        L0 = 0
        for i_, (mi, vi) in enumerate(zip(mus, vals)):
            li = mp.mpf(1)
            for j_, mj in enumerate(mus):
                if j_ != i_:
                    li *= (0 - mj) / (mi - mj)
            L0 += li * vi
        ref = J_full(xv)
        say(f"  x = {xv}: Abel mu = 0.08, 0.04, 0.02, 0.01: {[mp.nstr(v, 10) for v in vals]} -> {mp.nstr(L0, 10)};"
            f" Mellin {mp.nstr(ref, 12)}; rel diff {mp.nstr((L0 - ref) / ref, 2)}")
        assert abs(L0 - ref) < mp.mpf("1e-4") * abs(ref)

# check: J against the imaginary-frequency form quoted in claim P-054(a) (per oscillator)
say("Check: J(x) against P-054(a)'s form E = -(1/(pi R^6)) int dxi alpha_A(i xi) xi^-2 [e^-2u P(u) - 3], u = xi R/c")


def J_imag(xv):
    # E_w = -(f/(pi R^6 w^3)) int dt [e^{-2xt}P(xt) - 3]/(t^2 (1+t^2)); V_w = (f w^3 a^6/pi) J -> J = -g(x)/x^6
    xv = mp.mpf(xv)

    def br(u):
        if u < mp.mpf("0.05"):
            # Taylor series of e^{-2u}P(u) - 3 (avoids cancellation)
            return sum(cf * u**j for j, cf in enumerate(TAY))
        return mp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3

    g = mp.quad(lambda tt: br(xv * tt) / (tt**2 * (1 + tt**2)), [0, 1 / xv, 1, mp.inf])
    return -g / xv**6


with mp.workdps(40):
    TAY = mp.taylor(lambda uu: mp.exp(-2 * uu) * (uu**4 + 2 * uu**3 + 5 * uu**2 + 6 * uu + 3) - 3, 0, 40)
    for xv in (mp.mpf("0.01"), mp.mpf("0.3"), mp.mpf(3), mp.mpf(30)):
        a = J_imag(xv)
        b = J_full(xv)
        say(f"  x = {xv}: imaginary-axis form {mp.nstr(a, 18)}  Mellin {mp.nstr(b, 18)}  rel {mp.nstr((a - b) / b, 2)}")
        assert abs(a - b) < mp.mpf("1e-15") * abs(b)

# table of J_rem for the record
say("")
say("J_rem(x) (beyond alpha^7, per excitation, in units of f w^3 alpha^6/pi):")
TAB = {}
for xv in ("1e-4", "1e-3", "0.01", "0.1", "0.3", "1", "3", "10", "30", "100", "1000"):
    v = J_rem(mp.mpf(xv))
    TAB[xv] = mp.nstr(v, 20)
    say(f"  x = {xv}: {mp.nstr(v, 16)}")

data = {
    "source": "arXiv:1007.1440v1 eq. ION-ALL, F(k) after it, I(x) after CP-trig (checker's transcription)",
    "J_near_exact": {"x^-4": str(M3), "x^-3": str(-M2), "x^-2": str(M1),
                     "x^-1 ln x": "22/15", "x^-1": str(sp.simplify(-fin1))},
    "alpha7_constant_c7": str(const),
    "c7_minus_ln2_minus_gamma": str(c7_minus),
    "far_zone_exact": {f"x^-{n_}": str(sp.simplify(far[n_])) for n_ in (5, 6, 7)},
    "J_rem_series_P": [mp.nstr(v, 40) for v in P_coef],
    "J_rem_series_Q": [mp.nstr(v, 40) for v in Q_coef],
    "J_rem_const_exact": str(c0_exact),
    "J_rem_table": TAB,
    "Itil_reg_1": mp.nstr(fin1_mp, 40),
}
(HERE / "n6c_kernel.json").write_text(json.dumps(data, indent=1))
(HERE / "n6c_kernel_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_kernel.json and n6c_kernel_output.txt")
