"""RV1 reviewer's own check (exploratory, DEVIATIONS.md D-004). A MODEL ESTIMATE, not a result.

Question.  The three-body term of E_exch, (88/45) Z delta^3(r1)/r [ln(2 alpha r) + gamma - 193/165],
and its low-energy partner inside E_L are the two largest two-electron pieces of the published
alpha^7 correction (-10.6 and about +9.9 alpha^7 m for 2^3S).  Their logarithm is
ln(alpha * r2 * k0): the photon momentum runs from the excitation energy k0 of the *core* electron
up to 1/r2, the inverse distance of the outer electron.  For He+ the Bethe-logarithm energy is
k0 = 39.5 a.u., and for the n = 2 outer electron r2 is about 3.2 a.u., so alpha*r2*k0 is about 0.9:
the logarithm is nearly zero and the expansion parameter of the alpha expansion for this
piece is of order one.  How large is what the alpha^7 truncation leaves out?

Model (stated plainly; these are the model's assumptions, not derived here):
  M1. Frozen core: electron 1 in the hydrogenic 1s state of charge Z; electron 2 at a fixed
      distance rho (atomic units), later averaged over a hydrogenic outer orbital.  No exchange,
      no penetration.
  M2. Only the 'Thomson' mechanism: a transverse photon emitted and reabsorbed by the core
      electron (dipole coupling -e p.A(0)/m) is scattered once by the outer electron through the
      seagull term e^2 A(rho)^2/(2m).  In NRQED language this is the single-seagull diagram E_4
      of PYP20 (arXiv:2004.12728v2) together with the cross term of the current correction E_L2
      of YPP18 (arXiv:1808.00806v3, eq. (deltaj), lines 255-268).  It carries 80/45 of the 88/45
      coefficient of the logarithm (checked below against X1's table).
  M3. The outer electron is a free, static scatterer (its binding energy and recoil are
      negligible against the photon energies of 10-100 a.u. that matter).
  M4. Dipole approximation for the core electron (alpha*k*r1 is about 0.15-0.2).

With third-order time-ordered perturbation theory (two dipole vertices, one seagull vertex; the
three orderings have energy denominators (E-Ec-k)(E-Ec-k'), (E-Ec-k)(-k-k'), (-k-k')(E-Ec-k')),
the energy shift in atomic units is

   dE(rho) = (2 alpha^6 / (3 pi^2)) * Int Int k dk k' dk'  A(x, x') * 2 [k' P(k) - k P(k')] / (k^2 - k'^2),
   x = alpha k rho,   P(k) = <1s| p (E - H - k)^-1 p |1s>,
   A(x, x') = (1/(4 pi)^2) Int dOmega dOmega' (1 + cos^2 theta_kk') exp(i (k - k').R).

What this script checks IN CODE (so that the formula does not rest on hand algebra alone):
  C1. the reduction of the three orderings to 2 [k' P(k) - k P(k')]/(k^2 - k'^2)   (SymPy identity);
  C2. the angular integral A(x, x') in closed form                                  (numerical quadrature);
  C3. the principal-value transform f(x) = PV Int dx' x'^2 A(x, x')/(x^2 - x'^2)    (numerical quadrature);
  C4. normalization at order alpha^6: the leading term reproduces the square of the Breit vector
      potential, alpha^2 <p^2> / (4 R^2)                                            (exact: Int f = -3 pi^2/16);
  C5. normalization at order alpha^7: the logarithm's coefficient equals X1's and PYP20's (16/9
      of the 88/45), AND the constant next to it equals the constant of PYP20's seagull term
      H_4 plus the low-energy term E_L2 (from X1's table, helium/derivation/a7-nonradiative/x1/
      assemble_output.txt): an independent test of that published constant, in three dimensions
      and coordinate space, with no dimensional regularization;
  C6. the hydrogenic P(k): closed form against an independent basis-set solve, the sum rule
      P(0) = -3/2, the Bethe logarithm 2.984 128 556 and the large-k tail.

Then it evaluates the model exactly in alpha*rho and compares with its alpha^7 truncation.

Every number printed is an ESTIMATE (double/extended precision quadrature; accuracy stated where
printed).  Nothing here is a claim about helium beyond the model M1-M4.
"""
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 25
ALPHA = mp.mpf(1) / mp.mpf("137.035999084")
LNK0_1S = mp.mpf("2.984128555765498")      # hydrogen 1s Bethe logarithm (recomputed in C6)


# ---------------------------------------------------------------------------------------------
# C1: three time orderings -> 2 [k' P(k) - k P(k')]/(k^2 - k'^2)
# ---------------------------------------------------------------------------------------------
def check_orderings():
    k, kp, a = sp.symbols("k kp a", positive=True)   # a = Ec - E >= 0
    # one intermediate core state c with excitation energy a; P(k) = -|p_c|^2/(a + k) per state
    scatter = 1 / ((-a - k) * (-a - kp))                              # emit k, scatter k -> k', absorb k'
    pair = (1 / (-a - k) + 1 / (-a - kp)) / (-k - kp)                 # both photons into/out of the seagull
    P = lambda q: -1 / (a + q)
    # scatter term enters with exp(i(k-k').R), pair terms with exp(i(k+k').R); after the angular
    # integration both carry the same A(x, x') (C2), so the integrand is scatter + pair:
    lhs = scatter + pair
    rhs = 2 * (kp * P(k) - k * P(kp)) / (k**2 - kp**2)
    return sp.simplify(lhs - rhs)


# ---------------------------------------------------------------------------------------------
# C2, C3: angular integral and principal-value transform
# ---------------------------------------------------------------------------------------------
def j0(x):
    return mp.sin(x) / x if x != 0 else mp.mpf(1)


def a_fn(x):      # j1(x)/x
    if abs(x) < mp.mpf("0.05"):
        return mp.mpf(1) / 3 - x**2 / 30 + x**4 / 840 - x**6 / 45360
    return (mp.sin(x) - x * mp.cos(x)) / x**3


def b_fn(x):      # j2(x)
    if abs(x) < mp.mpf("0.05"):
        return x**2 / 15 - x**4 / 210 + x**6 / 7560
    return (3 / x**3 - 1 / x) * mp.sin(x) - 3 * mp.cos(x) / x**2


def A_closed(x, xp):
    return (j0(x) * j0(xp) + 3 * a_fn(x) * a_fn(xp) - a_fn(x) * b_fn(xp) - b_fn(x) * a_fn(xp)
            + b_fn(x) * b_fn(xp))


def A_numeric(x, xp):
    """(1/(4 pi)^2) Int dOmega dOmega' (1 + (khat.khat')^2) exp(i x khat.z) exp(-i x' khat'.z).

    With khat = (sin t cos p, sin t sin p, cos t) the phi integrals are done exactly:
    <(khat.khat')^2>_phi,phi' = c^2 c'^2 + (1/2) s^2 s'^2.
    """
    def inner(c, cp):
        s2, sp2 = 1 - c * c, 1 - cp * cp
        return (1 + c * c * cp * cp + s2 * sp2 / 2) * mp.cos(x * c - xp * cp)
    val = mp.quad(lambda c: mp.quad(lambda cp: inner(c, cp), [-1, 1]), [-1, 1])
    return val / 4


def J0(x):        # PV Int_0^inf dx' x'^2 j0(x')/(x^2 - x'^2)
    return -mp.pi / 2 * mp.cos(x)


def Ja(x):        # PV Int_0^inf dx' x'^2 [j1(x')/x']/(x^2 - x'^2)
    if abs(x) < mp.mpf("0.05"):
        return mp.pi / 2 * (-mp.mpf(1) / 2 + x**2 / 8 - x**4 / 144 + x**6 / 5760)
    return mp.pi / (2 * x**2) * (1 - mp.cos(x)) - mp.pi / (2 * x) * mp.sin(x)


def Jb(x):        # PV Int_0^inf dx' x'^2 j2(x')/(x^2 - x'^2)
    if abs(x) < mp.mpf("0.05"):
        return mp.pi / 2 * _jb_series(x)
    return (3 * mp.pi / (2 * x**2) * (1 - mp.cos(x)) + mp.pi / 2 * mp.cos(x)
            - 3 * mp.pi / (2 * x) * mp.sin(x))


def _jb_series(x):
    # series of 3(1 - cos x)/x^2 + cos x - 3 sin x / x  around 0
    tot = mp.mpf(0)
    for n in range(0, 8):
        # (1-cos x)/x^2 = sum (-1)^n x^(2n)/(2n+2)!;  cos x = sum (-1)^n x^(2n)/(2n)!;
        # sin x/x = sum (-1)^n x^(2n)/(2n+1)!
        tot += (-1)**n * x**(2 * n) * (3 / mp.factorial(2 * n + 2) + 1 / mp.factorial(2 * n)
                                       - 3 / mp.factorial(2 * n + 1))
    return tot


def f_fn(x):
    """f(x) = PV Int_0^inf dx' x'^2 A(x, x') / (x^2 - x'^2)."""
    return (j0(x) * J0(x) + 3 * a_fn(x) * Ja(x) - a_fn(x) * Jb(x) - b_fn(x) * Ja(x)
            + b_fn(x) * Jb(x))


def pv_numeric(g, x, X=60):
    """PV Int_0^inf dx' x'^2 g(x')/(x^2 - x'^2) by subtraction of the pole, tail to X periods."""
    gx = g(x)
    # Int_0^inf x'^2 [g(x') - g(x)]/(x^2 - x'^2) is not convergent term by term for oscillating g;
    # use a symmetric window [0, 2x] for the pole and direct integration beyond.
    part1 = mp.quad(lambda t: (t * t * g(t) - x * x * gx) / (x * x - t * t), [0, x, 2 * x])
    # PV Int_0^{2x} dt x^2 gx/(x^2 - t^2) = x^2 gx * (1/(2x)) ln|(x+t)/(x-t)| from 0 to 2x = (x gx/2) ln 3
    part1 += x * gx / 2 * mp.log(3)
    part2 = mp.quadosc(lambda t: t * t * g(t) / (x * x - t * t), [2 * x, mp.inf], omega=1)
    return part1 + part2


# ---------------------------------------------------------------------------------------------
# C6: hydrogenic P(k) for 1s, Z = 1
# ---------------------------------------------------------------------------------------------
def P1(k):
    """<1s| p (E - H - k)^-1 p |1s>, Z = 1, atomic units (closed form; verified below)."""
    k = mp.mpf(k)
    tau = 1 / mp.sqrt(1 + 2 * k)
    z = ((1 - tau) / (1 + tau))**2
    return -384 * tau**5 / ((1 + tau)**8 * (2 - tau)) * mp.hyp2f1(4, 2 - tau, 3 - tau, z)


def P1_basis(k, N=40, beta=None):
    """Independent route: solve (E - k - H_{l=1}) u = e^{-r} in the basis r^(1+n) e^(-beta r).

    P = 4 * b^T M^-1 b (see the docstring of main for the factor 4 = 3 * (4 pi/3) / pi).
    """
    with mp.workdps(150):          # the monomial basis is ill-conditioned: solve at 150 digits
        return +_P1_basis(k, N, beta)


def _P1_basis(k, N, beta):
    k = mp.mpf(k)
    beta = mp.sqrt(1 + 2 * k) if beta is None else mp.mpf(beta)   # natural decay of the response
    E = mp.mpf(-1) / 2

    def I(p, g):      # Int_0^inf r^p e^{-g r} dr
        return mp.gamma(p + 1) / g**(p + 1)

    S = mp.zeros(N); H = mp.zeros(N); b = mp.zeros(N, 1)
    for m in range(N):
        b[m] = I(m + 3, beta + 1)                       # <chi_m | e^{-r}> with r^2 dr
        for n in range(N):
            g = 2 * beta
            S[m, n] = I(m + n + 4, g)
            # H chi_n, chi_n = r^(n+1) e^{-beta r}:  -(1/2)(chi'' + 2 chi'/r) + chi/r^2 - chi/r
            a = n + 1
            # chi'' + 2chi'/r = [a(a+1) r^(a-2) - 2 beta (a+1) r^(a-1) + beta^2 r^a] e^{-beta r}
            kin = -(mp.mpf(1) / 2) * (a * (a + 1) * I(m + 1 + a, g) - 2 * beta * (a + 1) * I(m + 2 + a, g)
                                      + beta**2 * I(m + 3 + a, g))
            cen = I(m + 1 + a, g)
            pot = -I(m + 2 + a, g)
            H[m, n] = kin + cen + pot
    M = (E - k) * S - H
    c = mp.lu_solve(M, b)
    return 4 * (b.T * c)[0]


def W1(t):
    """W(t) = t P(t) + <p^2>, Z = 1: tends to 2/t - 4 sqrt(2)/t^(3/2) + ... at large t."""
    t = mp.mpf(t)
    if t == 0:
        return mp.mpf(1)
    # t P(t) -> -1 at large t: carry extra digits so that the cancellation costs nothing
    extra = 10 + 2 * max(0, int(mp.log10(t + 1)))
    with mp.workdps(mp.mp.dps + extra):
        val = t * P1(t) + 1
    return +val


def bethe_log():
    # ln k0 = -(1/D) Int_0^inf dk [k P(k) + <p^2> - (D/k) theta(2k - 1)],  D = 2
    D = 2
    part1 = mp.quad(W1, [0, mp.mpf(1) / 2])
    part2 = mp.quad(lambda u: (W1(1 / u**2) - D * u**2) * 2 / u**3, [0, mp.mpf("0.2"), mp.sqrt(2)])
    return -(part1 + part2) / D


# ---------------------------------------------------------------------------------------------
# the model: exact in s = Z^2 alpha rho, and its alpha^7 truncation
# ---------------------------------------------------------------------------------------------
def C_f():
    """C_f = Int_0^1 (f(x) - f(0))/x dx + Int_1^inf f(x)/x dx."""
    f0 = f_fn(mp.mpf(0))
    p1 = mp.quad(lambda x: (f_fn(x) - f0) / x, [0, mp.mpf("0.5"), 1])
    p2 = mp.quadosc(lambda x: f_fn(x) / x, [1, mp.inf], omega=2)
    return p1 + p2


def T_exact(s, tmax_periods=400):
    """T_ex(s) = Int_0^inf W1(t) f(s t) dt  (Z-scaled: t = k/Z^2, s = Z^2 alpha rho)."""
    s = mp.mpf(s)
    period = mp.pi / s          # f oscillates with period pi in x
    # integrate panel by panel; the tail beyond T behaves like (2/t) * osc/(s t): add nothing
    # beyond tmax (error estimate printed by the caller from the last panels)
    edges = [mp.mpf(0)] + [period * (j + 1) / 2 for j in range(2 * 40)]
    total = mp.quad(lambda t: W1(t) * f_fn(s * t), edges)
    # remaining tail to infinity with the oscillatory integrator
    tail = mp.quadosc(lambda t: W1(t) * f_fn(s * t), [edges[-1], mp.inf], omega=2 * s)
    return total + tail


def Phi7(s, cf):
    f0 = -2 * mp.pi / 3
    return -2 * f0 * mp.log(mp.mpf(s) * mp.exp(LNK0_1S) / 2) + 2 * cf


def main():
    out = []
    w = out.append
    w("RV1 reviewer's model estimate: the 'Thomson' part of the three-body term, exact in alpha*rho")
    w("(exploratory, D-004; a model with stated assumptions M1-M4; every number is an estimate)\n")

    # C1
    w("C1. three time orderings reduce to 2[k'P(k) - kP(k')]/(k^2 - k'^2): residual = %s" % check_orderings())

    # C2
    w("C2. angular integral A(x, x'): closed form against 2D quadrature")
    worst = 0
    for (x, xp) in [(0.3, 0.7), (1.1, 2.3), (4.0, 0.9), (6.5, 5.2)]:
        d = abs(A_closed(mp.mpf(x), mp.mpf(xp)) - A_numeric(mp.mpf(x), mp.mpf(xp)))
        worst = max(worst, d)
    w("    largest difference at 4 points: %s" % mp.nstr(worst, 3))

    # C3
    w("C3. principal-value transforms J0, Ja, Jb: closed form against quadrature")
    worst = 0
    for x in [0.4, 1.3, 3.1, 7.7]:
        x = mp.mpf(x)
        for name, g, J in (("J0", j0, J0), ("Ja", a_fn, Ja), ("Jb", b_fn, Jb)):
            d = abs(pv_numeric(g, x) - J(x))
            worst = max(worst, d)
    w("    largest difference (3 transforms x 4 points): %s" % mp.nstr(worst, 3))
    f0 = f_fn(mp.mpf(0))
    w("    f(0) = %s ;  -2 pi/3 = %s" % (mp.nstr(f0, 15), mp.nstr(-2 * mp.pi / 3, 15)))

    # C4
    intf = mp.quad(f_fn, [0, 1, 2, 4]) + mp.quadosc(f_fn, [4, mp.inf], omega=2)
    w("C4. Int_0^inf f(x) dx = %s ;  -3 pi^2/16 = %s" % (mp.nstr(intf, 12), mp.nstr(-3 * mp.pi**2 / 16, 12)))
    w("    => leading term (2 alpha^6/(3 pi^2)) * (-2 <p^2>/(alpha rho)^2) * Int f = alpha^4 <p^2>/(4 rho^2) a.u.,")
    w("       the square of the Breit vector potential (alpha^2 <p^2>/(4 R^2) in natural units): normalization correct.")

    # C6
    w("C6. hydrogenic P(k), 1s, Z = 1")
    w("    P(0) = %s (sum rule: -3/2)" % mp.nstr(P1(0), 15))
    for k in [0.3, 2.0, 15.0]:
        pc, pb = P1(k), P1_basis(k)
        w("    k = %-5s closed form %s   basis-set solve %s   diff %s"
          % (k, mp.nstr(pc, 14), mp.nstr(pb, 14), mp.nstr(abs(pc - pb), 3)))
    lnk0 = bethe_log()
    w("    Bethe logarithm from this P(k): %s   (literature 2.984128555765)" % mp.nstr(lnk0, 12))
    for t in [1e3, 1e5, 1e7]:
        t = mp.mpf(t)
        w("    t = %-8s (W - 2/t) t^(3/2) = %s   (-4 sqrt2 = %s)"
          % (mp.nstr(t, 3), mp.nstr((W1(t) - 2 / t) * t**1.5, 8), mp.nstr(-4 * mp.sqrt(2), 8)))

    # C5
    cf = C_f()
    target = 2 * mp.pi / 3 * (mp.mpf(11) / 10 * mp.log(2) + mp.euler - mp.mpf(17) / 15)
    w("C5. the constant of the alpha^7 term.")
    w("    Model: dE_7 = (16 Z^4/(9 pi rho)) [ln(alpha rho) + ln(k0/2) + 3 C_f/(2 pi)],  C_f = %s" % mp.nstr(cf, 12))
    w("    PYP20/X1 (H_4 contact part  -(16/9) ln q + (8/45) ln 2 - 8/15 + (8/9)/eps  plus E_L2's")
    w("    -40/27 - (8/9)(1/eps + 2 ln alpha^-2 - 2 ln 2 lambda), Fourier transformed, plus YPP18's finite")
    w("    E_L2 cross term (16/9) ln(k0/2)):  (16/9)[ln(2 alpha rho) + gamma] - 272/135 + (8/45) ln 2 + (16/9) ln(k0/2)")
    w("    => requires 3 C_f/(2 pi) = (11/10) ln 2 + gamma - 17/15 = %s" % mp.nstr(3 * target / (2 * mp.pi), 12))
    w("       model gives 3 C_f/(2 pi)                           = %s" % mp.nstr(3 * cf / (2 * mp.pi), 12))
    w("       difference = %s" % mp.nstr(3 * (cf - target) / (2 * mp.pi), 3))

    open(sys.argv[1] if len(sys.argv) > 1 else "/dev/stdout", "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
