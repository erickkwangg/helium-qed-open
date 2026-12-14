"""RV1 area D, check 1 (exploratory, DEVIATIONS.md D-004). Reviewer's own code; imports nothing
from the project.

WHAT IS TESTED
The 'Thomson chain' of the three-body contact term of E_exch: the single-seagull diagram H_4
(PYP20 = arXiv:2004.12728v2, heliuma7v13.tex lines 820-970) together with its low-energy partner,
the current correction E_L2 (lines 351-383) and the k < Lambda continuation of E_L2 inside the
Bethe-logarithm part.  In X1's table (helium/derivation/a7-nonradiative/x1/assemble_output.txt)
this chain carries 80/45 of the 88/45 logarithm and -272/135 + (8/45) ln 2 of the constant
-1544/675 of the contact combination b1 + b2/3.

HOW (a route that shares no formula, no integrand and no code with X1 or PYP20)
Model: an isotropic 'atom' at the origin (electron 2 near the nucleus) coupled to the transverse
photon field in the dipole approximation, -(e/m) p.A(0), and a static free charge at distance R
(electron 1) coupled through the seagull (e^2/2m) A(R)^2.  For the contact part (trace of
d^m d^n V_N(r2), i.e. delta^3(r2)) the dipole approximation is exact, because delta^3(r2) puts
electron 2 at the origin.  The energy shift to first order in the seagull and second order in p.A is
computed with the Euclidean (imaginary-frequency) transverse photon propagator in COORDINATE space,
in d = 3, with NO cutoff, NO dimensional regularization, NO split into low and middle photon
momenta and NO time orderings:

  E(R) = (e^4/(3 m^3)) sum_n |<0|p|n>|^2 (1/pi) Int_0^oo dw  a_n/(a_n^2 + w^2)  Tr[D(iw;R) D(iw;R)],
  D^{ij}(iw;R) = Int d^3k/(2pi)^3 (delta^ij - k^i k^j/k^2) e^{ik.R}/(k^2 + w^2),   a_n = E_n - E_0.

Then E(R) is expanded for a_n R << 1:  order a^0 is the alpha^6 term alpha^2 <p^2>/(4 m^3 R^2)
(normalization check); order a^1 is the alpha^7 three-body term
  E_7 = (16 pi alpha^2/(3 m^3 R)) sum_n |p_n|^2 a_n [ -tau1 ln(a_n R) + K ].
PYP20's operator (and X1's derivation) predicts, for the same model,
  E_7 = (alpha^2/(2 pi m^3 R)) sum_n |p_n|^2 a_n [ c0 + (16/9)(ln(2 a_n R) + gamma) ],
  c0 = -272/135 + (8/45) ln 2   (from PYP20's printed H_L2 and H_4,3; derived in part E below).

Parts:
 A. (SymPy) the frequency integral of a/((a^2+w^2)(k^2+w^2)(k'^2+w^2)) equals the sum of the three
    time-ordered diagrams with their energy denominators, times 1/(2k 2k'); its first order in a
    is -C_s/(4kk') with C_s the weight PYP20 prints in eq. (E4) (lines 859-866).  So the Euclidean
    formula and third-order time-ordered perturbation theory are the same thing.
 B. (SymPy) closed form of D(iw;R); checks: transverse, Helmholtz equation, static limit = Breit.
 C. (SymPy, exact) tau(u) = R^2 Tr D^2 at u = wR; tau(0), tau'(0); K = finite part of
    Int_0^oo (tau(u) - tau(0))/u^2 du by Mellin transform; (mpmath) the same by quadrature.
 D. (mpmath) the expansion of the exact model in beta = aR checked numerically.
 E. (SymPy) the prediction from PYP20's printed coefficients; comparison.

Run: python3 rv1d_thomson_euclid.py > rv1d_thomson_euclid_output.txt   (about 1 minute)
Numbers from quadrature are ESTIMATES (precision printed); SymPy results are exact.
"""
import sympy as sp
import mpmath as mp

out = print


# ------------------------------------------------------------------------------------------
# A. Euclidean frequency integral = three time orderings
# ------------------------------------------------------------------------------------------
def part_a():
    a, k, kp, w = sp.symbols("a k kp w", positive=True)
    # Int_{-oo}^{oo} dw/(2 pi) 1/(w^2 + A^2) = 1/(2A)
    A = sp.Symbol("A", positive=True)
    basic = sp.integrate(1 / (w**2 + A**2), (w, -sp.oo, sp.oo)) / (2 * sp.pi)
    assert sp.cancel(basic - 1 / (2 * A)) == 0
    W = sp.Symbol("W")
    expr = a / ((a**2 + W) * (k**2 + W) * (kp**2 + W))
    # partial fractions in W = w^2, written out and checked: sum_A res_A/(W + A^2)
    poles = (a, k, kp)
    res = {}
    for P in poles:
        others = [Q for Q in poles if Q is not P]
        res[P] = a / sp.prod([(Q**2 - P**2) for Q in others])
    pf = sum(res[P] / (W + P**2) for P in poles)
    assert sp.cancel(sp.together(pf - expr)) == 0
    total = sum(res[P] / (2 * P) for P in poles)          # term by term with the basic integral
    # three time orderings (third-order perturbation theory), each with photon factors 1/(2k 2k')
    scatter = 1 / ((a + k) * (a + kp))                      # emit k', scatter k' -> k, absorb k
    pair = (1 / (a + k) + 1 / (a + kp)) / (k + kp)          # seagull first or last
    orderings = (scatter + pair) / (4 * k * kp)
    d = sp.cancel(sp.together(total - orderings))
    out("A. Int dw/(2pi) a/((a^2+w^2)(k^2+w^2)(k'^2+w^2)) - [three time orderings]/(2k 2k') =", d)
    f = 4 * k * kp * orderings
    c0 = f.subs(a, 0)
    c1 = sp.diff(f, a).subs(a, 0)
    Cs = 1 / (k**2 * kp) + 1 / (k * kp**2) + (1 / k**2 + 1 / kp**2) / (k + kp)
    out("   order a^0 of the orderings is 2/(k k'):", sp.cancel(sp.together(c0 - 2 / (k * kp))) == 0)
    out("   order a^1 of the orderings is -C_s (PYP20 eq. E4, lines 859-866):",
        sp.cancel(sp.together(c1 + Cs)) == 0)
    return d


# ------------------------------------------------------------------------------------------
# B. Coordinate-space Euclidean transverse propagator
# ------------------------------------------------------------------------------------------
def part_b():
    r, w = sp.symbols("r w", positive=True)
    G = sp.exp(-w * r) / (4 * sp.pi * r)                    # FT of 1/(k^2+w^2)
    H = (1 - sp.exp(-w * r)) / (4 * sp.pi * w**2 * r)       # FT of 1/(k^2 (k^2+w^2))
    # D^{ij} = delta^ij G + d_i d_j H = delta^ij alpha + Rhat^i Rhat^j beta, with (radial H)
    # d_i d_j H = delta^ij H'/r + Rhat^i Rhat^j (H'' - H'/r)   [checked numerically below]
    alpha = G + sp.diff(H, r) / r
    beta = sp.diff(H, r, 2) - sp.diff(H, r) / r
    c1 = sp.simplify(sp.diff(H, r, 2) + 2 * sp.diff(H, r) / r + G)       # lap H = -G  => d_i D^{ij} = 0
    c2 = sp.simplify(sp.diff(G, r, 2) + 2 * sp.diff(G, r) / r - w**2 * G)  # (-lap + w^2) G = 0, r != 0
    c3 = sp.simplify(G + w**2 * H - 1 / (4 * sp.pi * r))                 # => (-lap+w^2) D = d_i d_j 1/(4 pi r)
    out("B. lap H + G =", c1, "(transversality);  (lap - w^2) G =", c2, ";  G + w^2 H - 1/(4 pi r) =", c3)
    out("   static limit: alpha ->", sp.limit(alpha, w, 0), ", beta ->", sp.limit(beta, w, 0),
        "  (Breit: both 1/(8 pi r))")
    # numerical check of the radial decomposition of d_i d_j H at a point
    x, y, z = sp.symbols("x y z", real=True)
    rr = sp.sqrt(x**2 + y**2 + z**2)
    Hc = H.subs(r, rr)
    pt = {x: sp.Rational(3, 10), y: -sp.Rational(7, 10), z: sp.Rational(11, 10), w: sp.Rational(7, 10)}
    rv = rr.subs(pt)
    worst = 0
    X = (x, y, z)
    for i in range(3):
        for j in range(i, 3):
            lhs = sp.N(sp.diff(Hc, X[i], X[j]).subs(pt), 30)
            rhs = sp.N((((1 if i == j else 0) * sp.diff(H, r) / r
                         + pt[X[i]] * pt[X[j]] / rv**2 * (sp.diff(H, r, 2) - sp.diff(H, r) / r))
                        .subs(r, rv).subs(w, pt[w])), 30)
            worst = max(worst, abs(lhs - rhs))
    out("   radial decomposition of d_i d_j H, largest error over the 6 components at a test point:", worst)
    u = sp.Symbol("u", positive=True)
    Dxx = sp.expand(alpha.subs(r, 1).subs(w, u))            # R = z axis, R = 1: D = diag(a, a, a + b)
    Dzz = sp.expand((alpha + beta).subs(r, 1).subs(w, u))
    return u, Dxx, Dzz


# ------------------------------------------------------------------------------------------
# numerical check of B against the defining k integral (radial form, mpmath)
# ------------------------------------------------------------------------------------------
def part_b_numeric(u, Dxx, Dzz):
    mp.mp.dps = 20
    wv = mp.mpf("0.7")
    j0 = lambda t: mp.sin(t) / t
    j1x = lambda t: (mp.sin(t) - t * mp.cos(t)) / t**3
    j2 = lambda t: (3 / t**3 - 1 / t) * mp.sin(t) - 3 * mp.cos(t) / t**2
    # angular averages <(1 - n_x^2) e^{i k n_z}> = j0 - j1/k and <(1 - n_z^2) e^{i k n_z}> = 2 j1/k,
    # checked by quadrature at one k:
    kk = mp.mpf("2.3")
    ax = mp.quad(lambda c: (1 - (1 - c * c) / 2) * mp.cos(kk * c), [-1, 0, 1]) / 2
    az = mp.quad(lambda c: (1 - c * c) * mp.cos(kk * c), [-1, 0, 1]) / 2
    out("   angular averages at k = 2.3: errors %s, %s"
        % (mp.nstr(ax - (j0(kk) - j1x(kk)), 3), mp.nstr(az - 2 * j1x(kk), 3)))
    gx = lambda t: t * t / (t * t + wv * wv) * (j0(t) - j1x(t))
    gz = lambda t: t * t / (t * t + wv * wv) * 2 * j1x(t)
    vx = mp.quadosc(gx, [0, mp.inf], omega=1) / (2 * mp.pi**2)
    vz = mp.quadosc(gz, [0, mp.inf], omega=1) / (2 * mp.pi**2)
    ex = sp.N(Dxx.subs(u, sp.Rational(7, 10)), 20)
    ez = sp.N(Dzz.subs(u, sp.Rational(7, 10)), 20)
    out("   defining k integral of D^{xx}, D^{zz} at w = 0.7, R = 1 (quadrature): %s, %s" % (mp.nstr(vx, 12), mp.nstr(vz, 12)))
    out("   closed form:                                                         %s, %s" % (sp.N(ex, 12), sp.N(ez, 12)))


# ------------------------------------------------------------------------------------------
# C. tau(u), tau0, tau1, K
# ------------------------------------------------------------------------------------------
def part_c(u, Dxx, Dzz):
    tau = sp.expand(2 * Dxx**2 + Dzz**2)
    ser3 = sp.series(tau, u, 0, 3).removeO()
    tau0 = ser3.coeff(u, 0)
    tau1 = ser3.coeff(u, 1)
    out("C. tau(u) = R^2 Tr D(iu/R;R)^2 =", tau)
    out("   tau(0)  =", tau0, " (alpha^6 check: E_6 = (e^4/(3 m^3 R^2)) <p^2> tau(0)/2 = alpha^2 <p^2>/(4 m^3 R^2):",
        sp.simplify(16 * sp.pi**2 * tau0 / 6 - sp.Rational(1, 4)) == 0, ")")
    # the alpha^6 term must be the seagull with the Breit vector potential of the moving charge:
    # (e^2/2m) <A^i A^i>, A^i = (e/(8 pi m R)) (delta^ij + Rhat^i Rhat^j) p^j, <p^j p^l> = delta^jl <p^2>/3
    Rh = sp.Matrix([0, 0, 1])
    Mb = sp.eye(3) + Rh * Rh.T
    e2 = 4 * sp.pi          # e^2 in units of alpha
    breit = sp.Rational(1, 2) * e2 * (e2 / (8 * sp.pi) ** 2) * (Mb.T * Mb).trace() / 3   # coefficient of alpha^2 <p^2>/(m^3 R^2)
    out("   (e^2/2m) <A_Breit^2> = %s alpha^2 <p^2>/(m^3 R^2); from tau(0): %s alpha^2 <p^2>/(m^3 R^2)"
        % (sp.nsimplify(breit), sp.nsimplify(16 * sp.pi**2 * tau0 / 6)))
    out("   tau'(0) =", tau1)
    # Mellin: M(s) = Int_0^oo u^(s-2) (tau(u) - tau0) du, 0 < s < 1; K = lim_{s->0} [M(s) - tau1/s]
    s = sp.Symbol("s")
    M = 0
    terms = sp.Add.make_args(sp.expand(tau - tau0))
    for t in terms:
        c, rest = t.as_independent(u)
        # rest = u^p * exp(-m u)
        m = 0
        p = 0
        for fac in sp.Mul.make_args(rest):
            if fac == 1:
                continue
            if fac.func == sp.exp:
                m = sp.simplify(-fac.args[0] / u)
            else:
                b, e = fac.as_base_exp()
                assert b == u, fac
                p += e
        if m == 0:
            continue                      # pure power: scaleless, 0 in the analytic continuation
        # Int u^(s-2+p) e^(-m u) du = Gamma(s-1+p)/m^(s-1+p)
        M += c * sp.gamma(s - 1 + p) / m**(s - 1 + p)
    lau = sp.series(M, s, 0, 1).removeO()
    out("   Mellin transform near s = 0: pole coefficient", sp.simplify(lau.coeff(s, -1)), "(must equal tau'(0))")
    assert sp.simplify(lau.coeff(s, -1) - tau1) == 0
    K = sp.simplify(sp.expand_log(sp.expand(lau.coeff(s, 0)), force=True))
    out("   K = FP Int_0^oo (tau - tau0)/u^2 du (Mellin, exact) =", K, "=", sp.N(K, 25))
    # the same by quadrature from the split definition
    mp.mp.dps = 40
    tau_f = sp.lambdify(u, tau, "mpmath")
    t0, t1 = mp.mpf(sp.N(tau0, 45)), mp.mpf(sp.N(tau1, 45))
    ser = sp.series(tau, u, 0, 9).removeO()
    ser_f = sp.lambdify(u, ser, "mpmath")

    def tau_safe(v):
        return ser_f(v) if v < mp.mpf("0.02") else tau_f(v)
    # below 0.02 integrate the series remainder exactly
    rem = sp.integrate(sp.expand((ser - tau0 - tau1 * u) / u**2), (u, 0, sp.Rational(1, 50)))
    part1 = mp.mpf(sp.N(rem, 45)) + mp.quad(lambda v: (tau_f(v) - t0 - t1 * v) / v**2, [mp.mpf("0.02"), 0.2, 1])
    part2 = mp.quad(lambda v: (tau_f(v) - t0) / v**2, [1, 3, 10, 40, mp.inf])
    Knum = part1 + part2
    out("   K by quadrature of the split definition (estimate; series below u = 0.02 truncated at u^8):", mp.nstr(Knum, 20))
    out("   difference from the exact value:", mp.nstr(Knum - mp.mpf(sp.N(K, 45)), 3))
    return tau, tau0, tau1, K, tau_safe


# ------------------------------------------------------------------------------------------
# D. expansion of the exact model checked numerically
# ------------------------------------------------------------------------------------------
def part_d(tau0, tau1, K, tau_safe):
    mp.mp.dps = 30
    t0, t1, Kf = (mp.mpf(sp.N(v, 40)) for v in (tau0, tau1, K))
    out("D. exact model g(beta) = (1/pi) Int_0^oo du beta/(beta^2+u^2) tau(u) against")
    out("   tau0/2 + (beta/pi)(-tau1 ln beta + K);  beta = a R.  (quadrature, estimates)")
    for b in ("1e-2", "1e-3", "1e-4", "1e-5"):
        beta = mp.mpf(b)
        f = lambda v: beta / (beta**2 + v**2) * tau_safe(v) / mp.pi
        val = mp.quad(f, [0, beta, 10 * beta, 100 * beta, 0.02, 0.2, 1, 3, 10, 40, mp.inf]) if beta < mp.mpf("1e-4") * 1.5 else \
            mp.quad(f, [0, beta, 10 * beta, 0.02, 0.2, 1, 3, 10, 40, mp.inf])
        asym = t0 / 2 + beta / mp.pi * (-t1 * mp.log(beta) + Kf)
        out("   beta = %s: exact %s  expansion %s  (exact - expansion)/beta^2 = %s"
            % (b, mp.nstr(val, 16), mp.nstr(asym, 16), mp.nstr((val - asym) / beta**2, 6)))


# ------------------------------------------------------------------------------------------
# E. prediction from PYP20's printed coefficients
# ------------------------------------------------------------------------------------------
def part_e(tau1, K):
    eps, lnq, ln2a = sp.symbols("eps lnq ln2a")
    R = sp.Rational
    # PYP20 H_L2, lines 374-376: [p2^i,[-Z/r2,p2^j]] (-20/9 - (4/3) L)(delta^ij - q^i q^j/q^2)/q^2
    # with L = ln Lambda_eps = 1/eps + 2 ln[alpha^-2] - 2 ln(2 lambda) (line 343), Lambda = m alpha^2 lambda
    # (line 286).  In units m = 1: L = 1/eps - 2 ln(2 Lambda).  Exact low-energy treatment of a level
    # with excitation energy a: Int_Lambda dk/k -> Int_0 dk/(k + a), i.e. ln(2 Lambda) -> ln(2 a).
    L = 1 / eps - 2 * ln2a
    HL2 = {"b1": -R(20, 9) - R(4, 3) * L, "b2": R(20, 9) + R(4, 3) * L}
    # PYP20 H_4,3, lines 966-970
    H43 = {"b1": R(4, 15) + R(4, 3) / eps - R(8, 15) * sp.log(2) - R(8, 3) * lnq,
           "b2": -R(12, 5) - R(4, 3) / eps + R(32, 15) * sp.log(2) + R(8, 3) * lnq}
    contact = sp.expand(HL2["b1"] + H43["b1"] + (HL2["b2"] + H43["b2"]) / 3)
    out("E. PYP20 printed H_L2 (lines 374-376) + H_4,3 (lines 966-970), contact combination b1 + b2/3,")
    out("   with ln(2 Lambda) -> ln(2a):", contact, "  (pole:", contact.coeff(eps, -1), ")")
    B = contact.coeff(lnq, 1)
    A0 = sp.expand(contact - B * lnq)
    # d = 3 Fourier transforms: 1/q^2 -> 1/(4 pi r), ln q/q^2 -> -(ln r + gamma)/(4 pi r)
    m, r = sp.symbols("m r", positive=True)
    master = 2**m * sp.pi**sp.Rational(-3, 2) * sp.gamma((3 + m) / 2) / sp.gamma(-m / 2) * r**(-3 - m)
    ft0 = sp.simplify(master.subs(m, -2))
    ft1 = sp.simplify(sp.diff(master, m).subs(m, -2))
    lnr = sp.Symbol("lnr")
    ft1 = sp.simplify(sp.expand_log(ft1, force=True).subs(sp.log(r), lnr))
    out("   Fourier transforms from the master formula: 1/q^2 ->", ft0, "; ln q/q^2 ->", ft1)
    # operator (alpha^3/m^3) c(q) [p,[-Z/r2,p]]/q^2 = (alpha^2/m^3) c(q) [p,[V_N,p]]/q^2 and
    # <[p^i,[V_N,p^i]]> = 2 sum_n |p_n|^2 a_n  ->  E_7 = (alpha^2/m^3) 2 sum |p_n|^2 a_n FT[c(q)/q^2]
    bracket = sp.expand(4 * sp.pi * r * (A0 * ft0 + B * ft1))    # E_7 = (alpha^2/(2 pi m^3 R)) sum |p|^2 a * bracket
    lnaR = sp.Symbol("lnaR")
    bracket = sp.expand(bracket.subs(ln2a, sp.log(2) + lnaR - lnr))
    out("   PYP20/X1 prediction: E_7 = (alpha^2/(2 pi m^3 R)) sum_n |p_n|^2 a_n * [", bracket, "]")
    mine = sp.expand(2 * sp.pi * sp.Rational(16, 3) * sp.pi * (-tau1 * lnaR + K))
    mine = sp.expand(sp.expand_log(mine, force=True))
    out("   this script:         E_7 = (alpha^2/(2 pi m^3 R)) sum_n |p_n|^2 a_n * [", mine, "]")
    diff = sp.simplify(sp.expand(mine - bracket))
    out("   DIFFERENCE (this script - PYP20/X1):", diff, "=", sp.N(diff, 15))
    out("   log coefficient: script", mine.coeff(lnaR, 1), " PYP20/X1", bracket.coeff(lnaR, 1))
    c_m = sp.expand(mine - mine.coeff(lnaR, 1) * lnaR)
    c_p = sp.expand(bracket - bracket.coeff(lnaR, 1) * lnaR)
    out("   constant: script", c_m, "=", sp.N(c_m, 15), "  PYP20/X1", c_p, "=", sp.N(c_p, 15))
    return diff


if __name__ == "__main__":
    out("RV1 area D check 1: Thomson chain of the three-body contact term, Euclidean coordinate-space route")
    out("(exploratory; SymPy results exact, quadrature results are estimates)")
    out("")
    part_a()
    u, Dxx, Dzz = part_b()
    part_b_numeric(u, Dxx, Dzz)
    tau, tau0, tau1, K, tau_safe = part_c(u, Dxx, Dzz)
    part_d(tau0, tau1, K, tau_safe)
    part_e(tau1, K)
