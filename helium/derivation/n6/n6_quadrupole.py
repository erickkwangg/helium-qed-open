#!/usr/bin/env python3
"""N6, step 1 (part): the electric-quadrupole (E2) term of the core response in N1's two-photon-exchange
formalism, and its remainder beyond alpha^7.

Exploratory (DEVIATIONS.md D-010).  Parts A-C are exact (SymPy); parts D-F are estimates (mpmath, 30 digits).

Formula (N1's Casimir-Polder form, outer electron = free static charge with response 1/xi^2 at imaginary
frequency; Gaussian atomic units, c = 1/alpha, q = xi/c, u = qR):
  dipole (N1):      E(R)   = -(1/2pi) Int dxi alpha_d(i xi) xi^-2 [G_ij G_ij - GL_ij GL_ij]
  quadrupole (here): E_Q(R) = -(1/2pi) Int dxi xi^-2 (1/4) chi_{ab,cd}(i xi) [d_a G_bi d_c G_di - (same with GL)]
with the core coupling (1/2) r_a r_b d_a E_b, chi_{ab,cd} = (alpha_q/3)[d_ac d_bd + d_ad d_bc - (2/3) d_ab d_cd],
alpha_q(i xi) = Sum_n 2 w_n |<n|r^2 P_2|0>|^2/(w_n^2 + xi^2)  (static: 15/Z^6 for hydrogenic 1s),
G_ij = (d_i d_j - q^2 delta_ij) exp(-qR)/R,  GL_ij = d_i d_j (1/R).

Scaling: E_Q(R; Z, alpha) = E_Q^(Z=1)(Z R; Z alpha), so everything is computed for Z = 1 as a function of
s = Z^2 alpha R (the same variable as N1's dipole function).

Run:  python3 helium/derivation/n6/n6_quadrupole.py      (about 2-4 min)
"""
import json
import os
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
RES = {}
T0 = time.time()


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


def check(name, ok):
    say(f"  [{'PASS' if ok else 'FAIL'}] {name}")
    RES.setdefault("checks", {})[name] = bool(ok)
    return ok


# =====================================================================================================
# Part A (exact): the kernels
# =====================================================================================================
def part_a():
    say("Part A (exact, SymPy): kernels")
    x, y, z = sp.symbols("x y z", real=True)
    q, R, u = sp.symbols("q R u", positive=True)
    X = (x, y, z)
    r = sp.sqrt(x**2 + y**2 + z**2)
    phi = sp.exp(-q * r) / r
    G = [[sp.diff(phi, X[i], X[j]) - (q**2 * phi if i == j else 0) for j in range(3)] for i in range(3)]
    GL = [[sp.diff(1 / r, X[i], X[j]) for j in range(3)] for i in range(3)]
    at = {x: 0, y: 0, z: R}

    def ev(e):
        return sp.simplify(e.subs(at))

    # dipole bracket (N1): Tr G^2 - Tr GL^2
    trG2 = ev(sum(G[i][j]**2 for i in range(3) for j in range(3)))
    trGL2 = ev(sum(GL[i][j]**2 for i in range(3) for j in range(3)))
    dip = sp.simplify((trG2 - trGL2).subs(q, u / R) * R**6)
    dip_n1 = 2 * sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 6
    check("dipole bracket equals N1's 2 e^{-2u}(u^4+2u^3+5u^2+6u+3) - 6 (times R^-6)", sp.simplify(dip - dip_n1) == 0)

    # quadrupole: third derivatives
    dG = [[[sp.diff(G[b][i], X[a]) for i in range(3)] for b in range(3)] for a in range(3)]
    dGL = [[[sp.diff(GL[b][i], X[a]) for i in range(3)] for b in range(3)] for a in range(3)]
    div = [ev(sum(dG[a][a][i] for a in range(3))) for i in range(3)]
    check("d_a G_ai = 0 away from the source (so the trace part of chi drops out)", all(d == 0 for d in div))

    def KQ(D):
        return sum(D[a][b][i] * D[a][b][i] + D[a][b][i] * D[b][a][i] for a in range(3) for b in range(3) for i in range(3))

    kq = sp.simplify(ev(KQ(dG)).subs(q, u / R) * R**8)
    kql = sp.simplify(ev(KQ(dGL)) * R**8)
    PQ = sp.expand(sp.simplify(kq * sp.exp(2 * u) / 2))
    say("  K_Q(G)  R^8 = 2 e^{-2u} *", PQ)
    say("  K_Q(GL) R^8 =", kql)
    PQ_poly = sp.Poly(PQ, u)
    lit = u**6 + 6 * u**5 + 27 * u**4 + 84 * u**3 + 162 * u**2 + 180 * u + 90
    check("K_Q(G) R^8 = 2 e^{-2u}(u^6+6u^5+27u^4+84u^3+162u^2+180u+90)  [the retarded dipole-quadrupole polynomial, "
          "quoted from memory of the Casimir-Polder literature; derived here]", sp.expand(PQ - lit) == 0)
    check("K_Q(GL) R^8 = 180 (= 2 * 90, the u -> 0 limit)", kql == 180 and PQ.subs(u, 0) == 90)

    # static normalization: -(1/2)(1/4) chi_{ab,cd} T_ab T_cd = -alpha_q/(2 R^6), T = dd(1/R)
    A = sp.symbols("A")
    d = sp.KroneckerDelta
    T = [[ev(GL[i][j]) for j in range(3)] for i in range(3)]
    con = sum(A * (d(a, c) * d(b, e) + d(a, e) * d(b, c) - sp.Rational(2, 3) * d(a, b) * d(c, e)) * T[a][b] * T[c][e]
              for a in range(3) for b in range(3) for c in range(3) for e in range(3))
    aq = sp.symbols("alpha_q")
    stat = sp.simplify((-sp.Rational(1, 8) * con).subs(A, aq / 3) * R**6)
    check("static normalization: -(1/8) chi T T = -alpha_q/(2 R^6) with chi's scalar A = alpha_q/3", sp.simplify(stat + aq / 2) == 0)
    # chi_{zz,zz} = (4/3) A and Theta_zz = (2/3) r^2 P_2  =>  (4/9) alpha_q = (4/3) A
    chi_zzzz = (d(2, 2) * d(2, 2) + d(2, 2) * d(2, 2) - sp.Rational(2, 3) * d(2, 2) * d(2, 2))
    check("chi_{zz,zz} = (4/3) A = (4/9) alpha_q, consistent with Theta_zz = (2/3) r^2 P_2", sp.Rational(4, 3) * sp.Rational(1, 3) == sp.Rational(4, 9) and chi_zzzz == sp.Rational(4, 3))

    bQ = sp.exp(-2 * u) * lit - 90
    bD = sp.exp(-2 * u) * (u**4 + 2 * u**3 + 5 * u**2 + 6 * u + 3) - 3
    serQ = sp.series(bQ, u, 0, 10).removeO()
    serD = sp.series(bD, u, 0, 8).removeO()
    say("  b_Q(u) = e^{-2u} P_Q(u) - 90 =", sp.collect(serQ, u), "+ O(u^10)")
    say("  b_D(u) = e^{-2u}(u^4+2u^3+5u^2+6u+3) - 3 =", sp.collect(serD, u), "+ O(u^8)")
    cq = [serQ.coeff(u, n) for n in range(10)]
    cd = [serD.coeff(u, n) for n in range(8)]
    check("b_Q has no u, u^3, u^5 terms (first odd power u^7); b_D has no u, u^3 (first odd power u^5)",
          cq[1] == 0 and cq[3] == 0 and cq[5] == 0 and cq[7] != 0 and cd[1] == 0 and cd[3] == 0 and cd[5] != 0)
    say("  So E_Q(R) = -(1/(12 pi R^8)) Int dxi xi^-2 alpha_q(i xi) b_Q(xi R/c),"
        "  and N1's E(R) = -(1/(pi R^6)) Int dxi xi^-2 alpha_d(i xi) b_D(xi R/c).")
    RES["kernel"] = {"P_Q": str(lit), "b_Q_series": [str(c) for c in cq], "b_D_series": [str(c) for c in cd]}
    return [sp.Rational(c) for c in cq], [sp.Rational(c) for c in cd], [int(c) for c in sp.Poly(lit, u).all_coeffs()[::-1]]


def mellin_at_neg_int(p, n):
    """Analytic continuation of M_b(z) = Int_0^inf u^(z-1) [e^{-2u} P(u) - P(0)] du to z = -n, where the u^n
    coefficient of the bracket vanishes: Sum_{k>n} p_k (k-n-1)! 2^(n-k) + Sum_{k<=n} p_k (-2)^(n-k)/(n-k)! H_(n-k)."""
    tot = sp.Integer(0)
    for k, pk in enumerate(p):
        if k > n:
            tot += pk * sp.factorial(k - n - 1) * sp.Rational(2)**(n - k)
        else:
            m = n - k
            tot += pk * sp.Rational((-2)**m, sp.factorial(m)) * sp.harmonic(m)
    return sp.nsimplify(tot)


def part_b(pQ):
    say()
    say("Part B (exact): Mellin constants of the kernels (analytic continuation), checked numerically")
    pD = [3, 6, 5, 2, 1]
    vals = {}
    for nm, p, n in (("M_D(-1)", pD, 1), ("M_D(-3)", pD, 3), ("M_Q(-3)", pQ, 3), ("M_Q(-5)", pQ, 5)):
        v = mellin_at_neg_int(p, n)
        # numerical check: Sum_k p_k Gamma(z+k) 2^(-z-k) at z = -n +- eps (the poles cancel)
        mp.mp.dps = 60
        eps = mp.mpf(10)**-20
        num = sum(pk * mp.gamma(-n + eps + k) * mp.mpf(2)**(n - eps - k) for k, pk in enumerate(p))
        num2 = sum(pk * mp.gamma(-n - eps + k) * mp.mpf(2)**(n + eps - k) for k, pk in enumerate(p))
        ok = abs((num + num2) / 2 - mp.mpf(v.p) / v.q) < mp.mpf(10)**-15
        vals[nm] = v
        check(f"{nm} = {v}  (Gamma-function continuation agrees: {mp.nstr((num + num2) / 2, 15)})", ok)
        mp.mp.dps = 30
    RES["mellin"] = {k: str(v) for k, v in vals.items()}
    return vals


def part_c():
    say()
    say("Part C (exact, SymPy): sum rules of hydrogen 1s (Z = 1) from expectation values")
    r = sp.symbols("r", positive=True)

    def Hm(uu, l):
        return sp.simplify(-sp.diff(uu, r, 2) / 2 + l * (l + 1) * uu / (2 * r**2) - uu / r + uu / 2)

    def ip(a, b):
        return sp.integrate(sp.expand(a * b), (r, 0, sp.oo))

    def chain(u0, l, n):
        c = [u0]
        for _ in range(n):
            c.append(Hm(c[-1], l))
        return c

    # dipole z: z psi = (2/sqrt3) r e^{-r} Y10 -> reduced u = (2/sqrt3) r^2 e^{-r}
    cz = chain(2 / sp.sqrt(3) * r**2 * sp.exp(-r), 1, 2)
    SD = {-1: 2 * ip(cz[0], cz[0]), 0: 2 * ip(cz[0], cz[1]), 1: 2 * ip(cz[1], cz[1]), 2: 2 * ip(cz[1], cz[2])}
    check(f"dipole S(-1), S(0), S(1), S(2) = {SD[-1]}, {SD[0]}, {SD[1]}, {SD[2]}  (known 2, 1, 2/3, 4/3)",
          [SD[k] for k in (-1, 0, 1, 2)] == [2, 1, sp.Rational(2, 3), sp.Rational(4, 3)])
    # quadrupole Q = r^2 P2: Q psi = (2/sqrt5) r^2 e^{-r} Y20 -> reduced u = (2/sqrt5) r^3 e^{-r}
    cq = chain(2 / sp.sqrt(5) * r**3 * sp.exp(-r), 2, 2)
    SQ = {-1: 2 * ip(cq[0], cq[0]), 0: 2 * ip(cq[0], cq[1]), 1: 2 * ip(cq[1], cq[1]), 2: 2 * ip(cq[1], cq[2]), 3: 2 * ip(cq[2], cq[2])}
    say("  quadrupole S_Q(k) = Sum_n f_n w_n^k, f_n = 2 w_n |<n|r^2 P_2|0>|^2:")
    say("   ", ", ".join(f"S_Q({k}) = {SQ[k]}" for k in (-1, 0, 1, 2, 3)))
    check("S_Q(-1) = (2/5)<r^4> = 9, S_Q(0) = 2<r^2> = 6, S_Q(1) = 24/5, S_Q(2) = 28/5, S_Q(3) = 104/5 (finite); S_Q(4) diverges",
          [SQ[k] for k in (-1, 0, 1, 2, 3)] == [9, 6, sp.Rational(24, 5), sp.Rational(28, 5), sp.Rational(104, 5)])
    # the next moment diverges: integrand of 2<u_2|(H-E0)|u_2> ~ 1/r^2 at the origin
    u3 = Hm(cq[2], 2)
    lead = sp.limit(sp.expand(cq[2] * u3) * r**2, r, 0)
    check(f"S_Q(4) = 2 Int u_2 u_3 dr diverges linearly at the nucleus (r^2 u_2 u_3 -> {lead} as r -> 0)", lead != 0 and lead.is_finite)
    # mixed dipole moment needed for the alpha^5 check of part G: S_13(0) = Sum 2w <0|z|n><n|r^2 z|0> = (5/3)<r^2> = 5
    c13 = chain(2 / sp.sqrt(3) * r**4 * sp.exp(-r), 1, 2)
    S13 = {-1: 2 * ip(cz[0], c13[0]), 0: 2 * ip(cz[0], c13[1]), 1: 2 * ip(cz[1], c13[1]), 2: 2 * ip(cz[1], c13[2]), 3: 2 * ip(cz[2], c13[2])}
    say("  mixed dipole moments S_13(k) = Sum_n 2 w_n^(k+1) <0|z|n><n|r^2 z|0>:")
    say("   ", ", ".join(f"S_13({k}) = {S13[k]}" for k in (-1, 0, 1, 2, 3)))
    check("S_13(-1) = (2/3)<r^4> = 15, S_13(0) = (5/3)<r^2> = 5, S_13(1) = 1, S_13(2) = -4/3, S_13(3) = -32/3 (finite)",
          [S13[k] for k in (-1, 0, 1, 2, 3)] == [15, 5, 1, -sp.Rational(4, 3), -sp.Rational(32, 3)])
    RES["sum_rules"] = {"dipole": {str(k): str(v) for k, v in SD.items()}, "quadrupole": {str(k): str(v) for k, v in SQ.items()},
                        "mixed_13": {str(k): str(v) for k, v in S13.items()}}
    SQ["S13"] = S13
    return SD, SQ


# =====================================================================================================
# Part D (estimates): responses of hydrogen 1s at imaginary frequency from the Coulomb-Sturmian expansion
# =====================================================================================================
def response(l, na, nb, ca, cb, xi):
    """2 Re <u_a| (H_l - E0 + i xi)^-1 |u_b>,  u = c r^n e^{-r} (reduced radial sources), E0 = -1/2, Z = 1.
    Sturmian expansion g_l = nu Sum_k k!/(k+2l+1)! S_k(r) S_k(r')/(k+l+1-nu), S_k = (2r/nu)^(l+1) e^(-r/nu) L_k^(2l+1)(2r/nu),
    Int r^n e^{-r} S_k dr = (nu/2)^(n+1) m! p^-(m+1) c_k,  m = n+l+1, p = (1+nu)/2, lam = (nu-1)/(nu+1),
    c_k = Sum_i C(j,i)(-1)^i a_(k-i),  a_k = C(k+m,m) lam^k,  j = n-l  (generating function of the Laguerre polynomials)."""
    xi = mp.mpf(xi)
    nu = 1 / mp.sqrt(mp.mpc(1, 2 * xi))
    p = (1 + nu) / 2
    lam = (nu - 1) / (nu + 1)
    b = 2 * l + 1

    def pref(n):
        m = n + l + 1
        return (nu / 2)**(n + 1) * mp.factorial(m) * p**(-(m + 1)), m, n - l

    pa, ma, ja = pref(na)
    pb, mb, jb = pref(nb)
    bina = [mp.binomial(ja, i) * (-1)**i for i in range(ja + 1)]
    binb = [mp.binomial(jb, i) * (-1)**i for i in range(jb + 1)]
    same = (na == nb)
    ha = [mp.mpc(0)] * (ja + 1)   # a_k, a_(k-1), ...
    hb = [mp.mpc(0)] * (jb + 1)
    wk = 1 / mp.factorial(b)
    tot = mp.mpc(0)
    tol = mp.mpf(10)**(-mp.mp.dps - 3)
    small = 0
    k = 0
    aa = mp.mpc(1)
    ab = mp.mpc(1)
    while True:
        if k > 0:
            aa = aa * lam * (k + ma) / k
            ab = aa if same else ab * lam * (k + mb) / k
            wk = wk * k / (k + b)
        ha = [aa] + ha[:-1]
        cka = sum(c * h for c, h in zip(bina, ha))
        if same:
            ckb = cka
        else:
            hb = [ab] + hb[:-1]
            ckb = sum(c * h for c, h in zip(binb, hb))
        term = wk * cka * ckb / (k + l + 1 - nu)
        tot += term
        if abs(term) <= tol * abs(tot) and k > max(ja, jb) + 2:
            small += 1
            if small >= 4:
                break
        else:
            small = 0
        k += 1
        if k > 400000:
            raise RuntimeError("Sturmian series did not converge")
    return 2 * (ca * cb * nu * pa * pb * tot).real


def gl_nodes(n):
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(200):
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.mpf(10)**(-mp.mp.dps + 2):
                break
        p0, p1 = mp.mpf(1), x
        for k in range(2, n + 1):
            p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


XI_SER = mp.mpf(10)**4        # Sturmian series up to here; asymptotic form beyond
T_MIN, T_MAX = -17, 16        # ln xi range of the quadrature (panels of width 1, 24-point Gauss-Legendre)


def build_nodes():
    xs, ws = gl_nodes(24)
    nodes = []
    for a in range(T_MIN, T_MAX):
        for x, w in zip(xs, ws):
            t = a + (x + 1) / 2
            xi = mp.exp(t)
            nodes.append((xi, w / 2 * xi))     # d xi = xi dt
    return nodes


def part_d(SD, SQ):
    say()
    say("Part D (estimates): the 1s responses at imaginary frequency (Coulomb-Sturmian series, 30 digits)")
    cq = 2 / mp.sqrt(5)
    cz = 2 / mp.sqrt(3)
    aq = lambda xi: response(2, 3, 3, cq, cq, xi)
    ad = lambda xi: response(1, 2, 2, cz, cz, xi)
    a0 = aq(0)
    d0 = ad(0)
    check(f"alpha_q(0) = {mp.nstr(a0, 20)} (exact 15)", abs(a0 - 15) < mp.mpf(10)**-25)
    check(f"alpha_d(0) = {mp.nstr(d0, 20)} (exact 9/2)", abs(d0 - mp.mpf(9) / 2) < mp.mpf(10)**-25)
    # large-xi tails
    sq0, sq2 = mp.mpf(6), mp.mpf(28) / 5
    tail = []
    for X in (mp.mpf(10)**3, mp.mpf(10)**4, mp.mpf(4) * 10**4):
        v = aq(X)
        tail.append((X, v, X**2 * v, X**2 * (X**2 * v - sq0), X**mp.mpf(5.5) * (v - sq0 / X**2 + sq2 / X**4)))
    for X, v, t1, t2, t3 in tail:
        say(f"    xi = {mp.nstr(X, 3)}: xi^2 alpha_q = {mp.nstr(t1, 12)},  xi^2 (xi^2 alpha_q - 6) = {mp.nstr(t2, 10)},"
            f"  xi^(11/2) [alpha_q - 6/xi^2 + (28/5)/xi^4] = {mp.nstr(t3, 10)}")
    check("xi^2 alpha_q -> S_Q(0) = 6 and xi^2 (xi^2 alpha_q - 6) -> -S_Q(2) = -28/5 (the next term falls like xi^(-3/2))",
          abs(tail[-1][2] - 6) < 1e-7 and abs(tail[-1][3] + 5.6) < 2e-4 * 30)
    # c_Q: coefficient of xi^(-11/2); the next term is d/xi^6, so Richardson in xi^(-1/2)
    (X1, _, _, _, c1), (X2, _, _, _, c2) = tail[1], tail[2]
    cQ = (c2 * mp.sqrt(X2) - c1 * mp.sqrt(X1)) / (mp.sqrt(X2) - mp.sqrt(X1))
    say(f"    half-power tail: alpha_q ~ 6/xi^2 - (28/5)/xi^4 + c_Q xi^(-11/2), c_Q = {mp.nstr(cQ, 8)} (Richardson, estimate; "
        f"raw {mp.nstr(c1, 8)}, {mp.nstr(c2, 8)})")
    RES["alpha_q"] = {"static": mp.nstr(a0, 25), "c_Q_halfpower_estimate": mp.nstr(cQ, 10),
                      "tail_table": [[mp.nstr(X, 6), mp.nstr(v, 20)] for X, v, _, _, _ in tail]}

    t1 = time.time()
    nodes = build_nodes()
    AQ, AD = [], []
    for xi, w in nodes:
        if xi <= XI_SER:
            AQ.append(aq(xi))
            AD.append(ad(xi))
        else:
            AQ.append(sq0 / xi**2 - sq2 / xi**4 + cQ / xi**mp.mpf(5.5))
            AD.append(1 / xi**2 - mp.mpf(4) / 3 / xi**4 + mp.mpf(8) / 3 / xi**mp.mpf(4.5))
    say(f"    {len(nodes)} nodes in ln xi from {T_MIN} to {T_MAX} (series up to xi = 1e4, asymptotic form beyond); {time.time() - t1:.0f} s")
    # sum-rule checks of the whole function: Int alpha dxi = (pi/2) S(-1); Int [xi^2 alpha - S(0) xi^2/(xi^2+1)] = -(pi/2)(S(1) - S(0))
    XM = nodes[-1][0] * mp.exp((1 - gl_nodes(24)[0][0]) / 2)   # = exp(T_MAX)
    XM = mp.exp(T_MAX)
    XL = mp.exp(T_MIN)
    i0q = sum(w * a for (xi, w), a in zip(nodes, AQ)) + sq0 / XM + 15 * XL
    i0d = sum(w * a for (xi, w), a in zip(nodes, AD)) + 1 / XM + mp.mpf(9) / 2 * XL
    check(f"Int_0^inf alpha_q dxi = {mp.nstr(i0q, 18)} = (pi/2) S_Q(-1) = 9 pi/2 (difference {mp.nstr(i0q - 9 * mp.pi / 2, 3)})",
          abs(i0q - 9 * mp.pi / 2) < mp.mpf(10)**-12)
    check(f"Int_0^inf alpha_d dxi = {mp.nstr(i0d, 18)} = pi (difference {mp.nstr(i0d - mp.pi, 3)})", abs(i0d - mp.pi) < mp.mpf(10)**-12)
    i2q = sum(w * (xi**2 * a - sq0 * xi**2 / (xi**2 + 1)) for (xi, w), a in zip(nodes, AQ)) + (sq0 - sq2) / XM
    tgt = -(mp.pi / 2) * (mp.mpf(24) / 5 - 6)
    check(f"Int [xi^2 alpha_q - 6 xi^2/(xi^2+1)] dxi = {mp.nstr(i2q, 15)} = -(pi/2)(S_Q(1) - S_Q(0)) = {mp.nstr(tgt, 15)}",
          abs(i2q - tgt) < mp.mpf(10)**-9)
    return nodes, AQ, AD, cQ


# =====================================================================================================
# Part E (estimates): the functions of s, the alpha expansion, the remainder beyond alpha^7
# =====================================================================================================
ALPHA = 1 / mp.mpf("137.035999084")
LNK0 = mp.mpf("2.984128555765498")


def make_functions(nodes, AQ, AD, vals, SQ):
    PQc = [90, 180, 162, 84, 27, 6, 1]
    PDc = [3, 6, 5, 2, 1]
    XM = mp.exp(T_MAX)

    def bQ(u):
        return mp.exp(-2 * u) * sum(c * u**k for k, c in enumerate(PQc)) - 90

    def bD(u):
        return mp.exp(-2 * u) * sum(c * u**k for k, c in enumerate(PDc)) - 3

    XL = mp.exp(T_MIN)

    def WQ(s):   # nodes + the analytic pieces below exp(T_MIN) (b_Q -> -18 u^2, alpha_q -> 15) and above exp(T_MAX) (b_Q -> -90)
        return sum(w * a * bQ(xi * s) / xi**2 for (xi, w), a in zip(nodes, AQ)) - 90 * 6 / (3 * XM**3) - 18 * 15 * s**2 * XL

    def WD(s):
        return sum(w * a * bD(xi * s) / xi**2 for (xi, w), a in zip(nodes, AD)) - 3 / (3 * XM**3) - mp.mpf(9) / 2 * s**2 * XL

    MQ3, MQ5 = [mp.mpf(vals[k].p) / vals[k].q for k in ("M_Q(-3)", "M_Q(-5)")]
    sqm1, sq0, sq1, sq2, sq3 = [mp.mpf(sp.Rational(SQ[k]).p) / sp.Rational(SQ[k]).q for k in (-1, 0, 1, 2, 3)]
    hp = mp.pi / 2
    # W_Q(s) = -18 s^2 (pi/2) S_Q(-1) + S_Q(0) M_Q(-3) s^3 + 3 s^4 (-(pi/2) S_Q(1)) - S_Q(2) M_Q(-5) s^5 + remainder
    cQ = {2: -18 * hp * sqm1, 3: sq0 * MQ3, 4: -3 * hp * sq1, 5: -sq2 * MQ5}
    lead6 = -1 * hp * sq3      # coefficient of s^6 in the remainder (b_6 = -1)

    def WQ_rem(s):
        return WQ(s) - sum(c * s**m for m, c in cQ.items())

    def T_dip(s):
        U = -WD(s) / s**5
        return 3 * mp.pi / 4 * (U - mp.pi / s**3 + mp.mpf(7) / 6 / s**2 - mp.pi / 3 / s)

    def phi7(s):
        return 22 * mp.pi / 15 * (mp.log(s) + LNK0 + mp.euler - mp.mpf(193) / 165)

    return WQ, WD, WQ_rem, cQ, lead6, T_dip, phi7


def part_e(nodes, AQ, AD, vals, SQ):
    say()
    say("Part E (estimates): functions of s = Z^2 alpha R, the alpha expansion of the E2 term, its remainder")
    WQ, WD, WQ_rem, cQ, lead6, T_dip, phi7 = make_functions(nodes, AQ, AD, vals, SQ)
    # validation of the whole pipeline on the dipole: N1's T(0.0823) and one grid point of n1_tgrid.json
    t0823 = T_dip(mp.mpf("0.0823"))
    check(f"dipole pipeline: T(0.0823) = {mp.nstr(t0823, 12)} (N1/N1c: -5.949 944 761)", abs(t0823 + mp.mpf("5.949944761")) < 5e-9)
    grid = json.load(open(os.path.join(HERE, "..", "n1", "n1_tgrid.json")))["grid"]
    row = min(grid, key=lambda g: abs(mp.log(mp.mpf(g["s"])) - mp.log(mp.mpf("0.1"))))
    sg = mp.mpf(row["s"])
    mine = T_dip(sg) - phi7(sg)
    check(f"dipole remainder T - Phi7 at s = {mp.nstr(sg, 6)}: {mp.nstr(mine, 12)} (n1_tgrid.json: {row['remainder_total'][:14]})",
          abs(mine - mp.mpf(row["remainder_total"])) < 5e-9)
    say("  E2 term, per unit outer density (Z = 1 units, s = alpha R):  E_Q = -W_Q(s)/(12 pi R^8),")
    say("    W_Q(s) = " + " + ".join(f"({mp.nstr(c, 12)}) s^{m}" for m, c in cQ.items()) + " + remainder,")
    say(f"    remainder -> ({mp.nstr(lead6, 12)}) s^6 = b_6 (pi/2) S_Q(3) s^6 as s -> 0   (exact: -(52 pi/5) s^6)")
    say("  In energy (general Z):  E_Q = (27/4) alpha^2/(Z^4 R^6) - (45/(8 pi)) alpha^3/(Z^2 R^5) + (3/5) alpha^4/R^4"
        " + (c_5) Z^2 alpha^5/R^3 + [remainder beyond alpha^7],")
    c5 = -cQ[5] / (12 * mp.pi)
    say(f"    c_5 = S_Q(2) M_Q(-5)/(12 pi) = {mp.nstr(c5, 12)};  leading remainder: +(13/15) Z^4 alpha^6/R^2  (order alpha^8 m)")
    tab = []
    for s in ("0.002", "0.005", "0.01", "0.02", "0.05", "0.1", "0.2", "0.5"):
        sv = mp.mpf(s)
        rem = WQ_rem(sv)
        tab.append((s, rem / sv**6))
        say(f"    s = {s}: remainder/s^6 = {mp.nstr(rem / sv**6, 10)}   (limit {mp.nstr(lead6, 10)})")
    check("remainder/s^6 tends to b_6 (pi/2) S_Q(3) = -52 pi/5 as s -> 0 (tests the kernel series, the four subtracted "
          "coefficients, the sum rules and the quadrature together)", abs(tab[0][1] / lead6 - 1) < 0.2 and abs(tab[1][1] / lead6 - 1) > abs(tab[0][1] / lead6 - 1))
    # fit of the next term: remainder/s^6 = lead6 + h sqrt(s) + ...
    s1, s2 = mp.mpf("0.002"), mp.mpf("0.005")
    h1 = (tab[0][1] - lead6) / mp.sqrt(s1)
    h2 = (tab[1][1] - lead6) / mp.sqrt(s2)
    say(f"    (remainder/s^6 - limit)/sqrt(s) = {mp.nstr(h1, 6)} (s = 0.002), {mp.nstr(h2, 6)} (s = 0.005): the next term is a half power, s^(13/2)")
    RES["E2_expansion"] = {"W_Q_coefficients": {str(m): mp.nstr(c, 20) for m, c in cQ.items()}, "lead6": mp.nstr(lead6, 20),
                           "c5": mp.nstr(c5, 15), "remainder_over_s6": [[s, mp.nstr(v, 12)] for s, v in tab],
                           "halfpower_next": [mp.nstr(h1, 8), mp.nstr(h2, 8)]}
    return WQ_rem, lead6, T_dip, phi7


# =====================================================================================================
# Part F (estimates): numbers for a Z = 2 core
# =====================================================================================================
def part_f(WQ_rem, lead6, T_dip, phi7):
    say()
    say("Part F (estimates): Z = 2 core; energies in alpha^7 m (= alpha^5 hartree) per unit outer-electron weight")
    Z = 2

    def eq_rem(r):
        """E2 remainder beyond alpha^7 at r2 = r, in alpha^7 m."""
        s = Z**2 * ALPHA * r
        w = lead6 * s**6 if s < mp.mpf("0.002") else WQ_rem(s)
        return -w / (12 * mp.pi * (Z * r)**8) / ALPHA**5

    def eq_lead(r):
        return mp.mpf(13) / 15 * Z**4 * ALPHA / r**2

    def dip_rem(r):
        s = Z**2 * ALPHA * r
        if s < mp.mpf("0.0005"):
            return 4 * Z**4 / (3 * mp.pi**2 * r) * (-848 * mp.sqrt(2) * mp.pi**mp.mpf(1.5) / 231) * mp.sqrt(s)
        return 4 * Z**4 / (3 * mp.pi**2 * r) * (T_dip(s) - phi7(s))

    say("   r2 (a.u.)   s        dipole remainder   E2 remainder   E2/dipole    E2 leading term (13/15) Z^4 alpha^6/r2^2")
    tab = []
    for r in (1, 2, 3, 4, 6, 10):
        d, e, l = dip_rem(mp.mpf(r)), eq_rem(mp.mpf(r)), eq_lead(mp.mpf(r))
        tab.append({"r2": r, "s": mp.nstr(Z**2 * ALPHA * r, 6), "dipole_remainder": mp.nstr(d, 10), "E2_remainder": mp.nstr(e, 10),
                    "ratio": mp.nstr(e / d, 6), "E2_leading_term": mp.nstr(l, 10)})
        say(f"   {r:4d}      {mp.nstr(Z**2 * ALPHA * r, 5):8s} {mp.nstr(d, 8):>14s}   {mp.nstr(e, 8):>12s}   {mp.nstr(e / d, 4):>9s}    {mp.nstr(l, 8)}")
    RES["table_r2"] = tab

    # radial quadrature nodes shared by all averages
    xs, ws = gl_nodes(12)
    edges = [0, mp.mpf("0.5"), 1, 2, 3, 4, 6, 8, 12, 16, 24, 40, 80]
    rn = []
    for a, b in zip(edges[:-1], edges[1:]):
        for x, w in zip(xs, ws):
            rn.append((a + (b - a) * (x + 1) / 2, w * (b - a) / 2))
    t1 = time.time()
    DR = [dip_rem(r) for r, _ in rn]
    ER = [eq_rem(r) for r, _ in rn]
    say(f"   ({len(rn)} radial nodes, {time.time() - t1:.0f} s)")

    WEIGHTS = {}

    def avg(wfun, label=None):
        if label is not None:
            WEIGHTS[label] = [w * wfun(r) for r, w in rn]
        tot_d = tot_e = 0
        reg_d = [0, 0, 0]
        reg_e = [0, 0, 0]
        nrm = 0
        for (r, w), d, e in zip(rn, DR, ER):
            ww = w * wfun(r)
            nrm += ww
            tot_d += ww * d
            tot_e += ww * e
            i = 0 if r < 2 else (1 if r < 4 else 2)
            reg_d[i] += ww * d
            reg_e[i] += ww * e
        return nrm, tot_d, tot_e, reg_d, reg_e

    out = {}
    u2s = lambda r: r**2 * (1 - r / 2)**2 * mp.exp(-r) / 2
    u2p = lambda r: r**4 * mp.exp(-r) / 24
    n1 = {"2s": "-3.0340", "2p": "-3.2481"}
    for nm, wf in (("2s", u2s), ("2p", u2p)):
        nrm, td, te, rd, re_ = avg(wf, f"hydrogenic_{nm}")
        out[f"hydrogenic_{nm}"] = {"norm": mp.nstr(nrm, 12), "dipole_remainder": mp.nstr(td, 10), "E2_remainder": mp.nstr(te, 10),
                                   "E2_by_region_lt2_2to4_gt4": [mp.nstr(v, 8) for v in re_]}
        say(f"   hydrogenic {nm} (charge 1): weight norm {mp.nstr(nrm, 10)}; dipole remainder {mp.nstr(td, 8)} (N1: {n1[nm]}); "
            f"E2 remainder {mp.nstr(te, 6)}  [r2 < 2: {mp.nstr(re_[0], 4)}, 2-4: {mp.nstr(re_[1], 4)}, > 4: {mp.nstr(re_[2], 4)}]")
        check(f"dipole remainder for hydrogenic {nm} reproduces N1's {n1[nm]}", abs(td - mp.mpf(n1[nm])) < 2e-4)
    wpath = os.path.join(HERE, "n6_weights.json")
    if os.path.exists(wpath):
        W = json.load(open(wpath))
        n1p = {"2^3S": "-3.6465", "2^3P": "-3.4026"}
        say("   Project wave functions: conditional weight w(r) = 4 r^2 D(r)/(Z^3 s_n), D = g^2 (S) or r^2 g^2/3 (P), g = Psi(0, r);")
        say("   this is the weight for which N1's delta^3(r1) form equals Int w(r) [(4 Z^4/(3 pi^2 r)) F(Z^2 alpha r)] dr.")
        say("   For the E2 term, which is not a contact term, using this weight is a MODEL CHOICE (frozen core, outer density")
        say("   taken as the density of the outer electron when the core electron is at the nucleus).")
        for key in sorted(W):
            rec = W[key]
            terms = [(mp.mpf(c), n, mp.mpf(p) / q) for c, n, p, q in rec["g_terms"]]
            sn = mp.mpf(rec["s"])
            sym = rec["sym"]

            def wf(r, terms=terms, sn=sn, sym=sym):
                g = sum(c * r**n * mp.exp(-lam * r) for c, n, lam in terms)
                D = g * g if sym == "S" else r**2 * g * g / 3
                return 4 * r**2 * D / (Z**3 * sn)

            nrm, td, te, rd, re_ = avg(wf, key)
            name = key.split("_")[0]
            out[key] = {"weight_norm": mp.nstr(nrm, 12), "dipole_remainder": mp.nstr(td, 10), "E2_remainder": mp.nstr(te, 10),
                        "dipole_by_region_lt2_2to4_gt4": [mp.nstr(v, 8) for v in rd],
                        "E2_by_region_lt2_2to4_gt4": [mp.nstr(v, 8) for v in re_]}
            say(f"   {key}: weight norm {mp.nstr(nrm, 8)}; dipole remainder {mp.nstr(td, 8)} (N1: {n1p[name]}); "
                f"E2 remainder {mp.nstr(te, 6)}  [r2 < 2: {mp.nstr(re_[0], 4)}, 2-4: {mp.nstr(re_[1], 4)}, > 4: {mp.nstr(re_[2], 4)}]")
            check(f"dipole remainder with the {key} weight reproduces N1's {n1p[name]}", abs(td - mp.mpf(n1p[name])) < 3e-4)
    else:
        say("   n6_weights.json not found: project-weight averages skipped")
    RES["averages"] = out
    return rn, WEIGHTS, DR, ER


# =====================================================================================================
# Part H (estimate under a stated ASSUMPTION): the other order-r1^2 term with a frequency-dependent response
# =====================================================================================================
def part_h(nodes, vals, SQ, cQh, rn, WEIGHTS, DR, ER):
    say()
    say("Part H (estimate, under an ASSUMPTION): the retardation correction of the dipole operator, E1'")
    say("  Assumption: the core's L = 1 operator is r (1 + kappa q^2 r^2) with kappa = 1/10 at every frequency.  Part G")
    say("  fixes kappa = 1/10 only at the alpha^5 (closure) level; the frequency dependence of the magnetic part of kappa")
    say("  (2/30 of the 3/30) is NOT derived.  Then  E_1' = -(2 kappa alpha^2/(pi R^6)) Int dxi alpha_13(i xi) b_D(xi R/c),")
    say("  alpha_13(i xi) = Sum_n 2 w_n <0|z|n><n|r^2 z|0>/(w_n^2 + xi^2).")
    S13 = SQ["S13"]
    s13 = {k: mp.mpf(sp.Rational(v).p) / sp.Rational(v).q for k, v in S13.items()}
    cz = 2 / mp.sqrt(3)
    a13 = lambda xi: response(1, 2, 4, cz, cz, xi)
    tl = []
    for X in (mp.mpf(10)**4, mp.mpf(4) * 10**4):
        v = a13(X)
        tl.append((X, X**mp.mpf(5.5) * (v - s13[0] / X**2 + s13[2] / X**4), X**2 * v))
    c13 = (tl[1][1] * mp.sqrt(tl[1][0]) - tl[0][1] * mp.sqrt(tl[0][0])) / (mp.sqrt(tl[1][0]) - mp.sqrt(tl[0][0]))
    check(f"xi^2 alpha_13 -> S_13(0) = 5 ({mp.nstr(tl[1][2], 12)} at xi = 4e4); half-power tail coefficient c_13 = {mp.nstr(c13, 8)} (estimate)",
          abs(tl[1][2] - 5) < 1e-7)
    A13 = [a13(xi) if xi <= XI_SER else s13[0] / xi**2 - s13[2] / xi**4 + c13 / xi**mp.mpf(5.5) for xi, w in nodes]
    XM, XL = mp.exp(T_MAX), mp.exp(T_MIN)
    i0 = sum(w * a for (xi, w), a in zip(nodes, A13)) + s13[0] / XM + A13[0] * XL
    check(f"Int_0^inf alpha_13 dxi = {mp.nstr(i0, 16)} = (pi/2) S_13(-1) = 15 pi/2 (difference {mp.nstr(i0 - 15 * mp.pi / 2, 3)})",
          abs(i0 - 15 * mp.pi / 2) < mp.mpf(10)**-10)
    PDc = [3, 6, 5, 2, 1]
    bD = lambda u: mp.exp(-2 * u) * sum(c * u**k for k, c in enumerate(PDc)) - 3
    MD1, MD3 = [mp.mpf(vals[k].p) / vals[k].q for k in ("M_D(-1)", "M_D(-3)")]
    hp = mp.pi / 2
    co = {1: s13[0] * MD1, 2: hp * s13[1], 3: -s13[2] * MD3}     # tail j=0; moment b_2 = -1 times -(pi/2) S(1); tail j=1
    lead4 = hp * s13[3]                                          # b_4 = +1 times (pi/2) S_13(3)

    def W13(s):
        return sum(w * a * bD(xi * s) for (xi, w), a in zip(nodes, A13)) - 3 * s13[0] / XM

    def W13_rem(s):
        return W13(s) - sum(c * s**m for m, c in co.items())

    say("    W_13(s) = Int dxi alpha_13 b_D(xi s) = " + " + ".join(f"({mp.nstr(c, 12)}) s^{m}" for m, c in co.items())
        + f" + remainder,  remainder -> ({mp.nstr(lead4, 12)}) s^4 = (pi/2) S_13(3) s^4")
    tab = []
    for sv in ("0.002", "0.005", "0.02", "0.1"):
        v = W13_rem(mp.mpf(sv)) / mp.mpf(sv)**4
        tab.append((sv, v))
        say(f"    s = {sv}: remainder/s^4 = {mp.nstr(v, 10)}   (limit {mp.nstr(lead4, 10)})")
    check("W_13 remainder/s^4 tends to (pi/2) S_13(3) = -16 pi/3 as s -> 0", abs(tab[0][1] / lead4 - 1) < 0.25)
    kappa = mp.mpf(1) / 10
    Z = 2

    def e13_rem(r):
        s = Z**2 * ALPHA * r
        w = lead4 * s**4 if s < mp.mpf("0.002") else W13_rem(s)
        return -(2 * kappa * (Z * ALPHA)**2 / (mp.pi * (Z * r)**6)) * w / ALPHA**5

    say("    leading remainder: +(16/15) Z^4 alpha^6/R^2 (order alpha^8 m), against +(13/15) Z^4 alpha^6/R^2 for E2")
    say("    Z = 2:  r2 (a.u.)   E1' remainder (alpha^7 m per unit weight, kappa = 1/10 assumed)   E2 remainder")
    for r in (1, 2, 3, 4, 6, 10):
        say(f"            {r:3d}        {mp.nstr(e13_rem(mp.mpf(r)), 8):>14s}")
    E13 = [e13_rem(r) for r, _ in rn]
    out = {}
    for key in sorted(WEIGHTS):
        ww = WEIGHTS[key]
        t13 = sum(a * b for a, b in zip(ww, E13))
        te = sum(a * b for a, b in zip(ww, ER))
        td = sum(a * b for a, b in zip(ww, DR))
        out[key] = {"E1prime_remainder_kappa_1_10": mp.nstr(t13, 8), "E2_remainder": mp.nstr(te, 8), "sum": mp.nstr(t13 + te, 8),
                    "dipole_remainder": mp.nstr(td, 10), "sum_over_dipole": mp.nstr((t13 + te) / td, 4)}
        say(f"    {key}: E1' remainder {mp.nstr(t13, 6)} (assumed kappa), E2 remainder {mp.nstr(te, 6)}, sum {mp.nstr(t13 + te, 6)} "
            f"= {mp.nstr(100 * (t13 + te) / td, 3)}% of the dipole remainder {mp.nstr(td, 7)}")
    # consistency of the E2 half-power term: h = c_Q M_Q(-13/2)
    MQh = sum(c * mp.gamma(k - mp.mpf(13) / 2) * mp.mpf(2)**(mp.mpf(13) / 2 - k) for k, c in enumerate([90, 180, 162, 84, 27, 6, 1]))
    say(f"    E2 half-power term: predicted coefficient of s^(13/2) in W_Q: c_Q M_Q(-13/2) = {mp.nstr(cQh, 6)} * {mp.nstr(MQh, 8)} = {mp.nstr(cQh * MQh, 6)}"
        " (part E's finite-s values 99 and 90 rise towards it as s -> 0; both are estimates)")
    RES["E1prime_assumed_kappa"] = {"kappa": "1/10 (assumed at all frequencies; fixed by the alpha^5 check only)", "c_13": mp.nstr(c13, 10),
                                    "W13_coefficients": {str(m): mp.nstr(c, 20) for m, c in co.items()}, "lead4": mp.nstr(lead4, 20),
                                    "remainder_over_s4": [[a, mp.nstr(b, 12)] for a, b in tab], "averages": out,
                                    "E2_halfpower_predicted": mp.nstr(cQh * MQh, 8)}


def main():
    mp.mp.dps = 30
    say("N6 step 1 (part): the electric-quadrupole (E2) term of the core response; exploratory (D-010)")
    say("=" * 100)
    cq, cd, pQ = part_a()
    vals = part_b(pQ)
    SD, SQ = part_c()
    mp.mp.dps = 30
    nodes, AQ, AD, cQh = part_d(SD, SQ)
    WQ_rem, lead6, T_dip, phi7 = part_e(nodes, AQ, AD, vals, SQ)
    rn, WEIGHTS, DR, ER = part_f(WQ_rem, lead6, T_dip, phi7)
    # the alpha^5 consistency check of the O(r1^2) terms
    say()
    say("Part G (exact arithmetic on the constants above): the alpha^5 check of the order-r1^2 terms")
    e2 = -sp.Rational(1, 12) * 2 * vals["M_Q(-3)"]          # in units <r1^2> alpha^3/(pi R^5): -(1/(12 pi)) S_Q(0) M_Q(-3), S_Q(0) = 2<r^2>
    dia = -sp.Rational(5, 24)                               # diamagnetic term (derived by the lead from the E-M kernel u^4+2u^3+u^2)
    e1p = lambda kappa: -2 * kappa * sp.Rational(5, 3) * vals["M_D(-1)"]   # dipole operator r (1 + kappa q^2 r^2): -(2 kappa/pi) S_13(0) M_D(-1)
    need = -sp.Rational(7, 6)
    say(f"  target: the r1^2 term of -(7/(6 pi)) alpha^3 <1/|R - r1|^3> = -(7/(6 pi)) <r1^2> alpha^3/R^5  ->  {need}")
    say(f"  E2 alone: {e2};  diamagnetic: {dia};  dipole operator's retardation correction r(1 + kappa q^2 r^2): {e1p(sp.Symbol('kappa'))}")
    kap = sp.solve(sp.Eq(e2 + dia + e1p(sp.Symbol("kappa")), need), sp.Symbol("kappa"))[0]
    say(f"  the three add up to the target only if kappa = {kap} (the long-wavelength E1 operator r[1 - (kr)^2/10] at k = iq;")
    say("  kappa = 1/30 from the electric (polarization) coupling alone is derived in the lead's notes, the rest is the magnetic L = 1 term).")
    check("E2 + diamagnetic + E1' reproduce the alpha^5 target with kappa = 1/10", kap == sp.Rational(1, 10))
    say("  => the E2 term is NOT the only order-r1^2 term with a frequency-dependent response: the E1' term (mixed response")
    say("     Sum 2w<0|z|n><n|r^2 z|0>/(w^2+xi^2)) also has a remainder beyond alpha^7; part H sizes it under an assumption.")
    RES["alpha5_check"] = {"E2": str(e2), "diamagnetic": str(dia), "E1prime_per_kappa": str(e1p(sp.Symbol("kappa"))), "kappa_required": str(kap)}
    part_h(nodes, vals, SQ, cQh, rn, WEIGHTS, DR, ER)
    RES["runtime_s"] = round(time.time() - T0)
    say(f"runtime {time.time() - T0:.0f} s")
    json.dump(RES, open(os.path.join(HERE, "n6_quadrupole.json"), "w"), indent=1)
    open(os.path.join(HERE, "n6_quadrupole_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
