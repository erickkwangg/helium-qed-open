"""N2, run 4: the e-e Breit cross term of E_L1 at leading order in 1/Z, for 2^3S (pseudo-state sums).

Exploratory (DEVIATIONS.md D-007). ESTIMATE (finite pseudo-state basis; u from basis changes). This is ONE piece of
T_L,cross (NOTES.md section 5.5, item 1). It is not T_N.

Definition (RBL22 = arXiv:2207.04722v1, eq:11-12, eq:7, eq:16). E_L1 = (2/(3 pi)) int dk [k P_L1 - A - D theta(k-1)/k]
in Z-scaled units (Z = 1 orbitals; the result is the coefficient of m alpha^2 (Z alpha)^5, as run 2's E_L2,B), with
    P_L1(k) = 2 <H_B G' P G(k) P> + <P G(k) [H_B - <H_B>] G(k) P>,   P = p1 + p2,  G(k) = (E - H - k)^-1.
Cross part (vertex label, NOTES.md 4.1): the terms with p1 at one photon vertex and p2 at the other. At leading
order (psi = (1s 2s - 2s 1s)/sqrt2, G = (E0 - h1 - h2 - k)^-1) the one-body Breit terms give no cross part (they keep
each electron's l, so p1 ... p2 cannot return both electrons to s states), and -<H_B> multiplies <p1 G^2 p2> = 0.
What is left is the e-e part H_ee = pi delta^3(r12) - (1/2) p1^i O^ij p2^j, O^ij = delta^ij/r + r^i r^j/r^3:
    vertex: 2 <psi| p1^k G H_ee G p2^k |psi>,    pwf: 4 <psi| H_ee G' p1^k G p2^k |psi>
(each is twice one ordering, by exchange symmetry; delta^3(r12) drops out of pwf because psi(r, r) = 0).

Method.
  * d^i O^ij = 0 (checked in n2_cross_logs.py), so p1^i O^ij p2^j = O^ij p1^i p2^j and each momentum may act on the
    bra or on the ket of its own electron (one sign per move). We choose the forms in which no pseudo-state is
    differentiated: every transition current is J^i = A(r) xhat^k xhat^i with A = (sqrt3/(4 pi)) F R_s', where F is a
    p-channel radial function and R_s' the derivative of the s orbital. Then
        <(n,k) s2'| B |s1 (m,k)> = -(1/2) K[A_n^s1, A_m^s2']   (vertex: electron 2's momentum moved to the bra),
        <(n,k)(m,k)| B |s1 s2>   = +(1/2) K[A_n^s1, A_m^s2]    (pwf),
        K[A1, A2] = sum_k int int J1^i O^ij J2^j = int int r1^2 r2^2 A1(r1) A2(r2) Omega(r1, r2) dr1 dr2,
        Omega = int dOmega1 dOmega2 c [c/rho + (r1 - r2 c)(r1 c - r2)/rho^3],  c = xhat1.xhat2.
    Omega is integrated exactly in SymPy (substitution u = rho). Independent check: the divergence form
    int int J1 O J2 = 2 int int J1.J2/r12 + int int (div J1) r12 (div J2) (O = 2 delta/r - dd r; in momentum space
    (8 pi/q^2)(delta - qhat qhat)), with multipole expansions, gives the same K for test functions.
  * delta term: sum_k <(n,k) s2'| pi delta^3(r12) |s1 (m,k)> = (3/4) int F_n F_m R_s1 R_s2' r^2 dr.
  * Radial double integrals of Slater primitives: int_0^inf dr2 r2^Q e^(-mu r2) int_0^r2 r1^P e^(-lam r1) dr1
    = Gamma(P+Q+2)/((P+1)(lam+mu)^(P+Q+2)) 2F1(1, P+Q+2; P+2; lam/(lam+mu))  (checked against quadrature).
  * p-channel pseudo-states chi_m (energies e_m) from H2 run 7 (bethe_log_ps.py; the sources R_s' are in the span),
    weights w_m(s) = <chi_m|R_s'>, Delta_m(s) = e_m - eps_s. With p^k|s> = -i (1/sqrt3) sum_m w_m(s) |m, k>:
        vertex: k P = sum sigma sigma' (1/3) w_n(s1') w_m(s2) X_nm k/((Delta_n(s1') + k)(Delta_m(s2) + k)),
                X_nm = -(1/2) K_nm(s1, s2') + (3/4) delta_nm(s1, s2'),  subtracted integral -(Dn ln Dn - Dm ln Dm)/(Dn - Dm);
        pwf:    k P = sum sigma sigma' (1/3) K_nm(s1', s2') (-1/Gamma_nm) w_n(s1) w_m(s2) k/(Delta_m(s2) + k),
                Gamma_nm = e_n + e_m - E0,  subtracted integral c Delta ln Delta.
  * Checks: (i) Omega against direct angular quadrature; (ii) Omega against the divergence form; (iii) the radial
    formula against quadrature; (iv) sum rule: the vertex D (coefficient of 1/k) from the pseudo-state sums equals the
    same expression evaluated directly with the source functions R_s' (completeness); (v) convergence over bases;
    (vii) the total log constant equals <[p1^k, [H_ee, p2^k]]> = -Q6T_0/2 (delta part), with the Breit-tensor parts of
    vertex and pwf cancelling (SymPy identities for the double commutator and for laplacian O);
    (vi) the same vertex + pwf formulas with H_ee -> 1/r12 reproduce run 1's alpha^5 cross term l1_cross and its split
    (n2_bethe_cross_output.txt, from H2 run 7's machinery in a different formulation).

Run: python helium/derivation/n2/n2_l1ee_cross.py [--quick]
"""

import argparse
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
import bethe_log_ps as bl  # noqa: E402  (H2 run 7: p-channel pseudo-states, exact Slater integrals)
import c1_parts as cp  # noqa: E402  (H2: exact leading-order expectation values)
import e70_parts as e70  # noqa: E402

mp.mp.dps = 40
S2 = mp.sqrt(2)
PREF = mp.sqrt(3) / (4 * mp.pi)  # A = PREF * F * R_s'
EPS = {"1s": -mp.mpf(1) / 2, "2s": -mp.mpf(1) / 8}
E0 = EPS["1s"] + EPS["2s"]
# Radial functions as lists of (c, j, a) for c r^j e^(-a r) (Z = 1): R_s and R_s' (the latter from bethe_log_ps).
RS = {"1s": [(mp.mpf(2), 0, mp.mpf(1))], "2s": [(1 / S2, 0, mp.mpf(1) / 2), (-1 / (2 * S2), 1, mp.mpf(1) / 2)]}
DRS = {s: [(mp.mpf(c), j, mp.mpf(a)) for (c, j, a) in bl.STATES[s]["sources"][1]] for s in ("1s", "2s")}
# psi = (|1s 2s> - |2s 1s>)/sqrt2: (s1, s2, sigma)
PAIRS = (("1s", "2s", 1), ("2s", "1s", -1))


# ---------------------------------------------------------------- 1. the angular kernel Omega (exact SymPy)
def omega_kernel():
    """Omega(r<, r>) = omega(t)/r>, t = r</r>, from the definition (u = rho substitution, exact)."""
    t, u = sp.symbols("t u", positive=True)
    c = (1 + t**2 - u**2) / (2 * t)  # r> = 1, r< = t; dc = -(u/t) du
    f = (c**2 / u + c * (t - c) * (t * c - 1) / u**3) * u / t
    w = sp.integrate(sp.expand(f), (u, 1 - t, 1 + t))
    omega = sp.expand(sp.simplify(8 * sp.pi**2 * w))
    return t, omega


def omega_numeric(r1, r2):
    """Direct angular quadrature of Omega's definition (check (i))."""
    def g(c):
        rho = mp.sqrt(r1**2 + r2**2 - 2 * r1 * r2 * c)
        return c * (c / rho + (r1 - r2 * c) * (r1 * c - r2) / rho**3)
    return 8 * mp.pi**2 * mp.quad(g, [-1, 0, 1])


def monomials(t, omega):
    """omega(t) = sum_k w_k t^k  ->  list of (k, w_k); Omega = sum_k w_k r<^k r>^(-k-1)."""
    poly = sp.Poly(sp.expand(omega * t**4), t)  # allow t^-4 .. (shifted)
    out = []
    for (deg,), coef in poly.terms():
        out.append((deg - 4, coef))
    return sorted(out)


# ---------------------------------------------------------------- 2. radial double integrals
def tri(P, lam, Q, mu):
    """int_0^inf dr2 r2^Q e^(-mu r2) int_0^r2 r1^P e^(-lam r1) dr1 (P > -1, P + Q + 2 > 0)."""
    n = P + Q + 2
    return mp.gamma(n) / ((P + 1) * (lam + mu) ** n) * mp.hyp2f1(1, n, P + 2, lam / (lam + mu))


def kfun(A1, A2, mono):
    """K[A1, A2] = int int r1^2 r2^2 A1 A2 Omega, for A = list of (c, j, a) (Slater primitives)."""
    tot = mp.mpf(0)
    for (c1, j1, a1) in A1:
        for (c2, j2, a2) in A2:
            s = mp.mpf(0)
            for (k, w) in mono:
                # region r1 < r2: r1^(j1 + 2 + k) r2^(j2 + 2 - k - 1); region r2 < r1: swap roles
                s += w * (tri(j1 + 2 + k, a1, j2 + 1 - k, a2) + tri(j2 + 2 + k, a2, j1 + 1 - k, a1))
            tot += c1 * c2 * s
    return tot


def deltafun(F1, F2, Ra, Rb):
    """(3/4) int F1 F2 Ra Rb r^2 dr."""
    tot = mp.mpf(0)
    for (c1, j1, a1) in F1:
        for (c2, j2, a2) in F2:
            for (c3, j3, a3) in Ra:
                for (c4, j4, a4) in Rb:
                    tot += c1 * c2 * c3 * c4 * bl.I(j1 + j2 + j3 + j4 + 2, a1 + a2 + a3 + a4)
    return mp.mpf(3) / 4 * tot


def prod(F, R):
    """PREF * F * R as a primitive list."""
    return [(PREF * cf * cr, jf + jr, af + ar) for (cf, jf, af) in F for (cr, jr, ar) in R]


# ---------------------------------------------------------------- 3. checks of the kernel
def check_kernel(t, omega, mono):
    out = []
    w = out.append
    om = sp.lambdify(t, omega, "mpmath")
    old = mp.mp.dps
    mp.mp.dps = 25
    for (r1, r2) in ((mp.mpf("0.3"), mp.mpf("1.7")), (mp.mpf("2.5"), mp.mpf("0.9"))):
        rl, rg = min(r1, r2), max(r1, r2)
        exact = om(rl / rg) / rg
        num = omega_numeric(r1, r2)
        w(f"   Omega({r1}, {r2}): closed form {mp.nstr(exact, 15)}, quadrature {mp.nstr(num, 15)}, diff {mp.nstr(exact - num, 2)}")
    # divergence form for test functions A1 = r e^-r, A2 = (1 + r) e^-2r
    A1 = lambda r: r * mp.exp(-r)
    dA1 = lambda r: (1 - r) * mp.exp(-r)
    A2 = lambda r: (1 + r) * mp.exp(-2 * r)
    dA2 = lambda r: (1 - 2 * (1 + r)) * mp.exp(-2 * r)
    a1 = lambda r: dA1(r) + 2 * A1(r) / r
    a2 = lambda r: dA2(r) + 2 * A2(r) / r

    def R(l, x, y):
        lo, hi = min(x, y), max(x, y)
        return lo**l / hi ** (l + 1)

    def K1(x, y):
        lo, hi = min(x, y), max(x, y)
        return lo**3 / (5 * hi**2) - lo

    def inner(f, r2):
        return mp.quad(lambda r1: f(r1, r2), [0, r2, mp.inf])

    div = (4 * mp.pi) ** 2 * mp.quad(lambda r2: inner(lambda r1, r2: r1**2 * r2**2 * (
        2 * A1(r1) * A2(r2) * (R(0, r1, r2) / 3 + 2 * R(2, r1, r2) / 15) + a1(r1) * a2(r2) * K1(r1, r2) / 3), r2),
        [0, 1, mp.inf])
    viaom = mp.quad(lambda r2: inner(lambda r1, r2: r1**2 * r2**2 * A1(r1) * A2(r2) * om(min(r1, r2) / max(r1, r2))
                                     / max(r1, r2), r2), [0, 1, mp.inf])
    viatri = kfun([(mp.mpf(1), 1, mp.mpf(1))], [(mp.mpf(1), 0, mp.mpf(2)), (mp.mpf(1), 1, mp.mpf(2))], mono)
    w(f"   K[r e^-r, (1+r) e^-2r]: via Omega (quadrature) {mp.nstr(viaom, 15)}; divergence form with multipoles "
      f"(quadrature) {mp.nstr(div, 15)}; via Omega and the 2F1 formula {mp.nstr(viatri, 15)}")
    # multipole coefficient K_1 of r12 against quadrature
    x, y = mp.mpf("0.6"), mp.mpf("1.9")
    k1num = mp.mpf(3) / 2 * mp.quad(lambda c: c * mp.sqrt(x**2 + y**2 - 2 * x * y * c), [-1, 1])
    w(f"   multipole K_1 of r12 at (0.6, 1.9): formula {mp.nstr(K1(x, y), 15)}, quadrature {mp.nstr(k1num, 15)}")
    mp.mp.dps = old
    return out, (viaom, div, viatri)


def check_double_commutator():
    """[p1^k, [f(r1 - r2), p2^k]] g = -(laplacian f) g for generic f, g (p = -i grad)."""
    x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    f = sp.Function("f")(x1 - x2, y1 - y2, z1 - z2)
    g = sp.Function("g")(x1, y1, z1, x2, y2, z2)
    v1, v2 = (x1, y1, z1), (x2, y2, z2)

    def p(v, k, h):
        return -sp.I * sp.diff(h, v[k])
    tot = 0
    for k in range(3):
        inner = lambda h: f * p(v2, k, h) - p(v2, k, f * h)  # [f, p2^k] h
        tot += p(v1, k, inner(g)) - inner(p(v1, k, g))
    lap = sum(sp.diff(f, v1[k], 2) for k in range(3))
    return sp.simplify(sp.expand(tot + lap * g)) == 0


def check_laplacian_O():
    """Regular part (r != 0) of laplacian O^ij = (2/r^5)(delta^ij r^2 - 3 r^i r^j); trace of the contact part:
    laplacian O^ii = laplacian(4/r) = -16 pi delta^3, so the contact part is -(16 pi/3) delta^ij delta^3(r)."""
    x, y, z = sp.symbols("x y z", real=True)
    v = (x, y, z)
    rr = sp.sqrt(x**2 + y**2 + z**2)
    ok = True
    for i in range(3):
        for j in range(3):
            O = sp.KroneckerDelta(i, j) / rr + v[i] * v[j] / rr**3
            lap = sum(sp.diff(O, q, 2) for q in v)
            ok &= sp.simplify(lap - 2 * (sp.KroneckerDelta(i, j) * rr**2 - 3 * v[i] * v[j]) / rr**5) == 0
    trace = sp.simplify(sum(sp.KroneckerDelta(i, i) / rr + v[i] * v[i] / rr**3 for i in range(3)) - 4 / rr) == 0
    return ok and trace


# ---------------------------------------------------------------- 4. the pseudo-state sums
def run(kmin, kmax, sub, mono):
    basis = bl.channel_basis(1, kmin, kmax, sub)
    E, C = bl.pseudo_states(basis, 1)
    nb = len(basis)
    F = [[(mp.mpf(1), n0, mp.mpf(z))] for (n0, z) in basis]  # primitives r^n0 e^(-zeta r)
    wv = {}
    for s in ("1s", "2s"):
        ov = bl.overlaps(basis, DRS[s])
        wv[s] = [mp.fsum(C[i, m] * ov[i] for i in range(nb)) for m in range(nb)]
    # primitive matrices, then pseudo-state transform
    Kps, Dps = {}, {}
    for sa in ("1s", "2s"):
        for sb in ("1s", "2s"):
            M = mp.matrix(nb, nb)
            Dm = mp.matrix(nb, nb)
            Aa = [prod(F[i], DRS[sa]) for i in range(nb)]
            Ab = [prod(F[i], DRS[sb]) for i in range(nb)]
            for i in range(nb):
                for j in range(nb):
                    M[i, j] = kfun(Aa[i], Ab[j], mono)
                    Dm[i, j] = deltafun(F[i], F[j], RS[sa], RS[sb])
            Kps[(sa, sb)] = C.T * M * C
            Dps[(sa, sb)] = C.T * Dm * C
    dl = {s: [E[m] - EPS[s] for m in range(nb)] for s in EPS}
    tiny = mp.mpf(10) ** -25

    def Lfun(x, y):
        if abs(x - y) < mp.mpf(10) ** -20:
            return -(mp.log(x) + 1)
        return -(x * mp.log(x) - y * mp.log(y)) / (x - y)

    Ever = Dver = DverB = DverD = mp.mpf(0)
    Epwf = Apwf = Dpwf = mp.mpf(0)
    parts = {"vertex B": mp.mpf(0), "vertex delta": mp.mpf(0)}
    for (s1p, s2p, sgp) in PAIRS:
        for (s1, s2, sg) in PAIRS:
            KX = Kps[(s1, s2p)]
            DX = Dps[(s1, s2p)]
            KP = Kps[(s1p, s2p)]
            for n in range(nb):
                for m in range(nb):
                    # vertex
                    wn, wm = wv[s1p][n], wv[s2][m]
                    dn, dm = dl[s1p][n], dl[s2][m]
                    base = sgp * sg * wn * wm / 3
                    cB = base * (-KX[n, m] / 2)
                    cD = base * DX[n, m]  # deltafun includes the factor 3/4
                    Dver += cB + cD
                    DverB += cB
                    DverD += cD
                    if abs(dn) > tiny and abs(dm) > tiny:
                        Lv = Lfun(dn, dm)
                        Ever += (cB + cD) * Lv
                        parts["vertex B"] += cB * Lv
                        parts["vertex delta"] += cD * Lv
                    # pwf
                    gam = E[n] + E[m] - E0
                    c = sgp * sg * KP[n, m] * (-1 / gam) * wv[s1][n] * wv[s2][m] / 3
                    dd = dl[s2][m]
                    Apwf += c
                    Dpwf += -c * dd
                    if abs(dd) > tiny:
                        Epwf += c * dd * mp.log(dd)
    pre = 2 / (3 * mp.pi)
    # sum rule (iv): vertex D directly from the sources (completeness)
    Ddir = mp.mpf(0)
    for (s1p, s2p, sgp) in PAIRS:
        for (s1, s2, sg) in PAIRS:
            Kd = kfun(prod(DRS[s1p], DRS[s1]), prod(DRS[s2], DRS[s2p]), mono)
            Dd = deltafun(DRS[s1p], DRS[s2], RS[s1], RS[s2p])
            Ddir += sg * sgp * (-Kd / 2 + Dd) / 3
    return dict(nb=nb, Ever=pre * Ever, Epwf=pre * Epwf, Dver=Dver, Ddir=Ddir, Apwf=Apwf, Dpwf=Dpwf, DverB=DverB,
                DverD=DverD,
                EB=pre * parts["vertex B"], Edelta=pre * parts["vertex delta"])


def coulomb_l1_cross(kmin, kmax, sub):
    """Check (vi): the same vertex + pwf formulas with H_ee -> 1/r12 give the cross part of the first-order
    nonrelativistic Bethe-log numerator, N1_cross = -(I_ver + I_pwf), and l1_cross = N1_cross/D0 with D0 = 9/4.
    Run 1 (n2_bethe_cross_output.txt) found l1_cross = 1.711 041 52e-4 with H2 run 7's machinery (a different
    formulation: Daleckii-Krein divided differences, both exchange symmetries), split into psi1 part
    -0.004 823 835 151 and vertex part +0.005 208 819 493 (N1 = -(our I)).
    Coulomb matrix elements: sum_k <(n,k) b|1/r12|a (m,k)> = int int r1^2 r2^2 (F_n R_a)(r1) (F_m R_b)(r2) r</r>^2
    (angular factor (3/(16 pi^2)) (4 pi)^2/3 = 1); the same for <(n,k)(m,k)|1/r12|a b>."""
    basis = bl.channel_basis(1, kmin, kmax, sub)
    E, C = bl.pseudo_states(basis, 1)
    nb = len(basis)
    F = [[(mp.mpf(1), n0, mp.mpf(z))] for (n0, z) in basis]
    mono1 = [(1, mp.mpf(1))]  # Omega_C = r< / r>^2
    wv = {}
    for s in ("1s", "2s"):
        ov = bl.overlaps(basis, DRS[s])
        wv[s] = [mp.fsum(C[i, m] * ov[i] for i in range(nb)) for m in range(nb)]

    def plain(Fi, R):
        return [(cf * cr, jf + jr, af + ar) for (cf, jf, af) in Fi for (cr, jr, ar) in R]
    Cps = {}
    for sa in ("1s", "2s"):
        for sb in ("1s", "2s"):
            M = mp.matrix(nb, nb)
            Aa = [plain(F[i], RS[sa]) for i in range(nb)]
            Ab = [plain(F[i], RS[sb]) for i in range(nb)]
            for i in range(nb):
                for j in range(nb):
                    M[i, j] = kfun(Aa[i], Ab[j], mono1)
            Cps[(sa, sb)] = C.T * M * C
    dl = {s: [E[m] - EPS[s] for m in range(nb)] for s in EPS}
    tiny = mp.mpf(10) ** -25

    def Lfun(x, y):
        if abs(x - y) < mp.mpf(10) ** -20:
            return -(mp.log(x) + 1)
        return -(x * mp.log(x) - y * mp.log(y)) / (x - y)
    Iver = Ipwf = Dv = Dp = mp.mpf(0)
    for (s1p, s2p, sgp) in PAIRS:
        for (s1, s2, sg) in PAIRS:
            for n in range(nb):
                for m in range(nb):
                    dn, dm = dl[s1p][n], dl[s2][m]
                    cv = sgp * sg * wv[s1p][n] * wv[s2][m] * Cps[(s1, s2p)][n, m] / 3
                    Dv += cv
                    if abs(dn) > tiny and abs(dm) > tiny:
                        Iver += cv * Lfun(dn, dm)
                    gam = E[n] + E[m] - E0
                    cp_ = 2 * sgp * sg * Cps[(s1p, s2p)][n, m] * (-1 / gam) * wv[s1][n] * wv[s2][m] / 3
                    Dp += -cp_ * dm
                    if abs(dm) > tiny:
                        Ipwf += cp_ * dm * mp.log(dm)
    n1 = -(Iver + Ipwf)
    # Run 1's split uses F(x) = x ln(2x), i.e. the log cutoff theta(k - 1/2) instead of theta(k - 1). Moving the
    # cutoff from 1 to 1/2 changes each subtracted integral by -ln2 x (its log constant), so N = -I changes by
    # +ln2 x D: run 1's vertex part is ours + ln2 D_ver, its psi1 part ours + ln2 D_pwf; the total D is 0.
    return dict(nb=nb, N1=n1, l1=n1 / (mp.mpf(9) / 4), psi1=-Ipwf, vertex=-Iver, D=Dv + Dp, Dv=Dv, Dp=Dp,
                vertex_run1conv=-Iver + mp.log(2) * Dv, psi1_run1conv=-Ipwf + mp.log(2) * Dp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    out = []
    w = out.append
    t0 = time.time()
    w("N2 run 4: e-e Breit cross term of E_L1 at leading order, 2^3S. Exploratory (D-007); ESTIMATE.")
    t, omega = omega_kernel()
    mono = monomials(t, omega)
    w(f"Omega(r<, r>) = omega(t)/r>, t = r</r>, omega(t) = {omega}")
    w("   monomials (k, w_k) of omega: " + ", ".join(f"({k}, {v})" for k, v in mono))
    monof = [(k, mp.mpf(sp.N(v, 50))) for (k, v) in mono]
    chk, _ = check_kernel(t, omega, monof)
    w("checks of the kernel (25 digits):")
    out.extend(chk)
    grid = [(-2, 6, 2), (-2, 8, 2)] if args.quick else [(-2, 8, 2), (-2, 10, 2), (-2, 12, 2), (-2, 10, 3),
                                                       (-2, 12, 3)]
    res = []
    for (kmin, kmax, sub) in grid:
        r = run(kmin, kmax, sub, monof)
        tot = r["Ever"] + r["Epwf"]
        res.append((kmin, kmax, sub, r, tot))
        w(f"basis zeta = 2^(k/{sub}), k/{sub} in [{kmin}, {kmax}] ({r['nb']} functions): E_ver = {mp.nstr(r['Ever'], 12)}"
          f" (B {mp.nstr(r['EB'], 10)}, delta {mp.nstr(r['Edelta'], 10)}); E_pwf = {mp.nstr(r['Epwf'], 12)};"
          f" total E_L1,ee,cross = {mp.nstr(tot, 12)}  [{time.time() - t0:.0f} s]")
        w(f"   sum rule: D_ver = {mp.nstr(r['Dver'], 15)}, direct {mp.nstr(r['Ddir'], 15)}, diff "
          f"{mp.nstr(r['Dver'] - r['Ddir'], 3)}; pwf A = {mp.nstr(r['Apwf'], 12)}, D_pwf = {mp.nstr(r['Dpwf'], 12)};"
          f" D_ver + D_pwf = {mp.nstr(r['Dver'] + r['Dpwf'], 12)}")
    tots = [x[4] for x in res]
    spread = max(tots) - min(tots)
    w(f"spread of the total over the bases: {mp.nstr(spread, 3)}")
    # Central value: the largest basis; u = the spread over all bases (ESTIMATE). The bases differ in range and
    # spacing; the sum rule holds to working precision in each, so the spread is the only visible basis error.
    last = res[-1][3]
    dsum = last["Dver"] + last["Dpwf"]
    w(f"central (largest basis): E_L1,ee,cross = {mp.nstr(tots[-1], 10)}, u = {mp.nstr(max(spread, mp.mpf(10)**-12), 2)}"
      f" (ESTIMATE: spread over the bases)")
    q6t = cp.leading_values()["S"][e70.S["Q6T"]]
    q6tm = mp.mpf(sp.N(q6t, 50))
    w(f"log constant D_ver + D_pwf = {mp.nstr(dsum, 15)}; expected <[p1^k, [H_ee, p2^k]]> = -Q6T_0/2 = "
      f"{mp.nstr(-q6tm / 2, 15)} (Q6T_0 = {q6t} from H2's hydrogenic_lo.q6t); diff {mp.nstr(dsum + q6tm / 2, 3)}")
    w(f"   split: delta part (vertex only) {mp.nstr(last['DverD'], 15)} (expected -Q6T_0/2, diff "
      f"{mp.nstr(last['DverD'] + q6tm / 2, 3)}); Breit-tensor parts vertex {mp.nstr(last['DverB'], 15)} + pwf "
      f"{mp.nstr(last['Dpwf'], 15)} = {mp.nstr(last['DverB'] + last['Dpwf'], 3)} (expected 0)")
    ok = check_double_commutator()
    w(f"   [p1^k, [f(r1 - r2), p2^k]] = -laplacian f on a test function (SymPy): {ok}")
    ok2 = check_laplacian_O()
    cc = coulomb_l1_cross(-2, 10, 3)
    run1 = (HERE / "n2_bethe_cross_output.txt").read_text()
    import re
    m4 = re.search(r"RESULT sub 4 l1 \S+ l1_cross (\S+)", run1)
    msp = re.search(r"kmin=-5 kmax=16 sub=4.*?psi1 part (\S+), vertex (\S+)\)", run1, re.S)
    w(f"check (vi), the same vertex + pwf formulas with H_ee -> 1/r12 (alpha^5 analogue; basis 2^(k/3), [-2, 10], "
      f"{cc['nb']} functions): l1_cross = {mp.nstr(cc['l1'], 13)} against run 1's {m4.group(1)} (H2 run 7's machinery);"
      f" in run 1's log convention (cutoff 1/2) psi1 part {mp.nstr(cc['psi1_run1conv'], 12)} (run 1: {msp.group(1)}),"
      f" vertex {mp.nstr(cc['vertex_run1conv'], 12)} (run 1: {msp.group(2)}); log constants {mp.nstr(cc['Dv'], 10)}"
      f" + {mp.nstr(cc['Dp'], 10)} = {mp.nstr(cc['D'], 3)} (4 pi <delta(r12)> = 0)")
    w(f"   laplacian O^ij = (2/r^5)(delta^ij r^2 - 3 r^i r^j) - (16 pi/3) delta^ij delta^3(r) (regular part and trace,"
      f" SymPy): {ok2}")
    w("   so the raw log constant is <[p1^k, [H_ee, p2^k]]> = -pi <lap delta^3(r12)> + <(delta^ij/r^3 - 3 r^i r^j/r^5)"
      " p1^i p2^j> - (8 pi/3) <delta^3(r12) p1.p2>; for s-orbital products at leading order the last two vanish"
      " (transverse kernel, gradient currents; psi(r, r) = 0)")
    text = "\n".join(out) + "\n"
    if not args.quick:
        (HERE / "n2_l1ee_cross_output.txt").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
