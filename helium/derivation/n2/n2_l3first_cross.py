"""N2, run 5: E_L3's cross part at first order in the e-e interaction, for 2^3S (pseudo-state sums).

Exploratory (DEVIATIONS.md D-007). ESTIMATE (finite pseudo-state basis; u from basis changes). This is ONE piece of
T_L,cross (NOTES.md section 6.5, item 1). It is not T_N.

Definition (RBL22 = arXiv:2207.04722v1, bethelog_helike3.tex, eq:11, eq:14, eq:16 and eq:a:4). For a ^3S state
(<L^2> = 0) eq:a:4 reads
    P_L3(k) = (k^2/10) [ 3 <Q^ij G Q^ij> - 2 <M^j G P^j> ],   G = (E - H - k)^-1,  P = p1 + p2,
    Q^ij = sum_a (r_a^i p_a^j)^(2) (symmetric traceless),  M^j = sum_a p_a^i (2 delta^ij r_a^2 - r_a^i r_a^j).
eq:a:4 comes from eq:14 by the angular average over k-hat; per pair (a, b) the scalar parts drop out and the
antisymmetric parts give 5 <A_a G A_b>, A_a ~ L_a. Cross part (a != b; in E_L3 the vertex and momentum labels agree,
NOTES.md 5.1): by exchange symmetry of the triplet,
    P_cross(k) = (k^2/10) [ 6 <Q_1 G Q_2> - 4 <M_1 G p_2> ]          (+ 5 sum_{a!=b} <A_a G A_b>, which is O(1/Z^2):
L_2 psi_0 = 0 and <psi_0| L_1 = 0 for 1s2s, so it starts at second order). Both Q and M are Hermitian
([p^i, 2 delta^ij r^2 - r^i r^j] = 0), and on an s orbital R(r)Y00:
    Q^ij |s> = -i r R'(r) (xhat^i xhat^j - delta^ij/3) Y00   (d wave, source r R'),
    M^j  |s> = -i r^2 R'(r) xhat^j Y00                        (p wave, source r^2 R'),   p^j |s> = -i R' xhat^j Y00.
At leading order (hydrogenic 1s2s, no e-e interaction) P_cross = 0 for all k. At first order (one 1/r12, the Z^5
coefficient in Z-scaled units) there are three parts for <X_1 G Y_2>:
    vertex: <psi0| X1 G0 V G0 Y2 |psi0>,   pwf_L: <psi1| X1 G0 Y2 |psi0>,   pwf_R: <psi0| X1 G0 Y2 |psi1>
(the E1 shift multiplies <X1 G0^2 Y2> = 0). Only the multipole l of 1/r12 that matches the rank survives: l = 2
(r<^2/r>^3) for Q, l = 1 (r</r>^2) for M and p. With pseudo-states chi_n (energies e_n) of the channel, source
weights x_n(s) = <chi_n|X-source of s>, Delta_n(s) = e_n - eps_s, Gamma_nm = e_n + e_m - E0, radial integrals
C_nm(sa, sb) = int int r1^2 r2^2 (chi_n R_sa)(r1) (chi_m R_sb)(r2) r<^l/r>^(l+1), and angular factors a_1 = 1/3,
a_2 = 2/15 (SymPy below):
    vertex = (1/2) sum sig' sig a_l x_n(s1') y_m(s2) C_nm(s1, s2') / ((Delta_n(s1') + k)(Delta_m(s2) + k)),
    pwf_L  = -(1/2) sum sig' sig a_l C_nm(s1', s2') x_n(s1) y_m(s2) / (Gamma_nm (Delta_m(s2) + k)),
    pwf_R  = -(1/2) sum sig' sig a_l C_nm(s1', s2') x_n(s1) y_m(s2) / (Gamma_nm (Delta_n(s1) + k)),
with psi0 = (|1s 2s> - |2s 1s>)/sqrt2 = sum over (s1, s2, sig).
k-integral (RBL22 eq:16; Z-scaled photon energies, theta(k - 1), the beta_L convention used in runs 2 and 4):
    E_L3,cross = (2/(3 pi)) int_0^inf dk [k P - G k^2 - F k - A - D theta(k - 1)/k]
(no B/sqrt(k) or C ln k/k term in the cross part: NOTES.md 6.5, judgment; tested here by the convergence of the
moments with the basis range). With k P = c k^3/((k + a)(k + b)) the subtracted integral is
(a^3 ln a - b^3 ln b)/(b - a), and with k P = c k^3/(k + a) it is a^3 ln a.

Checks:
  (i)   angular factors a_1, a_2 and the eq:a:4 reduction of eq:14's projector integrals (SymPy);
  (ii)  sources in the span of the bases: sum_n x_n^2 = <source|source> to working precision;
  (iii) the exact F coefficient: the k^1 term of the cross part is F_cross = -(1/5)<1/r12> (YPP18 = arXiv:1808.00806v3,
        bethe_rel_v4.tex, F_3 = <E - V - 1/(5r)>; its 1/(5r) is exactly the a != b part, derived in SymPy in
        check_F_cross) = -(1/5)(137/729) for 2^3S at first order;
  (iv)  the same code with X = Y = p, l = 1 and the Bethe-log k-power reproduces run 1's alpha^5 l1_cross;
  (v)   pwf_L = pwf_R for the Q term (X = Y);
  (vi)  convergence of the moments G, F, A, D and of the finite part over the basis range and spacing;
  (vii) D against run 3's Z part, -(2/15) Z Q3 + (4/5) Z Q62 + (7/5) Z Q18 = -0.060 373 at leading order; the rest of
        the cross D is YPP18's T5 + T6 + T7 e-e part, (3/4)(T5 + T6 + T7) = -(7/15) p 4 pi delta(r) p + (1/4) P T P
        + p T p = -(7/15) Q6T + (1/2) <p1 T p1 + p2 T p2>, T = delta/r^3 - 3 r r/r^5 (not evaluated here).

Run: python helium/derivation/n2/n2_l3first_cross.py [--quick]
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
sys.path.insert(0, str(HERE))
import bethe_log_ps as bl  # noqa: E402  (H2 run 7: Slater-basis pseudo-states, exact one-centre integrals)
import c1_parts as cp  # noqa: E402  (H2: exact leading-order expectation values)
import n2_l1ee_cross as l1  # noqa: E402  (run 4: radial double integrals of Slater primitives, tri)

mp.mp.dps = 50
S2 = mp.sqrt(2)
HALF = mp.mpf(1) / 2
EPS = {"1s": -HALF, "2s": -HALF / 4}
E0 = EPS["1s"] + EPS["2s"]
RS = {"1s": [(mp.mpf(2), 0, mp.mpf(1))], "2s": [(1 / S2, 0, HALF), (-1 / (2 * S2), 1, HALF)]}
DRS = {"1s": [(mp.mpf(-2), 0, mp.mpf(1))], "2s": [(-1 / S2, 0, HALF), (1 / (4 * S2), 1, HALF)]}  # R_s'
SRC = {
    "p": {s: DRS[s] for s in DRS},                                              # p^j |s>:  R'
    "M": {s: [(c, j + 2, a) for (c, j, a) in DRS[s]] for s in DRS},             # M^j |s>:  r^2 R'
    "Q": {s: [(c, j + 1, a) for (c, j, a) in DRS[s]] for s in DRS},             # Q^ij|s>:  r R'
}
PAIRS = (("1s", "2s", 1), ("2s", "1s", -1))
TINY = mp.mpf(10) ** -30


# ---------------------------------------------------------------- 1. angular algebra (exact SymPy)
def angular_checks():
    """a_l = (1/(4 pi)^2) int int [sum_mu T^mu(1) T^mu(2)] P_l(c) dOmega1 dOmega2 for the vector (l = 1) and the
    symmetric traceless tensor (l = 2), using sum_j x1^j x2^j = c and sum_ij (x1x1 - d/3)(x2x2 - d/3) = c^2 - 1/3;
    and eq:14 -> eq:a:4: (4/15) T.U - (1/15) tr T tr U - (1/15) T.U^T = 3 Q.Q' + 5 A.A' + 0 S S' for generic
    3 x 3 matrices T (left, p^i r^n) and U (right, r^m p^j), with Q, A, S the traceless symmetric, antisymmetric
    and trace parts (times 15/... normalisation of RBL22: (3/(8 pi)) 4 pi = 3/2; 3/2 x 1/15 = 1/10)."""
    c = sp.symbols("c")
    P1, P2 = c, (3 * c**2 - 1) / 2
    # int dOmega1 dOmega2 f(c) = 8 pi^2 int_-1^1 f(c) dc
    a1 = sp.Rational(1, 16) / sp.pi**2 * 8 * sp.pi**2 * sp.integrate(c * P1, (c, -1, 1))
    a2 = sp.Rational(1, 16) / sp.pi**2 * 8 * sp.pi**2 * sp.integrate((c**2 - sp.Rational(1, 3)) * P2, (c, -1, 1))
    # the identity sum_ij (x1^i x1^j - d/3)(x2^i x2^j - d/3) = c^2 - 1/3 with explicit unit vectors
    t1, f1, t2, f2 = sp.symbols("t1 f1 t2 f2", real=True)
    x1 = [sp.sin(t1) * sp.cos(f1), sp.sin(t1) * sp.sin(f1), sp.cos(t1)]
    x2 = [sp.sin(t2) * sp.cos(f2), sp.sin(t2) * sp.sin(f2), sp.cos(t2)]
    cc = sum(x1[i] * x2[i] for i in range(3))
    tt = sum((x1[i] * x1[j] - sp.KroneckerDelta(i, j) / 3) * (x2[i] * x2[j] - sp.KroneckerDelta(i, j) / 3)
             for i in range(3) for j in range(3))
    ok_tt = sp.simplify(sp.expand(tt - (cc**2 - sp.Rational(1, 3)))) == 0
    # projector integrals of eq:a:3 and the reduction to eq:a:4 for generic matrices
    T = sp.Matrix(3, 3, sp.symbols("T0:9"))
    U = sp.Matrix(3, 3, sp.symbols("U0:9"))
    th, ph = sp.symbols("th ph", real=True)
    kv = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]
    cache = {}

    def kavg(idx):
        """(1/(4 pi)) int dOmega_k of the product of k-hat components idx (exact)."""
        key = tuple(sorted(idx))
        if key not in cache:
            f = sp.Integer(1)
            for q in key:
                f *= kv[q]
            cache[key] = sp.integrate(sp.integrate(sp.expand(f * sp.sin(th)), (ph, 0, 2 * sp.pi)),
                                      (th, 0, sp.pi)) / (4 * sp.pi)
        return cache[key]
    # (1/(4 pi)) int dOmega_k (d^ij - k^i k^j) k^n k^m T^in U^mj  (T row index i, col n; U row m, col j)
    avg = 0
    for i in range(3):
        for j in range(3):
            for n in range(3):
                for m in range(3):
                    coef = sp.KroneckerDelta(i, j) * kavg((n, m)) - kavg((i, j, n, m))
                    if coef != 0:
                        avg += coef * T[i, n] * U[m, j]

    def parts(X):
        S = X.trace() / 3
        Qp = (X + X.T) / 2 - S * sp.eye(3)
        A = (X - X.T) / 2
        return S, Qp, A
    # right operator r^m p^j: as a tensor with (j, m) = (row, col) to match the left's (i, n)
    Ut = U.T
    sT, qT, aT = parts(T)
    sU, qU, aU = parts(Ut)
    dot = lambda X, Y: sum(X[i, j] * Y[i, j] for i in range(3) for j in range(3))
    target = sp.Rational(1, 15) * (3 * dot(qT, qU) + 5 * dot(aT, aU))
    ok_red = sp.simplify(sp.expand(avg - target)) == 0
    return a1, a2, ok_tt, ok_red


def check_F_cross():
    """The exact F target, by SymPy. YPP18's F_3 = (3/2) sum_ab int (d - kk) delta'_k2 <A_a (H - E) B_b>, A_a =
    p_a^i e^(-ik.r_a), B_b = p_b^j e^(ik.r_b). For a != b, (H - E) psi = 0 and real psi give
    <A_1 (H - E) B_2> + <A_2 (H - E) B_1> = (1/2)<[A_1, [H, B_2]]> + (1/2)<[A_2, [H, B_1]]>, and only V_ee survives in
    [A_1, [H, B_2]] (the other parts of H are sums of one-electron operators). Checked here: (1) on a generic test function
    g, [p1^i e^(-ik.r1), [f(r1 - r2), p2^j e^(ik.r2)]] g = -e^(-ik.(r1 - r2)) (d_i d_j f) g (a multiplication operator);
    (2) its k^2 coefficient, averaged with (d - kk) over k-hat, contracted, for f = 1/r (r != 0), times
    (3/2) x (1/2) x 2 = 3/2, is -1/(5r). Returns (ok1, coefficient of 1/r)."""
    x1, y1, z1, x2, y2, z2, kx, ky, kz = sp.symbols("x1 y1 z1 x2 y2 z2 kx ky kz", real=True)
    v1, v2, kk = (x1, y1, z1), (x2, y2, z2), (kx, ky, kz)
    f = sp.Function("f")(x1 - x2, y1 - y2, z1 - z2)
    g = sp.Function("g")(x1, y1, z1, x2, y2, z2)
    e1 = sp.exp(-sp.I * sum(kk[q] * v1[q] for q in range(3)))
    e2 = sp.exp(sp.I * sum(kk[q] * v2[q] for q in range(3)))
    ok1 = True
    for (i, j) in ((0, 0), (0, 1), (2, 1)):
        A = lambda h: -sp.I * sp.diff(e1 * h, v1[i])          # p1^i e^(-ik.r1) h  (e to the right of p)
        B = lambda h, j=j: -sp.I * sp.diff(e2 * h, v2[j])     # p2^j e^(ik.r2) h
        inner = lambda h, B=B: f * B(h) - B(f * h)            # [f, B] h
        dc = A(inner(g)) - inner(A(g))                        # [A, [f, B]] g
        target = -e1 * e2 * sp.diff(f, v1[i], v1[j]) * g      # d_i d_j f with respect to r = r1 - r2
        ok1 &= sp.simplify(sp.expand(dc - target)) == 0
    # (2) k^2 coefficient of -e^(-ik.r) d_i d_j (1/r): +(1/2)(k.r)^2 d_i d_j (1/r); k-hat average with (d - kk)
    X, Y, Z = sp.symbols("X Y Z", real=True)
    rv = (X, Y, Z)
    rr = sp.sqrt(X**2 + Y**2 + Z**2)
    th, ph = sp.symbols("th ph", real=True)
    kv = [sp.sin(th) * sp.cos(ph), sp.sin(th) * sp.sin(ph), sp.cos(th)]
    tot = 0
    for i in range(3):
        for j in range(3):
            dd = sp.diff(1 / rr, rv[i], rv[j])
            for m in range(3):
                for n in range(3):
                    w_ = (sp.KroneckerDelta(i, j) - kv[i] * kv[j]) * kv[m] * kv[n]
                    avg = sp.integrate(sp.integrate(sp.expand(w_ * sp.sin(th)), (ph, 0, 2 * sp.pi)),
                                       (th, 0, sp.pi)) / (4 * sp.pi)
                    if avg != 0:
                        tot += avg * sp.Rational(1, 2) * rv[m] * rv[n] * dd
    coef = sp.simplify(sp.Rational(3, 2) * tot * rr)  # (3/2) x [(1/2) x 2 orderings]; times r -> coefficient of 1/r
    return ok1, coef


# ---------------------------------------------------------------- 2. bases and pseudo-states
def basis(chan, kmin, kmax, sub):
    zs = [mp.mpf(2) ** (mp.mpf(k) / sub) for k in range(kmin * sub, kmax * sub + 1)]
    if chan == "p":  # e^(-zeta r) plus the extras that put R', r^2 R' (and 2p) exactly in the span
        return [(0, z) for z in zs] + [(1, HALF), (2, mp.mpf(1)), (2, HALF), (3, HALF)]
    return [(1, z) for z in zs] + [(2, HALF)]  # d: r e^(-zeta r) plus r^2 e^(-r/2) (r R' in the span)


def plain(Fi, R):
    return [(cf * cr, jf + jr, af + ar) for (cf, jf, af) in Fi for (cr, jr, ar) in R]


def channel(chan, kmin, kmax, sub):
    l = 1 if chan == "p" else 2
    b = basis(chan, kmin, kmax, sub)
    E, C = bl.pseudo_states(b, l)
    nb = len(b)
    F = [[(mp.mpf(1), n0, z)] for (n0, z) in b]
    names = ("p", "M") if chan == "p" else ("Q",)
    wts, normerr = {}, {}
    for nm in names:
        wts[nm] = {}
        for s in ("1s", "2s"):
            ov = bl.overlaps(b, SRC[nm][s])
            wts[nm][s] = [mp.fsum(C[i, m] * ov[i] for i in range(nb)) for m in range(nb)]
            normerr[(nm, s)] = mp.fsum(x**2 for x in wts[nm][s]) - bl.source_norms(SRC[nm][s])
    mono = [(l, mp.mpf(1))]
    Cm = {}
    for sa in ("1s", "2s"):
        for sbb in ("1s", "2s"):
            Mx = mp.matrix(nb, nb)
            Aa = [plain(F[i], RS[sa]) for i in range(nb)]
            Ab = [plain(F[i], RS[sbb]) for i in range(nb)]
            for i in range(nb):
                for j in range(nb):
                    Mx[i, j] = l1.kfun(Aa[i], Ab[j], mono)
            Cm[(sa, sbb)] = C.T * Mx * C
    return dict(E=E, nb=nb, w=wts, C=Cm, normerr=normerr, l=l)


# ---------------------------------------------------------------- 3. the sums
def xlogx(a, p):
    return mp.mpf(0) if abs(a) < TINY else a**p * mp.log(a)


def Lv(a, b, p):
    """Subtracted k-integral of k^p/((k + a)(k + b)), p odd: (a^p ln a - b^p ln b)/(b - a)."""
    if abs(a - b) < mp.mpf(10) ** -25:
        return mp.mpf(0) if abs(a) < TINY else -(p * a ** (p - 1) * mp.log(a) + a ** (p - 1))
    return (xlogx(a, p) - xlogx(b, p)) / (b - a)


def term(ch, xname, yname, a_l, p, weight):
    """<X_1 G Y_2> at first order, times weight; k P = weight * k^p * T(k). Returns finite part I (the subtracted
    k-integral, without 2/(3 pi)), the moments (coefficients of k^2, k, 1, 1/k in k P for p = 3) and the parts."""
    E, nb, C = ch["E"], ch["nb"], ch["C"]
    x, y = ch["w"][xname], ch["w"][yname]
    dl = {s: [E[m] - EPS[s] for m in range(nb)] for s in EPS}
    out = {k: mp.mpf(0) for k in ("Iv", "Il", "Ir", "G", "F", "A", "D", "Fv", "Fp", "Dv", "Dp")}
    for (s1p, s2p, sgp) in PAIRS:
        for (s1, s2, sg) in PAIRS:
            CV = C[(s1, s2p)]
            CP = C[(s1p, s2p)]
            for n in range(nb):
                xn_v = x[s1p][n]
                an = dl[s1p][n]
                xn_p = x[s1][n]
                for m in range(nb):
                    # vertex
                    c = weight * HALF * sgp * sg * a_l * xn_v * y[s2][m] * CV[n, m]
                    b = dl[s2][m]
                    out["Iv"] += c * Lv(an, b, p)
                    if p == 3:
                        out["F"] += c
                        out["Fv"] += c
                        out["A"] += -c * (an + b)
                        out["D"] += c * (an**2 + an * b + b**2)
                        out["Dv"] += c * (an**2 + an * b + b**2)
                    # pwf (both sides share the coefficient)
                    gam = E[n] + E[m] - E0
                    cpw = -weight * HALF * sgp * sg * a_l * CP[n, m] * xn_p * y[s2][m] / gam
                    aL = dl[s2][m]
                    aR = dl[s1][n]
                    out["Il"] += cpw * xlogx(aL, p)
                    out["Ir"] += cpw * xlogx(aR, p)
                    if p == 3:
                        out["G"] += 2 * cpw
                        out["F"] += -cpw * (aL + aR)
                        out["Fp"] += -cpw * (aL + aR)
                        out["A"] += cpw * (aL**2 + aR**2)
                        out["D"] += -cpw * (aL**3 + aR**3)
                        out["Dp"] += -cpw * (aL**3 + aR**3)
    out["I"] = out["Iv"] + out["Il"] + out["Ir"]
    return out


def poles(ch, xname, yname, a_l, weight):
    """The pseudo-state representation of k P = weight * k^3 * <X_1 G Y_2>_first order as pole lists:
    vertex (c, a, b): c k^3/((k + a)(k + b)); pwf (c, a): c k^3/(k + a)."""
    E, nb, C = ch["E"], ch["nb"], ch["C"]
    x, y = ch["w"][xname], ch["w"][yname]
    dl = {s: [E[m] - EPS[s] for m in range(nb)] for s in EPS}
    V, P = [], []
    for (s1p, s2p, sgp) in PAIRS:
        for (s1, s2, sg) in PAIRS:
            CV = C[(s1, s2p)]
            CP = C[(s1p, s2p)]
            for n in range(nb):
                for m in range(nb):
                    V.append((weight * HALF * sgp * sg * a_l * x[s1p][n] * y[s2][m] * CV[n, m], dl[s1p][n], dl[s2][m]))
                    cpw = -weight * HALF * sgp * sg * a_l * CP[n, m] * x[s1][n] * y[s2][m] / (E[n] + E[m] - E0)
                    P.append((cpw, dl[s2][m], "L"))
                    P.append((cpw, dl[s1][n], "R"))
    return V, P


def Rk(V, P, k):
    """R(k) = k P - G k^2 - F k - A for the pole lists (exact for the pseudo-state function)."""
    s = mp.mpf(0)
    for (c, a, b) in V:
        if abs(a - b) < mp.mpf(10) ** -25:
            s += c * (3 * a**2 * (k + a) - a**3) / (k + a) ** 2  # limit b -> a: d/da [a^3/(k + a)]
        else:
            s += c * (-a**3 / (k + a) + b**3 / (k + b)) / (b - a)
    for (c, a, _) in P:
        s += -c * a**3 / (k + a)
    return s


def lnq(K, a):
    return mp.mpf(0) if abs(a) < TINY else mp.log((K + a) / a)


def intR(V, P, K):
    """int_0^K R(k) dk, exact for the pole lists."""
    s = mp.mpf(0)
    for (c, a, b) in V:
        if abs(a - b) < mp.mpf(10) ** -25:
            s += c * (3 * a**2 * lnq(K, a) + a**3 / (K + a) - a**2) if abs(a) > TINY else 0  # d/da [a^3 ln((K+a)/a)]
        else:
            s += c * (-(a**3) * lnq(K, a) + b**3 * lnq(K, b)) / (b - a)
    for (c, a, _) in P:
        s += -c * a**3 * lnq(K, a)
    return s


KGRID = [mp.mpf(2) ** j for j in range(0, 13)]  # k = 1 .. 4096 (Z-scaled)


def compute(kmin, kmax, sub, a1, a2):
    t0 = time.time()
    chp = channel("p", kmin, kmax, sub)
    chd = channel("d", kmin, kmax, sub)
    tQ = term(chd, "Q", "Q", a2, 3, mp.mpf(6) / 10)
    tM = term(chp, "M", "p", a1, 3, mp.mpf(-4) / 10)
    # check (iv): Bethe-log analogue, X = Y = p, k P = k T(k) (p = 1), both orderings (weight 2)
    tB = term(chp, "p", "p", a1, 1, mp.mpf(2))
    pol = {"Q": poles(chd, "Q", "Q", a2, mp.mpf(6) / 10), "M": poles(chp, "M", "p", a1, mp.mpf(-4) / 10)}
    kR = {t: [k * Rk(*pol[t], k) for k in KGRID] for t in pol}
    res = dict(nbp=chp["nb"], nbd=chd["nb"], Q=tQ, M=tM, B=tB, pol=pol, kR=kR,
               normerr=max(abs(v) for ch in (chp, chd) for v in ch["normerr"].values()),
               l1=-tB["I"] / (mp.mpf(9) / 4), secs=time.time() - t0)
    for k in ("G", "F", "A", "D"):
        res[k] = tQ[k] + tM[k]
    return res


def lsq(rows, ys):
    """Least squares for small systems (mpmath)."""
    A = mp.matrix(rows)
    b = mp.matrix(ys)
    return mp.lu_solve(A.T * A, A.T * b)


def fit(ks, vals, form, Dfix=None):
    """Fit k R(k) on the window to D + E k^-1/2 (form 'E') or D + E k^-1/2 + E2/k ('EE'); with Dfix, D is fixed;
    form 'CE' adds C ln k (diagnostic for a ln k/k term)."""
    rows, ys = [], []
    for k, v in zip(ks, vals):
        r = [] if Dfix is not None else [mp.mpf(1)]
        if form.startswith("C"):
            r.append(mp.log(k))
        r.append(k ** (-HALF))
        if form.endswith("EE"):
            r.append(1 / k)
        rows.append(r)
        ys.append(v - (Dfix if Dfix is not None else 0))
    sol = lsq(rows, ys)
    j = 0
    out = {}
    if Dfix is None:
        out["D"] = sol[0]
        j = 1
    else:
        out["D"] = Dfix
    out["C"] = mp.mpf(0)
    if form.startswith("C"):
        out["C"] = sol[j]
        j += 1
    out["E"] = sol[j]
    out["E2"] = sol[j + 1] if form.endswith("EE") else mp.mpf(0)
    out["resid"] = max(abs(v - (out["D"] + out["C"] * mp.log(k) + out["E"] * k ** (-HALF) + out["E2"] / k))
                       for k, v in zip(ks, vals))
    return out


def ptp_ee():
    """<p1^i T^ij p1^j>_0 for 2^3S, T = PV(delta^ij/r^3 - 3 r^i r^j/r^5), r = r1 - r2 (quadrature, 30 digits).
    T_PV = -d_i d_j (1/r) - (4 pi/3) delta^ij delta^3(r). For s-orbital products, by parts in r1 and the angular
    average over r2-hat (int dOmega2 d_1^j (1/r12) = -4 pi x1hat^j theta(r1 - r2)/r1^2):
      F1 = -int_0^inf r2^2 dr2 [-Psi_1(r2, r2)^2 + 2 int_r2^inf Psi_1(r1, r2)^2/r1 dr1],
      F2 = -(1/3) int_0^inf r^2 Psi_1(r, r)^2 dr,   Psi_1 = d Psi/d r1,  Psi = (R1s R2s - R2s R1s)/sqrt2."""
    old = mp.mp.dps
    mp.mp.dps = 30
    s2 = mp.sqrt(2)
    R1 = lambda r: 2 * mp.exp(-r)
    dR1 = lambda r: -2 * mp.exp(-r)
    R2 = lambda r: (1 / s2) * (1 - r / 2) * mp.exp(-r / 2)
    dR2 = lambda r: (1 / s2) * (-1 + r / 4) * mp.exp(-r / 2)
    P1 = lambda r1, r2: (dR1(r1) * R2(r2) - dR2(r1) * R1(r2)) / s2
    inner = lambda r2: mp.quad(lambda r1: P1(r1, r2) ** 2 / r1, [r2, r2 + 1, r2 + 10, mp.inf])
    F1 = -mp.quad(lambda r2: r2**2 * (-P1(r2, r2) ** 2 + 2 * inner(r2)), [0, 1, 5, 20, mp.inf])
    F2 = -mp.mpf(1) / 3 * mp.quad(lambda r: r**2 * P1(r, r) ** 2, [0, 1, 5, 20, mp.inf])
    mp.mp.dps = old
    return F1, F2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    out = []

    def w(s):
        out.append(s)
        print(s, flush=True)
    w("N2 run 5: E_L3's cross part at first order in the e-e interaction, 2^3S. Exploratory (D-007); ESTIMATE.")
    a1, a2, ok_tt, ok_red = angular_checks()
    w(f"(i) angular factors (SymPy): a_1 = {a1}, a_2 = {a2}; sum_ij (x1x1 - d/3)(x2x2 - d/3) = c^2 - 1/3: {ok_tt};"
      f" eq:14's projector average = (1/15)(3 Q.Q' + 5 A.A' + 0 S S') for generic tensors: {ok_red}")
    a1m, a2m = mp.mpf(sp.Rational(a1).p) / sp.Rational(a1).q, mp.mpf(sp.Rational(a2).p) / sp.Rational(a2).q
    J = l1.kfun(plain(RS["1s"], RS["1s"]), plain(RS["2s"], RS["2s"]), [(0, mp.mpf(1))])
    Kx = l1.kfun(plain(RS["1s"], RS["2s"]), plain(RS["1s"], RS["2s"]), [(0, mp.mpf(1))])
    inv_r12 = J - Kx
    okF, cF = check_F_cross()
    w(f"(iii) F target (SymPy): [p1^i e^(-ik.r1), [f(r1 - r2), p2^j e^(ik.r2)]] = -e^(-ik.r) d_i d_j f on a test"
      f" function: {okF}; its k^2 coefficient, (d - kk)-averaged, times 3/2, for f = 1/r: {cF}/r (YPP18's F_3 = <E - V - 1/(5r)>)")
    w(f"<1/r12>_0 (2^3S, Z = 1) = J - K = {mp.nstr(J, 20)} - {mp.nstr(Kx, 20)} = {mp.nstr(inv_r12, 20)} (exact 137/729 ="
      f" {mp.nstr(mp.mpf(137) / 729, 20)}); target F_cross = -(1/5)<1/r12> = {mp.nstr(-inv_r12 / 5, 20)}")
    lo = cp.leading_values()["S"]
    import n2_groups as ng  # noqa: E402
    q3, q62, q18, q6t = (lo[ng.S[n]] for n in ("Q3", "Q62", "Q18", "Q6T"))
    dz = sp.Rational(-2, 15) * q3 + sp.Rational(4, 5) * q62 + sp.Rational(7, 5) * q18
    dzm = mp.mpf(sp.N(dz, 40))
    F1, F2 = ptp_ee()
    dee = -mp.mpf(7) / 15 * mp.mpf(sp.N(q6t, 40)) + F1 + F2
    Dt = dzm + dee
    w(f"(vii) target D of the cross part at Z^5: run 3's Z part {mp.nstr(dzm, 15)} + e-e part {mp.nstr(dee, 15)} ="
      f" {mp.nstr(Dt, 15)}")
    w(f"   e-e part = (3/4)(T5 + T6 + T7) of YPP18 = -(7/15) Q6T_0 + (1/2)<p1 T p1 + p2 T p2>_0, Q6T_0 = {q6t};"
      f" <p1 T p1>_0 = F1 + F2 = {mp.nstr(F1, 15)} + {mp.nstr(F2, 15)} (quadrature; F1 equals Q18_0 ="
      f" {mp.nstr(mp.mpf(sp.N(q18, 40)), 15)} to {mp.nstr(abs(F1 - mp.mpf(sp.N(q18, 40))), 2)}, F2 = -1/486 to"
      f" {mp.nstr(abs(F2 + mp.mpf(1) / 486), 2)})")
    grid = [(-2, 8, 3), (-2, 8, 4)] if args.quick else [(-2, 8, 3), (-2, 12, 3), (-2, 8, 4), (-2, 10, 4)]
    res = []
    w("")
    w("A. Moments of k P from the pseudo-state sums. G, F and A converge, and F is exact; the pseudo-state D does not")
    w("   converge (the velocity-form source p|s> = R' is not smooth at r = 0, so its high moments in a finite basis")
    w("   grow with the basis range), so D is taken from (vii) and the finite part from k R(k) at finite k (B-D):")
    for (kmin, kmax, sub) in grid:
        r = compute(kmin, kmax, sub, a1m, a2m)
        res.append(((kmin, kmax, sub), r))
        w(f"basis zeta = 2^(k/{sub}), k/{sub} in [{kmin}, {kmax}] (p: {r['nbp']}, d: {r['nbd']} functions; {r['secs']:.0f} s):")
        w(f"   G = {mp.nstr(r['G'], 14)}, F = {mp.nstr(r['F'], 14)} (exact target {mp.nstr(-inv_r12 / 5, 14)},"
          f" diff {mp.nstr(r['F'] + inv_r12 / 5, 3)}), A = {mp.nstr(r['A'], 12)}, pseudo-state D = {mp.nstr(r['D'], 8)}")
        w(f"   (ii) source norms: max |sum x^2 - <src|src>| = {mp.nstr(r['normerr'], 3)};  (iv) Bethe-log analogue"
          f" l1_cross = {mp.nstr(r['l1'], 13)} (run 1: 1.711041519e-4)")
    w("")
    w("B. k R(k) = k [k P - G k^2 - F k - A] at fixed k (Z-scaled photon energy), Q term and M term, by basis:")
    w("   k     " + "".join(f"  Q{b}  M{b}".ljust(34) for (b, _) in res))
    for i, k in enumerate(KGRID):
        w(f"   {int(k):5d} " + "".join(f"  {mp.nstr(r['kR']['Q'][i], 9):>13} {mp.nstr(r['kR']['M'][i], 9):>14}"
                                       for (_, r) in res))
    w("")
    w("C. Large-k fits of the total k R(k) = Q + M (no ln k term expected; form CE tests for one):")
    fits = []
    for (b, r) in res:
        tot = [q + m_ for q, m_ in zip(r["kR"]["Q"], r["kR"]["M"])]
        for (j0, j1) in ((5, 9), (6, 10), (4, 9)):
            ks, vs = KGRID[j0:j1 + 1], tot[j0:j1 + 1]
            for form in ("E", "EE", "CE"):
                f = fit(ks, vs, form)
                w(f"   basis {b}, k = 2^{j0}..2^{j1}, free D, form {form}: D = {mp.nstr(f['D'], 8)} (target {mp.nstr(Dt, 8)}),"
                  f" C = {mp.nstr(f['C'], 4)}, E = {mp.nstr(f['E'], 6)}, E2 = {mp.nstr(f['E2'], 4)}, resid {mp.nstr(f['resid'], 2)}")
            for form in ("E", "EE"):
                f = fit(ks, vs, form, Dfix=Dt)
                fits.append((b, (j0, j1), form, f))
                w(f"   basis {b}, k = 2^{j0}..2^{j1}, D fixed to the target, form {form}: E = {mp.nstr(f['E'], 6)},"
                  f" E2 = {mp.nstr(f['E2'], 4)}, resid {mp.nstr(f['resid'], 2)}")
    w("")
    w("D. Finite part E_L3,cross = (2/(3 pi)) [int_0^K R dk - D ln K + int_K^inf (R - D/k) dk], D = target (vii),")
    w("   R below K from the pseudo-states (exact integral), the tail from the fitted E/sqrt(k)^3 + E2/k^2:")
    vals = []
    for (b, win, form, f) in fits:
        r = dict(res)[b]
        for jK in (7, 8, 9):
            K = KGRID[jK]
            I = intR(*r["pol"]["Q"], K) + intR(*r["pol"]["M"], K) - Dt * mp.log(K) + 2 * f["E"] / mp.sqrt(K) + f["E2"] / K
            e = 2 / (3 * mp.pi) * I
            vals.append((b, win, form, int(K), e))
    for (b, win, form, K, e) in vals:
        w(f"   basis {b}, fit window 2^{win[0]}..2^{win[1]}, form {form}, K = {K}: E_L3,cross = {mp.nstr(e, 9)}")
    es = [v[4] for v in vals]
    big = [v[4] for v in vals if v[0] == res[-1][0]]
    cen = [v[4] for v in vals if v[0] == res[-1][0] and v[1] == (5, 9) and v[2] == "EE" and v[3] == 256][0]
    w("")
    w(f"E. Result (ESTIMATE): E_L3,cross = {mp.nstr(cen, 6)} (largest basis {res[-1][0]}, window 2^5..2^9, form EE, K = 256);"
      f" all {len(es)} variants span {mp.nstr(min(es), 6)} .. {mp.nstr(max(es), 6)}; largest basis alone"
      f" {mp.nstr(min(big), 6)} .. {mp.nstr(max(big), 6)}. u = max |variant - central| = {mp.nstr(max(abs(x - cen) for x in es), 2)}"
      f" (spread over bases, fit windows and forms, and K)")
    text = "\n".join(out) + "\n"
    if not args.quick:
        (HERE / "n2_l3first_cross_output.txt").write_text(text)


if __name__ == "__main__":
    main()
