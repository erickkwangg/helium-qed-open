"""W3c run 23: the regularized perturbed state delta psi_A of helium 2³S, which E_L1's P_pwf needs, with its source
vector at 50 digits. Blind to the lead (NOTES.md section 0). No integral over k and no value of E_L1 is formed here.

YPP18 (arXiv:1808.00806v3, e-print file bethe_rel_v4.tex, source lines 352 to 404, `eq:HA`) writes the Breit
correction to the state as delta psi = delta psi_A - (Q - <Q>) psi with

    delta psi_A = (E - H)'^-1 (H_A - <H_A>) psi,
    H_A = -(1/2)(E - V)^2 + (1/4) lap1 lap2 - (Z/4)(r1/r1^3).grad1 - (Z/4)(r2/r2^3).grad2 - (1/2) p1 B p2,
    B^ij = d^ij / r + r^i r^j / r^3,   V = -Z/r1 - Z/r2 + 1/r,   r = |r1 - r2|

(run 22 checked in SymPy that H4 psi = H_A psi + {H - E, Q} psi on eigenstates, he_pl1_ops.py). The same operator
is P06's H'_A (eq. label `11`), so the second-order energy E'_A = <psi|H_A (E - H)'^-1 H_A|psi> / <psi|psi> is the
quantity R3c computed for 2³S (helium/checks/r3c/NOTES.md sections 4 and 4r; its code is from 2026-12-16, before W3
started). E'_A checks delta psi_A: it is <(H_A - <H_A>) psi|delta psi_A> / <psi|psi>.

The source vector b_i = <phi_i|H_A psi> / pi^2 for a ³S basis function phi = chi - chi~ (chi a primitive of the
shared solver, chi~ the swapped one), with psi = S(omega_psi) of he_pl2.solve_psi. Derivatives in (r1, r2, r) as in
he_pl2 (u = f_1/r1, w = f_2/r2, C1 = (r1^2 - r2^2 + r^2)/(2 r1 r), pe.C2 = (r1^2 - r2^2 - r^2)/(2 r2 r)):

* (E - V)^2 = E^2 + 2 E W + W^2, W = -V: multiplicative (integrals with r1^-2, r2^-2, r^-2 at worst).
* (1/4) <phi|lap1 lap2 psi> = (1/4) <lap1 phi|lap2 psi> (lap2 psi has no 1/r1 term, so no delta function arises;
  both factors are regular enough that every product is integrable term by term, r^-2 at worst).
  lap2 g = g_22 + 2 g_2/r2 + g_rr + 2 g_r/r - 2 C2 g_2r.
* -(Z/4) <phi|(K1 + K2) psi> = -(Z/2) <phi|K1 psi> for antisymmetric phi and psi (exchange maps K2 to K1), with
  K1 f = (r1/r1^3).grad1 f = (f_1 + C1 f_r) / r1^2 and C1 / r1^2 = (1/2)[r1^-1 r^-1 + r1^-3 r^-1 (r^2 - r2^2)].
  The last kernel gives single monomials with r1^-3, each divergent, whose sum is finite: r^2 - r2^2 = O(r1) at
  fixed r2. They are integrated together, J(i, j, k) = I(i, j, k + 2) - I(i, j + 2, k), in closed form (`J_exact`:
  the r integral first, the c_1 terms of the two parts cancel exactly, then the two regions r1 < r2 and r2 < r1 by
  r2 = y r1 or r1 = y r2, which leaves Int_0^1 y^q (A + B y)^-M dy, done by a series or by partial fractions).
* Breit: -(1/2) <phi|p1 B p2 psi> = -(1/2) Int grad1 phi . B . grad2 psi, and with grad1 phi = r1vec u_phi +
  rvec phi_r / r, grad2 psi = r2vec w_psi - rvec psi_r / r this is
  -(1/2) Int [u_phi w_psi ((r1^2 + r2^2)/(2r) - 3r/4 + Dl^2/(4 r^3)) - u_phi psi_r (Dl + r^2)/r^2
              + phi_r w_psi (Dl - r^2)/r^2 - 2 phi_r psi_r / r],   Dl = r1^2 - r2^2.

Integrals: he_pl2.integral (exact tables, r2_exact, k3_exact) with he_pl3_sub.use_exact_rm2 (r1^-2, r2^-2 in closed
form), and J_exact here. On the ³S basis {phi_i} with the solver's exact S and H (fmpq; <phi_i|phi_j>/pi^2 = 2 S_ij,
checked in `check`), delta psi_A = sum c_i phi_i solves the bordered system

    [2 (E S - H)   s] [c     ]   [b]
    [s^T           0] [lambda] = [0],     s_i = <phi_i|psi>/pi^2,

so c is orthogonal to psi, and E'_A = b^T c / N with N = <psi|psi>/pi^2. Every number this file prints is an
estimate on a finite basis, except the checks, which compare two routes to the same exact quantity.

Run:  python helium/checks/w3c/he_ea.py check            (the code checks, small bases; about a minute)
      python helium/checks/w3c/he_ea.py single OMEGA       (psi = S(OMEGA), response = S(OMEGA): R3c's 'single' rows)
      python helium/checks/w3c/he_ea.py resp OMEGA_PSI MMAX (b on R3c's union R(MMAX; 8) + D5, stored in he_ea_rows/;
                                                            then F(m; 8; D4) for m up to MMAX and F(MMAX; 8; Dk))
      python helium/checks/w3c/he_ea.py compare            (the resp 8 12 rows of he_ea_output.txt against R3c's
                                                            stored rule EA-5 points; a diagnostic, no value formed)
      python helium/checks/w3c/he_ea.py compare_psi        (F(10; 8; D4) and F(10; 8; D0) for psi = S(7) to S(10)
                                                            against R3c's at its psi = S(14); a diagnostic)
"""
import math
import os
import sys
import time

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl3_sub as hs  # noqa: E402

hp = hs.hp
from pe import C1, C2 as C2PE, mono, mul  # noqa: E402
from solver import Primitive, hylleraas_set  # noqa: E402

Q = flint.fmpq
HALF = Q(1, 2)
Z = 2
DPS = 50
hs.use_exact_rm2()

W1 = {(-1, 0, 0): Q(Z), (0, -1, 0): Q(Z), (0, 0, -1): Q(-1)}          # W = -V = Z/r1 + Z/r2 - 1/r
W2 = mul(W1, W1)
DL = {(2, 0, 0): Q(1), (0, 2, 0): Q(-1)}


# ---------------------------------------------------------------------------------------------------------------
# the combined r1^-3 integral

def _Y(q, M, A, B):
    """Int_0^1 y^q (A + B y)^-M dy for q >= 0, M >= 1 (A, B > 0 mpf)."""
    if B <= A / 2:                    # (1 + x y)^-M = sum_n C(-M, n) x^n y^n, x = B/A <= 1/2
        x = B / A
        tot, term, n = mp.mpf(0), mp.mpf(1), 0
        while True:
            t = term / (q + n + 1)
            tot += t
            if n > 4 and abs(t) < mp.eps * abs(tot):
                break
            term = term * (-M - n) / (n + 1) * x
            n += 1
        return tot / A ** M
    tot = mp.mpf(0)
    for l in range(q + 1):
        e = l - M
        integ = mp.log((A + B) / A) if e == -1 else ((A + B) ** (e + 1) - A ** (e + 1)) / (e + 1)
        tot += math.comb(q, l) * (-A) ** (q - l) * integ
    return tot / B ** (q + 1)


def reg_lo(p, q, A, B):
    """Int_0^inf dr1 r1^p e^(-A r1) Int_0^r1 dr2 r2^q e^(-B r2) (region r2 < r1; q >= 0, p + q + 1 >= 0)."""
    return mp.factorial(p + q + 1) * _Y(q, p + q + 2, A, B)


def reg_hi(p, q, A, B):
    """the same over r1 < r2: Int_0^inf dr2 r2^q e^(-B r2) Int_0^r2 dr1 r1^p e^(-A r1) (p >= 0, p + q + 1 >= 0)."""
    return mp.factorial(p + q + 1) * _Y(p, p + q + 2, B, A)


def J_exact(i, j, k, A, B, dps=200):
    """[I(i, j, k + 2) - I(i, j + 2, k)] / pi^2 = Int r1^i r2^j r^k (r^2 - r2^2) e^(-A r1 - B r2) / pi^2,
    for i >= -3, j >= 0, k >= -1 (A, B strings 'p/q'). Finite at i = -3, where each part diverges."""
    with mp.workdps(dps):
        A = mp.mpf(hs.Fraction(A).numerator) / hs.Fraction(A).denominator
        B = mp.mpf(hs.Fraction(B).numerator) / hs.Fraction(B).denominator
        n = k + 2
        tot = mp.mpf(0)
        for m in range(1, n + 3, 2):
            cn2 = mp.mpf(math.comb(n + 2, m)) / (n + 2)
            cn = mp.mpf(math.comb(n, m)) / n if m <= n else mp.mpf(0)
            # r1 < r2: F_n = 2 sum_{m odd} C(n, m) r1^m r2^(n - m); the m = 1 terms cancel (cn2 = cn = 1)
            if m >= 3:
                tot += 2 * (cn2 - cn) * reg_hi(i + 1 + m, j + 1 + n + 2 - m, A, B)
            # r2 < r1: F_n = 2 sum_{m odd} C(n, m) r2^m r1^(n - m)
            tot += 2 * cn2 * reg_lo(i + 1 + n + 2 - m, j + 1 + m, A, B)
            if m <= n:
                tot -= 2 * cn * reg_lo(i + 1 + n - m, j + 3 + m, A, B)
        return +(8 * tot)


_JC = {}


def J(i, j, k, A, B):
    key = (i, j, k, A, B)
    if key not in _JC:
        if i >= -2:
            _JC[key] = hp.integral(i, j, k + 2, 0, A, B) - hp.integral(i, j + 2, k, 0, A, B)
        else:
            _JC[key] = J_exact(i, j, k, A, B)
    return _JC[key]


# ---------------------------------------------------------------------------------------------------------------
# functions

def lap2(f):
    """lap2 g = g_22 + 2 g_2/r2 + g_rr + 2 g_r/r - 2 C2 g_2r (C2 = pe.C2 = x2-hat . r-hat)."""
    f2, fr = hp.fd2(f), hp.fdr(f)
    out = hp.fadd(hp.fd2(f2), hp.fmulmono(f2, mono(0, -1, 0)), 2)
    out = hp.fadd(out, hp.fdr(fr))
    out = hp.fadd(out, hp.fmulmono(fr, mono(0, 0, -1)), 2)
    return hp.fadd(out, hp.fmulmono(hp.fdr(f2), C2PE), -2)


def swap(f):
    return {(key[1], key[0]): {(q, p, s): v for (p, q, s), v in m.items()} for key, m in f.items()}


def basis_fn(prim):
    """phi = chi - chi~ as a function dict."""
    return hp.clean(hp.fadd(hp.prim_fn(prim), hp.prim_fn(prim.swapped()), -1))


class PsiSide:
    """psi = S(omega_psi) and the psi-side functions of b, registered in he_pl2's contraction cache."""

    def __init__(self, omega_psi, pair=("5/2", "4/5")):
        mp.mp.dps = DPS
        self.omega_psi = omega_psi
        self.basis, self.x, self.E = hp.solve_psi(omega_psi, pair)
        psi, L1, u, w = hp.psi_functions(self.basis, self.x)
        self.psi = psi
        self.L1 = L1
        pr = hp.clean(hp.fdr(psi))
        p1 = hp.clean(hp.fd1(psi))
        self.fns = {
            "ea_psi": psi,
            "ea_W": hp.clean(hp.fmulmono(psi, W1)),
            "ea_W2": hp.clean(hp.fmulmono(psi, W2)),
            "ea_L2": hp.clean(lap2(psi)),
            "ea_K": hp.clean(hp.fadd(hp.fmulmono(p1, mono(-2, 0, 0)), hp.fmulmono(pr, mono(-1, 0, -1)), HALF)),
            "ea_pr": pr,
            "ea_w": hp.clean(w),
        }
        self.pr_terms = [(key, [(mon, hp._mpf(v)) for mon, v in m.items() if v != 0]) for key, m in pr.items()]
        self.norm = hp.psi_expect(psi, {(0, 0, 0): Q(1)})

    def register(self):
        hp.PSI_FN.clear()
        for name, g in self.fns.items():
            hp.register(name, g)
        hp.contracted.cache_clear()


def j_part(phi, ps):
    """Int phi psi_r r1^-3 r^-1 (r^2 - r2^2) / pi^2, the monomials grouped into J."""
    tot = mp.mpf(0)
    for (fa, fb), fm in phi.items():
        for (ga, gb), mons in ps.pr_terms:
            A, B = str(fa + ga), str(fb + gb)
            for (p, q, s), v in fm.items():
                if v == 0:
                    continue
                vv = hp._mpf(v)
                for (p2, q2, s2), v2 in mons:
                    tot += vv * v2 * J(p + p2 - 3, q + q2, s + s2 - 1, A, B)
    return tot


def b_entry(phi, ps, parts=False):
    """<phi|H_A psi> / pi^2 for a function phi (dict with fmpq coefficients); psi-side functions registered."""
    E = ps.E
    fi = hp.fast_integral
    mult = -(E * E * fi(phi, "ea_psi") + 2 * E * fi(phi, "ea_W") + fi(phi, "ea_W2")) / 2
    lap = fi(hp.clean(hp.lap1(phi)), "ea_L2") / 4
    kk = -mp.mpf(Z) / 2 * (fi(phi, "ea_K") + j_part(phi, ps) / 2)
    u_phi = hp.clean(hp.fmulmono(hp.fd1(phi), mono(-1, 0, 0)))
    phi_r = hp.clean(hp.fdr(phi))
    KA = {(2, 0, -1): HALF, (0, 2, -1): HALF, (0, 0, 1): Q(-3, 4)}       # (r1^2 + r2^2)/(2r) - 3r/4
    DLP = {(2, 0, -2): Q(1), (0, 2, -2): Q(-1), (0, 0, 0): Q(1)}         # (Dl + r^2)/r^2
    DLM = {(2, 0, -2): Q(1), (0, 2, -2): Q(-1), (0, 0, 0): Q(-1)}        # (Dl - r^2)/r^2
    br = fi(u_phi, "ea_w", extra=KA) + fi(u_phi, "ea_w", e=2) / 4
    br += -fi(u_phi, "ea_pr", extra=DLP) + fi(phi_r, "ea_w", extra=DLM) - 2 * fi(phi_r, "ea_pr", extra=mono(0, 0, -1))
    br = -br / 2
    if parts:
        return {"mult": mult, "lap": lap, "K": kk, "breit": br}
    return mult + lap + kk + br


def b_vector(prims, ps, verbose=False):
    ps.register()
    out = []
    t0 = time.time()
    for n, prim in enumerate(prims):
        out.append(b_entry(basis_fn(prim), ps))
        if verbose and (n + 1) % 50 == 0:
            print(f"  b {n + 1}/{len(prims)}  {time.time() - t0:.0f} s", flush=True)
    return out


def s_vector(prims, ps):
    ps.register()
    return [hp.fast_integral(basis_fn(p), "ea_psi") for p in prims]


def first_order(ps):
    """<psi|H_A|psi> / <psi|psi> (psi's own basis; b on psi's primitives contracted with x)."""
    b = b_vector(ps.basis, ps)
    return mp.fsum(hp._mpf(x) * bv for x, bv in zip(ps.x, b)) / ps.norm, b


class Bordered:
    """The bordered solve on a ³S response basis (exact S, H from the shared solver), arb at `prec` bits."""

    def __init__(self, prims, ps, prec=640):
        H, S = hp.s_build(prims, Z, triplet=True)
        flint.ctx.prec = prec
        n = len(prims)
        self.n = n
        Ea = flint.arb(mp.nstr(ps.E, DPS + 5))
        s = s_vector(prims, ps)
        A = (flint.arb_mat(S) * Ea - flint.arb_mat(H)) * 2
        M = flint.arb_mat(n + 1, n + 1)
        for i in range(n):
            for j in range(n):
                M[i, j] = A[i, j]
            M[i, n] = M[n, i] = flint.arb(mp.nstr(s[i], DPS))
        self.M = M
        self.S = S
        self.norm = flint.arb(mp.nstr(ps.norm, DPS))

    def solve(self, b):
        n = self.n
        rhs = flint.arb_mat(n + 1, 1)
        for i in range(n):
            rhs[i, 0] = flint.arb(mp.nstr(b[i], DPS))
        sol = self.M.solve(rhs, nonstop=True)
        c = [sol[i, 0].mid() for i in range(n)]
        ea = sum((rhs[i, 0] * c[i] for i in range(n)), flint.arb(0)) / self.norm
        return ea, c


# ---------------------------------------------------------------------------------------------------------------

def check():
    """Code checks with exact targets (no value of anything): see the printout."""
    mp.mp.dps = DPS
    # (1) J_exact against the difference of two finite integrals (i >= -2) and against a direct quadrature (i = -3)
    worst = 0
    for (i, j, k) in [(-2, 0, -1), (-2, 1, 0), (-1, 2, 1), (0, 0, 3), (-2, 3, 2)]:
        for A, B in [("5", "8/5"), ("33/10", "33/10"), ("8/5", "5"), ("20485/2", "8/5")]:
            ref = hp.integral(i, j, k + 2, 0, A, B) - hp.integral(i, j + 2, k, 0, A, B)
            worst = max(worst, abs(J_exact(i, j, k, A, B) / ref - 1))
    print(f"J_exact against I(i, j, k + 2) - I(i, j + 2, k) for i >= -2, 20 cases: largest relative gap {mp.nstr(worst, 3)}")
    worst = 0
    for (j, k) in [(0, -1), (0, 0), (1, 1), (2, -1), (3, 2)]:
        for A, B in [("5", "8/5"), ("8/5", "5"), ("33/10", "33/10")]:
            ref = j3_quad(j, k, A, B)
            worst = max(worst, abs(J_exact(-3, j, k, A, B) / ref - 1))
    print(f"J_exact(-3, j, k) against a direct quadrature of the grouped kernel, 15 cases: largest relative gap "
          f"{mp.nstr(worst, 3)}")
    # (2) lap2 is lap1 mirrored
    prim = Primitive(2, 1, 3, Q(5, 2), Q(4, 5))
    f = hp.prim_fn(prim)
    d = hp.clean(hp.fadd(lap2(swap(f)), swap(hp.lap1(f)), -1))
    print("lap2(swap f) - swap(lap1 f), exact:", "zero" if all(len(m) == 0 for m in d.values()) else d)
    # (3) normalization: <phi_i|psi>/pi^2 = 2 (S x)_i on psi's own basis, and E'_A's ingredients on a small psi
    ps = PsiSide(2)
    H, S = hp.s_build(ps.basis, Z, triplet=True)
    s = s_vector(ps.basis, ps)
    gap = max(abs(s[i] - 2 * sum(hp._mpf(S[i, j]) * hp._mpf(ps.x[j]) for j in range(len(ps.x))))
              for i in range(len(s)))
    print(f"<phi_i|psi>/pi^2 - 2 (S x)_i on S(2): largest {mp.nstr(gap, 3)}")
    # (4) K1 by parts: <phi|K1 psi> + <psi|K1 phi> = -4 pi <d3(r1) phi psi>, on psi = S(2) and three basis functions
    for prim in [Primitive(0, 0, 1, Q(5, 2), Q(4, 5)), Primitive(1, 0, 2, Q(5, 2), Q(4, 5)),
                 Primitive(0, 2, 1, Q(10240), Q(4, 5))]:
        print(f"K1 by parts, phi = {prim.a}{prim.b}{prim.c} ({prim.alpha}, {prim.beta}): residual "
              f"{mp.nstr(k1_parts_residual(basis_fn(prim), ps), 3)}")


def k1_parts_residual(phi, ps):
    """<phi|K1 psi> + <psi|K1 phi> + 4 pi Int d3(r1) phi psi, all / pi^2 (zero by parts)."""
    ps.register()
    a = hp.fast_integral(phi, "ea_K") + j_part(phi, ps) / 2
    # <psi|K1 phi>: the same with the roles exchanged
    tmp = PsiLike(phi)
    tmp.register()
    b = hp.fast_integral(ps.psi, "ea_K") + j_part(ps.psi, tmp) / 2
    ps.register()
    # 4 pi Int d3(r1) f d3r1 d3r2 / pi^2 = 16 Int r2^2 f(0, r2, r2) dr2
    dl = mp.mpf(0)
    for (fa, fb), fm in phi.items():
        for (ga, gb), gm in ps.psi.items():
            for (p, q, s), v in fm.items():
                for (p2, q2, s2), v2 in gm.items():
                    if p + p2 == 0 and v != 0 and v2 != 0:
                        nn = q + q2 + s + s2 + 2
                        dl += hp._mpf(v * v2) * mp.factorial(nn) / hp._mpf(fb + gb) ** (nn + 1)
    return a + b + 16 * dl


class PsiLike:
    """Registers K1's psi-side functions for an arbitrary function g (for the by-parts check)."""

    def __init__(self, g):
        pr = hp.clean(hp.fdr(g))
        p1 = hp.clean(hp.fd1(g))
        self.fns = {"ea_K": hp.clean(hp.fadd(hp.fmulmono(p1, mono(-2, 0, 0)), hp.fmulmono(pr, mono(-1, 0, -1)), HALF))}
        self.pr_terms = [(key, [(mon, hp._mpf(v)) for mon, v in m.items() if v != 0]) for key, m in pr.items()]

    def register(self):
        hp.PSI_FN.clear()
        for name, g in self.fns.items():
            hp.register(name, g)
        hp.contracted.cache_clear()


def j3_quad(j, k, A, B):
    """J(-3, j, k) / pi^2 by he_pl2's t quadrature with the two parts' integrands summed before integrating."""
    from fractions import Fraction
    with mp.workdps(hp.QDPS):
        Am = mp.mpf(Fraction(A).numerator) / Fraction(A).denominator
        Bm = mp.mpf(Fraction(B).numerator) / Fraction(B).denominator
        i = -3
        N = i + j + k + 2 + 5
        p = i + 1

        def m_of(z, n):
            if n == 0:
                return -mp.log1p(-2 * z)
            return -mp.expm1(n * mp.log1p(-2 * z)) / n

        def g(x, y, z):            # x = r1 fraction, y = 1 - x, z = distance of |t| to 1
            return x ** p * (y ** (j + 1) * m_of(z, k + 4) - y ** (j + 3) * m_of(z, k + 2)) / (Am * x + Bm * y) ** (N + 1)

        def left(x):
            return mp.mpf(0) if x == 0 else g(x, 1 - x, x)

        def right(y):
            return mp.mpf(0) if y == 0 else g(1 - y, y, y)
        pts = [mp.mpf(0), mp.mpf(1) / 2]
        val = 2 * (mp.quad(left, pts, maxdegree=hp.QDEG) + mp.quad(right, pts, maxdegree=hp.QDEG))
        return +(4 * mp.factorial(N) * val)


def single(omega):
    """psi = S(omega), response = S(omega): R3c's 'single' rows (NOTES.md section 4 of R3c)."""
    t0 = time.time()
    ps = PsiSide(omega)
    t1 = time.time()
    e1, bpsi = first_order(ps)
    t2 = time.time()
    bs = Bordered(ps.basis, ps)
    ea, c = bs.solve(bpsi)
    t3 = time.time()
    print(f"omega_psi {omega}  N {len(ps.basis)}  E {mp.nstr(ps.E, 20)}")
    print(f"  <psi|H_A|psi>/<psi|psi> = {mp.nstr(e1, 16)}")
    print(f"  E'_A (response = psi's basis) = {ea.str(16, radius=False)}")
    print(f"  seconds: psi {t1 - t0:.0f}, b {t2 - t1:.0f}, solve {t3 - t2:.0f}", flush=True)
    return e1, ea


# ---------------------------------------------------------------------------------------------------------------
# R3c's response family (helium/checks/r3c/run_ea_sep.py, response_primitives; solve_states.PAIRS["P"], PRUNE["P"])

STEEP = [("10", 7, (2, 2)), ("40", 6, (1, 1)), ("160", 5, (1, 1)), ("640", 4, (1, 1)), ("2560", 3, (1, 1))]  # P(8)
DEEP = ["10240", "40960", "163840", "655360", "2621440"]


def family(m, steep=True, deep=(), deepcap=3):
    """S(m) + the steep pairs of P(8) + deep pairs (kappa, 4/5), a + b + c <= deepcap, a, c <= 1: R3c's R(m; 8) + D."""
    out = list(hylleraas_set(m, "5/2", "4/5", triplet=True))
    seen = {(f.a, f.b, f.c, f.alpha, f.beta) for f in out}
    extra = []
    if steep:
        for al, cap, (ma, mc) in STEEP:
            extra += [f for f in hylleraas_set(cap, al, "4/5", triplet=True) if f.a <= ma and f.c <= mc]
    for kappa in deep:
        extra += [f for f in hylleraas_set(deepcap, kappa, "4/5", triplet=True) if f.a <= 1 and f.c <= 1]
    for f in extra:
        t = (f.a, f.b, f.c, f.alpha, f.beta)
        if t not in seen:
            seen.add(t)
            out.append(f)
    return out


def key(f):
    return (f.a, f.b, f.c, str(f.alpha), str(f.beta))


def response(omega_psi, mmax, workers=1):
    """b on the union R(mmax; 8) + D5 for psi = S(omega_psi), stored; then the nested series by subset solves."""
    import json
    path = os.path.join(HERE, "he_ea_rows", f"b_psi{omega_psi}_R{mmax}_8_D5.json")
    union = family(mmax, True, DEEP)
    ps = PsiSide(omega_psi)
    t0 = time.time()
    if os.path.exists(path):
        with open(path) as fh:
            d = json.load(fh)
        bmap = {tuple(k[:3]) + (k[3], k[4]): mp.mpf(v) for k, v in zip(d["keys"], d["b"])}
    else:
        b = b_vector(union, ps, verbose=True)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as fh:
            json.dump({"omega_psi": omega_psi, "E": mp.nstr(ps.E, 55), "norm": mp.nstr(ps.norm, 55),
                       "keys": [list(key(f)) for f in union], "b": [mp.nstr(v, DPS) for v in b],
                       "seconds": round(time.time() - t0)}, fh)
        bmap = {key(f): v for f, v in zip(union, b)}
    print(f"psi S({omega_psi}): union N {len(union)}, b in {time.time() - t0:.0f} s", flush=True)
    e1 = mp.fsum(hp._mpf(x) * bmap[key(f)] for x, f in zip(ps.x, ps.basis)) / ps.norm
    print(f"  <psi|H_A|psi>/<psi|psi> = {mp.nstr(e1, 16)}", flush=True)

    def point(prims):
        t = time.time()
        bs = Bordered(prims, ps)
        ea, _ = bs.solve([bmap[key(f)] for f in prims])
        return ea, time.time() - t
    res = {}
    for m in range(max(omega_psi, 6), mmax + 1):
        prims = family(m, True, DEEP[:4])
        ea, dt = point(prims)
        res[("m", m)] = ea
        print(f"  F({m}; 8; D4)  N {len(prims)}  {ea.str(12, radius=False)}  ({dt:.0f} s)", flush=True)
    for k in range(6):
        prims = family(mmax, True, DEEP[:k])
        ea, dt = point(prims)
        res[("d", k)] = ea
        print(f"  F({mmax}; 8; D{k})  N {len(prims)}  {ea.str(12, radius=False)}  ({dt:.0f} s)", flush=True)
    return res


def compare(path=None):
    """My series (stored output, psi = S(8), union R(12; 8) + D5) against R3c's rule EA-5 points at its psi = S(14)
    (helium/checks/r3c/out/ea_rule5_points.json): differences, steps, step ratios. Diagnostic; no value is formed."""
    import json
    import re
    path = path or os.path.join(HERE, "he_ea_output.txt")
    txt = open(path, encoding="utf-8").read()
    block = txt.split("## python helium/checks/w3c/he_ea.py resp 8 12")[1].split("\n## ")[0]
    mine = {(int(a), int(b)): float(v) for a, b, v in re.findall(r"F\((\d+); 8; D(\d)\)\s+N \d+\s+(-[\d.]+)", block)}
    with open(os.path.join(HERE, "..", "r3c", "out", "ea_rule5_points.json")) as fh:
        pts = json.load(fh)["points"]
    r3c = {(m, 4): pts[f"F{m}"][0] for m in range(8, 13)}
    r3c.update({(12, k): pts[f"F12_D{k}"][0] for k in (0, 1, 2, 3, 5)})
    print("response series F(m; 8; D4): mine (psi S(8)), R3c (psi S(14)), mine - R3c, steps mine / R3c")
    for m in range(8, 13):
        line = f"  m {m:2d}  {mine[(m, 4)]:.10f}  {r3c[(m, 4)]:.10f}  {mine[(m, 4)] - r3c[(m, 4)]:+.3e}"
        if m > 8:
            tm, tr = mine[(m, 4)] - mine[(m - 1, 4)], r3c[(m, 4)] - r3c[(m - 1, 4)]
            line += f"  steps {tm:.4e} / {tr:.4e}  (ratio {tm / tr:.4f}; t m^2 {tm * m * m:.4e} / {tr * m * m:.4e})"
        print(line)
    print("depth series F(12; 8; Dk): mine, R3c, mine - R3c, step d_k mine / R3c, d_k / d_(k-1) mine / R3c")
    for k in range(6):
        line = f"  D{k}  {mine[(12, k)]:.10f}  {r3c[(12, k)]:.10f}  {mine[(12, k)] - r3c[(12, k)]:+.3e}"
        if k > 0:
            dm, dr = mine[(12, k)] - mine[(12, k - 1)], r3c[(12, k)] - r3c[(12, k - 1)]
            line += f"  d {dm:.4e} / {dr:.4e}"
            if k > 1:
                dm0, dr0 = mine[(12, k - 1)] - mine[(12, k - 2)], r3c[(12, k - 1)] - r3c[(12, k - 2)]
                line += f"  ratio {dm / dm0:.4f} / {dr / dr0:.4f}"
        print(line)
    return mine, r3c


def compare_psi(path=None):
    """F(10; 8; Dk) for psi = S(7) to S(10) (the resp OMEGA_PSI 10 blocks of he_ea_output.txt) against R3c's F10 (k = 4)
    and F10_D0 at its psi = S(14): the differences and the psi steps. Diagnostic; no value is formed."""
    import json
    import re
    path = path or os.path.join(HERE, "he_ea_output.txt")
    txt = open(path, encoding="utf-8").read()
    with open(os.path.join(HERE, "..", "r3c", "out", "ea_rule5_points.json")) as fh:
        pts = json.load(fh)["points"]
    ref = {4: pts["F10"][0], 0: pts["F10_D0"][0]}
    rows = {}
    for om in (7, 8, 9, 10):
        block = txt.split(f"## python helium/checks/w3c/he_ea.py resp {om} 10")[1].split("\n## ")[0]
        rows[om] = {int(k): float(v) for k, v in re.findall(r"F\(10; 8; D(\d)\)\s+N \d+\s+(-[\d.]+)", block)}
    with open(os.path.join(HERE, "..", "r3c", "out", "ea_rule3.json")) as fh:
        A = json.load(fh)["points"]["A"]          # R3c's rule EA-3 point A: psi = S(10), response R(10; 8) + D4
    print(f"equal psi and response, S(10) on R(10; 8) + D4: mine {rows[10][4]:.10f}, R3c's point A {A[chr(69) + chr(39) + '_A']:.12f}"
          f" (its noise {A['noise shift']:.1e}), mine - R3c {rows[10][4] - A[chr(69) + chr(39) + '_A']:+.1e}")
    for k in (4, 0):
        print(f"F(10; 8; D{k}) by psi, R3c's at psi S(14) {ref[k]:.10f}:")
        for om in (7, 8, 9, 10):
            line = f"  psi S({om:2d})  {rows[om][k]:.10f}  minus R3c {rows[om][k] - ref[k]:+.3e}"
            if om > 7:
                line += f"  psi step {rows[om][k] - rows[om - 1][k]:+.3e}"
            print(line)
    return rows, ref


if __name__ == "__main__":
    if sys.argv[1] == "check":
        check()
    elif sys.argv[1] == "single":
        for om in sys.argv[2:]:
            single(int(om))
    elif sys.argv[1] == "resp":
        response(int(sys.argv[2]), int(sys.argv[3]))
    elif sys.argv[1] == "compare":
        compare()
    elif sys.argv[1] == "compare_psi":
        compare_psi()
