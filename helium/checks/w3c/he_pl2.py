"""W3c run 5: P_L2(k) of helium 2³S (YPP18 `eq:PL2:0`), the current correction, on an exact ³Pᵒ basis.

    P_L2(k) = < delta_j . (E - H - k)^-1 P >,
    delta_j = -1/2 (p1 p1^2 + p2 p2^2) - 1/2 B (p1 + p2),   B^ij = delta^ij / r + r^i r^j / r^3   (`eq:deltaj`).

For a real psi, P psi = i c and delta_j psi = i a with real vector functions

    c = -(grad1 + grad2) psi = -v,          v = x1 u + x2 w,   u = psi_1 / r1,   w = psi_2 / r2,
    a = -1/2 (grad1 lap1 + grad2 lap2) psi + 1/2 B v,

so P_L2(k) = <a| (E - H - k)^-1 |c>. On the basis F_m = x1 phi_m - x2 phi~_m of R3c (`helium/checks/r3c/po.py`,
written before W3 started), with M = (E - k) S - H and b_m = <F_m| v> (R3c's `b_vector`):

    P_L2,N(k) = a^T [H - (E - k) S]^-1 b / <psi|psi>,      a_m = <F_m| a>.

The vector a (this file; formulas derived in tests/test_w3c_he_pl2.py where they are not plain calculus):

* kinetic part. By exchange symmetry <F|grad2 lap2 psi> = <F|grad1 lap1 psi>, and by parts (no surface or delta
  terms: lap1 psi ~ 1/r1 and 1/r, F regular),  -1/2 <F|(grad1 lap1 + grad2 lap2) psi> = + Int (div1 F) (lap1 psi), with,
  for V = x1 A + x2 B,  div1 V = 3A + r1 A_1 + (r1^2 - d) A_r / r + d B_1 / r1 + (d - r2^2) B_r / r,  d = r1 . r2.
* Breit part.  1/2 <V| B v> = 1/2 Int [V.v / r + tau sigma / r^3],  tau = V . r_vec,  sigma = v . r_vec. With
  Dl = r1^2 - r2^2:  r1^2 - d = (Dl + r^2)/2,  d - r2^2 = (Dl - r^2)/2, so
  tau sigma / r^3 = 1/4 (A+B)(u+w) Dl^2 / r^3 + 1/4 [(A+B)(u-w) + (A-B)(u+w)] Dl / r + 1/4 (A-B)(u-w) r.
  The first term is integrable term by term (Dl^2 <= r^2 (r1 + r2)^2), but not with R3c's table (k >= -1).

Integrals. I_e(i, j, k) = Int d3r1 d3r2 r1^i r2^j r^k Dl^e exp(-A r1 - B r2). For i, j, k >= -1 and e = 0 the
exact table of task S7 (`helium/wavefunctions/integrals.py`) gives pi^2 times a rational. The other cases met here
(i or j = -2, k = -2, and e = 2 with k - 3 in {-3, -2}) are finite but not rational in general (logarithms of A/B).
They come from one quadrature in t, after the angular (Sack monopole) average and the substitution
r1 = rho (1 + t)/2, r2 = rho (1 - t)/2 with the rho integral done exactly:

    I_e / pi^2 = 4 N! Int_{-1}^{1} x^p (1-x)^q t^e m_n(t) s(t)^(-N-1) dt,
    x = (1 + t)/2, p = i + 1, q = j + 1, n = k + 2, N = i + j + k + 2e + 5, s = A x + B (1 - x),
    m_n(t) = (1 - |t|^n) / n  (n != 0),   m_0(t) = -ln|t|.

The kernel Dl^2 / r^3 itself (e = 2, k = -3, i, j >= -1) is rational: `k3_exact`; the r^-2 integrals with i, j >= -1
are a rational plus rationals times ln A and ln B: `r2_exact` (both added in run 5 after the rows of he_pl2_output.txt
were made; they agree with the quadrature to 1e-41 and to all 40 digits compared). `quad_I` evaluates the rest with mpmath (tanh-sinh at 80 digits, up to 10 levels) on the two halves t < 0 and t > 0, each
in the distance z = (1 - |t|)/2 to its end, so that m_n and x, 1 - x are computed without cancellation near t = -1, 1
(log1p, expm1); for steep exponents each half is split at z = 10^-m / 2, m = 1..8, where s^(-N-1) peaks. The tests compare it with the exact table wherever
both apply, steep exponents included. Every number this file prints is an estimate on a finite basis.

Run:  python helium/checks/w3c/he_pl2.py OMEGA [OMEGA_PSI]   (the rows of he_pl2_output.txt: P_L2 at a few k, the guards)
"""
import json
import math
import os
import sys
import time
from fractions import Fraction
from functools import lru_cache

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "r3c"))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import po  # noqa: E402
from pe import C1, d1, d2, dr, mono, mul  # noqa: E402
from integrals import IntegralTable  # noqa: E402
from solver import build_matrices as s_build, hylleraas_set, lowest_eigenvalue  # noqa: E402

Q = flint.fmpq
HALF = Q(1, 2)
DPS = 40
QDPS = 80         # working digits of the t quadrature (at 32 and 50 the steep cases lose digits; the tests ask 1e-16)
QDEG = 10         # tanh-sinh levels allowed (mpmath's default at 32 digits stops too early for steep exponents)
P1 = {(2, 0, 0): HALF, (0, 2, 0): -HALF, (0, 0, 2): HALF}     # r1^2 - d
P2 = {(2, 0, 0): HALF, (0, 2, 0): -HALF, (0, 0, 2): -HALF}    # d - r2^2
DOT = {(2, 0, 0): HALF, (0, 2, 0): HALF, (0, 0, 2): -HALF}    # d = r1 . r2
DL = {(2, 0, 0): Q(1), (0, 2, 0): Q(-1)}                       # Dl = r1^2 - r2^2


# ---------------------------------------------------------------------------------------------------------------
# integrals

_tables = {}


def _table(A, B):
    key = (A, B)
    if key not in _tables:
        _tables[key] = IntegralTable(A, B, 80)
    return _tables[key]


def _mpf(q):
    return mp.mpf(int(q.p)) / mp.mpf(int(q.q))


@lru_cache(maxsize=None)
def quad_I(i, j, k, e, A, B):
    """I_e(i, j, k) / pi^2 by the t quadrature (A, B as strings 'p/q'); i, j >= -2, k >= -3, finite cases only."""
    with mp.workdps(QDPS):
        Am, Bm = mp.mpf(Fraction(A).numerator) / Fraction(A).denominator, mp.mpf(Fraction(B).numerator) / Fraction(B).denominator
        p, q, n, N = i + 1, j + 1, k + 2, i + j + k + 2 * e + 5
        if N < 0:
            raise ValueError("divergent")

        def m_of(z):                 # m_n(t) at |t| = 1 - 2z, accurate for small z
            if n == 0:
                return -mp.log1p(-2 * z)
            return -mp.expm1(n * mp.log1p(-2 * z)) / n

        def left(x):                 # t = 2x - 1 < 0
            if x == 0:
                return mp.mpf(0)
            return x ** p * (1 - x) ** q * (1 - 2 * x) ** e * m_of(x) / (Am * x + Bm * (1 - x)) ** (N + 1)

        def right(y):                # t = 1 - 2y > 0
            if y == 0:
                return mp.mpf(0)
            return (1 - y) ** p * y ** q * (1 - 2 * y) ** e * m_of(y) / (Am * (1 - y) + Bm * y) ** (N + 1)
        if max(Am, Bm) / min(Am, Bm) > 8:            # steep: split decade by decade toward the ends t = -1, 1
            pts = [mp.mpf(0)] + [mp.mpf(10) ** -m / 2 for m in range(8, 0, -1)] + [mp.mpf(1) / 2]
        else:
            pts = [mp.mpf(0), mp.mpf(1) / 2]
        val = 2 * (mp.quad(left, pts, maxdegree=QDEG) + mp.quad(right, pts, maxdegree=QDEG))
        return +(4 * mp.factorial(N) * val)


@lru_cache(maxsize=None)
def _W(a, b, al, be):
    """W(a, b) = Int_0^inf r2^b e^(-be r2) Int_r2^inf r1^a e^(-al r1) dr1 dr2 (exact; recurrence of integrals.py)."""
    s_ = al + be
    if a == 0:
        return Q(math.factorial(b)) / (al * s_ ** (b + 1))
    return (Q(math.factorial(a + b)) / s_ ** (a + b + 1) + a * _W(a - 1, b, al, be)) / al


def k3_exact(i, j, A, B):
    """I_2(i, j, -3) / pi^2 = Int r1^i r2^j (r1^2 - r2^2)^2 / r^3 e^(-A r1 - B r2) / pi^2 for i, j >= -1, exactly:
    8 Int Int r1^p r2^q [(r1 + r2)^2 |r1 - r2| - (r1 - r2)^2 (r1 + r2)] e^(...) dr1 dr2 (Sack's monopole with n = -1),
    p = i + 1, q = j + 1; the |r1 - r2| parts by the ordered integrals W, the rest by factorials. Rational."""
    al = Q(Fraction(A).numerator, Fraction(A).denominator)
    be = Q(Fraction(B).numerator, Fraction(B).denominator)
    p, q = i + 1, j + 1

    def G(n, x):
        return Q(math.factorial(n)) / x ** (n + 1)

    def J1(a, b):           # Int Int r1^a r2^b |r1 - r2| e^(...)
        return _W(a + 1, b, al, be) - _W(a, b + 1, al, be) + _W(b + 1, a, be, al) - _W(b, a + 1, be, al)
    t1 = J1(p + 2, q) + 2 * J1(p + 1, q + 1) + J1(p, q + 2)
    t2 = G(p + 3, al) * G(q, be) - G(p + 2, al) * G(q + 1, be) - G(p + 1, al) * G(q + 2, be) + G(p, al) * G(q + 3, be)
    return 8 * (t1 - t2)


def r2_exact(i, j, A, B, dps=200):
    """I(i, j, -2) / pi^2 = Int r1^i r2^j r^-2 e^(-A r1 - B r2) / pi^2 for i, j >= -1, in closed form:
    8 Int Int r1^p r2^q [ln(r1 + r2) - ln|r1 - r2|] e^(...) dr1 dr2 (Sack's monopole, n -> 0), p = i + 1, q = j + 1.
    ln|r1 - r2|: r1 = r2 + u (and the mirror), Int u^l ln u e^(-a u) du = l!/a^(l+1) (H_l - gamma - ln a).
    ln(r1 + r2): r1 = rho x, r2 = rho (1 - x), the rho integral exact, then x -> s = B + (A - B) x, where every power of
    s is <= -2, so the s integral is elementary. Euler's gamma cancels between the two. The result is a rational plus
    rationals times ln A and ln B; the rationals are exact (fmpq) and only the final sum is taken at `dps` digits."""
    al = Q(Fraction(A).numerator, Fraction(A).denominator)
    be = Q(Fraction(B).numerator, Fraction(B).denominator)
    p, q = i + 1, j + 1
    M = p + q + 2
    H = [Q(0)]
    for n in range(1, M + 2):
        H.append(H[-1] + Q(1, n))
    # -Int ln|r1 - r2| ... without gamma: rational part r_B and coefficients of ln A, ln B
    rB, lnA, lnB = Q(0), Q(0), Q(0)
    for l in range(p + 1):
        f = Q(math.comb(p, l) * math.factorial(p - l + q)) / (al + be) ** (p - l + q + 1) * Q(math.factorial(l)) / al ** (l + 1)
        rB -= f * H[l]
        lnA += f
    for l in range(q + 1):
        f = Q(math.comb(q, l) * math.factorial(q - l + p)) / (al + be) ** (q - l + p + 1) * Q(math.factorial(l)) / be ** (l + 1)
        rB -= f * H[l]
        lnB += f
    # + Int ln(r1 + r2) ... without gamma: (p+q+1)! Int_0^1 x^p (1-x)^q s^-M (H_{p+q+1} - ln s) dx
    c = H[p + q + 1]
    rA, lnA2, lnB2 = Q(0), Q(0), Q(0)
    fac = Q(math.factorial(p + q + 1))
    if al == be:
        w = Q(math.factorial(p) * math.factorial(q)) / al ** M
        rA, lnA2 = w * c, -w
    else:
        poly = {0: Q(1)}                       # (s - be)^p (al - s)^q as {power: coefficient}
        for _ in range(p):
            poly = _polymul(poly, {1: Q(1), 0: -be})
        for _ in range(q):
            poly = _polymul(poly, {1: Q(-1), 0: al})
        scale = fac / (al - be) ** (p + q + 1)
        for m, cm in poly.items():
            e1 = m - M + 1                     # <= -1, never 0
            # Int s^(e1-1) (c - ln s) ds = s^e1 [(c - ln s)/e1 + 1/e1^2], between be and al
            rA += scale * cm * ((al ** e1 - be ** e1) * (c / e1 + Q(1, e1 * e1)))
            lnA2 += -scale * cm * al ** e1 / e1
            lnB2 += scale * cm * be ** e1 / e1
    with mp.workdps(dps):
        tot = (_mpf(rA + rB) + _mpf(lnA2 + lnA) * mp.log(_mpf(al)) + _mpf(lnB2 + lnB) * mp.log(_mpf(be)))
        return +(8 * tot)


def _polymul(f, g):
    out = {}
    for a, x in f.items():
        for b, y in g.items():
            out[a + b] = out.get(a + b, Q(0)) + x * y
    return out


@lru_cache(maxsize=None)
def integral(i, j, k, e, A, B):
    """I_e(i, j, k) / pi^2 as an mpf (A, B as strings)."""
    if e == 0 and i >= -1 and j >= -1 and k >= -1:
        return _mpf(_table(Q(Fraction(A).numerator, Fraction(A).denominator),
                           Q(Fraction(B).numerator, Fraction(B).denominator)).value(i, j, k))
    if e == 2 and i >= -1 and j >= -1 and k >= -1:
        return integral(i + 4, j, k, 0, A, B) - 2 * integral(i + 2, j + 2, k, 0, A, B) + integral(i, j + 4, k, 0, A, B)
    if e == 2 and k == -3 and i >= -1 and j >= -1:
        return _mpf(k3_exact(i, j, A, B))
    if e == 0 and k == -2 and i >= -1 and j >= -1:
        return r2_exact(i, j, A, B)
    if e == 2 and k == -2 and i >= -1 and j >= -1:
        return r2_exact(i + 4, j, A, B) - 2 * r2_exact(i + 2, j + 2, A, B) + r2_exact(i, j + 4, A, B)
    return quad_I(i, j, k, e, A, B)


# ---------------------------------------------------------------------------------------------------------------
# functions: dict (A, B) -> monomial dict {(p, q, s): coefficient}, i.e. sum of monomials times exp(-A r1 - B r2)

def fadd(f, g, c=1):
    out = {key: dict(m) for key, m in f.items()}
    for key, m in g.items():
        tgt = out.setdefault(key, {})
        for mon, v in m.items():
            tgt[mon] = tgt.get(mon, Q(0)) + c * v
    return out


def fmulmono(f, mdict):
    return {key: mul(m, mdict) for key, m in f.items()}


def fscale(f, c):
    return {key: {mon: c * v for mon, v in m.items()} for key, m in f.items()}


def prim_fn(prim):
    return {(prim.alpha, prim.beta): mono(prim.a, prim.b, prim.c)}


def fd1(f):
    return {key: d1(m, key[0]) for key, m in f.items()}


def fd2(f):
    return {key: d2(m, key[1]) for key, m in f.items()}


def fdr(f):
    return {key: dr(m) for key, m in f.items()}


def lap1(f):
    """lap1 g = g_11 + 2 g_1 / r1 + g_rr + 2 g_r / r + 2 C1 g_1r,  C1 = (r1^2 - r2^2 + r^2)/(2 r1 r)."""
    f1, fr = fd1(f), fdr(f)
    out = fadd(fd1(f1), fmulmono(f1, mono(-1, 0, 0)), 2)
    out = fadd(out, fdr(fr))
    out = fadd(out, fmulmono(fr, mono(0, 0, -1)), 2)
    return fadd(out, fmulmono(fdr(f1), C1), 2)


def div1(A, B):
    """div1 (x1 A + x2 B) = 3A + r1 A_1 + (r1^2 - d) A_r / r + d B_1 / r1 + (d - r2^2) B_r / r."""
    out = fscale(A, 3)
    out = fadd(out, fmulmono(fd1(A), mono(1, 0, 0)))
    out = fadd(out, fmulmono(fmulmono(fdr(A), mono(0, 0, -1)), P1))
    out = fadd(out, fmulmono(fmulmono(fd1(B), mono(-1, 0, 0)), DOT))
    return fadd(out, fmulmono(fmulmono(fdr(B), mono(0, 0, -1)), P2))


def clean(f):
    return {key: {mon: v for mon, v in m.items() if v != 0} for key, m in f.items()}


def pair_integral(f, g, e=0, extra=None):
    """Int f g [extra monomials] [Dl^2 / r^3 if e == 2] / pi^2 for two functions with fmpq coefficients (slow path)."""
    tot = mp.mpf(0)
    for (fa, fb), fm in f.items():
        for (ga, gb), gm in g.items():
            A, B = str(fa + ga), str(fb + gb)
            prod = {}
            for (p, q, s), v in fm.items():
                for (p2, q2, s2), v2 in gm.items():
                    key = (p + p2, q + q2, s + s2)
                    prod[key] = prod.get(key, Q(0)) + v * v2
            if extra is not None:
                prod = mul(prod, extra)
            for (p, q, s), v in prod.items():
                if v == 0:
                    continue
                tot += _mpf(v) * (integral(p, q, s - 3, 2, A, B) if e == 2 else integral(p, q, s, 0, A, B))
    return tot


PSI_FN = {}       # name -> [((A, B) fmpq, [((p, q, s), mpf), ...]), ...]: the psi-side functions, fixed per run


def register(name, g):
    PSI_FN[name] = [(key, [(mon, _mpf(v)) for mon, v in m.items() if v != 0]) for key, m in g.items()]
    contracted.cache_clear()


@lru_cache(maxsize=None)
def contracted(name, fa, fb, i, j, k, e):
    """Int r1^i r2^j r^k exp(-fa r1 - fb r2) g [Dl^2 / r^3 if e == 2] / pi^2 for the registered function g = name."""
    tot = mp.mpf(0)
    for (ga, gb), mons in PSI_FN[name]:
        A, B = str(fa + ga), str(fb + gb)
        for (p, q, s), v in mons:
            tot += v * (integral(i + p, j + q, k + s - 3, 2, A, B) if e == 2 else integral(i + p, j + q, k + s, 0, A, B))
    return tot


def fast_integral(f, name, e=0, extra=None):
    """Int f g [extra] [Dl^2 / r^3 if e == 2] / pi^2, f with fmpq coefficients, g registered."""
    tot = mp.mpf(0)
    for (fa, fb), fm in f.items():
        terms = mul(fm, extra) if extra is not None else fm
        for (p, q, s), v in terms.items():
            if v != 0:
                tot += _mpf(v) * contracted(name, fa, fb, p, q, s, e)
    return tot


# ---------------------------------------------------------------------------------------------------------------
# psi and the vector a

def solve_psi(omega_psi, pair=("5/2", "4/5")):
    """2³S on one exponent pair (R3c's 'single' basis of S8), shared solver; x as fmpq (60 digits), E as mpf."""
    basis = hylleraas_set(omega_psi, pair[0], pair[1], triplet=True)
    H, S = s_build(basis, 2, triplet=True)
    energy, x = lowest_eigenvalue(H, S, -2.1752, prec=512)
    xs = []
    for k in range(len(basis)):
        fr = Fraction(x[k, 0].str(60, radius=False))
        xs.append(Q(fr.numerator, fr.denominator))       # exact rationals of 60-digit decimals
    with mp.workdps(DPS + 10):
        E = mp.mpf(energy.str(60, radius=False))
    return basis, xs, E


def psi_functions(basis, xs):
    """psi, lap1 psi, u = psi_1 / r1, w = psi_2 / r2 as functions with fmpq coefficients (psi = sum x (chi - chi~))."""
    psi = {}
    for prim, xv in zip(basis, xs):
        psi = fadd(psi, fscale(prim_fn(prim), xv))
        psi = fadd(psi, fscale(prim_fn(prim.swapped()), -xv))
    psi = clean(psi)
    L1 = clean(lap1(psi))
    u = clean(fmulmono(fd1(psi), mono(-1, 0, 0)))
    w = clean(fmulmono(fd2(psi), mono(0, -1, 0)))
    return psi, L1, u, w


def a_entry(A, B):
    """<V| a> / pi^2 for V = x1 A + x2 B (kinetic, Breit parts), with lap1 psi, u, w, u + w, u - w registered."""
    kin = fast_integral(div1(A, B), "L1")
    ApB, AmB = fadd(A, B), fadd(A, B, -1)
    DOVR = {(2, 0, -1): HALF, (0, 2, -1): HALF, (0, 0, 1): -HALF}        # d / r
    br = fast_integral(A, "u", extra={(2, 0, -1): Q(1)}) + fast_integral(B, "w", extra={(0, 2, -1): Q(1)})
    br += fast_integral(A, "w", extra=DOVR) + fast_integral(B, "u", extra=DOVR)
    t1 = fast_integral(ApB, "upw", e=2)
    DLR = {(2, 0, -1): Q(1), (0, 2, -1): Q(-1)}                            # Dl / r
    t2 = fast_integral(ApB, "umw", extra=DLR) + fast_integral(AmB, "upw", extra=DLR)
    t3 = fast_integral(AmB, "umw", extra={(0, 0, 1): Q(1)})
    return kin, br / 2 + (t1 + t2 + t3) / 8


def a_vector(fbasis, L1, u, w, parts=False):
    for name, g in (("L1", L1), ("u", u), ("w", w), ("upw", fadd(u, w)), ("umw", fadd(u, w, -1))):
        register(name, clean(g))
    out = []
    for prim in fbasis:
        A = prim_fn(prim)
        B = fscale(prim_fn(prim.swapped()), -1)
        kin, br = a_entry(A, B)
        out.append((kin, br) if parts else kin + br)
    return out


def psi_expect(psi, mdict):
    """<psi| f |psi> / pi^2 for a monomial dict f."""
    return pair_integral(psi, psi, extra=mdict)


# ---------------------------------------------------------------------------------------------------------------

class PL2:
    """P_L2,N(k) on a basis (exact H, S, b from R3c's po.py; a from this file) in arb at `prec` bits."""

    def __init__(self, omega_psi, fbasis, prec=320, verbose=False):
        mp.mp.dps = DPS
        t0 = time.time()
        self.basis_psi, self.x, self.E = solve_psi(omega_psi)
        self.psi, self.L1, self.u, self.w = psi_functions(self.basis_psi, self.x)
        self.norm = psi_expect(self.psi, {(0, 0, 0): Q(1)})
        H, S = po.build_matrices(fbasis, 2, sign=-1, lam=1, upper_only=True)
        b = po.b_vector(fbasis, self.basis_psi, self.x)
        t1 = time.time()
        parts = a_vector(fbasis, self.L1, self.u, self.w, parts=True)
        t2 = time.time()
        self.a_kin = [p[0] for p in parts]
        self.a_br = [p[1] for p in parts]
        flint.ctx.prec = prec
        n = len(fbasis)
        self.n = n
        self.Ha, self.Sa = flint.arb_mat(H), flint.arb_mat(S)
        self.ba = flint.arb_mat([[b[i]] for i in range(n)])
        self.aa = flint.arb_mat([[flint.arb(mp.nstr(parts[i][0] + parts[i][1], DPS))] for i in range(n)])
        self.Ea = flint.arb(mp.nstr(self.E, DPS + 5))
        self.norma = flint.arb(mp.nstr(self.norm, DPS))
        self.seconds = (round(t1 - t0, 1), round(t2 - t1, 1))
        if verbose:
            print(f"N {n}  psi {len(self.basis_psi)}  E {mp.nstr(self.E, 20)}  seconds {self.seconds}")

    def P(self, k):
        k = flint.arb(k)
        M = self.Ha - (self.Ea - k) * self.Sa
        return (self.aa.transpose() * M.solve(self.ba))[0, 0] / self.norma

    def A2N(self):
        """lim k P_L2,N(k) = a^T S^-1 b / <psi|psi> on the basis."""
        return (self.aa.transpose() * self.Sa.solve(self.ba))[0, 0] / self.norma

    def guards(self):
        """P_L2(0) = (5/4)<p1^2 + p2^2> + 2<1/r> = (5/2)(E - <V>) + 2<1/r> (V = -2/r1 - 2/r2 + 1/r), and 4 pi <d(r1) + d(r2)>."""
        inv_r = psi_expect(self.psi, {(0, 0, -1): Q(1)}) / self.norm
        inv_r1 = psi_expect(self.psi, {(-1, 0, 0): Q(1)}) / self.norm
        V = -2 * 2 * inv_r1 + inv_r
        p0 = mp.mpf(5) / 2 * (self.E - V) + 2 * inv_r
        return {"P0_exact": p0, "inv_r": inv_r, "inv_r1": inv_r1}


def delta_sum(basis, xs):
    """4 pi <delta(r1) + delta(r2)> = 8 pi <delta(r1)> for psi = sum x (chi - chi~): psi(0, r2, r2) by one radial integral."""
    g0 = {}
    for prim, xv in zip(basis, xs):
        for sgn, h in ((1, prim), (-1, prim.swapped())):
            if h.a == 0:
                key = (h.b + h.c, h.beta)
                g0[key] = g0.get(key, Q(0)) + sgn * xv
    rad = mp.mpf(0)
    for (n1, b1), c1 in g0.items():
        for (n2, b2), c2 in g0.items():
            n = n1 + n2 + 2
            rad += _mpf(c1 * c2) * mp.factorial(n) / (_mpf(b1) + _mpf(b2)) ** (n + 1)
    return rad


def rows(om_psi, om):
    """The run-5 rows: psi's pair in both orders, full to om (no steep functions), psi to om_psi."""
    t0 = time.time()
    fb = po.po_set(om, "5/2", "4/5") + po.po_set(om, "4/5", "5/2")
    s = PL2(om_psi, fb)
    g = s.guards()
    rad = delta_sum(s.basis_psi, s.x)
    print(f"omega_psi {om_psi} omega {om} N {s.n} psi {len(s.basis_psi)} E {mp.nstr(s.E, 16)} seconds {s.seconds}")
    print("P(0): identity", mp.nstr(g["P0_exact"], 16), " basis", s.P(0).str(16, radius=False))
    print("<1/r>", mp.nstr(g["inv_r"], 16), " 4pi<d(r1)+d(r2)>", mp.nstr(32 * rad / s.norm, 16))
    print("A2N = lim kP", s.A2N().str(16, radius=False))
    for kk in ["0.25", "1", "4", "16", "64", "256", "1024"]:
        v = s.P(kk)
        print("k", kk, "P_L2", v.str(16, radius=False), " kP", (flint.arb(kk) * v).str(16, radius=False))
    print("total seconds", round(time.time() - t0, 1))


if __name__ == "__main__":
    w = int(sys.argv[1])
    rows(w, int(sys.argv[2]) if len(sys.argv) > 2 else w)
