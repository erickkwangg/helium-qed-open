#!/usr/bin/env python3
"""Task N6c, step 2: the quadrupole term of the core response, in the Casimir-Polder form of the dipole term.

Checker's own derivation, written after reading the claim texts (an independent code path, not blind; see NOTES.md
section 8 for what was seen). Builds on n6c_quadrupole_kernel.py (the kernel R^8 sum S_ijk^2 = e^-2u P_Q(u)).

Physics (atomic units, c = 1/alpha):
  * The core electron couples to the symmetric field gradient through A_ij = (r_i r_j - delta_ij r^2/3)/2 (the
    second term of the multipole expansion of -phi(r) for charge -1; the trace drops out since div E = 0).
    For an S state chi_{ij,kl} = chi (delta_ik delta_jl + delta_il delta_jk - 2/3 delta_ij delta_kl)/2, and
    A_zz = Q/3 with Q = r^2 P_2(cos theta), so chi(i xi) = alpha_2(i xi)/6, where
        alpha_2(i xi) = sum_n g_n / (w_n^2 + xi^2),   g_n = 2 w_n |<n|Q|0>|^2   (Dalgarno's 2^l-pole convention).
  * Static limit: the l = 2 term of the Coulomb interaction with the outer charge gives -alpha_2(0)/(2 R^6).
  * Retardation: exactly as for the dipole (Tr G^2 - Tr G_L^2, checked in n6c_kernel.py / n6c_ct.py against the
    printed potential), with alpha_A Tr G^2 replaced by chi sum S^2:
        dE_Q(R) = -(1/(12 pi R^8)) int_0^oo dxi alpha_2(i xi) xi^-2 b_Q(xi alpha R),   b_Q = e^-2u P_Q(u) - 90.
    The same normalization in the two-atom case gives -(15/(2 pi R^8)) int alpha_1^B alpha_2^A dxi, the usual
    dipole-quadrupole dispersion term (printed below as a consistency check of the 1/6).
  * Per excitation (w, g): dE = -(g/(12 pi w^3 R^8)) J_Q(x), x = w alpha R, J_Q(x) = int_0^oo t^-2 b_Q(xt)/(1+t^2) dt.
    Mellin: J_Q(x) = (1/2 pi i) int B(s) x^-s H(-1-s) ds, B(s) = sum_m p_m Gamma(s+m) 2^-(s+m) (the Mellin
    transform of b_Q, -2 < Re s < 0), H(z) = (pi/2)/sin(pi z/2) (the Mellin transform of 1/(1+t^2)).
    Small x: residues at s = -2, -3, ... ; large x: residues at s = -1, 0, 1, 3, 5, ...
  * The 1s quadrupole spectrum (own): discrete g_n by a closed form checked against direct integration of
    hydrogenic radial functions (n = 3..10, exact), continuum by the n -> i/k continuation of g_n n^3 with the
    Sommerfeld factor (the same rule as the dipole strengths of n6c_fold.py); checked by six sum rules
    M(k) = sum g w^k, k = -2..3, whose exact values are derived here from commutators on the 1s function.
  * Fold: E_rem = (1/(2 Z^3)) int W(R) T_Q(R) dR [alpha^7 m], T_Q(R) = -(alpha/(12 pi R^2)) sum g w^3 F(w alpha R),
    F(x) = J_rem(x)/x^6, J_rem = J_Q minus its x^2..x^5 terms (the alpha^4..alpha^7 pieces), with the contact
    weights W(R) of n6c_fold.py (the same model normalization as the dipole remainder).

Usage: python3 helium/derivation/n6c/n6c_quadrupole.py [/tmp/n6c_cache]   (about 1-2 min)
Outputs: n6c_quadrupole_output.txt, n6c_quadrupole.json. Exploratory (D-010); quadrature numbers are estimates.
"""

import json
import math
import pathlib
import sys
import time

import mpmath as mp
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
OUT = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


T0 = time.time()
RES = {}

# =============================================================================================
# A. Exact parts (SymPy)
# =============================================================================================
say("A1. Coupling convention and prefactor")
x_, y_, z_ = sp.symbols("x y z", real=True)
r_ = sp.sqrt(x_**2 + y_**2 + z_**2)
Qc = z_**2 - (x_**2 + y_**2) / 2                       # r^2 P_2(cos theta)
Azz = (z_**2 - r_**2 / 3) / 2
assert sp.simplify(Azz - Qc / 3) == 0
# S-state tensor: chi_{zz,zz} = chi * (1 + 1 - 2/3)/2 = (2/3) chi; and 2 sum |<n|A_zz|0>|^2/w = alpha_2/9
chi0 = sp.Rational(1, 9) / sp.Rational(2, 3)
say(f"  A_zz = Q/3; chi(0) = alpha_2(0) * {chi0}")
# static field gradient of a unit point charge at R z-hat, at the origin: (delta_ij - 3 n_i n_j)/R^3
Rr = sp.symbols("R", positive=True)
nvec = [0, 0, 1]
SL = [[(sp.KroneckerDelta(i, j) - 3 * nvec[i] * nvec[j]) / Rr**3 for j in range(3)] for i in range(3)]
sumSL2 = sp.simplify(sum(SL[i][j] ** 2 for i in range(3) for j in range(3)))
a2s = sp.symbols("alpha_2", positive=True)
Estatic = sp.simplify(-sp.Rational(1, 2) * chi0 * a2s * sumSL2)
say(f"  static: sum S_L^2 = {sumSL2}; E = -(1/2) chi(0) sum S^2 = {Estatic}  (Dalgarno: -alpha_2/(2 R^6))")
assert sp.simplify(Estatic + a2s / (2 * Rr**6)) == 0
pref = sp.Rational(1, 2) / sp.pi * chi0
say(f"  CP prefactor: (1/(2 pi)) * chi/alpha_2 = {pref} = 1/(12 pi); two-atom check: 90 * {pref} = {sp.simplify(90 * pref)}"
    " (the dipole-quadrupole dispersion coefficient 15/(2 pi))")
assert sp.simplify(pref - 1 / (12 * sp.pi)) == 0 and sp.simplify(90 * pref - sp.Rational(15, 2) / sp.pi) == 0

say("A2. 1s quadrupole moments M(k) = sum_n g_n w_n^k from commutators on the 1s function (Z symbolic)")
r, Z = sp.symbols("r Z", positive=True)
N2 = Z**3 / sp.pi            # |normalization|^2 of psi = N e^{-Z r}
ANG = sp.Rational(4, 5) * sp.pi   # int P_2^2 dOmega


def L2(f):
    """(H - E0) on f(r) P_2(cos theta) for the 1s(Z) ground state: radial l = 2 operator."""
    return sp.simplify(-(sp.diff(f, r, 2) + 2 * sp.diff(f, r) / r - 6 * f / r**2) / 2 - Z * f / r + Z**2 * f / 2)


def inner(f, g_):
    return sp.simplify(N2 * ANG * sp.integrate(sp.expand(f * g_ * r**2), (r, 0, sp.oo)))


phi0 = r**2 * sp.exp(-Z * r)     # Q psi / N (radial part)
phi1 = L2(phi0)                   # (H - E0) Q psi / N
phi2 = L2(phi1)
say(f"  (H-E0) Q psi = N P_2 * ({sp.factor(phi1)});  (H-E0)^2 Q psi = N P_2 * ({sp.factor(phi2)})")
# Dalgarno-Lewis for M(-2): (H - E0) F P_2 = Q psi, F = N (a r^2 + b r^3) e^{-Z r}
aa, bb = sp.symbols("a b")
Ftry = (aa * r**2 + bb * r**3) * sp.exp(-Z * r)
eqs = sp.Poly(sp.simplify((L2(Ftry) - phi0) * sp.exp(Z * r)), r).coeffs()
sol = sp.solve(eqs, [aa, bb], dict=True)[0]
Fdl = Ftry.subs(sol)
say(f"  Dalgarno-Lewis function: F = N P_2 ({sp.factor(Fdl)})")
M = {}
M[-2] = sp.simplify(2 * inner(phi0, Fdl))
M[-1] = sp.simplify(2 * inner(phi0, phi0))
# M(0) = <[Q,[H,Q]]> = <|grad Q|^2>, grad Q = (-x, -y, 2z): |grad Q|^2 = r^2 + 3 z^2, <z^2> = <r^2>/3
M[0] = sp.simplify(2 * sp.integrate(N2 * 4 * sp.pi * r**2 * r**2 * sp.exp(-2 * Z * r), (r, 0, sp.oo)))
M[1] = sp.simplify(2 * inner(phi1, phi1))
M[2] = sp.simplify(2 * inner(phi1, phi2))
M[3] = sp.simplify(2 * inner(phi2, phi2))
# consistency: M(0) also = 2 <Q psi | (H - E0) Q psi>
assert sp.simplify(M[0] - 2 * inner(phi0, phi1)) == 0
for k in range(-2, 4):
    say(f"  M({k:+d}) = {M[k]}")
want = {-2: 15 / Z**6, -1: 9 / Z**4, 0: 6 / Z**2, 1: sp.Rational(24, 5), 2: sp.Rational(28, 5) * Z**2,
        3: sp.Rational(104, 5) * Z**4}
for k, v in want.items():
    assert sp.simplify(M[k] - v) == 0, (k, M[k])
say("  alpha_2(0) = M(-2) = 15/Z^6 (H: 15, the known value)")
RES["moments_exact"] = {str(k): str(v) for k, v in M.items()}

say("A3. Discrete 1s -> nd strengths: closed form against direct integration")
from sympy.physics.hydrogen import R_nl  # noqa: E402

nn_ = sp.symbols("n", positive=True, integer=True)
g_closed = 4096 * nn_**7 * (nn_**2 - 4) * (nn_ - 1) ** (2 * nn_ - 6) / (5 * (nn_ + 1) ** (2 * nn_ + 6))
for nv in range(3, 11):
    Iv = sp.integrate(R_nl(nv, 2, r, 1) * R_nl(1, 0, r, 1) * r**4, (r, 0, sp.oo))
    wv = sp.Rational(1, 2) * (1 - sp.Rational(1, nv**2))
    gv = sp.nsimplify(2 * wv * Iv**2 / 5)
    assert sp.simplify(gv - g_closed.subs(nn_, nv)) == 0, nv
say("  g_n (Z = 1) = 4096 n^7 (n^2 - 4)(n - 1)^(2n-6) / (5 (n + 1)^(2n+6)): exact for n = 3..10;"
    f" g_3 = {g_closed.subs(nn_, 3)}")
say("  continuum (Z = 1): dg/dw = (4096/5)(1 + 4k^2) e^(-4 arctan(k)/k) / ((1 - e^(-2 pi/k)) (1 + k^2)^6), w = (1+k^2)/2")

say("A4. Per-excitation function J_Q(x) by Mellin transform")
s = sp.symbols("s")
u = sp.symbols("u", positive=True)
PQ = [90, 180, 162, 84, 27, 6, 1]
bQ = sp.exp(-2 * u) * sum(c * u**m for m, c in enumerate(PQ)) - 90
Bs = sum(c * sp.gamma(s + m) * 2 ** (-s - m) for m, c in enumerate(PQ))


def B_at(s0):
    e = sp.symbols("e")
    ser = sp.series(Bs.subs(s, s0 + e), e, 0, 1).removeO()
    ser = sp.expand(sp.simplify(ser))
    return sp.nsimplify(sp.simplify(ser.coeff(e, -1))), sp.simplify(ser.coeff(e, 0))


pole_m1, Bm1 = B_at(-1)
assert pole_m1 == 0 and sp.simplify(Bm1 + sp.Rational(273, 4)) == 0
pole_m3, Bm3 = B_at(-3)
pole_m5, Bm5 = B_at(-5)
assert pole_m3 == 0 and pole_m5 == 0
B1 = sp.simplify(Bs.subs(s, 1))
say(f"  B(-1) = {Bm1} (int b_Q u^-2 du, as n6c_quadrupole_kernel.py); B(-3) = {Bm3}; B(-5) = {Bm5}; B(1) = {B1}")
# numerical check of B in its strip
mp.mp.dps = 30
_bser30 = sp.series(bQ, u, 0, 30).removeO()
BQ_TAYLOR = {k: mp.mpf(sp.Rational(_bser30.coeff(u, k)).p) / sp.Rational(_bser30.coeff(u, k)).q for k in range(0, 30)}
for sv in (-1.5, -0.5):
    def bq_mp(uu):
        if uu < mp.mpf("0.01"):   # Taylor series: the closed form cancels 90 - 90 near u = 0
            return mp.fsum(BQ_TAYLOR[k] * uu**k for k in range(2, 30))
        return mp.e ** (-2 * uu) * sum(c * uu**m for m, c in enumerate(PQ)) - 90
    lhs = mp.quad(lambda uu: uu ** (sv - 1) * bq_mp(uu), [0, 0.01, 0.5, 2, 8, mp.inf])
    rhs = sp.N(Bs.subs(s, sv), 30)
    say(f"  B({sv}) quadrature {mp.nstr(lhs, 18)}, closed form {sp.N(rhs, 18)}")
    assert abs(lhs / mp.mpf(str(rhs)) - 1) < 1e-12
bser = sp.series(bQ, u, 0, 9).removeO()
A_coef = {n: sp.nsimplify(bser.coeff(u, n)) for n in range(0, 9)}
say(f"  b_Q Taylor coefficients u^2..u^8: {[A_coef[n] for n in range(2, 9)]}")
c = {2: sp.pi / 2 * A_coef[2], 3: Bm3, 4: -sp.pi / 2 * A_coef[4], 5: -Bm5, 6: sp.pi / 2 * A_coef[6]}
say("  small x: J_Q = " + " + ".join(f"({sp.simplify(c[n])}) x^{n}" for n in range(2, 7)) + " + O(x^7 ln x)")
assert sp.simplify(c[2] + 9 * sp.pi) == 0 and sp.simplify(c[4] + 3 * sp.pi / 2) == 0 and sp.simplify(c[6] + sp.pi / 2) == 0
# direct check of the x^2 coefficient: int t^-2 (-18 x^2 t^2)/(1+t^2) dt = -9 pi x^2
assert sp.simplify(sp.integrate(-18 / (1 + u**2), (u, 0, sp.oo)) + 9 * sp.pi) == 0
say("  large x: J_Q = B(-1) x + 45 pi - B(1)/x + B(3)/x^3 - ... (asymptotic; residues at s = -1, 0, 1, 3, ...)")

say("A5. Folded pieces (hartree), with M(k) from A2:  dE_Q = -(c_n/(12 pi)) alpha^n M(n-3) / R^(8-n)")
al, Rs_ = sp.symbols("alpha R", positive=True)
pieces = {}
for n in range(2, 7):
    pieces[n] = sp.simplify(-c[n] / (12 * sp.pi) * al**n * M[n - 3] / Rs_ ** (8 - n))
    say(f"  alpha^{n + 2} m: {pieces[n]}")
assert sp.simplify(pieces[2] - sp.Rational(27, 4) * al**2 / (Z**4 * Rs_**6)) == 0
assert sp.simplify(pieces[4] - sp.Rational(3, 5) * al**4 / Rs_**4) == 0
assert sp.simplify(pieces[6] - sp.Rational(13, 15) * Z**4 * al**6 / Rs_**2) == 0
say("  first term of the remainder beyond alpha^7: (13/15) Z^4 alpha^6 / R^2 hartree (exact)")
far1 = sp.simplify(-Bm1 / (12 * sp.pi) * al * M[-2] / Rs_**7)
say(f"  far zone: -alpha_2/(2R^6) + {far1} - (15/4) M(-3)/R^8 + (B(1)/(12 pi)) M(-4)/(alpha R^9) + ...;"
    f" i.e. (91/(16 pi)) alpha alpha_q / R^7 with alpha_q = 15/Z^6")
assert sp.simplify(far1 - sp.Rational(91, 16) / sp.pi * al * (15 / Z**6) / Rs_**7) == 0
RES["exact"] = {"B(-1)": str(Bm1), "B(-3)": str(Bm3), "B(-5)": str(Bm5), "B(1)": str(B1),
                "c": {str(n): str(sp.simplify(c[n])) for n in c},
                "pieces_hartree": {f"alpha^{n + 2}": str(pieces[n]) for n in pieces},
                "far_R7": str(far1), "far_R8_coef_of_M(-3)": "-15/4"}

# =============================================================================================
# B. Numerics
# =============================================================================================
ALPHA = 1 / 137.035999084
ZN = 2
mp.mp.dps = 60
PQm = [mp.mpf(v) for v in PQ]


def A_mp(n):
    return mp.fsum(PQm[m] * mp.mpf(-2) ** (n - m) / mp.factorial(n - m) for m in range(0, min(n, 6) + 1))


def B0_mp(n):
    tot = mp.fsum(PQm[m] * mp.mpf(-2) ** (n - m) / mp.factorial(n - m) * (mp.digamma(n - m + 1) - mp.log(2))
                  for m in range(0, min(n, 6) + 1))
    tot += mp.fsum(PQm[m] * mp.gamma(m - n) * mp.mpf(2) ** (n - m) for m in range(n + 1, 7))
    return tot


NSER = 170
SER_P, SER_Q = {}, {}
for n in range(2, NSER):
    if n % 2 == 0:
        SER_P[n] = mp.pi / 2 * (-1) ** (n // 2 + 1) * A_mp(n)
        SER_Q[n] = mp.mpf(0)
    else:
        h = -(-1) ** ((n - 1) // 2)
        SER_P[n] = h * B0_mp(n)
        SER_Q[n] = -h * A_mp(n)
assert abs(SER_P[3] - mp.mpf(str(sp.N(Bm3, 40)))) < 1e-35 and abs(SER_P[5] + mp.mpf(str(sp.N(Bm5, 40)))) < 1e-35
assert SER_Q[3] == 0 and SER_Q[5] == 0


def JQ_series(xv, nmin=2):
    xv = mp.mpf(xv)
    with mp.workdps(100):
        lx = mp.log(xv)
        return mp.fsum((SER_P[n] + SER_Q[n] * lx) * xv**n for n in range(nmin, NSER))


def JQ_quad(xv):
    xv = mp.mpf(xv)

    def f(t):
        uu = xv * t
        if uu < mp.mpf("1e-6"):
            bq = mp.fsum(A_mp(k) * uu**k for k in range(2, 12))
        else:
            bq = mp.e ** (-2 * uu) * mp.fsum(PQm[m] * uu**m for m in range(7)) - 90
        return bq / (t * t * (1 + t * t))
    pts = sorted(set([mp.mpf(0), 1 / xv, 4 / xv, 16 / xv, mp.mpf(1), mp.mpf(4), mp.inf]))
    return mp.quad(f, pts)


B_POS = {k: mp.fsum(PQm[m] * mp.gamma(k + m) * mp.mpf(2) ** (-k - m) for m in range(7)) for k in range(1, 80, 2)}


def JQ_far(xv):
    xv = mp.mpf(xv)
    tot = -mp.mpf(273) / 4 * xv + 45 * mp.pi
    prev = None
    for j in range(1, 40):
        term = (-1) ** j * B_POS[2 * j - 1] / xv ** (2 * j - 1)
        if prev is not None and abs(term) > abs(prev):
            break
        tot += term
        prev = term
    return tot


say("B1. J_Q numerically: series, direct quadrature and far zone")
for xv in ("0.05", "0.3", "1", "3", "8"):
    a_, b_ = JQ_series(xv), JQ_quad(xv)
    say(f"  x = {xv}: series {mp.nstr(a_, 20)}, quadrature {mp.nstr(b_, 20)}, rel diff {mp.nstr(abs(a_ / b_ - 1), 3)}")
    assert abs(a_ / b_ - 1) < 1e-15
for xv in ("30", "60", "120"):
    a_, b_ = JQ_far(xv), JQ_quad(xv)
    say(f"  x = {xv}: far zone {mp.nstr(a_, 20)}, quadrature {mp.nstr(b_, 20)}, rel diff {mp.nstr(abs(a_ / b_ - 1), 3)}")
    assert abs(a_ / b_ - 1) < 1e-10
POLY = {n: (SER_P[n], SER_Q[n]) for n in range(2, 6)}


def F_mp(xv):
    """F(x) = J_rem(x)/x^6, J_rem = J_Q minus its x^2..x^5 terms."""
    xv = mp.mpf(xv)
    if xv <= 12:
        with mp.workdps(100):
            lx = mp.log(xv)
            return mp.fsum((SER_P[n] + SER_Q[n] * lx) * xv ** (n - 6) for n in range(6, NSER))
    full = JQ_far(xv) if xv >= 40 else JQ_quad(xv)
    poly = mp.fsum((POLY[n][0] + POLY[n][1] * mp.log(xv)) * xv**n for n in range(2, 6))
    return (full - poly) / xv**6


say(f"  F(x) = J_rem/x^6 -> -pi/2 = {-math.pi / 2:.12f}: F(1e-4) = {mp.nstr(F_mp('1e-4'), 14)}; F(1) = {mp.nstr(F_mp(1), 14)};"
    f" F(12) = {mp.nstr(F_mp(12), 14)}; F(12.01) = {mp.nstr(F_mp('12.01'), 14)}; F(100) = {mp.nstr(F_mp(100), 14)}")

# Chebyshev tables of F in ln x
U_LO, U_HI, SEG, NCH = math.log(1e-5), math.log(40.0), 0.5, 22
segs = []
u0 = U_LO
while u0 < U_HI - 1e-12:
    u1 = min(u0 + SEG, U_HI)
    nodes = np.cos(np.pi * (np.arange(NCH) + 0.5) / NCH)
    us = 0.5 * (u0 + u1) + 0.5 * (u1 - u0) * nodes
    vals = np.array([float(F_mp(mp.e ** mp.mpf(float(uu)))) for uu in us])
    segs.append((u0, u1, np.polynomial.chebyshev.chebfit(nodes, vals, NCH - 1)))
    u0 = u1
SEG_LO = np.array([sg[0] for sg in segs])
SEG_HI = np.array([sg[1] for sg in segs])
COEF = np.array([sg[2] for sg in segs])
SP_f = np.array([float(SER_P[n]) for n in range(6, 18)])
SQ_f = np.array([float(SER_Q[n]) for n in range(6, 18)])
POLY_f = [(float(POLY[n][0]), float(POLY[n][1])) for n in range(2, 6)]
FAR_f = [(2 * j - 1, float((-1) ** j * B_POS[2 * j - 1])) for j in range(1, 8)]


def F_np(xv):
    xv = np.asarray(xv, dtype=float)
    out = np.empty_like(xv)
    lu = np.log(xv)
    small, big = xv < 1e-5, xv >= 40.0
    mid = ~(small | big)
    if small.any():
        xs, ls = xv[small], lu[small]
        acc = np.zeros_like(xs)
        for k in range(len(SP_f) - 1, -1, -1):
            acc = acc * xs + (SP_f[k] + SQ_f[k] * ls)
        out[small] = acc
    if mid.any():
        um = lu[mid]
        idx = np.clip(np.searchsorted(SEG_HI, um), 0, len(segs) - 1)
        tl = (2 * um - (SEG_LO[idx] + SEG_HI[idx])) / (SEG_HI[idx] - SEG_LO[idx])
        b1 = np.zeros_like(um)
        b2 = np.zeros_like(um)
        for j in range(NCH - 1, 0, -1):
            b1, b2 = 2 * tl * b1 - b2 + COEF[idx, j], b1
        out[mid] = tl * b1 - b2 + COEF[idx, 0]
    if big.any():
        xb = xv[big]
        lb = np.log(xb)
        full = -(273 / 4) * xb + 45 * np.pi
        for k, cf in FAR_f:
            full = full + cf * (1 / xb) ** k
        poly = np.zeros_like(xb)
        for i, n in enumerate(range(2, 6)):
            poly += (POLY_f[i][0] + POLY_f[i][1] * lb) * xb**n
        out[big] = (full - poly) / xb**6
    return out


errs = []
for xv in np.exp(np.linspace(math.log(2e-6), math.log(5e3), 89)):
    ref = float(F_mp(mp.mpf(float(xv))))
    errs.append(abs(F_np(np.array([xv]))[0] - ref) / max(1.0, abs(ref)))
say(f"  float64 F against 60-digit values at 89 points, x = 2e-6 .. 5e3: max error {max(errs):.1e}")
assert max(errs) < 1e-12

say("B2. The checker's 1s quadrupole spectrum (Z = 2)")
NDISC = 80


def g_disc(n):
    n = mp.mpf(n)
    return mp.mpf(4096) * n**7 * (n * n - 4) * (n - 1) ** (2 * n - 6) / (5 * (n + 1) ** (2 * n + 6))


gd = np.array([float(g_disc(n)) for n in range(3, NDISC + 1)]) / ZN**2
wd = np.array([ZN**2 * (1 - 1 / n**2) / 2 for n in range(3, NDISC + 1)])
nn = np.arange(NDISC + 1, 200001, dtype=float)
logg = (math.log(4096 / 5) + 7 * np.log(nn) + np.log(nn * nn - 4) + (2 * nn - 6) * np.log(nn - 1)
        - (2 * nn + 6) * np.log(nn + 1))
gt = np.exp(logg) / ZN**2
Cinf = gt[-1] * nn[-1] ** 3
g_tail = gt.sum() + Cinf / (2 * nn[-1] ** 2)
w_tail = (gt * ZN**2 * (1 - 1 / nn**2) / 2).sum() / gt.sum()


def dgdk(k):
    """quadrupole strength per unit k (Z scaled: g ~ Z^-2, w = Z^2 (1+k^2)/2)."""
    k = np.asarray(k, dtype=float)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        som = np.where(k > 1e-3, -np.expm1(-2 * np.pi / np.maximum(k, 1e-300)), 1.0)
        val = (4096 / 5) * (1 + 4 * k * k) * np.exp(-4 * np.arctan(k) / k) / (som * (1 + k * k) ** 6) * k
    return val / ZN**2


HV = 0.05
v = np.arange(-14.0, 46.0 + 1e-9, HV)
kc = np.exp(v)
wc = ZN**2 * (1 + kc * kc) / 2
gc = dgdk(kc) * kc * HV
W_ALL = np.concatenate([wd, [w_tail], wc])
G_ALL = np.concatenate([gd, [g_tail], gc])
say(f"  discrete n = 3..{NDISC}: sum g = {gd.sum():.15f}; tail n > {NDISC}: {g_tail:.3e}; continuum nodes {len(wc)}")
mom_num = {}
for k in range(-4, 4):
    val = float((G_ALL * W_ALL**k).sum())
    mom_num[k] = val
    if k >= -2:
        ex = float(want[k].subs(Z, ZN))
        say(f"  M({k:+d}) = {val:.13f}   exact {ex:.13f}   rel diff {val / ex - 1:.1e}")
        assert abs(val / ex - 1) < 1e-10
    else:
        say(f"  M({k:+d}) = {val:.13f}   (no closed form used)")
RES["moments_numeric_Z2"] = mom_num
ALPHA_Q = 15 / ZN**6

say("B3. The quadrupole term against its limits (Z = 2), by direct quadrature over xi with the spectrum")


def alpha2_im(xi):
    return float((G_ALL / (W_ALL**2 + xi * xi)).sum())


def dEQ_direct(Rv):
    """-(1/(12 pi R^8)) int dxi alpha_2(i xi) xi^-2 b_Q(xi alpha R), by quadrature in ln xi."""
    def integrand(lxi):
        xi = mp.e ** lxi
        uu = xi * ALPHA * Rv
        if uu < 1e-6:
            bq = -18 * uu**2 + 3 * uu**4
        else:
            bq = mp.e ** (-2 * uu) * mp.fsum(PQm[m] * uu**m for m in range(7)) - 90
        return alpha2_im(float(xi)) * bq / xi
    mp.mp.dps = 20
    val = mp.quad(integrand, [-30, -10, -5, -2, 0, 2, 5, 10, 20, 40])
    mp.mp.dps = 60
    return -float(val) / (12 * math.pi * Rv**8)


for Rv in (2000.0, 20000.0):
    num = dEQ_direct(Rv)
    far = (91 / (16 * math.pi)) * ALPHA * ALPHA_Q / Rv**7 - (15 / 4) * mom_num[-3] / Rv**8 \
        + (float(B_POS[1]) / (12 * math.pi)) * mom_num[-4] / (ALPHA * Rv**9)
    say(f"  R = {Rv:g}: dE_Q = {num:.10e}; far zone (3 terms) {far:.10e}; ratio {num / far:.10f}")
for Rv in (0.05, 0.2):
    num = dEQ_direct(Rv)
    near = sum(float(pieces[n].subs({al: ALPHA, Rs_: Rv, Z: ZN})) for n in range(2, 7))
    say(f"  R = {Rv:g}: dE_Q = {num:.12e}; alpha^4..alpha^8 terms {near:.12e}; ratio {num / near:.8f}")
RES["static_limit"] = "-alpha_2/(2 R^6), alpha_2 = 15/Z^6 = 15/64 for He+"

say("B4. Remainder beyond alpha^7, folded (alpha^7 m)")
HR = 0.02
rho = np.arange(math.log(1e-7), math.log(400.0) + 1e-9, HR)
Rn = np.exp(rho)
Rw = Rn * HR
GW3 = G_ALL * W_ALL**3


def TQ(Rvals, mask=None):
    gw3, ww = (GW3, W_ALL) if mask is None else (GW3[mask], W_ALL[mask])
    out = np.empty_like(Rvals)
    for i, Rv in enumerate(Rvals):
        out[i] = -(ALPHA / (12 * math.pi * Rv**2)) * np.dot(gw3, F_np(ww * ALPHA * Rv))
    return out


t1 = time.time()
T_R = TQ(Rn)
T1_R = (13 / 15) * ZN**4 * ALPHA / Rn**2        # first term, alpha^7 m
say(f"  T_Q(R) on {len(Rn)} x {len(W_ALL)} nodes: {time.time() - t1:.1f} s")
# grid check: every second continuum node (trapezoid step 2 HV) and every second R node (2 HR)
NDS = len(wd) + 1
GW3_c = np.concatenate([GW3[:NDS], 2 * GW3[NDS::2]])
W_c = np.concatenate([W_ALL[:NDS], W_ALL[NDS::2]])
T_R_coarse = np.array([-(ALPHA / (12 * math.pi * Rv**2)) * np.dot(GW3_c, F_np(W_c * ALPHA * Rv)) for Rv in Rn])
for Rv in (0.1, 0.5, 1, 2, 4, 10):
    i = int(np.argmin(abs(Rn - Rv)))
    say(f"  R = {Rn[i]:.3f}: T_Q = {T_R[i]:.6e}, first term {T1_R[i]:.6e}, ratio {T_R[i] / T1_R[i]:.4f}")


def hyd_density(n, l, rr):
    if (n, l) == (2, 0):
        return (1 / 8) * rr**2 * (2 - rr) ** 2 * np.exp(-rr)
    if (n, l) == (2, 1):
        return (1 / 24) * rr**4 * np.exp(-rr)
    raise ValueError


for (n, l, lab) in ((2, 0, "2s"), (2, 1, "2p")):
    dens = hyd_density(n, l, Rn)
    val = float(np.dot(dens * T_R, Rw))
    first = float(np.dot(dens * T1_R, Rw))
    say(f"  frozen 1s(Z=2) core x hydrogenic {lab}: E_Q,rem = {val:+.7f}; first term alone {first:+.7f}")
    RES[f"hyd_{lab}"] = {"E_rem": val, "first_term": first}

from states import load_cached_state  # noqa: E402

CACHE = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("/tmp/n6c_cache")


def contact_weight(st, Rvals):
    g = st._delta_r1_function()
    mp.mp.dps = 40
    terms = [(mp.mpf(cc.mid().str(40, radius=False)), n_, mp.mpf(int(lam.p)) / int(lam.q))
             for (n_, lam), cc in g.terms.items()]
    s_ = mp.mpf(st.s.mid().str(40, radius=False))
    out = np.empty_like(Rvals)
    for i, Rv in enumerate(Rvals):
        Rm = mp.mpf(float(Rv))
        gv = mp.fsum(cc * Rm**n_ * mp.e ** (-lam * Rm) for cc, n_, lam in terms)
        D = gv * gv if st.sym == "S" else Rm**2 * gv * gv / 3
        out[i] = float(8 * Rm**2 * D / s_)
    mp.mp.dps = 60
    return out


# split by core excitation energy: discrete + continuum below 10 Z^2, above 10 Z^2
mask_lo = W_ALL < 10 * ZN**2
T_lo = TQ(Rn, mask_lo)
for state in ("2^3S", "2^3P"):
    vals = {}
    for om in (8, 10):
        st = load_cached_state(str(CACHE / f"{state.replace('^', '')}_{om}.json"))
        Wr = contact_weight(st, Rn)
        q1 = float(np.dot(Wr, Rw))
        assert abs(q1 - float(st.Q1().mid())) < 1e-9 * q1
        E = float(np.dot(Wr * T_R, Rw)) / (2 * ZN**3)
        E1 = float(np.dot(Wr * T1_R, Rw)) / (2 * ZN**3)
        Elo = float(np.dot(Wr * T_lo, Rw)) / (2 * ZN**3)
        E_cs = float(np.dot(Wr * T_R_coarse, Rw)) / (2 * ZN**3)                   # spectral step doubled
        E_cr = float(np.dot((Wr * T_R)[::2], 2 * Rw[::2])) / (2 * ZN**3)          # radial step doubled
        vals[om] = (E, E1, Elo, max(abs(E_cs - E), abs(E_cr - E)))
        say(f"  {state} Omega = {om}: E_Q,rem = {E:+.7f} alpha^7 m; first term alone {E1:+.7f};"
            f" from w < 10 Z^2 hartree {Elo:+.7f}; step doubled: spectral {E_cs - E:+.1e}, radial {E_cr - E:+.1e}")
    u_ = 2 * abs(vals[10][0] - vals[8][0]) + vals[10][3]
    RES[state] = {"E_rem": vals[10][0], "u_Omega": u_, "first_term": vals[10][1], "below_10Z2": vals[10][2],
                  "Omega8": vals[8][0], "grid_change": vals[10][3]}
    say(f"  {state}: E_Q,rem = {vals[10][0]:+.7f} (u = twice the Omega 8 -> 10 change plus the step-doubling change:"
        f" {u_:.1e})")

(HERE / "n6c_quadrupole.json").write_text(json.dumps(RES, indent=1))
(HERE / "n6c_quadrupole_output.txt").write_text("\n".join(OUT) + "\n")
say(f"wrote n6c_quadrupole.json and n6c_quadrupole_output.txt ({time.time() - T0:.0f} s)")
