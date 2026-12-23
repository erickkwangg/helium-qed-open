"""W3c run 9: psi's own large-k constant D of P_L2 for two electrons (NOTES.md section 17), by the plan of section 16.

    D(psi) = FP <a|(H - E)|c> / N + 2 gamma C(psi),   gamma = gamma_E - (3/2) ln 2,   C(psi) = 2 pi Z sum_i Int g_i^2 / N,

with g_1(r2) = -d psi/d r1 at r1 = 0 (the angular part averages out there) and FP the finite part of the integral over
r1 > eps and r2 > eps (the 1/eps and ln eps terms dropped). One-electron form and constant: hyd_own_d.py (run 8).

Route (section 16's, coded here):
* a = -1/2 (grad1 lap1 + grad2 lap2) psi + 1/2 B v,  v = (grad1 + grad2) psi,  B v = v/r + r_vec (r_vec . v)/r^3;
  w = (H - E) c = -grad_P R + Z (x1/r1^3 + x2/r2^3) psi,  R = (H - E) psi,  grad_P R = x1 R_1/r1 + x2 R_2/r2.
  Every vector is x1 A + x2 B with A, B functions of (r1, r2, r) (fmpq coefficients, exact), and
  a . w = r1^2 A_a A_w + d (A_a B_w + B_a A_w) + r2^2 B_a B_w,  d = (r1^2 + r2^2 - r^2)/2, exactly, as monomials.
* The angular average of each monomial r1^p r2^q r^s exp(-A r1 - B r2) is closed: for r1 < r2, t = r1/r2,
  <r^s> = r2^s m_s(t),  m_s(t) = [(1+t)^n - (1-t)^n]/(2 t n) (n = s + 2),  m(t) = atanh(t)/t for n = 0.
  So the six-dimensional integral is 16 pi^2 Int Int r1^2 r2^2 (...) dr1 dr2, done numerically (Gauss-Legendre on
  graded panels), over r1 < r2 and, with the function swapped, r2 < r1.
* The nuclear singularities, exactly. With the r1^2 r2^2 weight, only the monomials with p = -4 and p = -3 are singular
  at r1 -> 0 (the code asserts p >= -4), and m_s(t) = 1 + O(t^2), so at fixed r2
      G(r1, r2) = c_2(r2)/r1^2 + c_1(r2)/r1 + O(1),
      c_2 = 16 pi^2 sum_{p=-4} coef r2^(q+s+2) e^(-B r2),   c_1 = 16 pi^2 sum_{p=-3} (same) - 16 pi^2 sum_{p=-4} A (same).
  FP Int_eps^r2 G dr1 = Int_0^r2 [G - c_2/r1^2 - c_1/r1] dr1 - c_2(r2)/r2 + c_1(r2) ln r2. The bracket is formed term by
  term without cancellation (expm1, a series for m_s - 1 at small t). The dropped terms give two checks:
  Int c_2 dr2 must be -4 pi sum_i Int g_i^2 (the 1/eps of -1/4 |grad lap psi|^2, which sets B) and Int c_1 dr2 must be
  4 pi Z sum_i Int g_i^2 (the ln eps of V a.c, which sets C), both from the one-electron derivation.
* Where the electrons meet, single monomials diverge (r^-3, r^-4: |r1 - r2|^-1, ^-2 after the average); for the
  antisymmetric psi their sum is finite. The quadrature does not sample r1 = r2 itself, and the panels are graded toward
  it; the agreement of two grids measures what is left.

Checks coded here: <psi|R> = 0 (E = <H>); <a|v>/N against run 6's A2(psi) (he_d2_output.txt); the product state
phi(r1) phi(r2) with the electron-electron terms and the Breit part switched off, where D must be twice the one-electron
D of hyd_own_d.py; the two singular coefficients against B and C. Everything this file prints is an estimate on a
finite basis and a numerical quadrature; nothing is proved.

Run:  python helium/checks/w3c/he_own_d.py product | OMEGA_PSI ...
"""
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import he_pl2 as P  # noqa: E402
from he_d2 import fprod  # noqa: E402

Q = P.Q
mono = P.mono
GAMMA = 0.57721566490153286061 - 1.5 * math.log(2.0)
D2_TARGETS = {3: 13.0, 4: -2.0, 5: 0.37}      # section 15: psi's own D minus appendix B's D2 on psi (half-ladder fits)


# ---------------------------------------------------------------------------------------------------------------------
# exact algebra on functions dict (A, B) -> {(p, q, s): fmpq}, times exp(-A r1 - B r2)

def fm(f, p, q, s):
    return P.fmulmono(f, mono(p, q, s))


def grad1(f):
    """grad1 f = x1 (f_1/r1 + f_r/r) + x2 (-f_r/r)."""
    f1, fr = P.fd1(f), P.fdr(f)
    return P.clean(P.fadd(fm(f1, -1, 0, 0), fm(fr, 0, 0, -1))), P.clean(P.fscale(fm(fr, 0, 0, -1), -1))


def grad2(f):
    """grad2 f = x1 (-f_r/r) + x2 (f_2/r2 + f_r/r)."""
    f2, fr = P.fd2(f), P.fdr(f)
    return P.clean(P.fscale(fm(fr, 0, 0, -1), -1)), P.clean(P.fadd(fm(f2, 0, -1, 0), fm(fr, 0, 0, -1)))


C2M = {(2, -1, -1): Q(-1, 2), (0, 1, -1): Q(1, 2), (0, -1, 1): Q(1, 2)}   # (r2^2 - r1^2 + r^2)/(2 r2 r) = r2^ . grad2 r


def lap2(f):
    """lap2 g = g_22 + 2 g_2/r2 + g_rr + 2 g_r/r + 2 C2M g_2r."""
    f2, fr = P.fd2(f), P.fdr(f)
    out = P.fadd(P.fd2(f2), fm(f2, 0, -1, 0), 2)
    out = P.fadd(out, P.fdr(fr))
    out = P.fadd(out, fm(fr, 0, 0, -1), 2)
    return P.clean(P.fadd(out, P.fmulmono(P.fdr(f2), C2M), 2))


def dot(Va, Vb):
    """(x1 A + x2 B) . (x1 A' + x2 B') as a function."""
    (A, B), (A2, B2) = Va, Vb
    out = fm(fprod(A, A2), 2, 0, 0)
    out = P.fadd(out, P.fmulmono(P.fadd(fprod(A, B2), fprod(B, A2)), P.DOT))
    return P.clean(P.fadd(out, fm(fprod(B, B2), 0, 2, 0)))


def vectors(psi, E, Z, ee=True, breit=True):
    """a, v, w = (H - E) c and R for a psi given as a function (not necessarily antisymmetric)."""
    Eq = Fraction(str(E)) if not isinstance(E, Fraction) else E
    Eq = Q(Eq.numerator, Eq.denominator)
    L1, L2 = P.clean(P.lap1(psi)), lap2(psi)
    g1, g2 = grad1(L1), grad2(L2)
    u = P.clean(fm(P.fd1(psi), -1, 0, 0))
    w_ = P.clean(fm(P.fd2(psi), 0, -1, 0))
    A = P.fscale(P.fadd(g1[0], g2[0]), Q(-1, 2))
    B = P.fscale(P.fadd(g1[1], g2[1]), Q(-1, 2))
    if breit:
        rv = P.fadd(P.fmulmono(u, P.P1), P.fmulmono(w_, P.P2))           # r_vec . v
        A = P.fadd(A, P.fadd(fm(u, 0, 0, -1), fm(rv, 0, 0, -3)), Q(1, 2))
        B = P.fadd(B, P.fadd(fm(w_, 0, 0, -1), fm(rv, 0, 0, -3), -1), Q(1, 2))
    a = (P.clean(A), P.clean(B))
    R = P.fscale(P.fadd(L1, L2), Q(-1, 2))
    R = P.fadd(R, fm(psi, -1, 0, 0), -Z)
    R = P.fadd(R, fm(psi, 0, -1, 0), -Z)
    if ee:
        R = P.fadd(R, fm(psi, 0, 0, -1))
    R = P.clean(P.fadd(R, psi, -Eq))
    Aw = P.fadd(P.fscale(fm(P.fd1(R), -1, 0, 0), -1), fm(psi, -3, 0, 0), Z)
    Bw = P.fadd(P.fscale(fm(P.fd2(R), 0, -1, 0), -1), fm(psi, 0, -3, 0), Z)
    return a, (u, w_), (P.clean(Aw), P.clean(Bw)), R


def swap(f):
    return {(b, a): {(q, p, s): v for (p, q, s), v in m.items()} for (a, b), m in f.items()}


def g_squared(psi):
    """Int g_1(r2)^2 d3r2 with g_1 = -d psi/d r1 at r1 = 0 (p = 0 monomials of psi_1; r = r2 there)."""
    g = {}
    for (fa, fb), m in P.fd1(psi).items():
        for (p, q, s), v in m.items():
            if v != 0 and p == 0:
                g[(q + s, fb)] = g.get((q + s, fb), Q(0)) + v
            elif v != 0 and p < 0:
                raise ValueError("psi_1 singular at r1 = 0")
    tot = 0.0
    for (n1, b1), c1 in g.items():
        for (n2, b2), c2 in g.items():
            nn = n1 + n2 + 2
            tot += float(c1 * c2) * math.factorial(nn) / (float(b1) + float(b2)) ** (nn + 1)
    return 4 * math.pi * tot


# ---------------------------------------------------------------------------------------------------------------------
# numerics: the angular average and the finite part over r1 < r2

def _binom_series_m1(n, t, terms=60):
    """m_s(t) - 1 = (1/n) sum_{j>=1} C(n, 2j+1) t^(2j) (n != 0), or sum_{j>=1} t^(2j)/(2j+1) (n = 0), for small t."""
    out = np.zeros_like(t)
    t2 = t * t
    pw = np.ones_like(t)
    for j in range(1, terms):
        pw = pw * t2
        k = 2 * j + 1
        if n == 0:
            c = 1.0 / k
        else:
            c = 1.0
            for i in range(k):
                c *= (n - i)
            c /= math.factorial(k) * n
            if c == 0.0:
                break
        out = out + c * pw
    return out


def m_s(n, t):
    """<r^s>/r2^s for r1 = t r2 < r2; accurate at small t (expm1 form) and near t = 1 (direct form)."""
    t = np.asarray(t, dtype=float)
    if n == 0:
        return np.arctanh(t) / t
    out = np.empty_like(t)
    lo = t < 0.5
    tl, th = t[lo], t[~lo]
    out[lo] = np.exp(n * np.log1p(-tl)) * np.expm1(2 * n * np.arctanh(tl)) / (2 * tl * n)
    out[~lo] = ((1 + th) ** n - (1 - th) ** n) / (2 * th * n)
    return out


def m_s_minus1(n, t):
    small = t < 0.25
    out = np.empty_like(t)
    out[small] = _binom_series_m1(n, t[small])
    out[~small] = m_s(n, t[~small]) - 1.0
    return out


def _gl(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


def t_nodes(n, depth=10):
    """Nodes on (0, 1), panels graded toward both ends (geometric, ratio 10)."""
    edges = sorted({0.0, 1.0, 0.5} | {10.0 ** -k for k in range(1, depth)} | {1 - 10.0 ** -k for k in range(1, depth)})
    xs, ws = [], []
    for a_, b_ in zip(edges[:-1], edges[1:]):
        x, w = _gl(a_, b_, n)
        xs.append(x)
        ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


def r_nodes(n, depth=8, rmax=80.0):
    edges = [0.0] + [10.0 ** -k for k in range(depth, 0, -1)] + [0.3, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0,
                                                                 48.0, rmax]
    xs, ws = [], []
    for a_, b_ in zip(edges[:-1], edges[1:]):
        x, w = _gl(a_, b_, n)
        xs.append(x)
        ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)


def prepare(S):
    """Group the monomials of S by exponent key and s; float coefficients; separate p = -4, -3."""
    out = []
    for (fa, fb), m in S.items():
        A, B = float(fa), float(fb)
        groups = {}
        for (p, q, s), v in m.items():
            if v == 0:
                continue
            if p < -4:
                raise ValueError(f"monomial r1^{p} with p < -4: the singular structure is not the expected one")
            groups.setdefault(s, []).append((p, q, float(v)))
        out.append((A, B, groups))
    return out


def fp_region(prep, nt=16, nr=16, tdepth=4, rdepth=8):
    """FP Int Int_{r1 < r2} 16 pi^2 r1^2 r2^2 f dr1 dr2 and the integrals of c_2 and c_1 over r2."""
    r2, wr = r_nodes(nr, rdepth)
    t, wt = t_nodes(nt, tdepth)
    T = t[None, :]
    R2 = r2[:, None]
    R1 = R2 * T
    total = np.zeros_like(r2)
    c2 = np.zeros_like(r2)
    c1 = np.zeros_like(r2)
    pref = 16 * math.pi ** 2
    for A, B, groups in prep:
        eB = np.exp(-B * r2)
        x = A * R1
        em1 = np.expm1(-x)
        e_x = np.exp(-x)
        em1x = np.where(x < 0.05, x * x * (0.5 - x / 6 + x * x / 24 - x ** 3 / 120 + x ** 4 / 720 - x ** 5 / 5040), em1 + x)
        for s, mons in groups.items():
            n = s + 2
            ms = m_s(n, T)
            msm1 = m_s_minus1(n, T.ravel()).reshape(T.shape)
            byp = {}
            for p, q, v in mons:                                  # r2-dependent factor of each monomial, summed per p
                byp[p] = byp.get(p, 0.0) + v * r2 ** (q + 2 + s)
            reg = np.zeros_like(R1)
            for p, rq in byp.items():
                rq = rq * eB
                if p == -4:
                    c2 += pref * rq
                    c1 -= pref * A * rq
                    brk = e_x * msm1 + em1x                       # e^-x m - 1 + x
                    total += pref * rq * (np.sum(wt * brk / (R1 * R1), axis=1) * r2)
                elif p == -3:
                    c1 += pref * rq
                    brk = e_x * msm1 + em1                        # e^-x m - 1
                    total += pref * rq * (np.sum(wt * brk / R1, axis=1) * r2)
                else:
                    reg += R1 ** (p + 2) * rq[:, None]
            total += pref * np.sum(wt * reg * ms * e_x, axis=1) * r2
    total += -c2 / r2 + c1 * np.log(r2)
    return float(np.sum(wr * total)), float(np.sum(wr * c2)), float(np.sum(wr * c1))


def fp_integral(S, **kw):
    """FP of the full integral (both regions) of the function S; returns (value, Int c_2, Int c_1)."""
    a1, b1, c1 = fp_region(prepare(S), **kw)
    a2, b2, c2 = fp_region(prepare(swap(S)), **kw)
    return a1 + a2, b1 + b2, c1 + c2, (a1, a2)


# ---------------------------------------------------------------------------------------------------------------------
# the two cases

def d_own_of(psi, E, Z, ee=True, breit=True, verbose=True, **kw):
    t0 = time.time()
    a, (u, w_), w, R = vectors(psi, E, Z, ee=ee, breit=breit)
    S = dot(a, w)
    t1 = time.time()
    norm = fp_integral(P.clean(fprod(psi, psi)), **kw)[0]
    psiR = fp_integral(P.clean(fprod(psi, R)), **kw)[0]
    av = fp_integral(dot(a, (u, w_)), **kw)[0]
    fp, ic2, ic1, halves = fp_integral(S, **kw)
    gg = g_squared(psi) + g_squared(swap(psi))
    C = 2 * math.pi * Z * gg / norm
    D = fp / norm + 2 * GAMMA * C
    out = {"N": norm, "psiR/N": psiR / norm, "A2(psi)": av / norm, "FP/N": fp / norm, "C(psi)": C, "D(psi)": D,
           "c2 check": ic2 / (-4 * math.pi * gg) - 1, "c1 check": ic1 / (4 * math.pi * Z * gg) - 1,
           "halves": halves, "monomials": sum(len(m) for m in S.values()), "build s": t1 - t0, "quad s": time.time() - t1}
    if verbose:
        for k, v in out.items():
            print(f"  {k:10s} {v}")
    return out


def product_case(ls=(1, Fraction(1, 2)), cs=(Fraction(6, 5), Fraction(3, 5)), Z=1, **kw):
    """phi(r1) phi(r2), no electron-electron terms, no Breit part: D must be 2 D(phi) of hyd_own_d.py."""
    import sympy as sp
    import hyd_own_d as H
    psi = {}
    for li, ci in zip(ls, cs):
        for lj, cj in zip(ls, cs):
            key = (Q(ci.numerator, ci.denominator) if isinstance(ci, Fraction) else Q(ci),
                   Q(cj.numerator, cj.denominator) if isinstance(cj, Fraction) else Q(cj))
            val = Q(Fraction(li).numerator, Fraction(li).denominator) * Q(Fraction(lj).numerator, Fraction(lj).denominator)
            psi = P.fadd(psi, {key: {(0, 0, 0): val}})
    t = H.parts([sp.Rational(Fraction(x).numerator, Fraction(x).denominator) for x in ls],
                [sp.Rational(Fraction(x).numerator, Fraction(x).denominator) for x in cs], Z)
    E1 = sp.nsimplify(t["E"])
    E = Fraction(str(sp.Rational(E1))) if E1.is_Rational else None
    if E is None:
        raise ValueError("E not rational")
    d1 = float(H.d_own(ls, cs, Z))
    print(f"product state, Z = {Z}, ls = {ls}, cs = {cs}: one-electron D(phi) = {d1:.12f}, E(phi) = {float(E):.12f}")
    out = d_own_of(P.clean(psi), 2 * E, Z, ee=False, breit=False, **kw)
    print(f"  D(product)/2 - D(phi) = {out['D(psi)'] / 2 - d1:.3e}")
    return out, d1


def helium_case(om, **kw):
    import mpmath as mp
    mp.mp.dps = P.DPS
    basis, xs, E = P.solve_psi(om)
    psi, L1, u, w = P.psi_functions(basis, xs)
    Ef = Fraction(mp.nstr(E, 60))
    print(f"helium 2³S, psi omega {om} (N_psi {len(basis)}), E = {mp.nstr(E, 16)}")
    out = d_own_of(psi, Ef, 2, **kw)
    return out


def d2_formula(path=os.path.join(HERE, "he_d2_output.txt")):
    """Appendix B's D2 on psi (run 6), by omega_psi."""
    out, om = {}, None
    for line in open(path):
        parts = line.split()
        if line.startswith("omega_psi") and len(parts) > 3 and parts[2] == "N_psi":
            om = int(parts[1])
        elif om is not None and parts[:1] == ["D2"]:
            out[om] = float(parts[1])
    return out


def half_rows(path=os.path.join(HERE, "he_pl2_ladder_output.txt"), ladder="half"):
    """The rows k P_N(k) of one ladder of he_pl2_ladder_output.txt by omega_psi (run 7's half ladder by default; run 9's
    steeper 'halfx' at omega_psi 5), with the D windows fitted there."""
    out, om = {}, None
    for line in open(path):
        parts = line.split()
        if line.startswith("basis") and f"ladder {ladder} steep" in line:
            om = int(parts[parts.index("psi") + 2])
            out[om] = {"rows": [], "fits": []}
        elif line.startswith("basis"):
            om = None
        elif om is not None and parts[:1] == ["k"] and "kP" in parts:
            out[om]["rows"].append((float(parts[1]), float(parts[3])))
        elif om is not None and line.startswith("D fit"):
            out[om]["fits"].append(float(parts[parts.index("D2") + 1]))
    return out


def table(oms=(3, 4, 5, 6, 7, 8)):
    import mpmath as mp
    d2f, rows = d2_formula(), half_rows()
    res = {}
    for om in oms:
        o = helium_case(om)
        res[om] = o
        if om in d2f:
            line = f"  D(psi) - D2 (appendix B on psi, run 6) = {o['D(psi)'] - d2f[om]:.6f}"
            if om in rows:
                fits = rows[om]["fits"]
                line += f";  run 7's half-ladder fits: {', '.join(f'{x:.3f}' for x in fits)} (mean {sum(fits) / 3:.3f})"
            print(line)
    print()
    print("the half-ladder rows of run 7 against psi's own constants (A2(psi), B(psi) = B2 (1 + rho), C(psi), D(psi)):")
    print("delta = k P_N - [A2(psi) + B(psi)/sqrt(k) + (C(psi) ln k + D(psi))/k];  k^1.5 delta is the next terms, E + F ln k,")
    print("while the basis follows P_L2, and turns down where the basis's own limit A2N < A2(psi) comes in.")
    for om in sorted(rows):
        if om not in res:
            continue
        o = res[om]
        B = -2 * math.sqrt(2) * o["C(psi)"] / 2          # B(psi) = -sqrt2 Z^2 4pi<d>(1 + rho) = -2 sqrt2 C(psi)/Z, Z = 2
        print(f"omega_psi {om}: A2(psi) {o['A2(psi)']:.10f}  B(psi) {B:.7f}  C(psi) {o['C(psi)']:.7f}  D(psi) {o['D(psi)']:.6f}")
        for k, kp in rows[om]["rows"]:
            d = kp - (o["A2(psi)"] + B / math.sqrt(k) + (o["C(psi)"] * math.log(k) + o["D(psi)"]) / k)
            print(f"  k {k:9.0f}  delta {d: .4e}  k^1.5 delta {d * k ** 1.5: .3f}")
    tail_fits(res, rows)
    for ladder, text in (("halfx", "half plus kappa = 7240 to 20480, N 848"),
                         ("halfx2", "halfx plus kappa = 28960 to 81920, N 976")):
        rows_x = half_rows(ladder=ladder)
        if not rows_x or 5 not in res:
            continue
        o = res[5]
        B = -2 * math.sqrt(2) * o["C(psi)"] / 2
        print()
        print(f"run 9's steeper half ladder ({ladder}: {text}), psi at omega 5, same delta:")
        for (k, kp), (k0, kp0) in zip(rows_x[5]["rows"], rows[5]["rows"]):
            d = kp - (o["A2(psi)"] + B / math.sqrt(k) + (o["C(psi)"] * math.log(k) + o["D(psi)"]) / k)
            print(f"  k {k:9.0f}  delta {d: .4e}  k^1.5 delta {d * k ** 1.5: 10.3f}   {ladder} - half rows {kp - kp0: .3e}")
        tail_fits({5: o}, rows_x, windows=((100, 1000), (300, 3000), (1000, 10000), (2000, 30000), (1000, 30000),
                                           (3000, 100000), (10000, 300000)))
    return res


def tail_fits(res, rows, windows=((100, 1000), (200, 2000), (300, 3000), (1000, 10000), (2000, 30000))):
    """With A2(psi), B(psi), C(psi), D(psi) fixed: least-squares fits of k^1.5 delta = E + F ln k (+ G/sqrt k) on run 7's
    half-ladder rows, and the tail Int_K^inf (E + F ln k) k^-1.5 dk = 2 (E + F (ln K + 2))/sqrt K (+ G (ln K + 1)/K) that
    a rule would add beyond K. Pointwise rows only; no integral of the rows over k."""
    print()
    print("fits of the next terms with psi's own A2, B, C, D fixed (k^1.5 delta = E + F ln k [+ G/sqrt k]), rms of the fit,")
    print("and the tail beyond K = 1e3, 1e4, 3e4 that each fit implies:")
    for om in sorted(rows):
        if om not in res:
            continue
        o = res[om]
        A, C, D = o["A2(psi)"], o["C(psi)"], o["D(psi)"]
        B = -2 * math.sqrt(2) * C / 2
        ks = np.array([k for k, _ in rows[om]["rows"]])
        kp = np.array([x for _, x in rows[om]["rows"]])
        dl = (kp - (A + B / np.sqrt(ks) + (C * np.log(ks) + D) / ks)) * ks ** 1.5
        print(f"omega_psi {om}")
        for lo, hi in windows:
            m = (ks >= lo) & (ks <= hi)
            X = np.vstack([np.ones(m.sum()), np.log(ks[m])]).T
            for label, cols in (("E + F ln k", X), ("E + F ln k + G/sqrt k", np.hstack([X, (1 / np.sqrt(ks[m]))[:, None]]))):
                if cols.shape[1] >= m.sum():
                    continue
                coef = np.linalg.lstsq(cols, dl[m], rcond=None)[0]
                E, F = coef[0], coef[1]
                G = coef[2] if len(coef) > 2 else 0.0
                tails = [2 * (E + F * (math.log(K) + 2)) / math.sqrt(K) + G * (math.log(K) + 1) / K for K in (1e3, 1e4, 3e4)]
                rms = float(np.sqrt(np.mean((cols @ coef - dl[m]) ** 2)))
                print(f"  k {lo:5d}-{hi:5d} {label:22s} E {E:8.2f} F {F:7.2f} G {G:8.1f}  rms {rms:5.2f}  tails "
                      + " ".join(f"{t:8.4f}" for t in tails))


HEADER = """W3c run 9: psi's own large-k constant D of P_L2 for helium 2³S (he_own_d.py, NOTES.md section 17). Blind to the lead.
D(psi) = FP <a|(H - E)|c>/N + 2 gamma C(psi), gamma = gamma_E - (3/2) ln 2 (run 8's one-electron constant); the integral
by the closed angular average and Gauss-Legendre in (r1, r2), the nuclear 1/r1^2 and 1/r1 parts subtracted exactly.
psi on R3c's single pair (5/2, 4/5), shared solver. Estimates (double-precision quadrature); no integral over k, no value
of E_L2. Checks per row: <psi|R>/N = 0; A2(psi) = <a|v>/N against run 6; the integrals of the two singular coefficients
against -4 pi sum Int g^2 and 4 pi Z sum Int g^2 (relative deviation printed); the two halves r1 < r2 and r2 < r1.
Grid: 16 nodes per panel, t panels graded to 1e-3 at both ends, r2 panels from 1e-8 to 80 (the defaults of fp_region;
deeper grading toward r1 = r2 only adds round-off there, NOTES.md section 17).
Made by  python helium/checks/w3c/he_own_d.py
"""


def main(argv):
    if not argv:
        print(HEADER)
        product_case()
        product_case(ls=(1,), cs=(Fraction(11, 10),), Z=1)
        product_case(ls=(1, Fraction(1, 2)), cs=(Fraction(5, 2), Fraction(3, 2)), Z=2)
        print()
        table()
        return
    for arg in argv:
        if arg == "product":
            product_case()
            product_case(ls=(1,), cs=(Fraction(11, 10),), Z=1)
            product_case(ls=(1, Fraction(1, 2)), cs=(Fraction(5, 2), Fraction(3, 2)), Z=2)
        else:
            helium_case(int(arg))


if __name__ == "__main__":
    main(sys.argv[1:])
