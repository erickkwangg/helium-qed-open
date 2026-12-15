#!/usr/bin/env python3
"""Task N6c, step 3: the two-electron low-excitation correction D3 for 2^3S and 2^3P (checker's own code).

Run 3 of N6c (GitHub Actions, claude-opus-5-5). Independent code, NOT blind: before this script existed the run had
read N6's journal entries (NOTES.md section 10a), which quote N6's leading-order values. Commit before comparing.

What D3 is. Per core excitation (energy w, strength f) the remainder beyond alpha^7 starts with the R-independent
constant -(2/3) f w^3 alpha^6 hartree = -(2/3) alpha f w^3 alpha^7 m (n6c_kernel.py: J_rem -> -2 pi/3). So at leading
order in w r / c the model error is set by sum f w^3. N1's model uses the He+ 1s spectrum weighted by the contact
density: sum_model = [sum_a <4 pi delta^3(r_a)> / (4 Z^3)] * sum_1s f w^3 (the weight of n6c_fold.py, summed over the
electron a at the nucleus). The true atom: the photon couples to the dipole r_a of the electron in the core, and
the intermediate states are the atom's own, so the strengths are f_n^(a) = (2/3) w_n |<n| r_a |0>|^2.
Sum rule (part A): [H, [H, r_a]] = grad_a V for the two-electron H (SymPy, A1); closure then gives
    sum_n f_n^(a) w_n^3 = (2/3) <|grad_a V|^2> - (2/3)|<grad_a V>|^2,  <grad_a V> = <[H,[H,r_a]]> = 0 (eigenstate).
So the true-atom sum is (2/3) sum_a <|grad_a V|^2>, with V = -Z/r1 - Z/r2 + 1/r12 (variant A). It contains the e-e force
terms 2 <r12^-4> - 4Z <r^1.r^12 / (r1^2 r12^2)> (A3), finite for triplets (|Psi|^2 ~ r12^2). The total dipole r1 + r2
(variant B) would cancel the e-e force (A2) and is reported for comparison only: the photon exchanged with the
outer electron does not couple to the outer electron's dipole at the core's end.
Regularization (A4): both sums diverge like Z^2 <r^-4> near the nucleus, with the same coefficient (the contact
density); the difference
    D3 = (4/3) Z^2 * 4 pi int_0^inf [n(r) - n(0) e^(-2 Z r)] r^-2 dr  +  (2/3) <e-e terms>,
n the spherically averaged one-electron density (per electron, normalized to 1). A4 checks in SymPy that the same
r-space subtraction gives the hydrogenic test (1/3)(5/4 - 2 ln 2), which run 2 got from the two exact spectra
summed per unit w (n6c_lowenergy_test.py): so subtracting in r and subtracting in w agree.
Energy: delta E = -(2/3) alpha D3 in alpha^7 m (leading order in w r / c only).
Cusp: the variational density has n'(0) = -2 Z' n(0) with Z' close to Z but not equal; the integrand then has a
kappa / r term, kappa = 4 pi (n'(0) + 2 Z n(0)), i.e. a log divergence that the exact state does not have. I remove
it (subtract kappa r e^(-2 Z r) / r^2, which is what an exact cusp gives) and report kappa and the Omega dependence.
Not included: the 2^3P -> 2^3S (downward) term of the sum (w = 0.042, f w^3 ~ 1e-5; its retardation function is the
resonant one); orders beyond the leading one in w r / c.
Usage: python3 helium/derivation/n6c/n6c_lowenergy_D3.py [/tmp/n6c_cache]
Outputs: n6c_lowenergy_D3_output.txt, n6c_lowenergy_D3.json. Exploratory (D-010); numbers are estimates.
"""

import json
import math
import pathlib
import sys
import time

import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
from quadrature import Evaluator  # noqa: E402
from states import load_cached_state  # noqa: E402

OUT = []
RES = {}


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


Z = 2
ALPHA = 1 / 137.035999084
CACHE = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("/tmp/n6c_cache")

# ---------------------------------------------------------------------------------------------- part A (SymPy)
say("Part A (exact, SymPy)")
x1, y1, z1, x2, y2, z2 = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
Zs = sp.Symbol("Z", positive=True)
X = (x1, y1, z1, x2, y2, z2)
r1s = sp.sqrt(x1**2 + y1**2 + z1**2)
r2s = sp.sqrt(x2**2 + y2**2 + z2**2)
r12s = sp.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
V = -Zs / r1s - Zs / r2s + 1 / r12s
psi = sp.Function("psi")(*X)


def H(f):
    return -sp.Rational(1, 2) * sum(sp.diff(f, v, 2) for v in X) + V * f


def comm_H(op, f):   # [H, op] f for a multiplicative or callable op
    return H(op(f)) - op(H(f))


xa = lambda f: x1 * f  # noqa: E731
double = comm_H(lambda f: comm_H(xa, f), psi)
a1_ok = sp.simplify(sp.expand(double - sp.diff(V, x1) * psi)) == 0
say(f"  A1: [H,[H,x1]] psi - (dV/dx1) psi = 0 for a generic psi(r1, r2): {a1_ok}")
ee = 1 / r12s
a2_ok = sp.simplify(sp.diff(ee, x1) + sp.diff(ee, x2)) == 0
say(f"  A2: d(1/r12)/dx1 + d(1/r12)/dx2 = 0, so the total dipole's double commutator has no e-e force: {a2_ok}")
# A3: sum_a |grad_a V|^2 in the lengths r1, r2, r12 (check at random points)
g1 = [sp.diff(V, v) for v in (x1, y1, z1)]
g2 = [sp.diff(V, v) for v in (x2, y2, z2)]
lhs = sum(g**2 for g in g1) + sum(g**2 for g in g2)
R1, R2, R12 = sp.symbols("R1 R2 R12", positive=True)
c1 = (R1**2 + R12**2 - R2**2) / (2 * R1 * R12)      # cos(r1, r12), r12 = r1 - r2
c2 = (R2**2 + R12**2 - R1**2) / (2 * R2 * R12)      # cos(r2, r21)
c12 = (R1**2 + R2**2 - R12**2) / (2 * R1 * R2)      # cos(r1, r2)
rhsA = Zs**2 / R1**4 + Zs**2 / R2**4 + 2 / R12**4 - 2 * Zs * (c1 / (R1**2 * R12**2) + c2 / (R2**2 * R12**2))
totB = sum((ga + gb) ** 2 for ga, gb in zip(g1, g2))
rhsB = Zs**2 / R1**4 + Zs**2 / R2**4 + 2 * Zs**2 * c12 / (R1**2 * R2**2)
rng = np.random.default_rng(3)
a3_err = 0.0
for _ in range(5):
    pt = {v: sp.Rational(int(rng.integers(-9, 10)), int(rng.integers(1, 5))) for v in X}
    sub = {R1: r1s.subs(pt), R2: r2s.subs(pt), R12: r12s.subs(pt), Zs: 2}
    a3_err = max(a3_err, abs(float((lhs.subs(pt).subs(Zs, 2) - rhsA.subs(sub)).evalf(30))),
                 abs(float((totB.subs(pt).subs(Zs, 2) - rhsB.subs(sub)).evalf(30))))
say(f"  A3: sum_a |grad_a V|^2 = Z^2 (r1^-4 + r2^-4) + 2 r12^-4 - 2Z [c1/(r1^2 r12^2) + c2/(r2^2 r12^2)];"
    f" |grad_1 V + grad_2 V|^2 = Z^2 (r1^-4 + r2^-4) + 2 Z^2 c12/(r1^2 r2^2): max error at 5 random points {a3_err:.1e}")
# A4: hydrogenic test in r space (Z = 1): (2/3) 4 pi int [n_2s - n_2s(0) e^(-2r)] r^-2 dr
r = sp.Symbol("r", positive=True)
# g(r) = r^2 x 4 pi [n_2s(r) - n_2s(0) e^(-2r)] = sum_k P_k(r) e^(-a_k r), with 4 pi n_2s = (1/2)(1 - r/2)^2 e^(-r)
parts = [(sp.Rational(1, 2) * (1 - r / 2) ** 2, 1), (-sp.Rational(1, 2), 2)]
g = sum(P * sp.exp(-a * r) for P, a in parts)
a4_series = sp.series(g, r, 0, 3).removeO()
# int_0^inf g/r^2 dr = int_0^inf g'/r dr (g = O(r^2) at 0); g' = sum_k c_k e^(-a_k r), c_k = P_k' - a_k P_k.
# Frullani: with sum_k c_k(0) = 0, int sum_k c_k(0) e^(-a_k r)/r dr = -sum_k c_k(0) ln a_k; the rest is polynomial.
cks = [(sp.expand(sp.diff(P, r) - a * P), a) for P, a in parts]
assert sp.simplify(sum(c.subs(r, 0) for c, _ in cks)) == 0
I4 = 0
for c, a in cks:
    poly = sp.Poly(sp.expand((c - c.subs(r, 0)) / r), r)
    I4 += sum(coef * sp.factorial(m) / sp.Integer(a) ** (m + 1) for (m,), coef in poly.terms())
    I4 += -c.subs(r, 0) * sp.log(a)
D3_test = sp.simplify(sp.Rational(2, 3) * I4)
# independent numerical check of the same integral (mpmath, direct, series near 0)
import mpmath as mp  # noqa: E402
mp.mp.dps = 30
gf = sp.lambdify(r, g / r**2, "mpmath")
num4 = mp.quad(lambda t: gf(t) if t > mp.mpf("1e-6") else -mp.mpf(1) / 8 + 0 * t, [0, 1e-6, 0.5, 2, 10, mp.inf])
say(f"      direct numerical integral (2/3) x {mp.nstr(num4, 15)} = {mp.nstr(2 * num4 / 3, 15)}")
target = sp.Rational(1, 3) * (sp.Rational(5, 4) - 2 * sp.log(2))
a4_ok = sp.simplify(D3_test - target) == 0
say(f"  A4: g(r) = r^2 x integrand near 0: {sp.simplify(a4_series)} (no r^0, r^1 terms: the cusps match)")
say(f"      (2/3) 4 pi int [n_2s - n_2s(0) e^(-2r)]/r^2 dr = {sp.simplify(D3_test)}; equals (1/3)(5/4 - 2 ln 2): {a4_ok}"
    f" ({float(target):.15f}; run 2's sum over the two spectra: -0.045431453706630")
RES["A"] = {"A1": bool(a1_ok), "A2": bool(a2_ok), "A3_max_err": a3_err, "A4": bool(a4_ok),
            "D3_test_exact": str(target), "D3_test": float(target)}


# ---------------------------------------------------------------------------------------------- part B (numerics)
def gl_composite(lo, hi, breaks, n):
    xs, ws = np.polynomial.legendre.leggauss(n)
    pts = [lo] + sorted(b for b in set(breaks) if lo < b < hi) + [hi]
    Xs, Ws = [], []
    for a, b in zip(pts[:-1], pts[1:]):
        Xs.append(0.5 * (a + b) + 0.5 * (b - a) * xs)
        Ws.append(0.5 * (b - a) * ws)
    return np.concatenate(Xs), np.concatenate(Ws)


def density2(ev, sym, r1, r2, r12):
    """m-averaged |Psi|^2 (Psi = F(r1,r2,r12) - F(r2,r1,r12) for S; Psi_m = r1_m F - r2_m F_swapped for P)."""
    F = ev(r1, r2, r12)[:, 0]
    G = ev(r2, r1, r12)[:, 0]
    if sym == "S":
        return (F - G) ** 2
    # m-average in scalar form, (1/3)[r1^2 F^2 - 2 (r1.r2) F G + r2^2 G^2], 2 r1.r2 = r1^2 + (r2 - r12)(r2 + r12).
    # (The first version summed the components of quadrature.frame, whose z part carries a relative error
    # 1e-16 r2/r1; the r^-2 weight of the nuclear part made that an NQ-dependent 3e-4 in I_nuc for 2^3P.)
    two_dot = r1**2 + (r2 - r12) * (r2 + r12)
    return (r1**2 * F**2 - two_dot * F * G + r2**2 * G**2) / 3


BR = [0.05, 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 4, 6, 8, 11, 15, 20, 28, 38, 50]


def nbar(ev, sym, r, norm, NQ):
    """Spherically averaged one-electron density n(r) = (2 pi / (r norm)) int dr2 r2 int dr12 r12 |Psi|^2."""
    # geometric breaks around r (first version had one panel from 2r to ~0.01: n(r) at r ~ 1e-4 was off at the 1e-9
    # level, enough to spoil n'(0) and the small-r integrand; NQ 12 -> 16 then moved D3 by 2e-3 relative)
    r2n, w2n = gl_composite(0.0, 70.0, BR + [r] + [r * f for f in (0.125, 0.25, 0.5, 0.75, 1.5, 2.0, 4.0, 8.0, 16.0,
                                                                   32.0, 64.0, 128.0, 256.0, 512.0) if r * f < 0.05]
                            + [r + d for d in (0.01, 0.05, 0.2)] + [r - d for d in (0.01, 0.05, 0.2) if r - d > 0], NQ)
    xs, ws = np.polynomial.legendre.leggauss(NQ)
    # r12 runs over (|r - r2|, r + r2): midpoint max(r, r2), half-width min(r, r2), both exact. (The first version
    # formed the width as a difference, which loses 1e-16 r2/r relative: 1e-10 at r = 1e-6, and the r^-2 weight of
    # the nuclear part turned that into an NQ-dependent error of 2e-4 in I_nuc.)
    mid = np.maximum(r, r2n)
    half = np.minimum(r, r2n)
    r12 = mid[:, None] + half[:, None] * xs[None, :]
    w12 = half[:, None] * ws[None, :]
    R2 = np.repeat(r2n[:, None], NQ, axis=1)
    rho = density2(ev, sym, np.full(r12.size, r), R2.ravel(), r12.ravel()).reshape(r12.shape)
    inner = (rho * r12 * w12).sum(axis=1)
    return 2 * math.pi / (r * norm) * float(np.dot(w2n, r2n * inner))


def ee_terms(ev, sym, NQ):
    """Half-space (r1 < r2 = R) quadrature of multiplicative symmetric operators, doubled; normalized by the norm."""
    R_out, wR_out = gl_composite(0.0, 70.0, BR, NQ)
    tot = np.zeros(6)
    for Rv, wRv in zip(R_out, wR_out):
        r1n, w1n = gl_composite(0.0, Rv, [Rv * f for f in (1e-3, 0.01, 0.05, 0.2, 0.5, 0.8)]
                                + [b for b in (0.05, 0.2, 0.5, 1.0, 2.0) if b < Rv]
                                + [Rv - dd for dd in (1e-6, 1e-5, 1e-4, 1e-3, 0.003, 0.01, 0.03, 0.1, 0.3)
                                   if dd < 0.5 * Rv], NQ)
        P1, P12, W = [], [], []
        for r1v, w1v in zip(r1n, w1n):
            lo, hi = Rv - r1v, Rv + r1v
            brk = [lo + b for b in (0.01, 0.05, 0.2, 0.5, 1.0, 2.0)]
            if lo < 0.05:
                brk += [lo * f for f in (2.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0) if lo * f < 0.1]
                brk += [b for b in (1e-5, 1e-4, 1e-3, 0.003) if lo < b]
            nodes, wi = gl_composite(lo, hi, brk, NQ)
            P1.append(np.full(nodes.shape, r1v))
            P12.append(nodes)
            W.append(w1v * wi * 8 * math.pi**2 * r1v * Rv * nodes)
        a1 = np.concatenate(P1)
        a12 = np.concatenate(P12)
        w = np.concatenate(W) * wRv
        a2 = np.full(a1.shape, Rv)
        rho = density2(ev, sym, a1, a2, a12)
        cc1 = (a1**2 + (a12 - a2) * (a12 + a2)) / (2 * a1 * a12)
        cc2 = (a2**2 + (a12 - a1) * (a12 + a1)) / (2 * a2 * a12)
        cc12 = (a1**2 + (a2 - a12) * (a2 + a12)) / (2 * a1 * a2)
        ops = np.stack([np.ones_like(a1),                                  # norm (half)
                        1 / a12**4,                                         # r12^-4
                        cc1 / (a1**2 * a12**2) + cc2 / (a2**2 * a12**2),     # force cross term, both electrons
                        cc12 / (a1**2 * a2**2),                              # nuclear x nuclear cross (total dipole)
                        -Z / a1 - Z / a2 + 1 / a12,                          # V (virial check)
                        1 / a12**2])                                         # r12^-2 (cross-check)
        tot += ops @ (w * rho)
    half_norm = tot[0]
    return {"norm": 2 * half_norm, "r12m4": tot[1] / half_norm, "force_cross_sum": tot[2] / half_norm,
            "nucnuc_cross": tot[3] / half_norm, "V": tot[4] / half_norm, "r12m2": tot[5] / half_norm}


def nuclear_part(ev, sym, norm, n0, NQ):
    """I = 4 pi int [n(r) - n(0) e^(-2 Z r) - (n'(0) + 2 Z n(0)) r e^(-2 Z r)] r^-2 dr, with kappa and n'(0)."""
    # n'(0) by the one-sided third-order difference (error ~ n''''(0) h^3 / 4 ~ 1e-9 at h = 2e-4); a second-order
    # difference at h = 1e-3 (first version) was off by ~3e-5, as large as the cusp error, and left a stray 1/r term
    h = 2e-4
    n1, n2, n3 = (nbar(ev, sym, k * h, norm, NQ) for k in (1, 2, 3))
    dn0 = (-11 * n0 + 18 * n1 - 9 * n2 + 2 * n3) / (6 * h)
    kap = dn0 + 2 * Z * n0
    rs, ws = gl_composite(0.0, 45.0, [1e-3, 0.01, 0.03, 0.06, 0.1, 0.2, 0.35, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 11,
                                      15, 20, 28, 36], NQ)
    nb = np.array([nbar(ev, sym, rv, norm, NQ) for rv in rs])
    f = 4 * math.pi * (nb - n0 * np.exp(-2 * Z * rs) - kap * rs * np.exp(-2 * Z * rs)) / rs**2
    # beyond r = 45 both n(r) (below 1e-20) and the subtraction (e^-180) are negligible
    q11 = 4 * math.pi * float(np.dot(ws, nb))           # <r1^-2> = 4 pi int n(r) dr: checks n(r), PYP21's Q11
    return float(np.dot(ws, f)), dn0, 4 * math.pi * kap, q11


t0 = time.time()
say("")
say("Part B (numerics; H3's states, my own quadrature)")
for state in ("2^3S", "2^3P"):
    for om in (8, 10):
        path = CACHE / f"{state.replace('^', '')}_{om}.json"
        st = load_cached_state(str(path))
        ev = Evaluator(st.float_coefficients())
        norm = 2 * math.pi**2 * float(st.s.mid())
        Q1 = float(st.Q1().mid())                  # <4 pi delta^3(r1)>
        n0 = Q1 / (4 * math.pi)
        out = {"Q1": Q1}
        for NQ in ((12, 16) if om == 8 else (12,)):
            ee = ee_terms(ev, st.sym, NQ)
            I_nuc, dn0, kappa, q11 = nuclear_part(ev, st.sym, norm, n0, NQ)
            D3_nuc = (4.0 / 3.0) * Z**2 * I_nuc
            D3_eeA = (2.0 / 3.0) * (2 * ee["r12m4"] - 2 * Z * ee["force_cross_sum"])
            D3_eeB = (2.0 / 3.0) * (2 * Z**2 * ee["nucnuc_cross"])
            D3A = D3_nuc + D3_eeA
            D3B = D3_nuc + D3_eeB
            weight = 2 * Q1 / (4 * Z**3)            # sum_a <4 pi delta(r_a)> / (4 Z^3)
            out[f"NQ{NQ}"] = {"norm_rel": ee["norm"] / norm - 1, "n0": n0, "dn0": dn0, "cusp_Zprime": -dn0 / (2 * n0),
                              "kappa": kappa, "I_nuc": I_nuc, "Q11": q11, "r12m4": ee["r12m4"],
                              "force_cross_sum": ee["force_cross_sum"], "nucnuc_cross": ee["nucnuc_cross"],
                              "r12m2": ee["r12m2"], "V": ee["V"], "E": float(st.energy.mid()) if st.energy is not None
                              else None, "D3_nuc": D3_nuc, "D3_eeA": D3_eeA, "D3_eeB": D3_eeB, "D3_A": D3A,
                              "D3_B": D3B, "weight": weight, "D3_A_per_weight": D3A / weight,
                              "dE_A": -(2 / 3) * ALPHA * D3A, "dE_B": -(2 / 3) * ALPHA * D3B,
                              "dE_nuc": -(2 / 3) * ALPHA * D3_nuc}
            o = out[f"NQ{NQ}"]
            say(f"{state} Omega = {om}, {NQ} nodes per piece ({time.time() - t0:.0f} s):")
            say(f"  norm (quadrature) / exact - 1 = {o['norm_rel']:.1e}; <V> = {o['V']:.10f}"
                + (f" (2E = {2 * o['E']:.10f})" if o["E"] is not None else ""))
            say(f"  n(0) = Q1/(4 pi) = {n0:.10f}; n'(0) = {dn0:.8f}; cusp Z' = -n'(0)/(2 n(0)) = {o['cusp_Zprime']:.8f}"
                f" (exact: {Z}); kappa = 4 pi (n'(0) + 2 Z n(0)) = {kappa:.2e}; <r1^-2> = 4 pi int n dr = {q11:.8f}")
            say(f"  I_nuc = 4 pi int [n - n(0) e^(-2Zr) (- kappa term)] r^-2 dr = {I_nuc:.8f};"
                f" D3 nuclear part (4/3) Z^2 I = {D3_nuc:.8f}")
            say(f"  <r12^-4> = {ee['r12m4']:.8f}; <c1/(r1^2 r12^2) + c2/(r2^2 r12^2)> = {ee['force_cross_sum']:.8f};"
                f" <r12^-2> = {ee['r12m2']:.8f}; <c12/(r1^2 r2^2)> = {ee['nucnuc_cross']:.8f}")
            say(f"  e-e part (own dipoles, variant A) (2/3)[2 <r12^-4> - 2Z <...>] = {D3_eeA:.8f};"
                f" total-dipole part (variant B) = {D3_eeB:.8f}")
            say(f"  D3 (variant A) = {D3A:.8f}; per unit model weight {weight:.6f}: {D3A / weight:.8f};"
                f" D3 (variant B) = {D3B:.8f}")
            say(f"  delta E = -(2/3) alpha D3: variant A {o['dE_A']:+.7f}, nuclear part alone {o['dE_nuc']:+.7f},"
                f" variant B {o['dE_B']:+.7f} alpha^7 m")
        RES[f"{state}_Omega{om}"] = out
(HERE / "n6c_lowenergy_D3.json").write_text(json.dumps(RES, indent=1))
(HERE / "n6c_lowenergy_D3_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_lowenergy_D3.json and n6c_lowenergy_D3_output.txt")
