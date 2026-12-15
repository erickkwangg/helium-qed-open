#!/usr/bin/env python3
"""N6, step 2, key check at alpha^6 for class T: the two-electron operator against N1's potential, by distance.

Exploratory (DEVIATIONS.md D-010).  Numbers are estimates (double-precision quadrature).

Class T (one electron's current twice, the other's seagull) with full couplings gives, at order alpha^6, the
energy of the second electron in the instantaneous transverse field of the first one's current,
    A^j = (1/(2 r)) (delta^ij + r^i r^j) p^i   (r = r12, unit vector r^),      (1/2) A^2  =>
    H_T6 = (alpha^4/8) Sum_{a != b} p_a^i [(delta^ij + 3 r^i r^j)/r^2] p_a^j  hartree
(the kernel algebra (delta + r^r^)^2 = delta + 3 r^r^ is checked below).  Source: K. Pachucki, Phys. Rev. A 71,
012503 (2005), arXiv:physics/0411168v1 (LaTeX): the equation labelled 52 defines the static field,
e A_a^i = Sum_{b != a} (alpha/(2 r_ab)) (delta^ij + r_ab^i r_ab^j/r_ab^2) p_b^j/m + (a spin term), and the one
labelled 57 gives delta H_6 = Sum_a (e^2/(2 m^2)) A_a^2 [printed so; the coupling of label 56 is (e^2/(2m)) A^2].
The operator here is its orbital, spin-independent part.  (Transcribed by the lead of this task; no blind check.)
Its first part is the tabulated operator Q23 = p_1 r^-2 p_1 (PYP21 Table 4, P06 Table 1), which this script
reproduces as a check of the quadrature.

N1's model gives for the same class Z^2 alpha^4/(4 R^2) per unit outer density (3/4 of the alpha^6 term, P-054(c)),
which in N1's contact-weight form is (alpha^4/(8Z)) <4 pi delta^3(r1)/r2^2>.

Class CT at alpha^6 is treated the same way (added late in run 2): the piece of the retardation correction to
one-photon exchange (delta H_A of the same paper, label 69) with the nuclear force on one electron and the Coulomb
force of the pair on the other is (Z/4)(r1/r1^3 - r2/r2^3).r/r^2, a term of the published formula
(arXiv:physics/0610122v3, label 08) whose expectation value is (Z/2) Q19.  Its frozen-core limit is N1's class-CT
share Z^2 alpha^4/(12 R^2).  The other pieces of delta H_A are not analysed here.

This script compares the two as functions of the distance of the farther electron from the nucleus (the model's
r2), with the project's wave functions; the operator keeps its full kernel in r12.  The true operator is split by which electron carries the current: the one nearer the nucleus
("core current", the class N1 computed) or the farther one ("outer current", the mirrored class that N1 sized).
The task's key check asks that the large-distance part match N1's potential; this is that check at alpha^6.

Run:  python3 helium/derivation/n6/n6_alpha6.py        (about 2 minutes)
"""
import json
import math
import os
import sys
import time

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

ZC = 2
OUT = []
PYP19 = {"2^3S": "0.054635", "2^3P": "0.075373"}   # helium/targets/reference_values.yaml, PYP21 Table 4, Q19


def say(*a):
    line = " ".join(str(x) for x in a)
    OUT.append(line)
    print(line, flush=True)


def kernel_check():
    n = sp.Matrix(sp.symbols("n1 n2 n3", real=True))
    P = sp.eye(3) + n * n.T
    sq = (P * P).applyfunc(sp.expand)
    target = sp.eye(3) + 3 * n * n.T
    diff = (sq - target).applyfunc(lambda e: sp.simplify(e.subs(n[2]**2, 1 - n[0]**2 - n[1]**2)))
    # (delta + n n)^2 = delta + (2 + n.n) n n, which is delta + 3 n n for a unit vector
    gen = (sq - sp.eye(3) - (2 + (n.T * n)[0]) * n * n.T).applyfunc(sp.expand)
    assert gen == sp.zeros(3, 3)
    # frozen-core limit: isotropic core momentum, <p^i p^j> = delta^ij Z^2/3
    Zs = sp.symbols("Z", positive=True)
    lim = sp.Rational(1, 8) * (Zs**2 / 3) * (3 + 3)
    assert sp.simplify(lim - Zs**2 / 4) == 0
    # operator ordering: the field kernel X^ij = (delta^ij + r^i r^j/r^2)/r is divergence-free, so
    # A^i = X^ij p^j = p^j X^ji and A.A = p^j (X X)^jk p^k, the Hermitian form evaluated below as grad Psi . K . grad Psi
    xs = sp.symbols("x y z", real=True)
    rr = sp.sqrt(sum(c**2 for c in xs))
    X = sp.Matrix(3, 3, lambda i, j: (sp.KroneckerDelta(i, j) + xs[i] * xs[j] / rr**2) / rr)
    div = [sp.simplify(sum(sp.diff(X[i, j], xs[j]) for j in range(3))) for i in range(3)]
    assert div == [0, 0, 0]
    say("   ordering: d_j [(delta^ij + r^i r^j/r^2)/r] = 0 (SymPy), so A.A = p^j (X X)^jk p^k with X the field kernel;")
    # class CT: the retardation kernel K^ij = (r^i r^j - 3 delta^ij r^2)/r of the one-photon exchange (delta H_A,
    # arXiv:physics/0411168v1, label 69), first term [p_a^i, V] K^ij [V, p_b^j] = grad_a^i V K^ij grad_b^j V.
    # Take the nuclear force on a, Z r_a/r_a^3, and the Coulomb force between the electrons on b, +r/r^3 (r = r_a - r_b).
    K = sp.Matrix(3, 3, lambda i, j: (xs[i] * xs[j] - 3 * sp.KroneckerDelta(i, j) * rr**2) / rr)
    rv = sp.Matrix(xs)
    contr = (K * rv / rr**3).applyfunc(sp.simplify)                       # K^ij r^j/r^3
    assert (contr + 2 * rv / rr**2).applyfunc(sp.simplify) == sp.zeros(3, 1)
    divK = [sp.simplify(sum(sp.diff(K[i, j], xs[i]) for i in range(3))) for j in range(3)]
    assert divK == [0, 0, 0]
    # so -(1/8) Z (r_a/r_a^3) . K . (r/r^3) = (Z/4) r_a.r/(r_a^3 r^2); with a <-> b: (Z/4)(r1/r1^3 - r2/r2^3).r/r^2,
    # a term of the published formula (arXiv:physics/0610122v3, label 08).  Frozen 1s core at the origin, outer
    # electron at -R: <r_a^i r_a^l/r_a^3> = delta^il Z/3, times d_l (r^i/r^2) at r = R  ->  (Z/4)(Z/3)(1/R^2)
    f = rv / rr**2
    div_f = sp.simplify(sum(sp.diff(f[i], xs[i]) for i in range(3)))
    assert sp.simplify(div_f - 1 / rr**2) == 0
    Zs2 = sp.symbols("Z", positive=True)
    assert sp.simplify(Zs2 / 4 * Zs2 / 3 - Zs2**2 / 12) == 0
    # beyond the frozen core, at large distance: the mean force on the core electron vanishes (<grad_a V> = 0 holds
    # exactly in a bound state), so Z <r_a/r_a^3> = <r/r^3> -> -R/R^3 with the outer electron at R (r = r_a - r_b -> -R).
    # 1/R^3 terms of the four pieces of -(1/8) grad_a V . K . grad_b V (xs stands for R here; K is even in r):
    Rv, Rn = rv, rr
    P = -Rv / (Zs2 * Rn**3)                                             # <r_a/r_a^3>, the polarized core
    rm = -Rv                                                            # r = -R
    near3 = sp.simplify(Zs2 / 4 * P.dot(rm) / Rn**2)                    # (Z/4) <r_a/r_a^3> . r/r^2
    far3 = sp.simplify(-Zs2 / 4 * (Rv / Rn**3).dot(rm) / Rn**2)         # -(Z/4) (r_b/r_b^3) . r/r^2
    nn3 = sp.simplify(-sp.Rational(1, 8) * (Zs2 * P.T * K * (Zs2 * Rv / Rn**3))[0, 0])
    ee3 = sp.simplify(-sp.Rational(1, 8) * ((-rm / Rn**3).T * K * (rm / Rn**3))[0, 0])
    assert sp.simplify(near3 - 1 / (4 * Rn**3)) == 0 and sp.simplify(far3 - Zs2 / (4 * Rn**3)) == 0
    assert sp.simplify(nn3 + Zs2 / (4 * Rn**3)) == 0 and sp.simplify(ee3 + 1 / (4 * Rn**3)) == 0
    assert sp.simplify(near3 + far3 + nn3 + ee3) == 0
    say("   class CT: K^ij r^j/r^3 = -2 r^i/r^2 and d_i K^ij = 0 for K^ij = (r^i r^j - 3 delta^ij r^2)/r (SymPy); so the piece of")
    say("   delta H_A with the nuclear force on one electron and the Coulomb force of the pair on the other is")
    say("   (Z/4)(r1/r1^3 - r2/r2^3).r/r^2, and for a frozen 1s core it is (Z/4)(Z/3)/R^2 = Z^2/(12 R^2): N1's class-CT share (1/4).")
    say("   beyond the frozen core (SymPy; uses the exact zero mean force on the core electron, Z<r_a/r_a^3> = <r/r^3> -> -R/R^3):")
    say("   the two evaluated pieces carry +1/(4R^3) (force on the nearer electron) and +Z/(4R^3) (on the farther one); the two")
    say("   pieces not evaluated, (nuclear force)x(nuclear force) and (pair force)x(pair force), carry -Z/(4R^3) and -1/(4R^3):")
    say("   the four cancel.  Against the model Z^2/(12R^2): nearer/model -> 1 + 3/(Z^2 R), farther/model -> 3/(Z R).")
    say("   kernel: (delta + n n)^2 = delta + (2 + n.n) n n = delta + 3 n n for a unit vector (SymPy);")
    say("   frozen 1s core at distance R: (1/8)(Z^2/3)(3 + 3)/R^2 = Z^2/(4 R^2), N1's class-T share (3/4) of Z^2 alpha^4/(3 R^2).")
    del diff


def local_terms(ev, sym, r1, r2, r12):
    """|Psi|^2, |grad_1 Psi|^2, and a_k = |grad_k Psi|^2 + 3 (r^.grad_k Psi)^2 for k = 1, 2 (m-averaged for P).

    Adapted from helium/wavefunctions/quadrature.py (local_quantities), which does not return these."""
    from quadrature import frame
    Fd = ev(r1, r2, r12)
    Fs = ev(r2, r1, r12)
    F, F1, F2, F12 = Fd.T
    G, G1, G2, G12 = Fs[:, 0], Fs[:, 2], Fs[:, 1], Fs[:, 3]
    v1, v2, vr = frame(r1, r2, r12)
    u1, u2, ur = v1 / r1[:, None], v2 / r2[:, None], vr / r12[:, None]
    if sym == "S":
        P1, P2, P12 = F1 - G1, F2 - G2, F12 - G12
        psi = (F - G)[:, None]
        g1 = (P1[:, None] * u1 + P12[:, None] * ur)[:, None, :]
        g2 = (P2[:, None] * u2 - P12[:, None] * ur)[:, None, :]
        ncomp = 1
    else:
        eye = np.eye(3)[None, :, :]
        gradF1 = F1[:, None] * u1 + F12[:, None] * ur
        gradF2 = F2[:, None] * u2 - F12[:, None] * ur
        gradG1 = G1[:, None] * u1 + G12[:, None] * ur
        gradG2 = G2[:, None] * u2 - G12[:, None] * ur
        psi = v1 * F[:, None] - v2 * G[:, None]
        g1 = eye * F[:, None, None] + v1[:, :, None] * gradF1[:, None, :] - v2[:, :, None] * gradG1[:, None, :]
        g2 = -eye * G[:, None, None] + v1[:, :, None] * gradF2[:, None, :] - v2[:, :, None] * gradG2[:, None, :]
        ncomp = 3
    rho = (psi**2).sum(axis=1) / ncomp
    n1 = (g1**2).sum(axis=(1, 2)) / ncomp
    n2 = (g2**2).sum(axis=(1, 2)) / ncomp
    l1 = (np.einsum("nmi,ni->nm", g1, ur)**2).sum(axis=1) / ncomp
    l2 = (np.einsum("nmi,ni->nm", g2, ur)**2).sum(axis=1) / ncomp
    return rho, n1, n1 + 3 * l1, n2 + 3 * l2


def composite(edges, n):
    x, w = np.polynomial.legendre.leggauss(n)
    nodes, weights = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        nodes.append(0.5 * (hi - lo) * x + 0.5 * (hi + lo))
        weights.append(0.5 * (hi - lo) * w)
    return np.concatenate(nodes), np.concatenate(weights)


def radial_profile(ev, sym, R, n1=10, n12=10):
    """Densities in R = distance of the farther electron from the nucleus (unnormalized):
    2 * 8 pi^2 R Int_0^R r1 dr1 Int_{R-r1}^{R+r1} r12 dr12 [a_k/(8 r12^2) or |Psi|^2], electron 1 the nearer one.

    The integrand goes like 1/r12 where the electrons meet, so r1 is refined toward R and r12 geometrically
    from its lower limit."""
    near = [1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.2, 0.5, 1.0]
    brk = sorted({bb for bb in (0.05, 0.15, 0.4, 0.8, 1.5, 2.5, 4.0, 6.0, 9.0) if bb < R} | {R - d for d in near if d < R})
    r1n, w1 = composite([0.0] + brk + [R], n1)
    P1, P12, W = [], [], []
    for r1, wr in zip(r1n, w1):
        lo, hi = R - r1, R + r1
        e = [lo]
        f = 4.0
        while lo * f < hi and lo * f < lo + 0.5:
            e.append(lo * f)
            f *= 4.0
        e += [lo + d for d in (0.5, 1.5, 4.0) if e[-1] < lo + d < hi] + [hi]
        x12, w12 = composite(e, n12)
        P1.append(np.full(x12.shape, r1))
        P12.append(x12)
        W.append(wr * w12)
    r1a, r12a, wt = np.concatenate(P1), np.concatenate(P12), np.concatenate(W)
    r2a = np.full(r1a.shape, float(R))
    rho, _, a1, a2 = local_terms(ev, sym, r1a, r2a, r12a)
    pref = 2 * 8 * math.pi**2 * R
    base = wt * r1a * r12a
    # class CT: (Z/4) (r1/r1^3 - r2/r2^3).r/r^2 with r = r1 - r2, split into the term with the nuclear force on the
    # nearer electron (r1.r = (r1^2 + r^2 - R^2)/2) and on the farther one (r2.r = (r1^2 - R^2 - r^2)/2)
    ct_core = ZC / 4 * (r1a**2 + r12a**2 - R**2) / (2 * r1a**3 * r12a**2)
    ct_outer = -ZC / 4 * (r1a**2 - R**2 - r12a**2) / (2 * R**3 * r12a**2)
    return (pref * float(np.sum(base * a1 / (8 * r12a**2))), pref * float(np.sum(base * a2 / (8 * r12a**2))),
            pref * float(np.sum(base * rho)), pref * float(np.sum(base * rho * ct_core)),
            pref * float(np.sum(base * rho * ct_outer)))


R_SHOW = [0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 14.0]
R_EDGES = [0, 0.05, 0.15, 0.3, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 11, 15, 20, 28, 40, 60, 90]


def run_state(name, omega, nquad, q23_ref, q19_ref):
    from quadrature import Evaluator, triangle_rule
    from states import solve_state
    t0 = time.time()
    st = solve_state(name, omega)
    ev = Evaluator(st.float_coefficients())
    # (i) totals and Q23 with H3's triangle rule
    r1, r2, r, w, idx, ro, wo = triangle_rule(nquad, 90.0)
    norm = q23 = tin = tout = 0.0
    chunk = 20000
    for start in range(0, r1.size, chunk):
        sl = slice(start, start + chunk)
        rho, n1, a1, a2 = local_terms(ev, st.sym, r1[sl], r2[sl], r[sl])
        norm += float(np.sum(w[sl] * rho))
        q23 += float(np.sum(w[sl] * n1 / r[sl]**2))
        inner = np.where(r1[sl] < r2[sl], a1, a2)       # current of the electron nearer the nucleus
        outer = np.where(r1[sl] < r2[sl], a2, a1)
        tin += float(np.sum(w[sl] * inner / (8 * r[sl]**2)))
        tout += float(np.sum(w[sl] * outer / (8 * r[sl]**2)))
    norm_exact = 2 * math.pi**2 * float(st.s.mid())
    q23, tin, tout = q23 / norm, tin / norm, tout / norm
    # (ii) N1's class-T alpha^6 term in the contact-weight form: (1/(8Z)) <4 pi delta^3(r1)/r2^2> = Int D(R)/(Z s) dR
    g = st._delta_r1_function()
    s = float(st.s.mid())

    def model(R):
        gv = g.value(float(R))
        return (gv**2 if st.sym == "S" else R**2 * gv**2 / 3) / (ZC * s)

    model_exact = float(st._delta_moment(0).mid()) / (8 * ZC)
    # (iii) the same operator as a density in R, by a second quadrature with R as the outer variable
    Rn, Rw = composite(R_EDGES, 8)
    prof = np.array([radial_profile(ev, st.sym, R) for R in Rn]) / norm_exact
    tin2, tout2, norm2, ctc, cto = (float(np.sum(Rw * prof[:, k])) for k in range(5))
    rows = []
    for R in R_SHOW:
        c, o, _, cc, co = (v / norm_exact for v in radial_profile(ev, st.sym, R))
        rows.append({"R": R, "core_current": c, "outer_current": o, "model": model(R),
                     "ct_core_force": cc, "ct_outer_force": co, "ct_model": model(R) / 3})
    rec = {"state": name, "omega": omega, "N": len(st.basis), "quadrature_n": nquad, "npoints": int(r1.size),
           "norm_rel_err": norm / norm_exact - 1, "Q23": q23, "Q23_reference": q23_ref,
           "T6_core_current": tin, "T6_outer_current": tout, "T6_model_exact": model_exact,
           "second_quadrature": {"norm": norm2, "T6_core_current": tin2, "T6_outer_current": tout2},
           "CT6_core_force": ctc, "CT6_outer_force": cto, "CT6_model_exact": model_exact / 3,
           "Q19_from_CT": (ctc + cto) * 2 / ZC, "Q19_reference": q19_ref,
           "profile": rows, "seconds": time.time() - t0}
    say(f"   {name} Omega = {omega} (N = {rec['N']}, {rec['npoints']} points): norm {rec['norm_rel_err']:+.1e};"
        f" Q23 = <p1 r^-2 p1> = {q23:.7f} (H5: {q23_ref['h5']:.7f}; PYP21 Table 4: {q23_ref['pyp21']})")
    say(f"      two-electron operator (1/8) Sum_a <p_a (delta + 3 r^r^)/r^2 p_a>: core current {tin:.5f} + outer current {tout:.5f}"
        f" = {tin + tout:.5f}   (units alpha^4 hartree)")
    say(f"      second quadrature (R outermost): norm {norm2 - 1:+.1e}, core current {tin2:.5f}, outer current {tout2:.5f}")
    say(f"      N1's class T in contact-weight form, <4 pi delta^3(r1)/r2^2>/(8Z): {model_exact:.5f}")
    say("      densities in R, the distance of the farther electron from the nucleus:")
    say("         R (a.u.) | core current | outer current | N1 model | core/model | (core+outer)/model")
    for rw in rows:
        say(f"         {rw['R']:5.2f} | {rw['core_current']:.6f} | {rw['outer_current']:.6f} | {rw['model']:.6f} |"
            f" {rw['core_current'] / rw['model']:.4f} | {(rw['core_current'] + rw['outer_current']) / rw['model']:.4f}")
    say(f"      class CT, <(Z/4)(r1/r1^3 - r2/r2^3).r/r^2>: nuclear force on the nearer electron {ctc:.5f} + on the farther one {cto:.5f}"
        f" = {ctc + cto:.5f};  as Q19 = <r1.r/(r1^3 r^2)>: {(ctc + cto) * 2 / ZC:.7f} (H5: {q19_ref['h5']:.7f}; PYP21 Table 4: {q19_ref['pyp21']})")
    say(f"      N1's class CT in contact-weight form, <4 pi delta^3(r1)/r2^2>/(24Z): {model_exact / 3:.5f}")
    say("         R (a.u.) | force on nearer | force on farther | N1 model | nearer/model")
    for rw in rows:
        say(f"         {rw['R']:5.2f} | {rw['ct_core_force']:.6f} | {rw['ct_outer_force']:.6f} | {rw['ct_model']:.6f} |"
            f" {rw['ct_core_force'] / rw['ct_model']:.4f}")
    return rec


def main():
    t0 = time.time()
    say("N6 step 2, key check at alpha^6 for class T: two-electron operator against N1's potential (exploratory, D-010)")
    say("=" * 100)
    kernel_check()
    h5, h5q19 = {}, {}
    for name, fn in (("2^3S", "results_h5_23S.json"), ("2^3P", "results_h5_23P.json")):
        runs = json.load(open(os.path.join(ROOT, "helium", "checks", "h5", fn)))["runs"]
        h5[name] = runs[-1]["values"]["Q23"]
        h5q19[name] = runs[-1]["values"]["Q19"]
    pyp = {"2^3S": "0.243754", "2^3P": "0.279229"}     # helium/targets/reference_values.yaml, PYP21 Table 4, Q23
    pyp19 = PYP19                                        # same table, Q19
    res = {}
    for name in ("2^3S", "2^3P"):
        res[name] = run_state(name, 8, 10, {"h5": h5[name], "pyp21": pyp[name]}, {"h5": h5q19[name], "pyp21": pyp19[name]})
    # What the alpha^6 mismatch means for the remainder beyond alpha^7: a sizing (judgment), not a computation.
    # Only core-sized excitations feel the alpha^6-level mismatch in full.  Take all excitations below 5 Z^2 hartree
    # as core-sized (run 1's shares at fixed r2, n6_spectral.json) and weight the mismatch with the remainder by region.
    say()
    say("   Sizing for the remainder beyond alpha^7 (judgment): Sum over regions of |remainder| x (share of excitations")
    say("   below 5 Z^2 hartree) x (alpha^6 mismatch of the core current), regions r2 < 2 / 2-4 / > 4 a.u.:")
    spec = json.load(open(os.path.join(HERE, "n6_spectral.json")))["D_split"]
    for name in ("2^3S", "2^3P"):
        d = spec[f"{name}_omega10"]
        prof = {row["R"]: row["core_current"] / row["model"] - 1 for row in res[name]["profile"]}
        share = {float(k): v["share_w_below_5"] for k, v in d["per_radius"].items()}
        parts = [abs(d["by_region_r2_lt2_2to4_gt4"][0]) * 0.5 * (share[1.0] + share[2.0]) * prof[1.5],
                 abs(d["by_region_r2_lt2_2to4_gt4"][1]) * share[3.0] * prof[3.0],
                 abs(d["by_region_r2_lt2_2to4_gt4"][2]) * share[6.0] * prof[6.0]]
        res[name]["sizing_for_remainder_alpha7m"] = {"parts": parts, "sum": sum(parts)}
        say(f"      {name}: " + " + ".join(f"{v:.4f}" for v in parts) + f" = {sum(parts):.4f} alpha^7 m"
            "   (run 1's computed order-r1^2 terms: about +0.010)")
    say()
    say(f"total time {time.time() - t0:.0f} s")
    json.dump(res, open(os.path.join(HERE, "n6_alpha6.json"), "w"), indent=1)
    open(os.path.join(HERE, "n6_alpha6_output.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
