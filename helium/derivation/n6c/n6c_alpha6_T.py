#!/usr/bin/env python3
"""Task N6c, step 4 (part): class T's alpha^6 operator by the distance R of the farther electron (checker's own quadrature).

Written after this run had read N6's task notes and claim P-065 (independent code, not blind; NOTES.md section 8).
Operator (n6c_operators.py, the orbital part of delta H_6, label 57 of arXiv:physics/0411168v1), in alpha^4 m:
    O_T = (1/8) sum_a p_a^i [(delta^ij + 3 r^i r^j)/r^2] p_a^j,   r = r1 - r2,
    <O_T> = (1/8) sum_a int [|grad_a Psi|^2 + 3 (r^ . grad_a Psi)^2] / r^2   (Psi real; the kernel is divergence-free).
Split by the electron that carries the current: the nearer one (closer to the nucleus) and the farther one.
Model (N1's class T at alpha^6 in the contact-weight form; frozen-core limit Z^2/(4 R^2), n6c_operators.py):
    density W(R) / (8 Z R^2), W the radial density of <4 pi delta^3(r1) delta(r2 - R)> (as in n6c_fold.py).
Quadrature (own): outer R = r2 (the farther electron), r1 in (0, R), r12 in (R - r1, R + r1), composite Gauss-Legendre
with breaks; the half r1 > r2 is the mirror image (|Psi|^2 and the sum over a are symmetric under exchange), so
every total is twice the half-space integral. Wave functions: H3's states (helium/wavefunctions/, cached Omega = 8, 10),
evaluated with its Evaluator (F and its partial derivatives); the Cartesian gradients are assembled here.
Checks: the norm against the exact 2 pi^2 x^T S x; the model's total against the exact <4 pi delta(r1)/r2^2>-type
moment of the state code (8 int W/R^2 = Q3-like moment, computed by its own quadrature here); the frozen-core limit.
Usage: python3 helium/derivation/n6c/n6c_alpha6_T.py [/tmp/n6c_cache]
Outputs: n6c_alpha6_T_output.txt, n6c_alpha6_T.json. Exploratory (D-010); all numbers are estimates.
"""

import json
import math
import pathlib
import sys
import time

import mpmath as mp
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
from quadrature import Evaluator, frame  # noqa: E402
from states import load_cached_state  # noqa: E402

OUT = []


def say(*a):
    s_ = " ".join(str(v) for v in a)
    print(s_, flush=True)
    OUT.append(s_)


Z = 2
CACHE = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else pathlib.Path("/tmp/n6c_cache")


def gl_composite(lo, hi, breaks, n):
    xs, ws = np.polynomial.legendre.leggauss(n)
    pts = [lo] + sorted(b for b in set(breaks) if lo < b < hi) + [hi]
    X, W = [], []
    for a, b in zip(pts[:-1], pts[1:]):
        X.append(0.5 * (a + b) + 0.5 * (b - a) * xs)
        W.append(0.5 * (b - a) * ws)
    return np.concatenate(X), np.concatenate(W)


def gradients(ev, sym, r1, r2, r12):
    """Psi (components m for P) and the Cartesian gradients grad_1 Psi, grad_2 Psi in the frame of quadrature.frame."""
    Fd = ev(r1, r2, r12)
    Fs = ev(r2, r1, r12)
    F, F1, F2, F12 = Fd.T
    G, G1, G2, G12 = Fs[:, 0], Fs[:, 2], Fs[:, 1], Fs[:, 3]   # G(r1, r2, r12) = F(r2, r1, r12)
    v1, v2, vr = frame(r1, r2, r12)
    u1, u2, ur = v1 / r1[:, None], v2 / r2[:, None], vr / r12[:, None]
    if sym == "S":
        psi = (F - G)[:, None]
        g1 = ((F1 - G1)[:, None] * u1 + (F12 - G12)[:, None] * ur)[:, None, :]
        g2 = ((F2 - G2)[:, None] * u2 - (F12 - G12)[:, None] * ur)[:, None, :]
    else:
        e = np.eye(3)[None, :, :]
        dF1 = F1[:, None] * u1 + F12[:, None] * ur
        dF2 = F2[:, None] * u2 - F12[:, None] * ur
        dG1 = G1[:, None] * u1 + G12[:, None] * ur
        dG2 = G2[:, None] * u2 - G12[:, None] * ur
        psi = v1 * F[:, None] - v2 * G[:, None]
        g1 = e * F[:, None, None] + v1[:, :, None] * dF1[:, None, :] - v2[:, :, None] * dG1[:, None, :]
        g2 = -e * G[:, None, None] + v1[:, :, None] * dF2[:, None, :] - v2[:, :, None] * dG2[:, None, :]
    return psi, g1, g2, ur


def contact_weight(st, Rvals):   # as in n6c_fold.py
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
    return out


R_REPORT = np.array([1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0])
NQ = 12
R_out, wR_out = gl_composite(0.0, 70.0, [0.05, 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 4, 6, 8, 11, 15, 20, 28, 38, 50], NQ)
R_all = np.concatenate([R_out, R_REPORT])
wR_all = np.concatenate([wR_out, np.zeros(R_REPORT.size)])


def shell_densities(ev, sym, Rv):
    """Inner integrals at fixed farther distance R = r2: |Psi|^2, nearer and farther current of O_T."""
    # breaks approach r1 = R geometrically: there r12 can reach 0, where the 1/r12^2 kernel makes the r12 integral
    # logarithmic in R - r1
    r1n, w1n = gl_composite(0.0, Rv, [Rv * f for f in (1e-3, 0.01, 0.05, 0.2, 0.5, 0.8)]
                            + [b for b in (0.05, 0.2, 0.5, 1.0, 2.0) if b < Rv]
                            + [Rv - dd for dd in (1e-6, 1e-5, 1e-4, 1e-3, 0.003, 0.01, 0.03, 0.1, 0.3) if dd < 0.5 * Rv], NQ)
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
    r1 = np.concatenate(P1)
    r12 = np.concatenate(P12)
    w = np.concatenate(W)
    r2 = np.full(r1.shape, Rv)
    psi, g1, g2, ur = gradients(ev, sym, r1, r2, r12)
    nc = psi.shape[1]
    rho = (psi**2).sum(axis=1) / nc
    t1 = ((g1**2).sum(axis=(1, 2)) + 3 * (np.einsum("nmi,ni->nm", g1, ur) ** 2).sum(axis=1)) / nc / (8 * r12**2)
    t2 = ((g2**2).sum(axis=(1, 2)) + 3 * (np.einsum("nmi,ni->nm", g2, ur) ** 2).sum(axis=1)) / nc / (8 * r12**2)
    q23 = ((g1**2).sum(axis=(1, 2)) + (g2**2).sum(axis=(1, 2))) / nc / r12**2
    return float(np.dot(w, rho)), float(np.dot(w, t1)), float(np.dot(w, t2)), float(np.dot(w, q23))


RES = {}
t0 = time.time()
for state in ("2^3S", "2^3P"):
    for om in (8, 10):
        st = load_cached_state(str(CACHE / f"{state.replace('^', '')}_{om}.json"))
        ev = Evaluator(st.float_coefficients())
        dens = np.array([shell_densities(ev, st.sym, Rv) for Rv in R_all])
        half_norm = float(np.dot(wR_all, dens[:, 0]))
        norm_exact = 2 * math.pi**2 * float(st.s.mid())
        Tn = float(np.dot(wR_all, dens[:, 1])) / half_norm
        Tf = float(np.dot(wR_all, dens[:, 2])) / half_norm
        q23 = 0.5 * float(np.dot(wR_all, dens[:, 3])) / half_norm
        Wr = contact_weight(st, R_all)
        model_tot = float(np.dot(wR_all, Wr / (8 * Z * R_all**2)))
        model_exact = float(st._delta_moment(0).mid()) / (8 * Z)
        rep = slice(R_out.size, R_all.size)
        ratio = (dens[rep, 1] / half_norm) / (Wr[rep] / (8 * Z * R_all[rep] ** 2))
        ratio_f = (dens[rep, 2] / half_norm) / (Wr[rep] / (8 * Z * R_all[rep] ** 2))
        say(f"{state} Omega = {om}: norm (2 x half) {2 * half_norm:.12f}, exact {norm_exact:.12f}"
            f" (rel {2 * half_norm / norm_exact - 1:.1e}); {time.time() - t0:.0f} s")
        say(f"  <O_T>: nearer-electron current {Tn:.6f}, farther {Tf:.6f}, total {Tn + Tf:.6f};"
            f" model <4 pi delta(r1)/r2^2>/(8Z) = {model_tot:.6f} (exact moment {model_exact:.6f})")
        say(f"  <p1 r12^-2 p1> = {q23:.7f}")
        say("  nearer current over model at R = " + ", ".join(f"{R_:g}: {x:.4f}" for R_, x in zip(R_REPORT, ratio)))
        say("  farther current over model at R = " + ", ".join(f"{R_:g}: {x:.4f}" for R_, x in zip(R_REPORT, ratio_f)))
        RES[f"{state}_Omega{om}"] = {"norm_rel": 2 * half_norm / norm_exact - 1, "T_near": Tn, "T_far": Tf,
                                      "model": model_tot, "model_exact": model_exact, "Q23": q23,
                                      "ratio_near": dict(zip([str(x) for x in R_REPORT], ratio.tolist())),
                                      "ratio_far": dict(zip([str(x) for x in R_REPORT], ratio_f.tolist()))}
# convergence check: 2^3S at Omega = 8 with 16 Gauss-Legendre nodes per piece instead of 12
NQ = 16
R_out, wR_out = gl_composite(0.0, 70.0, [0.05, 0.15, 0.3, 0.6, 1, 1.5, 2, 3, 4, 6, 8, 11, 15, 20, 28, 38, 50], NQ)
R_all = np.concatenate([R_out, R_REPORT])
wR_all = np.concatenate([wR_out, np.zeros(R_REPORT.size)])
st = load_cached_state(str(CACHE / "23S_8.json"))
ev = Evaluator(st.float_coefficients())
dens = np.array([shell_densities(ev, st.sym, Rv) for Rv in R_all])
hn = float(np.dot(wR_all, dens[:, 0]))
Wr = contact_weight(st, R_all)
rep = slice(R_out.size, R_all.size)
ratio16 = (dens[rep, 1] / hn) / (Wr[rep] / (8 * Z * R_all[rep] ** 2))
base = RES["2^3S_Omega8"]
chg = {"T_near": float(np.dot(wR_all, dens[:, 1])) / hn - base["T_near"],
       "T_far": float(np.dot(wR_all, dens[:, 2])) / hn - base["T_far"],
       "Q23": 0.5 * float(np.dot(wR_all, dens[:, 3])) / hn - base["Q23"],
       "ratio_max": float(max(abs(a - base["ratio_near"][str(R_)]) for a, R_ in zip(ratio16, R_REPORT)))}
say("convergence, 2^3S Omega = 8, 12 -> 16 nodes per piece: changes " + ", ".join(f"{k} {v:+.1e}" for k, v in chg.items()))
RES["convergence_2^3S_Omega8_NQ16"] = chg
(HERE / "n6c_alpha6_T.json").write_text(json.dumps(RES, indent=1))
(HERE / "n6c_alpha6_T_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_alpha6_T.json and n6c_alpha6_T_output.txt")
