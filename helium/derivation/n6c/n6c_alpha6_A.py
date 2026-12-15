#!/usr/bin/env python3
"""Task N6c, step 4 (part): the first term of delta H_A at alpha^6 by the distance R of the farther electron (own quadrature).

Written after this run had read claims P-065 and P-066 and N6's task notes (independent code, not blind; NOTES.md 8a).
Operator: the first term of delta H_A (label 69 of arXiv:physics/0411168v1, transcription in n6c_operators.py),
    O_A = -(1/8) grad_1 V . K(r) . grad_2 V,   K^ij = (r^i r^j - 3 delta^ij r^2)/r,  r = r1 - r2,  V = -Z/r1 - Z/r2 + 1/r,
    grad_1 V = Z r1/r1^3 - r/r^3,  grad_2 V = Z r2/r2^3 + r/r^3   (alpha^4 m; symmetric under 1 <-> 2).
Pieces (K.r/r^3 = -2 r/r^2): nuclear x nuclear -(Z^2/8) (r1/r1^3).K.(r2/r2^3); nuclear(1) x pair(2) (Z/4)(r1.r)/(r1^3 r^2);
nuclear(2) x pair(1) -(Z/4)(r2.r)/(r2^3 r^2); pair x pair -1/(4 r^3).
Model (N1's class CT at alpha^6, contact-weight form; frozen-core limit Z^2/(12 R^2), n6c_operators.py): W(R)/(24 Z R^2).
Quadrature: as n6c_alpha6_T.py (outer R = r2 the farther electron; the mirror half doubles every total).
Usage: python3 helium/derivation/n6c/n6c_alpha6_A.py [/tmp/n6c_cache]
Outputs: n6c_alpha6_A_output.txt, n6c_alpha6_A.json. Exploratory (D-010); all numbers are estimates.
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


def shell_A(ev, sym, Rv):
    """Inner integrals at fixed farther distance R = r2: |Psi|^2 and the four pieces of O_A (electron 1 the nearer)."""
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
    rho = (psi**2).sum(axis=1) / psi.shape[1]
    v1, v2, vr = frame(r1, r2, r12)
    Kv = lambda a: (vr * (vr * a).sum(axis=1)[:, None] - 3 * a * (r12**2)[:, None]) / r12[:, None]  # noqa: E731
    n1 = v1 / (r1**3)[:, None]
    n2 = v2 / (r2**3)[:, None]
    nn = -(Z**2 / 8) * (n1 * Kv(n2)).sum(axis=1)
    np_ = (Z / 4) * (v1 * vr).sum(axis=1) / (r1**3 * r12**2)
    pn = -(Z / 4) * (v2 * vr).sum(axis=1) / (r2**3 * r12**2)
    pp = -0.25 / r12**3
    return np.array([np.dot(w, rho), np.dot(w, rho * nn), np.dot(w, rho * np_), np.dot(w, rho * pn), np.dot(w, rho * pp)])


RES = {}
t0 = time.time()
for state in ("2^3S", "2^3P"):
    for om in (8, 10):
        st = load_cached_state(str(CACHE / f"{state.replace('^', '')}_{om}.json"))
        ev = Evaluator(st.float_coefficients())
        dens = np.array([shell_A(ev, st.sym, Rv) for Rv in R_all])
        hn = float(np.dot(wR_all, dens[:, 0]))
        norm_exact = 2 * math.pi**2 * float(st.s.mid())
        parts = [float(np.dot(wR_all, dens[:, k])) / hn for k in range(1, 5)]
        total = sum(parts)
        Wr = contact_weight(st, R_all)
        model_exact = float(st._delta_moment(0).mid()) / (24 * Z)
        rep = slice(R_out.size, R_all.size)
        prof = dens[rep, 1:].sum(axis=1) / hn
        model_R = Wr[rep] / (24 * Z * R_all[rep] ** 2)
        ratio = prof / model_R
        say(f"{state} Omega = {om}: norm (2 x half) rel {2 * hn / norm_exact - 1:.1e}; {time.time() - t0:.0f} s")
        say(f"  <O_A> = {total:+.7f}: nuclear x nuclear {parts[0]:+.7f}, nuclear(nearer) x pair {parts[1]:+.7f},"
            f" nuclear(farther) x pair {parts[2]:+.7f}, pair x pair {parts[3]:+.7f}; model {model_exact:.7f}")
        say("  whole first term over model at R = " + ", ".join(f"{R_:g}: {x:.4f}" for R_, x in zip(R_REPORT, ratio)))
        RES[f"{state}_Omega{om}"] = {"norm_rel": 2 * hn / norm_exact - 1, "total": total, "parts": parts,
                                      "model_exact": model_exact,
                                      "ratio": dict(zip([str(x) for x in R_REPORT], ratio.tolist()))}
(HERE / "n6c_alpha6_A.json").write_text(json.dumps(RES, indent=1))
(HERE / "n6c_alpha6_A_output.txt").write_text("\n".join(OUT) + "\n")
say("wrote n6c_alpha6_A.json and n6c_alpha6_A_output.txt")
