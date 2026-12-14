#!/usr/bin/env python3
"""RV1 area G: Q62, Q63 (and a few regular operators as controls) for helium 2^3S from the
reviewer's own wave function (indep_hyl.py), by the reviewer's own quadrature.  No project imports.

Operators (PYP21 Table 4, arXiv:2103.01037v2 main.tex lines 754-832; r = r1 - r2, the operator as
written, electron 1 singled out, NOT summed over electrons):
  Q7  = 1/r                      Q53 = 1/r1                  Q9 = 1/r^3      Q10 = 1/r^4
  Q18 = (r1.r)/(r1^3 r^3)        Q58 = Q18 kernel (ln r + gamma)
  Q62 = r^i r^j (delta^ij r1^2 - 3 r1^i r1^j)/(r1^5 r^3) = [r^2 r1^2 - 3 (r1.r)^2]/(r1^5 r^3)
  Q63 = Q62 kernel (ln r + gamma)
with r1.r = (r1^2 + r^2 - r2^2)/2.
Q62/Q63 are conditionally convergent at r1 -> 0 (kernel ~ (1-3cos^2)/r1^3): here the integral over
r12 at fixed (r1, r2) (i.e. over the angle) is done FIRST, which is the spherical prescription.

Coordinates: region A (r1<r2): r1=x, r2=x+y;  region B (r1>r2): r2=x, r1=x+y;  x,y in (0,inf) by
Gauss-Laguerre;  r12 in [y, y+2x] by Gauss-Legendre in t with either r12 = y + 2 x t ("lin") or
r12 = y (1+2x/y)^t ("geo").  Measure r1 r2 r12 dr1 dr2 dr12 (the 8 pi^2 cancels in ratios).
All numbers are ESTIMATES (finite basis, long-double quadrature).

Usage: python3 indep_q63.py wf.json NX NY NT [lin|geo]
"""
import sys, json
import numpy as np
from numpy.polynomial.laguerre import laggauss
from numpy.polynomial.legendre import leggauss

LD = np.longdouble
GAMMA = LD("0.5772156649015328606065120900824024310422")


def frac(s):
    if "/" in s:
        p, q = s.split("/")
        return LD(p) / LD(q)
    return LD(s)


def psi_eval(basis, c, a, b, r1, r2, r12, omega):
    P1 = [np.ones_like(r1)]
    P2 = [np.ones_like(r1)]
    P12 = [np.ones_like(r1)]
    for _ in range(omega):
        P1.append(P1[-1] * r1)
        P2.append(P2[-1] * r2)
        P12.append(P12[-1] * r12)
    D = np.zeros_like(r1)
    X = np.zeros_like(r1)
    AD = np.zeros_like(r1)
    AX = np.zeros_like(r1)
    for (i, j, k), cn in zip(basis, c):
        t = P1[i] * P2[j] * P12[k]
        D += cn * t
        AD += abs(cn) * t
        t = P1[j] * P2[i] * P12[k]
        X += cn * t
        AX += abs(cn) * t
    E1 = np.exp(-a * r1 - b * r2)
    E2 = np.exp(-b * r1 - a * r2)
    return D * E1 - X * E2, AD * E1 + AX * E2


def main():
    fn = sys.argv[1]
    nx, ny, nt = int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    mode = sys.argv[5] if len(sys.argv) > 5 else "geo"
    d = json.load(open(fn))
    basis = [tuple(e) for e in d["basis"]]
    c = [LD(s) for s in d["coeffs"]]
    a, b = frac(d["a"]), frac(d["b"])
    omega = d["omega"]
    lamx = 2 * (a + b)          # decay of psi^2 in the inner radius
    lamy = 2 * b                # slowest decay in the outer-minus-inner radius
    sx, wx = laggauss(nx)
    sy, wy = laggauss(ny)
    tt, wt = leggauss(nt)
    tt = (tt + 1) / 2
    wt = wt / 2
    x = (LD(1) * sx / lamx)[:, None, None]
    y = (LD(1) * sy / lamy)[None, :, None]
    t = (LD(1) * tt)[None, None, :]
    W = ((wx * np.exp(sx))[:, None, None] / lamx) * ((wy * np.exp(sy))[None, :, None] / lamy) * wt[None, None, :]
    if mode == "geo":
        L = np.log1p(2 * x / y)
        em1 = np.expm1(t * L)           # r12/y - 1
        r12 = y * (1 + em1)
        jac = r12 * L
        r12_minus_y = y * em1
    else:
        r12_minus_y = 2 * x * t + 0 * y
        r12 = y + r12_minus_y
        jac = 2 * x + 0 * r12
    acc = {}
    names = ["norm", "Q53", "Q7", "Q9", "Q10", "Q18", "Q58", "Q62", "Q62*ln r", "Q62*ln r1", "Q62*ln r2",
             "abs(Q62 integrand)"]
    canc = 0.0
    for region in ("A", "B"):
        if region == "A":
            r1 = x + 0 * r12
            r2 = x + y + 0 * r12
            # r1.r = (r1^2 + r12^2 - r2^2)/2 ;  r12 - r2 = (r12 - y) - x
            dot = (x * x + (r12_minus_y - x) * (r12 + r2)) / 2
        else:
            r2 = x + 0 * r12
            r1 = x + y + 0 * r12
            dot = (y * (2 * x + y) + r12 * r12) / 2
        psi, apsi = psi_eval(basis, c, a, b, r1, r2, r12, omega)
        rho = psi * psi * r1 * r2 * r12 * jac * W
        canc = max(canc, float(np.sum(apsi * apsi * r1 * r2 * r12 * jac * W)))
        k62 = (r12 ** 2 * r1 ** 2 - 3 * dot ** 2) / (r1 ** 5 * r12 ** 3)
        lr = np.log(r12)
        ops = {
            "norm": 1, "Q53": 1 / r1, "Q7": 1 / r12, "Q9": 1 / r12 ** 3, "Q10": 1 / r12 ** 4,
            "Q18": dot / (r1 ** 3 * r12 ** 3), "Q58": dot / (r1 ** 3 * r12 ** 3) * (lr + GAMMA),
            "Q62": k62, "Q62*ln r": k62 * lr, "Q62*ln r1": k62 * np.log(r1), "Q62*ln r2": k62 * np.log(r2),
            "abs(Q62 integrand)": np.abs(k62),
        }
        for nm in names:
            # sum over t FIRST (the angular integral), then over y, then over x
            v = np.sum(np.sum(np.sum(rho * ops[nm], axis=2), axis=1), axis=0)
            acc[nm] = acc.get(nm, LD(0)) + v
    N = acc["norm"]
    res = {nm: float(acc[nm] / N) for nm in names if nm != "norm"}
    res["Q63 = Q62*(ln r + gamma)"] = float((acc["Q62*ln r"] + GAMMA * acc["Q62"]) / N)
    res["variant (ln r1 + gamma)"] = float((acc["Q62*ln r1"] + GAMMA * acc["Q62"]) / N)
    res["variant (ln r2 + gamma)"] = float((acc["Q62*ln r2"] + GAMMA * acc["Q62"]) / N)
    res["norm_quadrature/norm_exact"] = float(N / LD(d["NT"]))
    res["cancellation: sum|c phi|^2 / psi^2 (norm integral)"] = canc / float(N)
    print("file=%s omega=%d N=%d a=%s b=%s grid %dx%dx%d %s" % (fn.split("/")[-1], omega, d["N"], d["a"], d["b"], nx, ny, nt, mode))
    print("  exact (matrix) controls from indep_hyl.py: Q53=%s Q7=%s E=%s" % (d["Q53_<1/r1>"], d["Q7_<1/r12>"], d["E"]))
    for k, v in res.items():
        print("  %-52s % .12f" % (k, v))


if __name__ == "__main__":
    main()
