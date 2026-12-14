"""H2 run 7: code checks of the formulas bethe_log_1z.py uses (exploratory, D-003).

1. First-order formula (Daleckii-Krein). For N(lambda) = <v|F(A)|v> with A = A0 + lambda A1, A0 = diag(x),
   v = v0 + lambda v1 and F(x) = x ln(2x):
      dN/dlambda = 2 sum_n v1_n F(x_n) v0_n + sum_{n,n'} v0_n v0_n' F[x_n, x_n'] (A1)_{nn'},
   with the divided difference F[x, y] = (F(x) - F(y))/(x - y). Checked against a central finite difference of the
   exact matrix function (mpmath eigendecomposition) for random positive spectra (spread over six decades, as the
   pseudo-spectra are), and with v0 restricted to a subspace (the "support" property: states outside supp(v0) drop
   out). A deliberately wrong variant (the vertex term without the divided difference, F'(x_n) on the diagonal only)
   must fail.
2. Angular factors (numerical quadrature on the sphere, exact for these polynomials):
   (a) sum_i d_i [P(r) Y_1i] = sqrt3 (P' + 2P/r) Y_00, for the real harmonics Y_1i = sqrt(3/4pi) x_i/r;
   (b) sum_i Y_1i(1) d_i phi(2) = R'(r2) Y11_0(1,2) for phi = R(r) Y_00, with Y11_0 = sum_i Y_1i(1) Y_1i(2)/sqrt3;
   (c) <Y11_0| cos(theta12) |Y00 Y00> = 1/sqrt3;  (d) <Y_1z(1) Y00(2)| cos(theta12) |Y00(1) Y_1z(2)> = 1/3;
   (e) <Y_1z(1) Y00(2)| P_L(cos theta12) |Y_1z(1) Y00(2)> = delta_L0 (direct term: monopole only).
Usage: python bethe_log_dk_check.py. Output: bethe_log_dk_check_output.txt (a few seconds).
"""

import random

import mpmath as mp
import numpy as np

mp.mp.dps = 40


def F(t):
    return t * mp.log(2 * t)


def matfun(A):
    E, Q = mp.eigsy(A)
    n = A.rows
    D = mp.matrix(n, n)
    for i in range(n):
        D[i, i] = F(E[i])
    return Q * D * Q.T


def quad(v, M, w):
    return (v.T * M * w)[0]


def dk_check(n=8, seed=1, support=None, wrong=False):
    rnd = random.Random(seed)
    x = [mp.mpf(10) ** mp.mpf(rnd.uniform(-2, 4)) for _ in range(n)]
    A0 = mp.diag(x)
    A1 = mp.matrix(n, n)
    for i in range(n):
        for j in range(i, n):
            A1[i, j] = A1[j, i] = mp.mpf(rnd.uniform(-1, 1))
    v0 = mp.matrix([mp.mpf(rnd.uniform(-1, 1)) for _ in range(n)])
    v1 = mp.matrix([mp.mpf(rnd.uniform(-1, 1)) for _ in range(n)])
    if support is not None:
        for i in range(n):
            if i not in support:
                v0[i] = 0
    h = mp.mpf(10) ** -12

    def N(lam):
        v = v0 + lam * v1
        return quad(v, matfun(A0 + lam * A1), v)
    fd = (N(h) - N(-h)) / (2 * h)

    def Fd(a, b):
        return (F(a) - F(b)) / (a - b) if a != b else mp.log(2 * a) + 1
    psi = 2 * mp.fsum(v1[i] * F(x[i]) * v0[i] for i in range(n))
    if wrong:
        vert = mp.fsum(v0[i] ** 2 * (mp.log(2 * x[i]) + 1) * A1[i, i] for i in range(n))
    else:
        vert = mp.fsum(v0[i] * v0[j] * Fd(x[i], x[j]) * A1[i, j] for i in range(n) for j in range(n))
    return fd, psi + vert


def sphere_rule(nt=12, nphi=24):
    t, w = np.polynomial.legendre.leggauss(nt)
    phi = 2 * np.pi * np.arange(nphi) / nphi
    pts, wts = [], []
    for ti, wi in zip(t, w):
        st = np.sqrt(1 - ti * ti)
        for p in phi:
            pts.append((st * np.cos(p), st * np.sin(p), ti))
            wts.append(wi * 2 * np.pi / nphi)
    return np.array(pts), np.array(wts)


def angular_checks():
    pts, wts = sphere_rule()
    c1 = np.sqrt(3 / (4 * np.pi))
    y00 = 1 / np.sqrt(4 * np.pi)
    Y1 = c1 * pts  # Y_1i at the points, columns i = x, y, z
    out = {}
    # (a) divergence of P(r) Y_1i r-hat-i structure: check at a radius with P(r) = r^2 e^-r by finite differences.
    r0, hh = 0.7, 1e-5
    def P(r): return r * r * np.exp(-r)
    def P1(r): return (2 * r - r * r) * np.exp(-r)
    u = np.array([0.3, -0.5, 0.81])
    u = u / np.linalg.norm(u)
    def field(xyz):
        r = np.linalg.norm(xyz)
        return P(r) * c1 * xyz / r  # vector with components P(r) Y_1i
    div = 0.0
    for i in range(3):
        e = np.zeros(3)
        e[i] = hh
        div += (field(r0 * u + e)[i] - field(r0 * u - e)[i]) / (2 * hh)
    out["a"] = div - np.sqrt(3) * (P1(r0) + 2 * P(r0) / r0) * y00
    # (b) sum_i Y_1i(1) d_i phi(2) with phi = R(r) Y00: d_i phi = R'(r) x_i/r Y00 -> compare with R' Y11_0.
    u2 = np.array([-0.2, 0.9, 0.1])
    u2 = u2 / np.linalg.norm(u2)
    lhs = np.sum(c1 * u * u2 * y00)          # per unit R'(r2)
    rhs = np.sum(c1 * u * c1 * u2) / np.sqrt(3)
    out["b"] = lhs - rhs
    # (c), (d), (e): double sphere integrals.
    cos12 = pts @ pts.T
    W2 = np.outer(wts, wts)
    Y11 = (Y1 @ Y1.T) / np.sqrt(3)
    out["c"] = np.sum(W2 * Y11 * cos12 * y00 * y00) - 1 / np.sqrt(3)
    out["d"] = np.sum(W2 * (Y1[:, 2][:, None] * y00) * cos12 * (y00 * Y1[:, 2][None, :])) - 1 / 3
    legendre = [np.ones_like(cos12), cos12, (3 * cos12 ** 2 - 1) / 2]
    for L in range(3):
        val = np.sum(W2 * (Y1[:, 2][:, None] ** 2) * y00 ** 2 * legendre[L])
        out[f"e(L={L})"] = val - (1 if L == 0 else 0)
    return out


def main():
    print("H2 run 7: code checks for bethe_log_1z.py (exploratory, D-003)")
    print("1. Daleckii-Krein first-order formula vs central finite difference (h = 1e-12, 40 digits):")
    for seed in (1, 2, 3):
        fd, f = dk_check(seed=seed)
        print(f"   seed {seed}: finite difference {mp.nstr(fd, 15)}  formula {mp.nstr(f, 15)}  diff {mp.nstr(fd - f, 3)}")
    fd, f = dk_check(seed=4, support={0, 2, 5})
    print(f"   v0 supported on 3 of 8 states: diff {mp.nstr(fd - f, 3)}")
    fd, f = dk_check(seed=1, wrong=True)
    print(f"   wrong variant (no divided differences): diff {mp.nstr(fd - f, 3)} (must be large)")
    print("2. Angular factors (sphere quadrature; residuals must be ~1e-10 or smaller):")
    for k, v in angular_checks().items():
        print(f"   ({k}) residual {v:.2e}")


if __name__ == "__main__":
    main()
