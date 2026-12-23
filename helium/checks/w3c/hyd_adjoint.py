"""W3c run 10: the steep ladders' error law, c0 sqrt(k)/kappa_max (NOTES.md section 18), in the one-electron model, and
a test of its suggested cause (blind; one electron, no helium number).

Cause suggested in section 18: the adjoint solution (E - H - k)^-1 dj phi tends to a constant times r-hat at the nucleus
(dj phi goes as r-hat/r^2 there), which l = 1 functions r^a exp(-zeta r) Y_1 with a >= 1 (the one-electron form of
x1 r1^a', a' >= 0) can follow only down to r of about 1/zeta_max. If so, (1) truncating hyd_pl2's 96-function ladder at
zeta_max must give the same law, rows off by c sqrt(k)/zeta_max for sqrt(2k) << zeta_max, steps in the ratio of the
zeta_max; and (2) adding a few functions with a = 0, r^0 exp(-zeta r) Y_1 (a constant times r-hat at the nucleus, the
analogue of x1/r1), with moderate zeta, must remove most of it. Three sets of a = 0 functions are tried; the first
contains zeta = Z, so it holds p phi exactly, and the other two do not.

Matrix elements for f_a = r^a exp(-zeta r) in the l = 1 channel, s = zeta_a + zeta_b, all exact closed forms:
    S = (a+b+2)!/s^(a+b+3),
    T = (1/2)[ab (a+b)!/s^(a+b+1) - (a zeta_b + b zeta_a)(a+b+1)!/s^(a+b+2) + zeta_a zeta_b (a+b+2)!/s^(a+b+3)
              + 2 (a+b)!/s^(a+b+1)],    V = -Z (a+b+1)!/s^(a+b+2),
and the source vectors of hyd_pl2 (p phi and dj phi on 1s, the same common factors), with t = zeta + Z:
    v_a = (a+2)!/t^(a+3),   w_a = Z a!/t^(a+1) + Z^2 (a+1)!/t^(a+2) - Z^3 (a+2)!/(2 t^(a+3)).
At a = 1 these are hyd_pl2.build's (checked to 1e-50 in main). P_L2 = 4 Z^4 w^T (H - (E - k) S)^-1 v, E = -Z^2/2.
Estimates on finite bases (mpmath, 60 digits).

Run:  python helium/checks/w3c/hyd_adjoint.py        (output: hyd_adjoint_output.txt)
"""
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hyd_pl2  # noqa: E402

KS = ("100", "1000", "10000", "100000", "1000000")
TRUNC = (68, 75, 82, 89)          # first n functions of the 96-function ladder; zeta_max grows by 1.22^7, about 4
A0S = (("0.5", "1", "2", "4"), ("0.7", "1.4", "2.8", "5.6"), ("3",))   # zetas of the added a = 0 functions; the second
# and third sets avoid zeta = Z, so p phi = i Z r-hat exp(-Z r) is not in the span (the first set contains it)


def build(funcs, Z):
    Z = mp.mpf(Z)
    n = len(funcs)
    S, H = mp.matrix(n, n), mp.matrix(n, n)
    f = mp.factorial
    for i, (a, za) in enumerate(funcs):
        for j, (b, zb) in enumerate(funcs):
            s = za + zb
            S[i, j] = f(a + b + 2) / s ** (a + b + 3)
            T = (a * b * f(a + b) / s ** (a + b + 1) - (a * zb + b * za) * f(a + b + 1) / s ** (a + b + 2)
                 + za * zb * f(a + b + 2) / s ** (a + b + 3) + 2 * f(a + b) / s ** (a + b + 1)) / 2
            H[i, j] = T - Z * f(a + b + 1) / s ** (a + b + 2)
    v = mp.matrix([f(a + 2) / (z + Z) ** (a + 3) for a, z in funcs])
    w = mp.matrix([Z * f(a) / (z + Z) ** (a + 1) + Z ** 2 * f(a + 1) / (z + Z) ** (a + 2)
                   - Z ** 3 * f(a + 2) / (2 * (z + Z) ** (a + 3)) for a, z in funcs])
    return H, S, v, w


def kp(mats, Z, k):
    H, S, v, w = mats
    return mp.mpf(k) * hyd_pl2.pl2(H, S, v, w, Z, k)


def limit(mats, Z):
    """The basis's own k -> infinity limit, 4 Z^4 w^T S^-1 v (exact: 5 Z^4/2)."""
    H, S, v, w = mats
    x = mp.lu_solve(S, v)
    return 4 * mp.mpf(Z) ** 4 * sum(w[i] * x[i] for i in range(len(x)))


def main():
    mp.mp.dps = 60
    Z = 1
    n, z0, g = hyd_pl2.LADDERS[2]
    lad = hyd_pl2.ladder(n, z0, g)
    H0, S0, v0, w0 = hyd_pl2.build(lad, Z)
    H1, S1, v1, w1 = build([(1, z) for z in lad], Z)
    dev = max(abs(x - y) for M, N in ((H0, H1), (S0, S1)) for x, y in zip(M, N))
    dev = max(dev, max(abs(x - y) for x, y in zip(v0, v1)), max(abs(x - y) for x, y in zip(w0, w1)))
    print(__doc__.split("Run:")[0].strip())
    print()
    print(f"check: build with a = 1 against hyd_pl2.build on the 96-function ladder, largest difference {mp.nstr(dev, 3)}")
    full = (H1, S1, v1, w1)
    ref = {k: kp(full, Z, k) for k in KS}
    print(f"exact 1s, Z = 1; rows of the full ladder (zeta_max {mp.nstr(lad[-1], 3)}) as the reference")
    rows = {}
    for extra in ((),) + A0S:
        tag = "a = 1 only" if not extra else f"plus a = 0 functions, zeta = {', '.join(extra)}"
        print()
        print(f"truncated ladders, {tag}: kP(truncated) - kP(full ladder), and the basis's own limit minus 5/2")
        for m in TRUNC:
            funcs = [(1, z) for z in lad[:m]] + [(0, mp.mpf(z)) for z in extra]
            mats = build(funcs, Z)
            rows[(extra, m)] = {k: kp(mats, Z, k) - ref[k] for k in KS}
            lim = limit(mats, Z) - mp.mpf(5) / 2
            print(f"  n {m} (zeta_max {mp.nstr(lad[m - 1], 4)}), limit - 5/2 {mp.nstr(lim, 4)}: " + "  ".join(
                f"k {k}: {mp.nstr(rows[(extra, m)][k], 4)} (/sqrt k {mp.nstr(rows[(extra, m)][k] / mp.sqrt(k), 4)})"
                for k in KS))
        print("  ratio of successive truncation errors (n to n + 7), by k:")
        for m1, m2 in zip(TRUNC, TRUNC[1:]):
            print(f"    {m1} / {m2}: " + "  ".join(
                f"k {k}: {mp.nstr(rows[(extra, m1)][k] / rows[(extra, m2)][k], 4)}" for k in KS))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
