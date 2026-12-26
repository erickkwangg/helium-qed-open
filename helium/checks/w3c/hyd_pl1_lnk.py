"""W3c (blind checker), run 80: how the ln k/k^2 term of P_L1 splits among its parts for a hydrogen-like 1s state, on
run 3's exact one-electron rows (hyd_pl1.py; NOTES.md section 96). One electron only, no helium number; fits of rows on
a finite basis are estimates.

Run 3 writes dphi = g phi, g = Z/(4 r) - (Z^2/2) ln r + c0, as dphi = -(Q - <Q>) phi + dphi_A with Q = -Z/(4 r) and
dphi_A = -(Z^2/2)(ln r - <ln r>) phi, and P_L1(k) = 8 Z^4 y.x + 4 Z^5 x^T O x (P_pwf, then P_ver). Its source y splits
the same way, with p^a (g phi) = -i N (x^a/r) e^(-Z r) (g' - Z g) and the integrals Int r^3 e^(-s r) [...] dr:

    y_A = -Z^2/s^3 + (3 Z^3/s^4)(11/6 - gamma - ln s) - 6 Z c_A/s^4,   c_A = (Z^2/2)(3/2 - gamma - ln 2Z) = (Z^2/2)<ln r>,
    y_Q = -Z/(4 s^2) - Z^2/(2 s^3) - 6 Z c_Q/s^4,                       c_Q = -Z^2/4 = -<Z/(4 r)>,

y_A + y_Q = y (checked). Section 96 found that in helium the delta psi_A part alone carries c ln k/k^2 with
c = 2 C1, C1 = Z^3 <pi [delta3(r1) + delta3(r2)]> (appendix A), while the whole P_L1 carries C1 ln k/k^2 (run 3's tail
form). For one electron C1 = Z^6, so the prediction is: dphi_A's part 2 Z^6, the Q part and P_ver together -Z^6.

Each part's W(k) = k^2 P(k) is fitted on k = 10^(e/4) Z^2 by a k + b sqrt k + c ln k + d + (e ln k + f)/sqrt k
+ (g ln k + h)/k (least squares at DPS digits).

Run:  python helium/checks/w3c/hyd_pl1_lnk.py [Z ...]     (output hyd_pl1_lnk_output.txt)
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import hyd_pl1 as h1  # noqa: E402

WINDOWS = ((12, 28), (16, 32), (20, 36))           # e: k = 10^(e/4) Z^2, so 1e3 .. 1e7, 1e4 .. 1e8, 1e5 .. 1e9


def split_sources(zetas, Z):
    Z = mp.mpf(Z)
    cA = Z ** 2 / 2 * (mp.mpf(3) / 2 - mp.euler - mp.log(2 * Z))
    cQ = -Z ** 2 / 4
    yA, yQ = [], []
    for z in zetas:
        s = z + Z
        yA.append(-Z ** 2 / s ** 3 + 3 * Z ** 3 / s ** 4 * (mp.mpf(11) / 6 - mp.euler - mp.log(s)) - 6 * Z * cA / s ** 4)
        yQ.append(-Z / (4 * s ** 2) - Z ** 2 / (2 * s ** 3) - 6 * Z * cQ / s ** 4)
    return mp.matrix(yA), mp.matrix(yQ)


def part_rows(Z, lad=h1.LADDERS[-1], es=range(12, 37)):
    """{e: (k, P_A, P_Q, P_ver)} on run 3's ladder lad, and the largest |y_A + y_Q - y|."""
    r = h1.Rows(Z, lad)
    yA, yQ = split_sources(r.zetas, Z)
    gap = max(abs(yA[i] + yQ[i] - r.y[i]) for i in range(len(r.zetas)))
    Zm = mp.mpf(Z)
    out = {}
    for e in es:
        k = mp.mpf(10) ** (mp.mpf(e) / 4) * Zm ** 2
        x = r.solve(k)
        n = len(x)
        pa = 8 * Zm ** 4 * sum(yA[i] * x[i] for i in range(n))
        pq = 8 * Zm ** 4 * sum(yQ[i] * x[i] for i in range(n))
        _, pv = r.parts(k, x)
        out[e] = (k, pa, pq, pv)
    return out, gap


def fit_c(pts):
    """c of W = a k + b sqrt k + c ln k + d + (e ln k + f)/sqrt k + (g ln k + h)/k, and the largest residual."""
    basis = [lambda k: k, lambda k: mp.sqrt(k), lambda k: mp.log(k), lambda k: 1,
             lambda k: mp.log(k) / mp.sqrt(k), lambda k: 1 / mp.sqrt(k), lambda k: mp.log(k) / k, lambda k: 1 / k]
    A = mp.matrix([[g(k) for g in basis] for k, _ in pts])
    y = mp.matrix([w for _, w in pts])
    c = mp.qr_solve(A, y)[0]
    res = max(abs(sum(c[j] * basis[j](k) for j in range(len(basis))) - w) for k, w in pts)
    return c[2], c[0], res


def main(argv):
    mp.mp.dps = h1.DPS
    zs = [int(a) for a in argv] or [1, 2]
    print("W3c run 80: the ln k/k^2 coefficient c of P_L1's parts for hydrogen-like 1s on run 3's rows (ladder "
          f"{h1.LADDERS[-1]}); prediction: dphi_A's part 2 Z^6, the Q part plus P_ver -Z^6, the sum Z^6 = C1 "
          "(NOTES.md section 96). Fits of rows on a finite basis: estimates.", flush=True)
    for Z in zs:
        rows, gap = part_rows(Z)
        print(f"Z = {Z}: max |y_A + y_Q - y| = {mp.nstr(gap, 3)}; Z^6 = {Z ** 6}", flush=True)
        for lo, hi in WINDOWS:
            sel = [rows[e] for e in range(lo, hi + 1)]
            res = {}
            for name, f in (("dphi_A part", lambda t: t[1]), ("Q part", lambda t: t[2]), ("P_ver", lambda t: t[3]),
                            ("Q part + P_ver", lambda t: t[2] + t[3]), ("sum", lambda t: t[1] + t[2] + t[3])):
                res[name] = fit_c([(t[0], t[0] ** 2 * f(t)) for t in sel])
            print(f"   k = 1e{lo / 4:g} .. 1e{hi / 4:g} Z^2: " + "; ".join(
                f"{name} c/Z^6 {mp.nstr(c / mp.mpf(Z) ** 6, 8)} (A {mp.nstr(a, 6)}, residual {mp.nstr(r_, 2)})"
                for name, (c, a, r_) in res.items()), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
