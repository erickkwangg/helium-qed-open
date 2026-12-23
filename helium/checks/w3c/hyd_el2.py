"""W3c (blind checker), run 1: E_L2 of a hydrogen-like 1s state from hyd_pl2.py's P_L2(k). One electron only.

THE ESTIMATOR AND ITS u ARE FIXED HERE, BEFORE ANY VALUE OF E_L2 EXISTS (run 1, rule H-E2). Pushed before the
first application; the script's output is stored as hyd_el2_output.txt.

Definition (YPP18 = arXiv:1808.00806v3, `eqL2`), in units of alpha^7 m (YPP18 drops the prefactor):

    E_L2 = (4/3pi) I2,   I2 = int_0^inf dk [ k P_L2(k) - A2 - B2/sqrt(k) - (C2 ln k + D2)/k theta(k - 1) ],

with A2 = 5Z^4/2, B2 = -4 sqrt(2) Z^5, C2 = 2 Z^6 (hyd_pl2.exact) and D2 = Z^6 (9 - 10 ln 2 - 4 ln Z) (hyd_d2.py,
YPP18 appendix B as read for one electron; the rows agree with it to 1e-5, NOTES.md section 4). k in atomic units,
so the theta(k - 1) is at k = 1 hartree for every Z.

Estimator (rule H-E2):
  I2 = Q1 + Q2 + T, on the ladder L96 = (96, 0.01 Z, 1.22) of hyd_pl2 (the largest of run 1), 60 digits:
  Q1 = int_0^1 (k P_L2 - A2) dk - 2 B2, Gauss-Legendre with N1 = 40 nodes in k on [0, 1] (the integrand is
       smooth there: no state of the l = 1 family lies below the 1s level, so P_L2 has no pole for k >= 0);
  Q2 = int_1^K R(k) dk, R = k P_L2 - A2 - B2/sqrt(k) - (C2 ln k + D2)/k, K = 10^5 Z^2, in u = ln k, Gauss-Legendre
       with N2 = 24 nodes on each of the intervals [1, Z^2] (only if Z > 1) and Z^2 [10^j, 10^(j+1)], j = 0..4;
  T  = int_K^inf R dk with R = (e ln k + f) k^-3/2 + (g ln k + h) k^-2, its coefficients from a least-squares fit
       of k R(k) = (e ln k + f) k^-1/2 + (g ln k + h) k^-1 on k = 10^(m/4) Z^2, m = 12..20 (D2 fixed at the value
       above), integrated in closed form:  2 K^-1/2 (e (ln K + 2) + f) + K^-1 (g (ln K + 1) + h).
  E_L2 = (4/3pi) I2.

u (rule H-E2; terms added linearly, as PREREGISTRATION.md section 2 says for numerical estimates):
  u_basis = 2 |I2(L96) - I2(L72)|, L72 = (72, 0.02 Z, 1.3), the same estimator;
  u_quad  = |I2(N1 = 40, N2 = 24) - I2(N1 = 60, N2 = 36)| on L96;
  u_tail  = the larger of |T(K = 10^5) + Q2 - (T(K = 10^4.5) + Q2(K = 10^4.5))| (the tail moved inward by half a
            decade, its fit window m = 10..18) and |T|/10 (a floor for the model's form);
  u = (4/3pi)(u_basis + u_quad + u_tail).
Guards (the rule's value is reported only if all pass): P_L2(0) within 1e-12 of 5Z^2/4 on L96; the local slope of
(k P_L2 - A2 - B2/sqrt k) k against ln k between 10^4 and 10^5 Z^2 within 5e-3 of C2/Z^6 * Z^6; |T| < 1e-2 Z^6.

Scaling check (not part of the rule): with k = Z^2 kappa, I2(Z) = Z^6 [I2(1) + 2 C2(1) ln^2 Z - 2 D2(1) ln Z]
(the theta(k - 1) at k = 1 in atomic units; NOTES.md section 4). The script prints I2(2) both ways.

Run:  python helium/checks/w3c/hyd_el2.py      (Z = 1 and Z = 2; prints the rule's value, u and guards)
"""
import sys

import mpmath as mp

import hyd_pl2 as h

L96 = (96, "0.01", "1.22")
L72 = (72, "0.02", "1.3")


def gl(n):
    x, w = [], []
    # Gauss-Legendre nodes on [-1, 1] from mpmath's tanh-sinh-free routine
    for i in range(1, n + 1):
        r = mp.cos(mp.pi * (i - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), r
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * r * p1 - (j - 1) * p0) / j
            dp = n * (r * p1 - p0) / (r * r - 1)
            dr = p1 / dp
            r -= dr
            if abs(dr) < mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        x.append(r)
        w.append(2 / ((1 - r * r) * dp * dp))
    return x, w


def constants(Z):
    ex = h.exact(Z)
    Z = mp.mpf(Z)
    ex["D2"] = Z ** 6 * (9 - 10 * mp.log(2) - 4 * mp.log(Z))
    return ex


class Rows:
    def __init__(self, Z, ladder):
        self.Z = Z
        n, z0, g = ladder
        self.mats = h.build([q * Z for q in h.ladder(n, z0, g)], Z)
        self.ex = constants(Z)

    def kp(self, k):
        H, S, v, w = self.mats
        return mp.mpf(k) * h.pl2(H, S, v, w, self.Z, k)

    def R(self, k):
        ex = self.ex
        k = mp.mpf(k)
        return self.kp(k) - ex["A2"] - ex["B2"] / mp.sqrt(k) - (ex["C2"] * mp.log(k) + ex["D2"]) / k


def q1(rows, n1):
    x, w = gl(n1)
    s = 0
    for xi, wi in zip(x, w):
        k = (xi + 1) / 2
        s += wi / 2 * (rows.kp(k) - rows.ex["A2"])
    return s - 2 * rows.ex["B2"]


def q2(rows, n2, logK):
    Z = mp.mpf(rows.Z)
    edges = [mp.mpf(0)]
    if Z > 1:
        edges.append(mp.log(Z ** 2))
    j = 1
    base = mp.log(Z ** 2)
    while base + j * mp.log(10) < logK - mp.mpf(10) ** -20:
        edges.append(base + j * mp.log(10))
        j += 1
    edges.append(logK)
    x, w = gl(n2)
    s = 0
    for a, b in zip(edges[:-1], edges[1:]):
        for xi, wi in zip(x, w):
            u = (b - a) / 2 * xi + (a + b) / 2
            k = mp.exp(u)
            s += wi * (b - a) / 2 * rows.R(k) * k
    return s


def tail(rows, logK, m_lo, m_hi):
    Z = mp.mpf(rows.Z)
    A, b = [], []
    for m in range(m_lo, m_hi + 1):
        k = mp.mpf(10) ** (mp.mpf(m) / 4) * Z ** 2
        L = mp.log(k)
        A.append([L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
        b.append(k * rows.R(k))
    e, f, g, hh = mp.qr_solve(mp.matrix(A), mp.matrix(b))[0]
    K = mp.exp(logK)
    return 2 / mp.sqrt(K) * (e * (logK + 2) + f) + (g * (logK + 1) + hh) / K


def i2(rows, n1=40, n2=24, logK=None, window=(12, 20)):
    Z = mp.mpf(rows.Z)
    if logK is None:
        logK = mp.log(mp.mpf(10) ** 5 * Z ** 2)
    a = q1(rows, n1)
    b = q2(rows, n2, logK)
    t = tail(rows, logK, *window)
    return a + b + t, (a, b, t)


def rule(Z):
    mp.mp.dps = h.DPS
    r96 = Rows(Z, L96)
    r72 = Rows(Z, L72)
    Zm = mp.mpf(Z)
    val, parts = i2(r96)
    v72, _ = i2(r72)
    vq, _ = i2(r96, n1=60, n2=36)
    vin, _ = i2(r96, logK=mp.log(mp.mpf(10) ** mp.mpf("4.5") * Zm ** 2), window=(10, 18))
    u_basis = 2 * abs(val - v72)
    u_quad = abs(val - vq)
    u_tail = max(abs(val - vin), abs(parts[2]) / 10)
    pref = 4 / (3 * mp.pi)
    # guards
    H, S, v, w = r96.mats
    g1 = abs(h.pl2(H, S, v, w, Z, 0) - 5 * Zm ** 2 / 4) < mp.mpf("1e-12")
    sl = h.slopes(H, S, v, w, Z, [4, 5])[0][2]
    g2 = abs(sl - r96.ex["C2"]) < mp.mpf("5e-3") * Zm ** 6
    g3 = abs(parts[2]) < mp.mpf("1e-2") * Zm ** 6
    return {"Z": Z, "I2": val, "parts": parts, "I2_L72": v72, "I2_quad": vq, "I2_inward": vin,
            "u_terms": (u_basis, u_quad, u_tail), "E_L2": pref * val, "u": pref * (u_basis + u_quad + u_tail),
            "guards": (g1, g2, g3), "slope": sl}


def main():
    from multiprocessing import Pool
    with Pool(2) as pool:                     # Z = 1 and Z = 2 side by side (one thread each)
        results = pool.map(rule, [1, 2])
    out = {}
    for res in results:
        Z = res["Z"]
        out[Z] = res
        a, b, t = res["parts"]
        print(f"Z = {Z}: I2 = {mp.nstr(res['I2'], 14)}  (Q1 = {mp.nstr(a, 12)}, Q2 = {mp.nstr(b, 12)}, T = {mp.nstr(t, 6)})")
        print(f"   L72: {mp.nstr(res['I2_L72'], 14)};  more nodes: {mp.nstr(res['I2_quad'], 14)};  "
              f"tail from 10^4.5: {mp.nstr(res['I2_inward'], 14)}")
        ub, uq, ut = res["u_terms"]
        print(f"   u terms (in I2): basis {mp.nstr(ub, 3)}, quadrature {mp.nstr(uq, 3)}, tail {mp.nstr(ut, 3)}")
        print(f"   guards: P_L2(0) {res['guards'][0]}, slope {mp.nstr(res['slope'], 8)} {res['guards'][1]}, "
              f"|T| {res['guards'][2]}")
        print(f"   E_L2(1s, Z = {Z}) = {mp.nstr(res['E_L2'], 12)}  u = {mp.nstr(res['u'], 3)}  (alpha^7 m; an estimate)")
    i1 = out[1]["I2"]
    pred = 2 ** 6 * (i1 + 2 * 2 * mp.log(2) ** 2 - 2 * (9 - 10 * mp.log(2)) * mp.log(2))
    print(f"scaling check: I2(Z = 2) = {mp.nstr(out[2]['I2'], 14)}; from I2(1): {mp.nstr(pred, 14)}; "
          f"difference {mp.nstr(out[2]['I2'] - pred, 3)}")


if __name__ == "__main__":
    sys.exit(main())
