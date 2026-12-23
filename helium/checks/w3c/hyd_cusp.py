"""W3c run 6: which cusp do the large-k constants of P_L2 follow? A one-electron model (no helium number).

psi = (c^3/pi)^(1/2) exp(-c r) in the potential V = -Z/r with c != Z: a trial function whose electron-nucleus cusp c
misses Kato's value Z, as a variational helium psi does slightly (he_d2.cusp_ratio). With E = <psi|H|psi> = c^2/2 - Z c,
P_L2(k) = <delta_j psi| (E - H - k)^-1 |p psi> on hyd_pl2.py's l = 1 ladders: the source vectors are hyd_pl2's with
Z -> c (p psi = i c (r^a/r) psi, delta_j psi = -i N (r^a/r) exp(-c r) [c/r^2 + c^2/r - c^3/2]), the matrices keep Z:

    P_L2(k) = 4 c^4 w^T (T + V_Z + (k - E) S)^-1 v,   v_i = 6/s^4,  w_i = c/s^2 + 2 c^2/s^3 - 3 c^3/s^4,  s = zeta_i + c.

k P_L2 -> A = <p^4>/2 = 5 c^4/2 (psi's own; YPP18's A2 with Z -> c). The question is B: the rows' (k P - A) sqrt(k) at large
k against appendix B's B2 = -sqrt(2) Z^2 <4 pi delta(r)> = -4 sqrt(2) Z^2 c^3 evaluated on psi, and against the same with
Z^2 -> Z c and Z^2 -> c^2. An estimate on a finite basis (mpmath, 60 digits).

Run:  python helium/checks/w3c/hyd_cusp.py [C] [Z]      (rows at one c)
      python helium/checks/w3c/hyd_cusp.py fit           (the fits of hyd_cusp_output.txt)
"""
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hyd_pl2  # noqa: E402

mp.mp.dps = 60


def build(zetas, Z, c):
    H, S, _, _ = hyd_pl2.build(zetas, Z)
    c = mp.mpf(c)
    v = mp.matrix([6 / (z + c) ** 4 for z in zetas])
    w = mp.matrix([c / (z + c) ** 2 + 2 * c ** 2 / (z + c) ** 3 - 3 * c ** 3 / (z + c) ** 4 for z in zetas])
    return H, S, v, w


def kp(H, S, v, w, Z, c, k):
    Z, c, k = mp.mpf(Z), mp.mpf(c), mp.mpf(k)
    E = c ** 2 / 2 - Z * c
    x = mp.lu_solve(H + (k - E) * S, v)
    return k * 4 * c ** 4 * sum(w[i] * x[i] for i in range(len(x)))


def main(c, Z):
    c, Z = mp.mpf(c), mp.mpf(Z)
    A = 5 * c ** 4 / 2
    cands = {"Z^2 (appendix B on psi)": -4 * mp.sqrt(2) * Z ** 2 * c ** 3, "Z c": -4 * mp.sqrt(2) * Z * c ** 4,
             "c^2": -4 * mp.sqrt(2) * c ** 5}
    print(f"c = {c}, Z = {Z}; A = 5c^4/2 = {mp.nstr(A, 12)}; B candidates:",
          ", ".join(f"{key} {mp.nstr(val, 8)}" for key, val in cands.items()))
    for (n, z0, g) in hyd_pl2.LADDERS[1:]:
        zetas = [zz * max(Z, c) for zz in hyd_pl2.ladder(n, z0, g)]
        H, S, v, w = build(zetas, Z, c)
        print(f"ladder n = {n}:")
        for e in (2, 3, 4, 5, 6, 7):
            k = mp.mpf(10) ** e
            val = kp(H, S, v, w, Z, c, k)
            print(f"  k 1e{e}  kP {mp.nstr(val, 14)}  (kP - A) sqrt(k) {mp.nstr((val - A) * mp.sqrt(k), 10)}")


def fit_b(c, Z):
    """B, C, D of (k P - A) sqrt(k) = B + (C ln k + D)/sqrt(k) through k = 10^6, 10^6.5, 10^7 (and B through 10^5 to 10^6)
    on the 96-function ladder, against -4 sqrt(2) c^5 (= -sqrt(2) c^2 <4 pi delta>) and appendix B's -4 sqrt(2) Z^2 c^3."""
    c_, Z_ = mp.mpf(c), mp.mpf(Z)
    A = 5 * c_ ** 4 / 2
    n, z0, g = hyd_pl2.LADDERS[2]
    zetas = [zz * max(Z_, c_) for zz in hyd_pl2.ladder(n, z0, g)]
    H, S, v, w = build(zetas, Z_, c_)
    ks = [mp.mpf(10) ** e for e in (5, 5.5, 6, 6.5, 7)]
    rows = [(kp(H, S, v, w, Z_, c_, k) - A) * mp.sqrt(k) for k in ks]
    sols = []
    for sel in (ks[2:], ks[:3]):
        M = mp.matrix([[1, mp.log(k) / mp.sqrt(k), 1 / mp.sqrt(k)] for k in sel])
        sols.append(mp.lu_solve(M, mp.matrix([rows[ks.index(k)] for k in sel])))
    B, C, D = sols[0]
    own, appb = -4 * mp.sqrt(2) * c_ ** 5, -4 * mp.sqrt(2) * Z_ ** 2 * c_ ** 3
    print(f"c {c} Z {Z}: fitted B {mp.nstr(B, 10)} (window 1e5-1e6: {mp.nstr(sols[1][0], 10)}); C {mp.nstr(C, 6)};  "
          f"-sqrt2 c^2 <4 pi d> {mp.nstr(own, 10)} (B/that - 1 = {mp.nstr(B / own - 1, 2)});  "
          f"appendix B on psi {mp.nstr(appb, 10)} (B/that - 1 = {mp.nstr(B / appb - 1, 3)})")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "fit":
        for c, Z in (("1", "1"), ("1.1", "1"), ("0.95", "1"), ("2.0004", "2")):
            fit_b(c, Z)
        sys.exit()
    main(sys.argv[1] if len(sys.argv) > 1 else "1.1", sys.argv[2] if len(sys.argv) > 2 else "1")
