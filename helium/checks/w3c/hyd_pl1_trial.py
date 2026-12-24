"""W3c run 31: the 1/sqrt(k) terms of T_Q and P_ver for one-electron trial functions phi = N e^(-zeta r), zeta != Z, in
V = -Z/r: a test of he_pl1_bown.py's model off Kato's point (NOTES.md section 42). One electron only; no helium number.

The model says, per electron, B_Q / B_1 = -2 psi1/(Z psi0) and B_ver / B_1 = -psi1^2/(Z psi0)^2 with B_1 = sqrt2 Z^2 pi psi0^2;
for phi: psi0^2 = N^2 = zeta^3/pi and psi1 = -zeta psi0, so B_1 = sqrt2 Z^2 zeta^3, B_Q/B_1 = 2 zeta/Z, B_ver/B_1 = -zeta^2/Z^2.
The printed formula's reading, B_ver = -B_1 for any phi, would give -1. T_A has no 1/sqrt(k) term (section 40) and needs
phi's perturbed function, so it is not computed here.

Rows on run 3's ladder L96 (hyd_pl1.LADDERS[2], zeta_i = 0.01 Z 1.22^i, 60 digits), with the true H (hyd_pl1.build) and
E = <H> = zeta^2/2 - Z zeta. Per component, without the factor 4 pi/3 (s = zeta_i + zeta):
    <chi_i^a | p^a phi>               =  i zeta N v_i,           v_i = 6/s^4,
    <chi_i^a | p^a (Q - <Q>) phi>     = -i (Z N/4) q_i,         q_i = 1/s^2 + 2 zeta/s^3 - 6 zeta^2/s^4,
from Q = -Z/(4 r), <Q> = -Z zeta/4 and p^a [(1/r - zeta) e^(-zeta r)] = i (x^a/r)(1/r^2 + zeta/r - zeta^2) e^(-zeta r). With
x = (H + (k - E) S)^-1 v:
    T_Q(k)   = -2 <P (Q - <Q>) phi | (E - H - k)^-1 | P phi> = -2 Z zeta^4 q.x,      A_Q = 2 <p (Q - <Q>) phi | p phi> = -Z zeta^3,
    P_ver(k) = <P phi | G [H4 - <H4>] G | P phi> = 4 zeta^5 x^T [-(1/8) P4 - <H4> S] x,  <H4> = -5 zeta^4/8 + Z zeta^3/2
(H4 = -p^4/8 on p waves; its delta function vanishes there). For zeta = Z these are hyd_pl1's terms (A_Q = -Z^4, section 40).
Fits: (k X - A_X) sqrt(k) = B + (C ln k + D)/sqrt(k) + (E ln k + F)/k on k = 10^(m/4) Z^2, m = 16 .. 28 (10^4 .. 10^7 Z^2).
The fits' C (of C ln k/k in k X) is printed too, against C_1 = Z^3 pi psi0^2 = Z^3 zeta^3: whether T_Q's -C_1 follows psi0^2
or the slope (the model has no C: it needs the Coulomb correction to the propagator).

Run:  python helium/checks/w3c/hyd_pl1_trial.py      (zeta/Z = 0.9, 1, 1.1 at Z = 1; about two minutes)
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import hyd_pl1 as h  # noqa: E402


class Trial:
    def __init__(self, Z, zeta, lad=h.LADDERS[2]):
        self.Z, self.zeta = mp.mpf(Z), mp.mpf(zeta)
        n, z0, g = lad
        self.zetas = [z * self.Z for z in h.ladder(n, z0, g)]
        self.H, self.S, self.P4, _, _ = h.build(self.zetas, Z)
        zt = self.zeta
        self.v = mp.matrix([6 / (z + zt) ** 4 for z in self.zetas])
        self.q = mp.matrix([1 / (z + zt) ** 2 + 2 * zt / (z + zt) ** 3 - 6 * zt ** 2 / (z + zt) ** 4 for z in self.zetas])
        self.E = zt ** 2 / 2 - self.Z * zt
        self.H4 = -5 * zt ** 4 / 8 + self.Z * zt ** 3 / 2
        self.O = -self.P4 / 8 - self.H4 * self.S
        self.A_Q = -self.Z * zt ** 3

    def parts(self, k):
        """(T_Q(k), P_ver(k))."""
        k = mp.mpf(k)
        x = mp.lu_solve(self.H + (k - self.E) * self.S, self.v)
        n = len(x)
        tq = -2 * self.Z * self.zeta ** 4 * sum(self.q[i] * x[i] for i in range(n))
        Ox = self.O * x
        pv = 4 * self.zeta ** 5 * sum(x[i] * Ox[i] for i in range(n))
        return tq, pv


def fit_b(ks, rs):
    """B, C, D, E, F of (k X - A) sqrt(k) = B + (C ln k + D)/sqrt(k) + (E ln k + F)/k, least squares."""
    A = mp.matrix([[1, mp.log(k) / mp.sqrt(k), 1 / mp.sqrt(k), mp.log(k) / k, 1 / k] for k in ks])
    y = mp.matrix([r * mp.sqrt(k) for k, r in zip(ks, rs)])
    sol, res = mp.qr_solve(A, y)
    return list(sol), res / mp.sqrt(len(ks))


def run(Z, zeta):
    t = Trial(Z, zeta)
    ks = [mp.mpf(10) ** (mp.mpf(m) / 4) * mp.mpf(Z) ** 2 for m in range(16, 29)]
    rq, rv = [], []
    for k in ks:
        tq, pv = t.parts(k)
        rq.append(k * tq - t.A_Q)
        rv.append(k * pv)
    B1 = mp.sqrt(2) * mp.mpf(Z) ** 2 * t.zeta ** 3
    sq, rmsq = fit_b(ks, rq)
    sv, rmsv = fit_b(ks, rv)
    t0 = t.parts(0)
    return {"B1": B1, "BQ": sq[0] / B1, "Bver": sv[0] / B1, "rmsQ": rmsq, "rmsV": rmsv, "CQ": sq[1], "Cver": sv[1],
            "k0": t0, "model_Q": 2 * t.zeta / Z, "model_ver": -(t.zeta / Z) ** 2}


def main():
    mp.mp.dps = h.DPS
    Z = 1
    print("one-electron trial functions phi = N e^(-zeta r) in -Z/r (Z = 1), ladder L96 at 60 digits; fits on k = 1e4 .. 1e7:")
    for zeta in ("1", "0.9", "1.1"):
        r = run(Z, mp.mpf(zeta))
        print(f"  zeta/Z = {zeta}: B_Q/B_1 = {mp.nstr(r['BQ'], 9)} (model 2 zeta/Z = {mp.nstr(r['model_Q'], 6)}, difference "
              f"{mp.nstr(r['BQ'] - r['model_Q'], 2)});  B_ver/B_1 = {mp.nstr(r['Bver'], 9)} (model -zeta^2/Z^2 = "
              f"{mp.nstr(r['model_ver'], 6)}, difference {mp.nstr(r['Bver'] - r['model_ver'], 2)}; the reading -1 misses by "
              f"{mp.nstr(r['Bver'] + 1, 3)});  sum {mp.nstr(r['BQ'] + r['Bver'], 9)} (model 1 - (1 - zeta/Z)^2 = "
              f"{mp.nstr(1 - (1 - mp.mpf(zeta)) ** 2, 6)});  rms {mp.nstr(r['rmsQ'], 2)}, {mp.nstr(r['rmsV'], 2)};  "
              f"T_Q(0), P_ver(0) = {mp.nstr(r['k0'][0], 10)}, {mp.nstr(r['k0'][1], 10)}")
        C1 = mp.mpf(Z) ** 3 * mp.mpf(zeta) ** 3           # C_1 = Z^3 pi psi0^2 per electron (appendix A)
        print(f"      C of the same fits (B free): C_Q/C_1 = {mp.nstr(r['CQ'] / C1, 7)}, C_ver/C_1 = {mp.nstr(r['Cver'] / C1, 4)} "
              f"(section 40 at zeta = Z: -1 and 0; -1 times zeta/Z would be {mp.nstr(-mp.mpf(zeta), 4)})")


if __name__ == "__main__":
    main()
