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


class TrialA(Trial):
    """T_A for the trial function: delta phi_A = (E - H)'^-1 (H_A - <H_A>) phi by the bordered solve of he_ea.py, with
    he_ea's H_A for one electron, H_A = -(1/2)(E - V)^2 - (Z/4)(r/r^3).grad, on the s-wave ladder e^(-z_i r) (the same
    zetas as the l = 1 ladder). H_A phi = [-E^2/2 - E Z/r + (Z zeta/4 - Z^2/2)/r^2] phi, so near the nucleus the source's
    1/r^2 coefficient is -(Z^2/2) psi0 - (Z/4) psi1 (psi1 = -zeta psi0). Integrals with all factors (s = z_i + zeta):
        S_ij = 8 pi/(z_i + z_j)^3, H_ij = 4 pi z_i z_j/(z_i + z_j)^3 - 4 pi Z/(z_i + z_j)^2, s_i = <e^(-z_i r)|phi> = 8 pi N/s^3,
        b_i = 4 pi N [(-E^2/2 - <H_A>) 2/s^3 - E Z/s^2 + (Z zeta/4 - Z^2/2)/s],
        <H_A> = -E^2/2 - E Z zeta + (Z zeta/4 - Z^2/2) 2 zeta^2,
        [E S - H, s; s^T, 0] [c; lam] = [b; 0];
    then <chi_j^a | p^a delta phi_A> = i (4 pi/3) d_j, d_j = sum_i c_i z_i 6/(z_j + z_i)^4, and
        T_A(k) = 2 <P delta phi_A | (E - H - k)^-1 | P phi> = -8 pi zeta N d.x,   A_A = -2 <grad delta phi_A|grad phi>
               = -2 sum_i c_i N z_i zeta 8 pi/(z_i + zeta)^3 (psi's own, from the same delta phi_A).
    For zeta = Z, delta phi_A = -(Z^2/2)(ln r - <ln r>) phi (NOTES.md section 9) and A_A = -Z^4 (section 40)."""

    def __init__(self, Z, zeta, lad=h.LADDERS[2]):
        super().__init__(Z, zeta, lad)
        Zm, zt, E = self.Z, self.zeta, self.E
        N = mp.sqrt(zt ** 3 / mp.pi)
        self.N = N
        z = self.zetas
        n = len(z)
        HA = -E ** 2 / 2 - E * Zm * zt + (Zm * zt / 4 - Zm ** 2 / 2) * 2 * zt ** 2
        M = mp.matrix(n + 1, n + 1)
        rhs = mp.matrix(n + 1, 1)
        for i in range(n):
            for j in range(n):
                a = z[i] + z[j]
                M[i, j] = E * 8 * mp.pi / a ** 3 - (4 * mp.pi * z[i] * z[j] / a ** 3 - 4 * mp.pi * Zm / a ** 2)
            si = z[i] + zt
            M[i, n] = M[n, i] = 8 * mp.pi * N / si ** 3
            rhs[i] = 4 * mp.pi * N * ((-E ** 2 / 2 - HA) * 2 / si ** 3 - E * Zm / si ** 2 + (Zm * zt / 4 - Zm ** 2 / 2) / si)
        sol = mp.lu_solve(M, rhs)
        self.c = [sol[i] for i in range(n)]
        self.d = mp.matrix([sum(self.c[i] * z[i] * 6 / (z[j] + z[i]) ** 4 for i in range(n)) for j in range(n)])
        self.A_A = -2 * sum(self.c[i] * N * z[i] * zt * 8 * mp.pi / (z[i] + zt) ** 3 for i in range(n))
        self.HA = HA

    def ta(self, k):
        k = mp.mpf(k)
        x = mp.lu_solve(self.H + (k - self.E) * self.S, self.v)
        return -8 * mp.pi * self.zeta * self.N * sum(self.d[i] * x[i] for i in range(len(x)))


def run_a(Z, zeta):
    t = TrialA(Z, zeta)
    ks = [mp.mpf(10) ** (mp.mpf(m) / 4) * mp.mpf(Z) ** 2 for m in range(16, 29)]
    ra = [k * t.ta(k) - t.A_A for k in ks]
    sa, rms = fit_b(ks, ra)
    B1 = mp.sqrt(2) * mp.mpf(Z) ** 2 * t.zeta ** 3
    C1 = mp.mpf(Z) ** 3 * t.zeta ** 3
    x = t.zeta / Z
    return {"A_A": t.A_A, "B": sa[0] / B1, "C": sa[1] / C1, "rms": rms, "T_A(0)": t.ta(0), "x": x,
            "model": 2 * x * (2 - x), "if_psi0": 2 * x, "if_psi1": 2 * x ** 2}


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


def main_a():
    mp.mp.dps = h.DPS
    Z = 1
    print("\nT_A of the same trial functions (delta phi_A by he_ea's H_A and bordered solve on the s-wave ladder; fits of "
          "k T_A - A_A on k = 1e4 .. 1e7, A_A psi's own):")
    for zeta in ("1", "0.9", "1.1"):
        r = run_a(Z, mp.mpf(zeta))
        print(f"  zeta/Z = {zeta}: A_A = {mp.nstr(r['A_A'], 12)} (exact at zeta = Z: -Z^4);  T_A(0) = {mp.nstr(r['T_A(0)'], 10)};  "
              f"B/B_1 = {mp.nstr(r['B'], 3)};  C_A/C_1 = {mp.nstr(r['C'], 7)} (model x(2 - x) times 2 = {mp.nstr(r['model'], 6)}; "
              f"if the log followed psi0 only: {mp.nstr(r['if_psi0'], 4)}, psi1 only: {mp.nstr(r['if_psi1'], 4)});  rms "
              f"{mp.nstr(r['rms'], 2)}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["ta"]:
        main_a()
    else:
        main()
