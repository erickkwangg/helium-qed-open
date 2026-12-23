"""W3c run 22: YPP18's printed P_ver (arXiv:1808.00806v3, source lines 383 to 401) tested on hydrogen-like 1s against
run 3's direct second term of P_L1 (hyd_pl1.py). One electron only; no helium number, no value of E_L1.

P_ver is the regularized form of the second term of `eqL12`, <P G [H4 - <H4>] G P>, G = (E - H - k)^-1:
    P_ver(k) = <chi| H_B - 2 k Q_B - k^2/2 - <H_B> |chi> - <[2 P Q_B + k P] G P> - (1/2) <P^2>,   chi = G P phi,
with YPP18's H_B and Q_B (he_pl1_ops.py checks identity (B) behind it in SymPy). For one electron (drop electron 2
and the e-e distance r; then (E - V)(E - 1/r) -> (E - V) E):
    H_B = -(1/2) E (E + Z/r) - (Z/4) p (1/r) p,      Q_B = -E/2 - Z/(4 r),      <H_B> = -Z^4/8 = E4 on 1s.
So the bracket is M = -(Z/4) p (1/r) p + (Z/2)(k - E)/r - (E - k)^2/2 - <H_B>. The k-dependent terms (-2 k Q_B,
-k^2/2 and k P) vanish at k = 0, so the helium guard P_L1(0) (he_pl1_ops.py) cannot test them; this file does.

On hyd_pl1.py's l = 1 ladders (chi_i^a = x^a exp(-zeta_i r); per-component matrices without 4 pi/3; s = zeta_i +
zeta_j, or zeta_i + Z for source vectors), with x = (T + V + (k - E) S)^-1 v, chi = -i Z N sum x_i chi_i,
|Z N|^2 4 pi = 4 Z^5 (hyd_pl1.py's conventions):
    <chi_i|1/r|chi_j> = 6/s^4,   <chi_i|p (1/r) p|chi_j> = 1/s^2 + 6 zeta_i zeta_j/s^4   (derived in the test, SymPy),
    <P phi|Q_B|chi> = -4 Z^5 sum_i x_i [-(E/2) 6/s_i^4 - (Z/4) 2/s_i^3],   <P phi|chi> = -4 Z^5 v.x,   <P^2> = Z^2,
    P_ver(k) = 4 Z^5 x^T M x - 2 <P phi|Q_B|chi> - k <P phi|chi> - Z^2/2.
The exact second term is the same function of k, so on a basis that follows chi the two agree to the basis error.
Run 3's direct form (-p^4/8 + Z^4/8 on chi) and its equation-of-motion form agree to 2.5e-12 in k P_L1 up to k = 1e7
on n = 96 (NOTES.md section 9). Control: the sign of -2 k Q_B flipped.

Run:  python helium/checks/w3c/hyd_pl1_ver.py [Z]     (prints k, k * second term, k * (P_ver - second term), control)
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import hyd_pl1  # noqa: E402

KS = ["0", "0.01", "0.1", "1", "10", "100", "1e3", "1e4", "1e5", "1e6", "1e7"]


class Ver:
    """P_ver(k) on one of hyd_pl1.py's ladders, beside run 3's direct second term on the same solve."""

    def __init__(self, Z, lad):
        self.rows = hyd_pl1.Rows(Z, lad)
        z = self.rows.zetas
        n = len(z)
        Zm = mp.mpf(Z)
        self.R1 = mp.matrix(n, n)
        self.PRP = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                s = z[i] + z[j]
                self.R1[i, j] = 6 / s ** 4
                self.PRP[i, j] = 1 / s ** 2 + 6 * z[i] * z[j] / s ** 4
        self.w0 = [6 / (zi + Zm) ** 4 for zi in z]          # <(x/r) e^(-Z r)| chi_i>
        self.w1 = [2 / (zi + Zm) ** 3 for zi in z]          # <(x/r) e^(-Z r)| 1/r |chi_i>

    def ver(self, k, x=None, sign=1):
        """P_ver(k); sign = -1 flips -2 k Q_B (the control)."""
        R = self.rows
        Z = mp.mpf(R.Z)
        E = -Z ** 2 / 2
        k = mp.mpf(k)
        if x is None:
            x = R.solve(k)
        n = len(x)
        HB_av = -Z ** 4 / 8
        M = (-Z / 4) * self.PRP + (-E * Z / 2 + sign * k * Z / 2) * self.R1 \
            + (-E ** 2 / 2 + sign * k * E - k ** 2 / 2 - HB_av) * R.S
        Mx = M * x
        quad = 4 * Z ** 5 * sum(x[i] * Mx[i] for i in range(n))
        pqc = -4 * Z ** 5 * sum(x[i] * (-E / 2 * self.w0[i] - Z / 4 * self.w1[i]) for i in range(n))
        pc = -4 * Z ** 5 * sum(x[i] * R.v[i] for i in range(n))
        return quad - 2 * pqc - k * pc - Z ** 2 / 2

    def compare(self, k):
        """(second term, P_ver, P_ver with the control's sign), all from one solve."""
        x = self.rows.solve(k)
        _, t2 = self.rows.parts(k, x)
        return t2, self.ver(k, x), self.ver(k, x, sign=-1)


def main():
    Z = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    mp.mp.dps = hyd_pl1.DPS
    print(f"Z = {Z}; YPP18's P_ver against run 3's direct second term of P_L1 (hyd_pl1.py), k in units of Z^2")
    for lad in hyd_pl1.LADDERS:
        v = Ver(Z, lad)
        print(f"ladder n = {lad[0]} (z0 {lad[1]}, ratio {lad[2]})")
        for ks in KS:
            k = mp.mpf(ks) * Z ** 2
            t2, pv, ctl = v.compare(k)
            kk = k if k > 0 else 1
            print(f"  k {ks:>5s}   k*second {mp.nstr(kk * t2, 14):>22s}   k*(P_ver - second) {mp.nstr(kk * (pv - t2), 3):>10s}"
                  f"   control k*(.) {mp.nstr(kk * (ctl - t2), 3):>10s}")


if __name__ == "__main__":
    main()
