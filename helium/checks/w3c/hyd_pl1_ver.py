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

The closed forms at k = 0 (k0_split, SymPy, exact; NOTES.md section 33, item 4). Since G(0) P psi = -i R psi and
R.grad psi = -(1/2)(H - E) R^2 psi - 3 psi (grad = grad1 + grad2, R = r1 + r2; one electron: R = r),
    P_pwf(0) = -2 <dpsi_A|R.grad psi> + 2 <(Q - <Q>) psi|R.grad psi>,   <dpsi_A|R.grad psi> = (1/2) <(H_A - <H_A>) psi|R^2 psi>,
    P_ver(0) = <R psi|H_B - <H_B>|R psi> - 2 <Q_B psi|R.grad psi> - (1/2) <P^2>.
On 1s they give -3 Z^2/4 and -Z^2/2, run 3's two terms at k = 0, and the identity for <dpsi_A|R.grad psi> holds with
the exact dphi_A; <H_A> = <H_B> = -Z^4/8.

Run:  python helium/checks/w3c/hyd_pl1_ver.py [Z]     (prints k, k * second term, k * (P_ver - second term), control)
      python helium/checks/w3c/hyd_pl1_ver.py k0     (the exact k = 0 split)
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


def k0_split():
    """The k = 0 closed forms on hydrogen-like 1s, exactly in SymPy: a dict of the identity's two sides, <H_A>, <H_B>,
    P_pwf(0) and P_ver(0) as functions of Z."""
    import sympy as sp
    r, Z = sp.symbols("r Z", positive=True)
    E = -Z ** 2 / 2
    phi = sp.exp(-Z * r) * sp.sqrt(Z ** 3 / sp.pi)
    dphi = sp.diff(phi, r)

    def ip(g, h):
        return sp.simplify(sp.integrate(g * h * 4 * sp.pi * r ** 2, (r, 0, sp.oo)))

    def av(f):
        return ip(phi, f * phi)
    dA = -Z ** 2 / 2 * (sp.log(r) - av(sp.log(r))) * phi       # exact dphi_A (section 9)
    rgrad = r * dphi                                            # r.grad phi
    HA = (Z ** 2 / (4 * r ** 2) - (E + Z / r) ** 2 / 2) * phi      # H_A phi for one electron
    HAav = ip(phi, HA)
    lhs = ip(dA, rgrad)
    rhs = ip(HA - HAav * phi, r ** 2 * phi) / 2
    Q = -Z / (4 * r)
    pwf0 = sp.simplify(-2 * lhs + 2 * ip((Q - av(Q)) * phi, rgrad))
    # sum_a <x^a phi| p (1/r) p |x^a phi> = Int (3 phi^2 + 2 r phi phi' + r^2 phi'^2) / r
    prp = ip(1, (3 * phi ** 2 + 2 * r * phi * dphi + r ** 2 * dphi ** 2) / r)
    HBav = sp.simplify(-E ** 2 / 2 - E * Z / 2 * av(1 / r) - Z / 4 * ip(1, dphi ** 2 / r))
    RHBR = -E ** 2 / 2 * av(r ** 2) - E * Z / 2 * av(r) - Z / 4 * prp
    QB = -E / 2 - Z / (4 * r)
    ver0 = sp.simplify(RHBR - HBav * av(r ** 2) - 2 * ip(QB * phi, rgrad) - Z ** 2 / 2)
    return {"lhs": sp.simplify(lhs), "rhs": sp.simplify(rhs), "HA": HAav, "HB": HBav, "Ppwf0": pwf0, "Pver0": ver0}


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "k0":
        for key, val in k0_split().items():
            print(f"{key:6s} {val}")
        return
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
