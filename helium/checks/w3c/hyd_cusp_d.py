"""W3c run 7: does the large-k constant D of P_L2 follow the trial function too? The one-electron model of hyd_cusp.py
(psi = exp(-c r) in V = -Z/r, E = <H> = c^2/2 - Z c, the 96-function l = 1 ladder, mpmath at 60 digits). No helium number.

With psi's own A = 5c^4/2 (exact), B = -4 sqrt(2) c^5 (derived, NOTES.md section 15) and C = 2 Z c^5 ((Z c^2/2) <4 pi delta>,
run 6's fit), the rows give D by a least-squares fit of
    k P - A - B/sqrt(k) - C ln k / k = D/k + (E1 + F ln k)/k^(3/2) + (G + H ln k)/k^2
on k = 10^(j/2), j = 6..14. Against it: appendix B's D2 read for one electron (hyd_d2.py) evaluated on psi,
    D_f = -(E/2 - Z^2 (5 - 3 ln 2)/2) 4 Z c^3 + 2 Z^2 E c^2 - 4 Z^3 c^3 ln(2c) - Z^2 c^4,
from <4 pi delta> = 4c^3, <r^-2> = 2c^2, <r^-3>_reg = -4c^3 ln(2c) (hyd_d2.py with Z -> c), <p (Z^2/r^2) p> = 2 Z^2 c^4.
At c = Z it is Z^6 (9 - 10 ln 2 - 4 ln Z). The difference D - D_f shows how much of the trial's local error D carries.
Estimates on a finite basis.

Run:  python helium/checks/w3c/hyd_cusp_d.py          (one exponential, the first table of hyd_cusp_d_output.txt)
      python helium/checks/w3c/hyd_cusp_d.py mixed    (two exponentials, some with Kato's cusp exactly: the second table)
"""
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hyd_cusp  # noqa: E402
import hyd_pl2  # noqa: E402

mp.mp.dps = 60


def d_formula(c, Z):
    c, Z = mp.mpf(c), mp.mpf(Z)
    E = c ** 2 / 2 - Z * c
    return (-(E / 2 - Z ** 2 * (5 - 3 * mp.log(2)) / 2) * 4 * Z * c ** 3 + 2 * Z ** 2 * E * c ** 2
            - 4 * Z ** 3 * c ** 3 * mp.log(2 * c) - Z ** 2 * c ** 4)


def d_fit(c, Z, ladder=2, js=range(6, 15)):
    c_, Z_ = mp.mpf(c), mp.mpf(Z)
    A, B, C = 5 * c_ ** 4 / 2, -4 * mp.sqrt(2) * c_ ** 5, 2 * Z_ * c_ ** 5
    n, z0, g = hyd_pl2.LADDERS[ladder]
    zetas = [zz * max(Z_, c_) for zz in hyd_pl2.ladder(n, z0, g)]
    H, S, v, w = hyd_cusp.build(zetas, Z_, c_)
    ks = [mp.mpf(10) ** (mp.mpf(j) / 2) for j in js]
    y = mp.matrix([hyd_cusp.kp(H, S, v, w, Z_, c_, k) - A - B / mp.sqrt(k) - C * mp.log(k) / k for k in ks])
    M = mp.matrix([[1 / k, k ** -1.5, mp.log(k) * k ** -1.5, k ** -2, mp.log(k) * k ** -2] for k in ks])
    return mp.qr_solve(M, y)[0][0]


def main():
    print("c, Z, rho = c^2/Z^2 - 1, D (rows, 96 functions), D (rows, 72 functions), D_f (appendix B on psi), D - D_f, "
          "(D - D_f)/rho")
    for c, Z in (("1", "1"), ("1.01", "1"), ("0.99", "1"), ("1.1", "1"), ("0.95", "1"), ("2", "2"), ("2.0004", "2"),
                 ("1.9996", "2")):
        D96, D72, Df = d_fit(c, Z), d_fit(c, Z, ladder=1), d_formula(c, Z)
        rho = mp.mpf(c) ** 2 / mp.mpf(Z) ** 2 - 1
        ratio = mp.nstr((D96 - Df) / rho, 6) if rho != 0 else "-"
        print(f"c {c} Z {Z}  rho {mp.nstr(rho, 6)}  D {mp.nstr(D96, 10)}  D72 {mp.nstr(D72, 10)}  D_f {mp.nstr(Df, 10)}  "
              f"D - D_f {mp.nstr(D96 - Df, 6)}  ratio {ratio}")
        sys.stdout.flush()


# ---------------------------------------------------------------------------------------------------------------------
# Two exponentials (added later in run 7): psi = sum_a l_a exp(-c_a r), whose cusp -psi'(0)/psi(0) = sum l c / sum l can be
# made exactly Z without psi being the eigenstate. Unnormalized source vectors per exponential are hyd_cusp.build's:
# p psi_c = i c r^ psi_c -> c v(c); delta_j psi_c -> w(c); P = 4 pi W^T (H + (k - E) S)^-1 V / <psi|psi> (4 c^4 w^T x for one
# exponential), V = sum l c v(c), W = sum l w(c). Psi's own A = ||p^2 psi||^2 / (2 <psi|psi>), B = -4 sqrt(2) pi g^2 / <psi|psi>,
# C = 2 pi Z g^2 / <psi|psi>, g = sum l c; D_f with psi's averages (formulas in mixed()).

def mixed(cs, ls, Z, ladder=2, js=range(6, 15), fit=True):
    cs, ls, Z = [mp.mpf(c) for c in cs], [mp.mpf(x) for x in ls], mp.mpf(Z)
    pairs = [(la * lb, ca, cb) for la, ca in zip(ls, cs) for lb, cb in zip(ls, cs)]
    norm = 8 * mp.pi * mp.fsum(w / (a + b) ** 3 for w, a, b in pairs)
    T = 4 * mp.pi * mp.fsum(w * a * b / (a + b) ** 3 for w, a, b in pairs) / norm          # (1/2) <|grad psi|^2>
    V = -Z * 4 * mp.pi * mp.fsum(w / (a + b) ** 2 for w, a, b in pairs) / norm
    E = T + V
    psi0, g = mp.fsum(ls), mp.fsum(la * ca for la, ca in zip(ls, cs))
    p4 = 4 * mp.pi * mp.fsum(w * (4 * a * b / (a + b) - 2 * (a * b * b + a * a * b) / (a + b) ** 2
                                  + 2 * a * a * b * b / (a + b) ** 3) for w, a, b in pairs)
    A, B, C = p4 / (2 * norm), -4 * mp.sqrt(2) * mp.pi * g ** 2 / norm, 2 * mp.pi * Z * g ** 2 / norm
    d4 = 4 * mp.pi * psi0 ** 2 / norm
    inv_r2 = 4 * mp.pi * mp.fsum(w / (a + b) for w, a, b in pairs) / norm
    inv_r3 = -4 * mp.pi * mp.fsum(w * mp.log(a + b) for w, a, b in pairs) / norm
    grad_r2 = 4 * mp.pi * mp.fsum(w * a * b / (a + b) for w, a, b in pairs) / norm
    Df = (-(E / 2 - Z ** 2 * (5 - 3 * mp.log(2)) / 2) * Z * d4 + Z ** 2 * E * inv_r2 + Z ** 3 * inv_r3
          - Z ** 2 * grad_r2 / 2)
    out = {"cusp": g / psi0, "E": E, "A": A, "B": B, "C": C, "Df": Df, "B2": -mp.sqrt(2) * Z ** 2 * d4}
    if not fit:
        return out
    n, z0, gg = hyd_pl2.LADDERS[ladder]
    zetas = [zz * max([Z] + cs) for zz in hyd_pl2.ladder(n, z0, gg)]
    H, S, _, _ = hyd_pl2.build(zetas, Z)
    Vv = sum((la * ca * hyd_cusp.build(zetas, Z, ca)[2] for la, ca in zip(ls, cs)), mp.zeros(n, 1))
    Wv = sum((la * hyd_cusp.build(zetas, Z, ca)[3] for la, ca in zip(ls, cs)), mp.zeros(n, 1))
    ks = [mp.mpf(10) ** (mp.mpf(j) / 2) for j in js]

    def kp(k):
        x = mp.lu_solve(H + (k - E) * S, Vv)
        return k * 4 * mp.pi * sum(Wv[i] * x[i] for i in range(n)) / norm
    y = mp.matrix([kp(k) - A - B / mp.sqrt(k) - C * mp.log(k) / k for k in ks])
    M = mp.matrix([[1 / k, k ** -1.5, mp.log(k) * k ** -1.5, k ** -2, mp.log(k) * k ** -2] for k in ks])
    out["D"] = mp.qr_solve(M, y)[0][0]
    return out


def main_mixed():
    print("two exponentials: c's, l's, Z, cusp, E, D (rows, 96 functions), D_f (appendix B on psi), D - D_f")
    for cs, ls in ((("1",), ("1",)), (("1.1",), ("1",)), (("1.2", "0.6"), ("1", "0.5")), (("1.2", "0.6"), ("1", "0.4")),
                   (("1.5", "0.8"), ("1", "2.5")), (("1.5", "0.8"), ("1", "2"))):
        o = mixed(cs, ls, 1)
        print(f"c {cs} l {ls} Z 1  cusp {mp.nstr(o['cusp'], 8)}  E {mp.nstr(o['E'], 10)}  D {mp.nstr(o['D'], 10)}  "
              f"D_f {mp.nstr(o['Df'], 10)}  D - D_f {mp.nstr(o['D'] - o['Df'], 6)}")
        sys.stdout.flush()


if __name__ == "__main__":
    main_mixed() if sys.argv[1:] == ["mixed"] else main()
