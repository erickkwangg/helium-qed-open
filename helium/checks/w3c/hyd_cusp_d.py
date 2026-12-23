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

Run:  python helium/checks/w3c/hyd_cusp_d.py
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


if __name__ == "__main__":
    main()
