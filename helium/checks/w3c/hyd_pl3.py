"""W3c (blind checker), run 2: P_L3(k) of a hydrogen-like 1s state by a direct solve at each photon energy k.

One electron only: no helium number and no value of E_L3 is formed here. Only the integrand and its large-k
constants, checked against exact one-electron values. Estimates, not proofs (mpmath at DPS digits on a finite basis).

Definition (YPP18 = arXiv:1808.00806v3, `eq:PL3:0` and its second form `eq:PL3c`), one electron, V = -Z/r, atomic
units, phi = N exp(-Z r) with N^2 = Z^3/pi, E = -Z^2/2, G = (E - H - k)^-1:

    P_L3(k) = (k^2/10) [ 3 <T G T+> - (5/2k) <L^2> - 2 <W^a G p^a> ],
    T^ij = (p^i r^j)^(2) (symmetric traceless part),  W^a = p^i (2 delta^ia r^2 - r^i r^a),  <L^2> = 0 for 1s.

On 1s (each line is checked in SymPy in tests/test_w3c_hyd_pl3.py):
    T+^ij phi = i Z N (r^i r^j)^(2) e^-Zr / r          (an l = 2 function)
    W+^a  phi = i Z N r r^a e^-Zr,   p^a phi = i Z N (r^a/r) e^-Zr     (l = 1)
    (H - E) T+ phi = i N (r^i r^j)^(2) e^-Zr (2Z/r^3 + Z^2/r^2)
    (H - E) W+ phi = i Z N r^a e^-Zr (2Z - 2/r),     (H - E) p^a phi = i Z N r^a e^-Zr / r^3.

Two forms are computed on the same basis:
  direct:      P_L3 = (4 Z^5 k^2/5) [ y^T M1^-1 v - b^T M2^-1 b ];
  subtracted:  G = -1/k - (E - H)/k^2 + (E - H) G (E - H)/k^2 turns the bracket into
               0/k + 5 Z^2/k^2 + R(k)/k^2 (the first two coefficients exact: 3<T T+> = 2<W.p> = 6 and
               3<T (E-H) T+> - 2<W (E-H) p> = -5 Z^2), so
               P_L3(k) = Z^2/2 + R(k)/10,  R(k) = -8 Z^3 c^T M2^-1 c + 8 Z^5 d^T M1^-1 e.
The subtracted form needs no cancellation between the l = 1 and l = 2 parts at large k (in the direct form the k^2
terms cancel exactly, G_3 = 0 for one electron), so it is the one used for the large-k constants.

Basis (as in R3c's lk_hyd.py and hyd_pl2.py): an even-tempered ladder zeta_n = z0 g^n, the l = 1 functions
r^a e^(-zeta r) and the l = 2 functions x y e^(-zeta r) (one component; the angular factors 4 pi/3 and 4 pi/15
cancel in every pairing, and the sum over the five l = 2 components is 10 times the x y one). With s the sum of the
two exponents (or zeta_n + Z for the source vectors):
    l = 1:  S1 = 24/s^5,  H1 = 12 zeta zeta'/s^5 - 6 Z/s^4;   v = 6/s^4, y = 120/s^6, d = 48 Z/s^5 - 12/s^4, e = 1/s^2
    l = 2:  S2 = 720/s^7, H2 = 360 zeta zeta'/s^7 - 120 Z/s^6;  b = 120/s^6, c = 12 Z/s^4 + 24 Z^2/s^5
    M_l(k) = H_l + (k - E) S_l.

Exact checks:
  (1) k = 0: R(0) = -5 Z^2 (so P_L3(0) = 0), with its parts -7 Z^2 (l = 2) and +2 Z^2 (l = 1); in the direct form
      3<T (E-H)^-1 T+> = -15/(2 Z^2) (from (E - H)^-1 T+ phi = -(i N/2)(r^i r^j)^(2) e^-Zr) and
      -2<W (E-H)^-1 p> = 15/Z^2 (from (E - H)^-1 p phi = -i r phi).
  (2) large k, k P_L3 = G3 k^2 + F3 k + A3 + B3/sqrt(k) + C3 ln(k)/k + D3/k + ... with
      G3 = 0, F3 = Z^2/2 (YPP18 appendix C: G3 is a pure two-electron term; F3 = <E - V>),
      A3 = -(1/10)[3 ||(H-E) T+ phi||^2 - 2 <(H-E) W+ phi | (H-E) p phi>] = -(1/10)(26 + 4) Z^4 = -3 Z^4,
           the same as the direct expansion of eq:PL3:0, -(1/5)<p^4> - <p (H-E) p> = -(4/5)<(E-V)^2> - 2 pi Z <delta>;
           YPP18 appendix C's printed A3, read for one electron, (1/10)<-(4/5)(E-V)^2 - 2 pi Z delta(r)>,
           is a tenth of that (-3 Z^4/10); the rows decide (NOTES.md section 6);
      B3 = 2 sqrt(2) Z^2 <4 pi delta(r)> = 8 sqrt(2) Z^5,   C3 = -2 Z^3 <4 pi delta(r)> = -8 Z^6,
      D3 = YPP18 appendix C's final D3 as read for one electron (every term with r12, r2 or p2 dropped):
           (1/5) < -20 X1 + (3/4) p 4 pi Z delta(r) p + (7E/2 - 83 Z^2/4 + 10 Z^2 ln 2) 4 pi Z delta(r) >
           = Z^6 (-47/5 + 24 ln 2 + 16 ln Z)  (= 7.235532 for Z = 1; tests/test_w3c_hyd_pl3.py, SymPy),
           with X1 and the regularized <r^-3> as in hyd_d2.py and <p 4 pi Z delta p> = 4 pi Z |grad phi(0)|^2.
      The ln Z of D3 cancels the 2 C3 ln Z of C3 ln k when k is scaled by Z^2, as it must.

Run:  python helium/checks/w3c/hyd_pl3.py [Z]      (prints the checks; writes nothing)
"""
import sys

import mpmath as mp

DPS = 60


def ladder(n, z0, g):
    return [mp.mpf(z0) * mp.mpf(g) ** i for i in range(n)]


def build(zetas, Z):
    """The l = 1 and l = 2 matrices and the source vectors, without common factors (docstring)."""
    Z = mp.mpf(Z)
    n = len(zetas)
    S1, H1, S2, H2 = (mp.matrix(n, n) for _ in range(4))
    for i in range(n):
        for j in range(n):
            s = zetas[i] + zetas[j]
            zz = zetas[i] * zetas[j]
            S1[i, j] = 24 / s ** 5
            H1[i, j] = 12 * zz / s ** 5 - 6 * Z / s ** 4
            S2[i, j] = 720 / s ** 7
            H2[i, j] = 360 * zz / s ** 7 - 120 * Z / s ** 6
    src = {}
    sz = [q + Z for q in zetas]
    src["v"] = mp.matrix([6 / s ** 4 for s in sz])
    src["y"] = mp.matrix([120 / s ** 6 for s in sz])
    src["d"] = mp.matrix([48 * Z / s ** 5 - 12 / s ** 4 for s in sz])
    src["e"] = mp.matrix([1 / s ** 2 for s in sz])
    src["b"] = mp.matrix([120 / s ** 6 for s in sz])
    src["c"] = mp.matrix([12 * Z / s ** 4 + 24 * Z ** 2 / s ** 5 for s in sz])
    return (H1, S1, H2, S2), src


def _dot(a, b):
    return sum(a[i] * b[i] for i in range(len(a)))


class Rows:
    def __init__(self, Z, lad):
        self.Z = mp.mpf(Z)
        n, z0, g = lad
        self.mats, self.src = build([q * self.Z for q in ladder(n, z0, g)], self.Z)
        self.E = -self.Z ** 2 / 2

    def _m(self, l, k):
        H1, S1, H2, S2 = self.mats
        H, S = (H1, S1) if l == 1 else (H2, S2)
        return H + (mp.mpf(k) - self.E) * S

    def R_parts(self, k):
        """(l = 2 part, l = 1 part) of R(k) = -8 Z^3 c^T M2^-1 c + 8 Z^5 d^T M1^-1 e."""
        Z, s = self.Z, self.src
        x2 = mp.lu_solve(self._m(2, k), s["c"])
        x1 = mp.lu_solve(self._m(1, k), s["e"])
        return -8 * Z ** 3 * _dot(s["c"], x2), 8 * Z ** 5 * _dot(s["d"], x1)

    def R(self, k):
        a, b = self.R_parts(k)
        return a + b

    def pl3(self, k):
        """Subtracted form: P_L3(k) = Z^2/2 + R(k)/10."""
        return self.Z ** 2 / 2 + self.R(k) / 10

    def direct_parts(self, k):
        """(3 <T G T+>, -2 <W G p>) on the basis: (-8 Z^5 b^T M2^-1 b, +8 Z^5 y^T M1^-1 v)."""
        Z, s = self.Z, self.src
        x2 = mp.lu_solve(self._m(2, k), s["b"])
        x1 = mp.lu_solve(self._m(1, k), s["v"])
        return -8 * Z ** 5 * _dot(s["b"], x2), 8 * Z ** 5 * _dot(s["y"], x1)

    def pl3_direct(self, k):
        a, b = self.direct_parts(k)
        return mp.mpf(k) ** 2 / 10 * (a + b)


def exact(Z):
    Z = mp.mpf(Z)
    return {"F3": Z ** 2 / 2, "A3": -3 * Z ** 4, "B3": 8 * mp.sqrt(2) * Z ** 5, "C3": -8 * Z ** 6,
            "D3": Z ** 6 * (-mp.mpf(47) / 5 + 24 * mp.log(2) + 16 * mp.log(Z)),
            "A3_printed_1e": -3 * Z ** 4 / 10, "R(0)": -5 * Z ** 2}


def tail_a(rows, k):
    """k R(k)/10 = k P_L3 - F3 k, whose large-k form is A3 + B3/sqrt(k) + C3 ln(k)/k + D3/k + ..."""
    k = mp.mpf(k)
    return k * rows.R(k) / 10


def remainder(rows, k):
    """(k P_L3 - F3 k - A3 - B3/sqrt k) k, whose large-k form is C3 ln k + D3 + O(k^-1/2)."""
    ex = exact(rows.Z)
    k = mp.mpf(k)
    return (tail_a(rows, k) - ex["A3"] - ex["B3"] / mp.sqrt(k)) * k


def slopes(rows, exps):
    """Local slopes of remainder(k) against ln k between k = 10^e Z^2 and 10^(e+1) Z^2: they tend to C3."""
    out, prev = [], None
    for e in exps:
        k = mp.mpf(10) ** e * rows.Z ** 2
        r = remainder(rows, k)
        if prev is not None:
            out.append((e - 1, e, (r - prev[1]) / (mp.log(k) - mp.log(prev[0]))))
        prev = (k, r)
    return out


def fit_d3(rows, e_lo=12, e_hi=22):
    """D3 from remainder(k) - C3 ln k = D3 + (E ln k + F) k^-1/2 + (G ln k + H) k^-1, least squares on
    k = 10^(e/4) Z^2, e = e_lo .. e_hi (10^3 .. 10^5.5 by default). A reading (the model is the expected form of the
    next terms, as in hyd_pl2.fit_d2), not a derivation."""
    ex = exact(rows.Z)
    A, b = [], []
    for e in range(e_lo, e_hi + 1):
        k = mp.mpf(10) ** (mp.mpf(e) / 4) * rows.Z ** 2
        L = mp.log(k)
        A.append([1, L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
        b.append(remainder(rows, k) - ex["C3"] * L)
    return mp.qr_solve(mp.matrix(A), mp.matrix(b))[0]


LADDERS = [(48, "0.03", "1.5"), (72, "0.02", "1.3"), (96, "0.01", "1.22")]


def main():
    mp.mp.dps = DPS
    Z = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    ex = exact(Z)
    print(f"Z = {Z}; exact: " + ", ".join(f"{k} = {mp.nstr(v, 12)}" for k, v in ex.items()))
    for lad in LADDERS:
        rows = Rows(Z, lad)
        n, z0, g = lad
        a0, b0 = rows.R_parts(0)
        print(f"\nbasis n = {n}, zeta = {z0} Z * {g}^i:")
        print(f"  k = 0: R parts (l = 2, l = 1) = {mp.nstr(a0, 15)}, {mp.nstr(b0, 15)} (exact -7 Z^2, 2 Z^2); "
              f"R(0) + 5 Z^2 = {mp.nstr(a0 + b0 - ex['R(0)'], 3)}")
        d2, d1 = rows.direct_parts(0)
        print(f"  k = 0, direct parts: {mp.nstr(d2, 15)}, {mp.nstr(d1, 15)} (exact -7.5/Z^2, 15/Z^2)")
        for kk in ["0.3", "3", "30"]:
            k = mp.mpf(kk) * Z ** 2
            print(f"  k = {kk} Z^2: P_L3 subtracted {mp.nstr(rows.pl3(k), 15)}, direct {mp.nstr(rows.pl3_direct(k), 15)}")
        for e in [2, 3, 4, 5, 6, 7]:
            k = mp.mpf(10) ** e * Z ** 2
            t = tail_a(rows, k)
            print(f"  k = 1e{e} Z^2: k P_L3 - F3 k = {mp.nstr(t, 12)} (tends to A3 = {mp.nstr(ex['A3'], 6)}); "
                  f"(that - A3) sqrt(k) = {mp.nstr((t - ex['A3']) * mp.sqrt(k), 10)} (tends to B3)")
        for (e0, e1, sl) in slopes(rows, range(2, 8)):
            print(f"  slope of remainder against ln k, k = 1e{e0} .. 1e{e1} Z^2: {mp.nstr(sl, 10)} (tends to C3)")
        for e in range(3, 8):
            k = mp.mpf(10) ** e * Z ** 2
            dd = remainder(rows, k) - ex["C3"] * mp.log(k)
            print(f"  k = 1e{e} Z^2: remainder - C3 ln k = {mp.nstr(dd, 10)} (diagnostic; tends to D3)")
        if n >= 72:
            d3 = fit_d3(rows)
            print(f"  fit_d3 on k = 1e3 .. 1e5.5 Z^2: D3 = {mp.nstr(d3, 12)}; minus the reading "
                  f"Z^6 (-47/5 + 24 ln 2 + 16 ln Z): {mp.nstr(d3 - ex['D3'], 3)}")


if __name__ == "__main__":
    main()
