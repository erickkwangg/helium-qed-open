"""W3c (blind checker), run 3: P_L1(k) of a hydrogen-like 1s state by a direct solve at each photon energy k.

The one-electron test of NOTES.md section 3 (step 2), third part. No helium number and no value of E_L1 here: only
the integrand and its large-k constants, checked against exact one-electron values. An estimate, not a proof (mpmath
at DPS digits on a finite basis).

Definition (YPP18 = arXiv:1808.00806v3, `eqL12`, `H4`), for one electron in V = -Z/r, atomic units:

    P_L1(k) = 2 < H4 (E - H)'^-1 p^a (E - H - k)^-1 p^a > + < p^a (E - H - k)^-1 [H4 - <H4>] (E - H - k)^-1 p^a >,
    H4 = -p^4/8 + (Z pi/2) delta^3(r)      (the one-electron part of YPP18's spin-independent H4),

phi = N exp(-Z r), N^2 = Z^3/pi, E = -Z^2/2, <H4> = E4 = -Z^4/8.

The perturbed function, in closed form (derived in tests/test_w3c_hyd_pl1.py in SymPy). YPP18's `eq:HA` with its
Q = -Z/(4 r) for one electron gives H4 phi = H_A phi + {H - E, Q} phi with H_A phi = [Z^2/(4 r^2) - (E - V)^2/2] phi,
no delta function left. So

    dphi = (E - H)'^-1 (H4 - E4) phi = -(Q - <Q>) phi + dphi_A,   dphi_A = -(Z^2/2) (ln r - <ln r>) phi,
    dphi = g(r) phi,   g = Z/(4 r) - (Z^2/2) ln r + c0,   c0 = -Z^2/4 + (Z^2/2)(3/2 - gamma - ln 2Z),

where dphi_A solves the radial equation of (E - H) dphi_A = (H_A - E4) phi exactly and c0 makes <phi|dphi> = 0.

Basis (as in hyd_pl2.py): the l = 1 functions chi_i^a = r^a exp(-zeta_i r); matrices per component without the
factor 4 pi/3 (s = zeta_i + zeta_j, or zeta_i + Z for source vectors):
    S_ij = 24/s^5, (T + V)_ij = 12 zeta_i zeta_j/s^5 - 6 Z/s^4,
    P4_ij = <p^2 chi_i | p^2 chi_j> = 8 zeta_i zeta_j/s^3 + 24 zeta_i^2 zeta_j^2/s^5   (p^2 chi = x^a (4 zeta/r - zeta^2) e^(-zeta r)),
    <chi_i^a | p^a phi>     =  i Z N (4 pi/3) v_i,  v_i = 6/s^4,
    <chi_i^a | p^a dphi>    = -i N (4 pi/3) y_i,
        y_i = -Z/(4 s^2) - 3 Z^2/(2 s^3) + (3 Z^3/s^4)(11/6 - gamma - ln s) - 6 Z c0/s^4,
because p^a dphi = -i N (x^a/r) e^(-Z r) [-Z/(4 r^2) - 3 Z^2/(4 r) + (Z^3/2) ln r - Z c0]. With x = (T + V + (k - E) S)^-1 v,

    P_L1(k) = 8 Z^4 y.x + 4 Z^5 x^T [-(1/8) P4 + (Z^4/8) S] x       (the delta function vanishes on p waves).

p^a dphi goes as 1/r^2 at the nucleus and is not square integrable; y_i is finite and its pairing with the regular
solve converges, as for dj phi in hyd_pl2.py.

Exact one-electron values (each derived again in SymPy in the test file):
  (1) k = 0: P_L1(0) = -(1/2) < [r^a, [r^a, H4]] > = -(5/4) <p^2> = -5 Z^2/4 (from p = i [H, r]; the TRK sum is
      unperturbed for the local parts of H4). Its two terms are -3 Z^2/4 and -Z^2/2.
  (2) A_1 = -2 <H4 (E - H)'^-1 p^2> = -2 <dphi | p^2 phi> = -2 Z^4 (YPP18 `A1`, one electron).
  (3) B_1 = sqrt(2) Z^2 <pi delta(r)> = sqrt(2) Z^5,  C_1 = Z^3 <pi delta(r)> = Z^6 (YPP18 appendix A).
  (4) D_1 (appendix A's final formula, read for one electron, NOTES.md section 9): Z^6 (-5 + 7 ln 2 - 2 ln Z) with
      its term (Z/2) <p pi delta(r) p> = Z^6/2 kept, or Z^6 (-11/2 + 7 ln 2 - 2 ln Z) with that term projected onto
      L = 0 between the p's (zero on 1s), as appendix C prescribes for its own p delta p term. The rows decide
      (fit_d1); appendix A itself says nothing about a projection.

Run:  python helium/checks/w3c/hyd_pl1.py [Z]      (prints the checks; writes nothing)
"""
import sys

import mpmath as mp

DPS = 60

LADDERS = [(48, "0.03", "1.5"), (72, "0.02", "1.3"), (96, "0.01", "1.22")]


def ladder(n, z0, g):
    return [mp.mpf(z0) * mp.mpf(g) ** i for i in range(n)]


def c0(Z):
    Z = mp.mpf(Z)
    return -Z ** 2 / 4 + Z ** 2 / 2 * (mp.mpf(3) / 2 - mp.euler - mp.log(2 * Z))


def build(zetas, Z):
    """T + V, S, P4 and the source vectors v (p phi) and y (p dphi), without common factors."""
    Z = mp.mpf(Z)
    n = len(zetas)
    S = mp.matrix(n, n)
    H = mp.matrix(n, n)
    P4 = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            a, b = zetas[i], zetas[j]
            s = a + b
            S[i, j] = 24 / s ** 5
            H[i, j] = 12 * a * b / s ** 5 - 6 * Z / s ** 4
            P4[i, j] = 8 * a * b / s ** 3 + 24 * a ** 2 * b ** 2 / s ** 5
    c = c0(Z)
    v, y = [], []
    for z in zetas:
        s = z + Z
        v.append(6 / s ** 4)
        y.append(-Z / (4 * s ** 2) - 3 * Z ** 2 / (2 * s ** 3)
                 + 3 * Z ** 3 / s ** 4 * (mp.mpf(11) / 6 - mp.euler - mp.log(s)) - 6 * Z * c / s ** 4)
    return H, S, P4, mp.matrix(v), mp.matrix(y)


class Rows:
    """P_L1(k) on one ladder (n, z0, g), zeta_i = z0 Z g^i."""

    def __init__(self, Z, lad):
        self.Z = Z
        n, z0, g = lad
        self.zetas = [z * Z for z in ladder(n, z0, g)]
        self.H, self.S, self.P4, self.v, self.y = build(self.zetas, Z)
        Zm = mp.mpf(Z)
        self.O = -self.P4 / 8 + Zm ** 4 / 8 * self.S
        n = len(self.zetas)
        # for the second form of the p^4 term (eom_parts): <chi_i|Z/r|chi_j>, <chi_i|Z^2/r^2|chi_j>, and the pairings
        # of (E - k + Z/r) chi_i with (x^a/r) e^(-Z r), all without the factor 4 pi/3
        self.V1 = mp.matrix(n, n)
        self.V2 = mp.matrix(n, n)
        for i in range(n):
            for j in range(n):
                s = self.zetas[i] + self.zetas[j]
                self.V1[i, j] = 6 * Zm / s ** 4
                self.V2[i, j] = 2 * Zm ** 2 / s ** 3
        self.c1 = [6 / (z + Zm) ** 4 for z in self.zetas]
        self.c2 = [2 * Zm / (z + Zm) ** 3 for z in self.zetas]

    def solve(self, k):
        Z = mp.mpf(self.Z)
        E = -Z ** 2 / 2
        return mp.lu_solve(self.H + (mp.mpf(k) - E) * self.S, self.v)

    def parts(self, k, x=None):
        """(first term, second term) of P_L1(k); the second with <psi|p^4|psi> = |p^2 psi|^2 on the basis function."""
        Z = mp.mpf(self.Z)
        if x is None:
            x = self.solve(k)
        n = len(x)
        t1 = 8 * Z ** 4 * sum(self.y[i] * x[i] for i in range(n))
        Ox = self.O * x
        t2 = 4 * Z ** 5 * sum(x[i] * Ox[i] for i in range(n))
        return t1, t2

    def eom_second(self, k, x=None):
        """The second term with p^2 psi/2 replaced by (E - k - V) psi - p phi, which holds for the exact
        psi = (E - H - k)^-1 p phi: -(1/8)|p^2 psi|^2 -> -(1/2)|(E - k - V) psi - p phi|^2. A check of the basis."""
        Z = mp.mpf(self.Z)
        E = -Z ** 2 / 2
        k = mp.mpf(k)
        if x is None:
            x = self.solve(k)
        n = len(x)
        a = E - k
        M = a ** 2 * self.S + 2 * a * self.V1 + self.V2
        Mx = M * x
        q = sum(x[i] * Mx[i] for i in range(n))
        c = sum(x[i] * (a * self.c1[i] + self.c2[i]) for i in range(n))
        quarter_p4 = 4 * Z ** 5 * (q + 2 * c + 1 / (4 * Z ** 3))
        Sx = self.S * x
        return -quarter_p4 / 2 + Z ** 4 / 8 * 4 * Z ** 5 * sum(x[i] * Sx[i] for i in range(n))

    def both(self, k):
        """(P_L1 with the direct p^4 term, P_L1 with the eom form of it), from one solve."""
        x = self.solve(k)
        t1, t2 = self.parts(k, x)
        return t1 + t2, t1 + self.eom_second(k, x)

    def pl1(self, k):
        a, b = self.parts(k)
        return a + b


def exact(Z):
    Z = mp.mpf(Z)
    return {"P_L1(0)": -5 * Z ** 2 / 4, "A1": -2 * Z ** 4, "B1": mp.sqrt(2) * Z ** 5, "C1": Z ** 6,
            "D1_plain": Z ** 6 * (-5 + 7 * mp.log(2) - 2 * mp.log(Z)),
            "D1_projected": Z ** 6 * (-mp.mpf(11) / 2 + 7 * mp.log(2) - 2 * mp.log(Z))}


def remainder(rows, k):
    """(k P_L1 - A1 - B1/sqrt k) k, whose large-k form is C1 ln k + D1 + O(k^-1/2)."""
    ex = exact(rows.Z)
    k = mp.mpf(k)
    return (k * rows.pl1(k) - ex["A1"] - ex["B1"] / mp.sqrt(k)) * k


def slopes(rows, exps):
    """Local slopes of remainder(k) against ln k between k = 10^e Z^2 and 10^(e+1) Z^2: they tend to C1."""
    Z = mp.mpf(rows.Z)
    out, prev = [], None
    for e in exps:
        k = mp.mpf(10) ** e * Z ** 2
        r = remainder(rows, k)
        if prev is not None:
            out.append((e - 1, e, (r - prev[1]) / (mp.log(k) - mp.log(prev[0]))))
        prev = (k, r)
    return out


def fit_d1(rows, e_lo=12, e_hi=22):
    """D1 from remainder(k) - C1 ln k = D1 + (E ln k + F) k^-1/2 + (G ln k + H) k^-1, least squares on
    k = 10^(e/4) Z^2, e = e_lo .. e_hi (10^3 .. 10^5.5 by default), as fit_d2 and fit_d3 do. A reading."""
    ex = exact(rows.Z)
    Z = mp.mpf(rows.Z)
    A, b = [], []
    for e in range(e_lo, e_hi + 1):
        k = mp.mpf(10) ** (mp.mpf(e) / 4) * Z ** 2
        L = mp.log(k)
        A.append([1, L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
        b.append(remainder(rows, k) - ex["C1"] * L)
    return mp.qr_solve(mp.matrix(A), mp.matrix(b))[0]


def main():
    mp.mp.dps = DPS
    Z = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    ex = exact(Z)
    print(f"Z = {Z}; exact: " + ", ".join(f"{k} = {mp.nstr(v, 12)}" for k, v in ex.items()))
    for lad in LADDERS:
        r = Rows(Z, lad)
        t1, t2 = r.parts(0)
        print(f"\nladder {lad} (largest zeta {mp.nstr(r.zetas[-1], 4)}):")
        print(f"  P_L1(0) = {mp.nstr(t1 + t2, 18)}  minus exact {mp.nstr(t1 + t2 - ex['P_L1(0)'], 3)};  "
              f"terms {mp.nstr(t1, 12)} (exact -3Z^2/4), {mp.nstr(t2, 12)} (exact -Z^2/2)")
        for e in [1, 3, 5, 7]:
            k = mp.mpf(10) ** e * Z ** 2
            kp = k * r.pl1(k)
            print(f"  k = 1e{e} Z^2: k P_L1 - A1 = {mp.nstr(kp - ex['A1'], 12)};  (k P_L1 - A1) sqrt k = "
                  f"{mp.nstr((kp - ex['A1']) * mp.sqrt(k), 12)} (tends to B1)")
        for (e0, e1, sl) in slopes(r, range(2, 8)):
            print(f"  slope of remainder against ln k, 1e{e0} .. 1e{e1} Z^2: {mp.nstr(sl, 10)} (tends to C1)")
        if lad[0] >= 72:
            d1 = fit_d1(r)[0]
            print(f"  fit_d1 (1e3 .. 1e5.5 Z^2): D1 = {mp.nstr(d1, 12)};  minus plain reading "
                  f"{mp.nstr(d1 - ex['D1_plain'], 4)};  minus projected reading {mp.nstr(d1 - ex['D1_projected'], 4)}")


if __name__ == "__main__":
    main()
