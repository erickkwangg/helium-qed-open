"""W3c (blind checker), run 1: P_L2(k) of a hydrogen-like 1s state by a direct solve at each photon energy k.

A one-electron test of the route in NOTES.md section 3 (step 2). No helium number is formed here, and no value of
E_L2: only the integrand and its large-k constants, which are checked against exact one-electron values. An
estimate, not a proof (mpmath at DPS digits on a finite basis).

Definition (YPP18 = arXiv:1808.00806v3, labels `eq:deltaj` and `eq:PL2:0`), for one electron in the potential
V = -Z/r, atomic units:

    delta j = i [H4, r] = -(1/2) p p^2,       P_L2(k) = < phi | delta j^a (E - H - k)^-1 p^a | phi >,

phi = (Z^3/pi)^(1/2) exp(-Z r), E = -Z^2/2. The delta-function part of H4 commutes with r, so it does not enter.

Basis (as in R3c's lk_hyd.py): the l = 1 functions chi_i^a = r^a exp(-zeta_i r), an even-tempered ladder
zeta_i = z0 g^i. Per component a, every matrix element carries the factor 4 pi/3, which cancels; then
(s = zeta_i + zeta_j for the matrices, s = zeta_i + Z for the source vectors)

    S_ij = 24/s^5,   T_ij = 12 zeta_i zeta_j/s^5,   V_ij = -6 Z/s^4,
    <chi_i^a | p^a phi>      =  i Z N (4 pi/3) v_i,   v_i = 6/s^4,
    <chi_i^a | dj^a phi>     = -i N (4 pi/3) w_i,     w_i = Z/s^2 + 2 Z^2/s^3 - 3 Z^3/s^4,

because p^a phi = i Z (r^a/r) phi and dj^a phi = -i N (r^a/r) exp(-Z r) [Z/r^2 + Z^2/r - Z^3/2] (N^2 = Z^3/pi).
Summing the three components,

    P_L2(k) = 4 Z^4 w^T (T + V + (k - E) S)^-1 v.

dj^a phi is not square integrable (it goes as 1/r^2 at the nucleus), but w_i is finite and the pairing with the
regular solve converges; that is what the checks below test.

Exact checks (derived in the docstring's terms; each is a one-line integral):
  (1) k = 0: p^a = i [H, r^a] gives (E - H)^-1 p^a phi = -i r^a phi, so P_L2(0) = -i <dj^a phi | r^a phi> = 5 Z^2/4.
  (2) k -> infinity: k P_L2 -> A_2 = -<dj . p> = <p^4>/2 = 5 Z^4/2 (YPP18 appendix B's A_2 for one electron).
  (3) the next terms, k P_L2 = A_2 + B_2/sqrt(k) + C_2 ln(k)/k + D_2/k + ..., with YPP18 appendix B's
      B_2 = -sqrt(2) Z^2 <4 pi delta(r)> = -4 sqrt(2) Z^5 and C_2 = (Z^3/2) <4 pi delta(r)> = 2 Z^6
      (<pi delta(r)> = Z^3 for 1s). B_2 was also derived independently in run 1 from the free resolvent and
      the large-q forms of dj phi and grad(V) phi (NOTES.md section 4). D_2 is read off by a fit (fit_d2) and
      compared with hyd_d2.py's exact value of appendix B's D_2 as read for one electron, Z^6 (9 - 10 ln 2 - 4 ln Z).

Run:  python helium/checks/w3c/hyd_pl2.py [Z]      (prints the checks; writes nothing)
"""
import sys

import mpmath as mp

DPS = 60


def ladder(n, z0, g):
    return [mp.mpf(z0) * mp.mpf(g) ** i for i in range(n)]


def build(zetas, Z):
    """Matrices T + V and S, and the source vectors v (for p phi) and w (for dj phi), without common factors."""
    Z = mp.mpf(Z)
    n = len(zetas)
    S = mp.matrix(n, n)
    H = mp.matrix(n, n)
    for i in range(n):
        for j in range(n):
            s = zetas[i] + zetas[j]
            S[i, j] = 24 / s ** 5
            H[i, j] = 12 * zetas[i] * zetas[j] / s ** 5 - 6 * Z / s ** 4
    v = mp.matrix([6 / (z + Z) ** 4 for z in zetas])
    w = mp.matrix([Z / (z + Z) ** 2 + 2 * Z ** 2 / (z + Z) ** 3 - 3 * Z ** 3 / (z + Z) ** 4 for z in zetas])
    return H, S, v, w


def pl2(H, S, v, w, Z, k):
    """P_L2(k) = 4 Z^4 w^T (H - (E - k) S)^-1 v with E = -Z^2/2."""
    Z = mp.mpf(Z)
    E = -Z ** 2 / 2
    x = mp.lu_solve(H + (mp.mpf(k) - E) * S, v)
    return 4 * Z ** 4 * sum(w[i] * x[i] for i in range(len(x)))


def exact(Z):
    Z = mp.mpf(Z)
    return {"P_L2(0)": 5 * Z ** 2 / 4, "A2": 5 * Z ** 4 / 2, "B2": -4 * mp.sqrt(2) * Z ** 5, "C2": 2 * Z ** 6}


def remainder(H, S, v, w, Z, k):
    """(k P_L2 - A2 - B2/sqrt k) k, whose large-k form is C2 ln k + D2 + O(k^-1/2)."""
    ex = exact(Z)
    k = mp.mpf(k)
    return (k * pl2(H, S, v, w, Z, k) - ex["A2"] - ex["B2"] / mp.sqrt(k)) * k


def fit_c_d(H, S, v, w, Z, ks):
    """Least squares of remainder(k) = C ln k + D + E k^-1/2 + F ln(k) k^-1/2 + G k^-1 on the given k (a diagnostic)."""
    rows = []
    rhs = []
    for k in ks:
        k = mp.mpf(k)
        rows.append([mp.log(k), 1, k ** -0.5, mp.log(k) * k ** -0.5, 1 / k])
        rhs.append(remainder(H, S, v, w, Z, k))
    A = mp.matrix(rows)
    b = mp.matrix(rhs)
    sol = mp.qr_solve(A, b)[0]
    return sol


def slopes(H, S, v, w, Z, exps):
    """Local slopes of remainder(k) against ln k between k = 10^e Z^2 and 10^(e+1) Z^2: they tend to C2."""
    out = []
    prev = None
    for e in exps:
        k = mp.mpf(10) ** e * Z ** 2
        r = remainder(H, S, v, w, Z, k)
        if prev is not None:
            out.append((e - 1, e, (r - prev[1]) / (mp.log(k) - mp.log(prev[0]))))
        prev = (k, r)
    return out


def fit_d2(H, S, v, w, Z, e_lo=12, e_hi=22):
    """D2 from remainder(k) - C2 ln k = D2 + (E ln k + F) k^-1/2 + (G ln k + H) k^-1, least squares on
    k = 10^(e/4) Z^2 for e = e_lo .. e_hi (10^3 .. 10^5.5 by default, where the run-1 ladders agree). A reading:
    the model is the next terms' expected form, not derived."""
    ex = exact(Z)
    rows, rhs = [], []
    for e in range(e_lo, e_hi + 1):
        k = mp.mpf(10) ** (mp.mpf(e) / 4) * Z ** 2
        L = mp.log(k)
        rows.append([1, L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
        rhs.append(remainder(H, S, v, w, Z, k) - ex["C2"] * L)
    return mp.qr_solve(mp.matrix(rows), mp.matrix(rhs))[0]


LADDERS = [(48, "0.03", "1.5"), (72, "0.02", "1.3"), (96, "0.01", "1.22")]


def main():
    mp.mp.dps = DPS
    Z = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    ex = exact(Z)
    print(f"Z = {Z}; exact: " + ", ".join(f"{k} = {mp.nstr(val, 15)}" for k, val in ex.items()))
    for (n, z0, g) in LADDERS:
        zetas = [z * Z for z in ladder(n, z0, g)]
        H, S, v, w = build(zetas, Z)
        p0 = pl2(H, S, v, w, Z, 0)
        print(f"\nbasis n = {n}, zeta = {z0} Z * {g}^i (largest {mp.nstr(zetas[-1], 4)}):")
        print(f"  P_L2(0) = {mp.nstr(p0, 20)}   minus exact: {mp.nstr(p0 - ex['P_L2(0)'], 3)}")
        for e in [1, 3, 5, 7]:
            k = mp.mpf(10) ** e * Z ** 2
            kp = k * pl2(H, S, v, w, Z, k)
            print(f"  k = 1e{e} Z^2:  k P_L2 - A2 = {mp.nstr(kp - ex['A2'], 12)};  "
                  f"(k P_L2 - A2) sqrt(k) = {mp.nstr((kp - ex['A2']) * mp.sqrt(k), 12)} (tends to B2)")
        for (e0, e1, sl) in slopes(H, S, v, w, Z, range(2, 8)):
            print(f"  slope of remainder against ln k, k = 1e{e0} .. 1e{e1} Z^2: {mp.nstr(sl, 10)} (tends to C2)")
        for e in range(3, 8):
            k = mp.mpf(10) ** e * Z ** 2
            d = remainder(H, S, v, w, Z, k) - ex["C2"] * mp.log(k)
            print(f"  k = 1e{e} Z^2: remainder - C2 ln k = {mp.nstr(d, 10)} (diagnostic; tends to D2)")
        ks = [mp.mpf(10) ** (e / mp.mpf(4)) * Z ** 2 for e in range(8, 25)]
        sol = fit_c_d(H, S, v, w, Z, ks)
        print(f"  fit on k = 1e2 .. 1e6 Z^2: C2 = {mp.nstr(sol[0], 10)} (exact {mp.nstr(ex['C2'], 10)}), "
              f"D2 = {mp.nstr(sol[1], 10)} (diagnostic)")
        if n >= 72:
            d2 = fit_d2(H, S, v, w, Z)[0]
            ref = Z ** 6 * (9 - 10 * mp.log(2) - 4 * mp.log(Z))
            print(f"  fit_d2 on k = 1e3 .. 1e5.5 Z^2: D2 = {mp.nstr(d2, 12)}; minus Z^6 (9 - 10 ln 2 - 4 ln Z) "
                  f"(hyd_d2.py): {mp.nstr(d2 - ref, 3)}")


if __name__ == "__main__":
    main()
