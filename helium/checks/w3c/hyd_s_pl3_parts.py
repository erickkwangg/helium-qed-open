"""W3c run 20: the finite-part constants of P_L3's two parts separately, for one electron (NOTES.md section 30).

Why: section 29 fixed one kappa (and one B3 constant, 5 sqrt 2/7) for the sum of the two parts of R(k) = 3<AX|G|AX> -
2<AY|G|Av>: the l = 2 part (X) and the l = 1 part (Y, v). On s states their poles stand in fixed ratios (P1 6 to 1, Lam
4 to 1), so one constant fits both. For two electrons (he_d3_own.py) the ratios can move, and then each part may need
its own constant: D = sum_part (FP_part + kappa_part Lam_part). Here each part's rows, -8 pi c^T M2^-1 c and
8 pi d^T M1^-1 e of hyd_s_pl3.SRows, are fitted separately at large k:
    k R_part/10 = A_part + B_part/sqrt k + C_part ln k/k + D_part/k + (E ln k + F)/k^1.5 + (G ln k + H)/k^2,
with A_part exact (convergent norms) and B, C, D, ... free; then B_part/P1_part, C_part/Lam_part and
kappa_part = (D_part - FP_part)/Lam_part, with FP, P1, Lam of each part from SymPy (hyd_s_pl3.fp_int, pole1).
Estimates: least-squares readings of rows on a finite basis (mpmath, 60 digits).

Run:  python helium/checks/w3c/hyd_s_pl3_parts.py [STATE ...]   (default 1s 2s t1s:1.1)
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import hyd_pl3  # noqa: E402
import hyd_s_pl3 as S  # noqa: E402

r = S.r


def part_constants(name, Z=1):
    """Exact A, FP, P1 (1/eps) and Lam (ln eps) of each part, normalized f (SymPy)."""
    f, E = S.state(name, Z)
    Zs = sp.Integer(Z)
    L = lambda u, l: -(sp.diff(u, r, 2) + 2 * (l + 1) * sp.diff(u, r) / r) / 2 - Zs * u / r - E * u
    fp = sp.diff(f, r)
    aX, aY, av = -L(-fp / r, 2), -L(-fp * r, 1), -L(-fp / r, 1)
    eX = 8 * sp.pi / 3 * r ** 6 * aX * L(aX, 2)
    eY = 4 * sp.pi * r ** 4 * L(aY, 1) * av
    fX, lX = S.fp_int(eX)
    fY, lY = S.fp_int(eY)
    out = {"X": {"A": -sp.Rational(3, 10) * S.fp_int(8 * sp.pi / 3 * r ** 6 * aX ** 2)[0],
                 "FP": sp.Rational(3, 10) * fX, "Lam": sp.Rational(3, 10) * lX, "P1": sp.Rational(3, 10) * S.pole1(eX)},
           "Y": {"A": sp.Rational(2, 10) * S.fp_int(4 * sp.pi * r ** 4 * aY * av)[0],
                 "FP": -sp.Rational(2, 10) * fY, "Lam": -sp.Rational(2, 10) * lY, "P1": -sp.Rational(2, 10) * S.pole1(eY)}}
    return {p: {k: mp.mpf(sp.N(v, S.DPS + 10)) for k, v in d.items()} for p, d in out.items()}


def part_rows(rows, k):
    x2 = mp.lu_solve(rows._m(2, k), rows.c)
    x1 = mp.lu_solve(rows._m(1, k), rows.e)
    return {"X": -8 * mp.pi * hyd_pl3._dot(rows.c, x2), "Y": 8 * mp.pi * hyd_pl3._dot(rows.d, x1)}


FUNCS = [lambda k, L: 1 / mp.sqrt(k), lambda k, L: L / k, lambda k, L: 1 / k, lambda k, L: L / k ** 1.5,
         lambda k, L: 1 / k ** 1.5, lambda k, L: L / k ** 2, lambda k, L: 1 / k ** 2]


def fits(name, lad, windows=((12, 22), (14, 24), (10, 20)), nterms=(6, 7), Z=1):
    ex = part_constants(name, Z)
    rows = S.SRows(name, Z, lad)
    es = sorted({e for lo, hi in windows for e in range(lo, hi + 1)})
    vals = {}
    for e in es:
        k = mp.mpf(10) ** (mp.mpf(e) / 4) * rows.Z ** 2
        vals[e] = (k, part_rows(rows, k))
    out = {}
    for part in ("X", "Y"):
        res = []
        for lo, hi in windows:
            for nt in nterms:
                M, b = [], []
                for e in range(lo, hi + 1):
                    k, pr = vals[e]
                    L = mp.log(k)
                    M.append([fn(k, L) for fn in FUNCS[:nt]])
                    b.append(k * pr[part] / 10 - ex[part]["A"])
                sol = mp.qr_solve(mp.matrix(M), mp.matrix(b))[0]
                B, C, D = sol[0], sol[1], sol[2]
                c = ex[part]
                res.append(((lo, hi), nt, B / c["P1"], -C / c["Lam"], (D - c["FP"]) / c["Lam"], D))
        out[part] = res
    return ex, out


def main(names):
    mp.mp.dps = S.DPS
    k0 = sp.Rational(4, 5) + sp.log(2) / 2 - sp.EulerGamma
    print("W3c run 20: hyd_s_pl3_parts.py (NOTES.md section 30). Each part of k R/10 fitted separately at large k with")
    print("its exact A fixed; B/P1 (5 sqrt2/7 = %s for the sum), -C/Lam (1/2 for the sum) and kappa = (D - FP)/Lam"
          % mp.nstr(5 * mp.sqrt(2) / 7, 12))
    print("(%s for the sum, = 4/5 + ln2/2 - gamma). k = 10^(e/4), e in the window; 6 or 7 free terms. Estimates." % mp.nstr(
        mp.mpf(sp.N(k0, 30)), 12))
    for name in names:
        for lad in hyd_pl3.LADDERS[-1:]:
            ex, out = fits(name, lad)
            print(f"\n{name}, ladder n = {lad[0]}")
            for part in ("X", "Y"):
                c = ex[part]
                print(f"  part {part}: A {mp.nstr(c['A'], 15)}  FP {mp.nstr(c['FP'], 15)}  P1 {mp.nstr(c['P1'], 15)}  "
                      f"Lam {mp.nstr(c['Lam'], 15)}")
                for (lo, hi), nt, bq, cq, kap, D in out[part]:
                    print(f"    e {lo}-{hi}, {nt} terms: B/P1 {mp.nstr(bq, 10)}  -C/Lam {mp.nstr(cq, 10)}  "
                          f"kappa {mp.nstr(kap, 10)}  (D {mp.nstr(D, 12)})")


if __name__ == "__main__":
    main(sys.argv[1:] or ["1s", "2s", "t1s:1.1"])
