"""W3c run 13: an independent check of the S and H elements of the x1/r1 functions (he_x1r1.py) (NOTES.md section 21).
No helium number: matrix elements of the 3Po basis only, no psi, no P_L2.

Run 11 checked he_x1r1's S and H elements only against themselves (H applied to the bra or to the ket, the same po.py
formulas) and by the lambda = 0 test (the lowest 3Po value stays -5/2). Here the same elements come by the direct
route of prod_r12.py, which shares no code with po.py or he_pl2: for F = x1 A + x2 B and G = x1 C + x2 E,

    S = Int F.G,   F.G = A C r1^2 + (A E + B C) d + B E r2^2,   d = x1.x2 = (r1^2 + r2^2 - r^2) / 2,
    H G = x1 C' + x2 E',  C' = -1/2 (lap1 C + lap2 C + 2 C_1 / r1 + 2 C_r / r - 2 E_r / r) + V C,
                          E' = -1/2 (lap1 E + lap2 E + 2 E_2 / r2 - 2 C_r / r + 2 E_r / r) + V E,

V = -Z / r1 - Z / r2 + lambda / r, Z = 2, lambda = 1 (from lap (x f) = x lap f + 2 grad f, with
grad1 f = x1 f_1 / r1 + (x1 - x2) f_r / r and grad2 f = x2 f_2 / r2 - (x1 - x2) f_r / r). The integrals are those of
prod_r12.Accumulator (r and radial-scale integrals exact, one integral over t at 50 digits). The code side is
he_x1r1.pair_SH, with H on the ket, as he_x1r1.new_rows uses it (for a new bra and an old ket, H acts on the old one).

Run:  python helium/checks/w3c/x1r1_sh_direct.py   (writes x1r1_sh_direct_output.txt)
"""
import os
import sys
import time

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_x1r1 as hx  # noqa: E402
import prod_r12 as P  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402

r1, r2, r, D = P.r1, P.r2, P.r, P.D
Z, LAM = 2, 1


def _new(z, be, b):
    return Primitive(-1, b, 0, to_fmpq(z), to_fmpq(be))


def _old(a, b, c, z, be):
    return Primitive(a, b, c, to_fmpq(z), to_fmpq(be))


PAIRS = [
    (_new("3", "4/5", 1), _new("3", "4/5", 1)),
    (_new("3", "4/5", 1), _new("6", "5/2", 3)),
    (_new("6", "5/2", 3), _new("3", "4/5", 1)),
    (_new("6", "5/2", 2), _new("3", "4/5", 2)),
    (_new("5120", "4/5", 1), _new("3", "4/5", 1)),
    (_new("3", "4/5", 2), _old(0, 0, 0, "5/2", "4/5")),
    (_new("6", "5/2", 1), _old(1, 0, 1, "3", "5/2")),
    (_new("3", "4/5", 1), _old(0, 1, 0, "4/5", "5/2")),
    (_new("3", "5/2", 3), _old(0, 0, 1, "640", "4/5")),
]


def h_parts(g):
    """H G for G = x1 g - x2 g~, as [((exponent pair), C', E')] with exponentials kept apart (one pair per part)."""
    out = []
    for (al, be), C, E in P.f_parts(g):
        def d1(h, al=al):
            return sp.diff(h, r1) - al * h

        def d2(h, be=be):
            return sp.diff(h, r2) - be * h

        def dr(h):
            return sp.diff(h, r)

        def lap(h):
            l1 = d1(d1(h)) + 2 * d1(h) / r1 + dr(dr(h)) + 2 * dr(h) / r + 2 * (r1 ** 2 - D) / (r1 * r) * d1(dr(h))
            l2 = d2(d2(h)) + 2 * d2(h) / r2 + dr(dr(h)) + 2 * dr(h) / r + 2 * (r2 ** 2 - D) / (r2 * r) * d2(dr(h))
            return l1 + l2
        V = -Z / r1 - Z / r2 + sp.Integer(LAM) / r
        Cp = -sp.Rational(1, 2) * (lap(C) + 2 * d1(C) / r1 + 2 * dr(C) / r - 2 * dr(E) / r) + V * C
        Ep = -sp.Rational(1, 2) * (lap(E) + 2 * d2(E) / r2 - 2 * dr(C) / r + 2 * dr(E) / r) + V * E
        out.append(((al, be), Cp, Ep, C, E))
    return out


def direct_SH(f, g):
    accS, accH = P.Accumulator(), P.Accumulator()
    hp = h_parts(g)
    for (fa1, fa2), A, B in P.f_parts(f):
        for (ga1, ga2), Cp, Ep, C, E in hp:
            meas = 8 * r1 * r2 * r
            accS.add(fa1 + ga1, fa2 + ga2, meas * (A * C * r1 ** 2 + (A * E + B * C) * D + B * E * r2 ** 2))
            accH.add(fa1 + ga1, fa2 + ga2, meas * (A * Cp * r1 ** 2 + (A * Ep + B * Cp) * D + B * Ep * r2 ** 2))
    return accS.integral(), accH.integral()


def main():
    lines = [__doc__.split("Run:")[0].strip(), "",
             f"{'bra (a b c zeta beta)':>24} {'ket':>24}  {'S (code)':>26} {'rel diff':>9}  "
             f"{'H (code)':>26} {'rel diff':>9}"]
    worst = {"S": 0, "H": 0}
    for f, g in PAIRS:
        t0 = time.time()
        with mp.workdps(hx.NDPS):
            sc, hc = hx.pair_SH(f, hx.ket_actions(g, Z, LAM))
        sd, hd = direct_SH(f, g)
        with mp.workdps(hx.NDPS):
            rs, rh = abs(sc - sd) / abs(sd), abs(hc - hd) / abs(hd)
        worst["S"], worst["H"] = max(worst["S"], rs), max(worst["H"], rh)
        lf, lg = f"{f.a} {f.b} {f.c} {f.alpha} {f.beta}", f"{g.a} {g.b} {g.c} {g.alpha} {g.beta}"
        lines.append(f"{lf:>24} {lg:>24}  {mp.nstr(sc, 20):>26} {mp.nstr(rs, 2):>9}  {mp.nstr(hc, 20):>26} "
                     f"{mp.nstr(rh, 2):>9}   ({time.time() - t0:.0f} s)")
        print(lines[-1], flush=True)
    lines.append("")
    lines.append("worst relative differences: " + ", ".join(f"{k} {mp.nstr(v, 2)}" for k, v in worst.items()))
    text = "\n".join(lines)
    print(lines[-1])
    with open(os.path.join(HERE, "x1r1_sh_direct_output.txt"), "w", encoding="utf-8") as fh:
        fh.write(text + "\n")
    return worst


if __name__ == "__main__":
    main()
