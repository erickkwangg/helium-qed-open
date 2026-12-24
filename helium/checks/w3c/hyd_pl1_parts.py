"""W3c run 29: the per-part split of B_1 and C_1 (NOTES.md section 40) tested on a hydrogen-like 1s state, where every
part is known in closed form (NOTES.md section 9). One electron only; no helium number, no integral over k.

For one electron P_pwf is run 3's first term and P_ver its second (hyd_pl1.py; run 22 checked the printed P_ver against
that second term, hyd_pl1_ver.py). dphi = g phi with g = -(Q - <Q>) + dphi_A/phi splits as

    g_Q = Z/(4 r) - Z^2/4          (-(Q - <Q>), Q = -Z/(4 r), <Q> = -Z^2/4)
    g_A = -(Z^2/2) (ln r - <ln r>)  (dphi_A / phi),

and hyd_pl1.py's source vector y (p dphi; p (g phi) = -i (x/r) e^(-Z r) N [g' - Z g]) splits the same way, term by term:
1/r^2 -> 1/s^2, 1/r -> 2/s^3, ln r -> (6/s^4)(11/6 - gamma - ln s), 1 -> 6/s^4 (s = zeta + Z; the map of hyd_pl1.build).
Then T_Q = 8 Z^4 y_Q.x, T_A = 8 Z^4 y_A.x and P_ver = run 3's second term, from one solve per k on run 3's n = 96 ladder.
A_Q and A_A, the parts' k -> infinity limits, are computed exactly in SymPy (`exact_parts`). The helium rows of section
40 suggest B_Q = 2 B_1, B_A = 0, B_ver = -B_1 and C_Q = -C_1, C_A = 2 C_1, C_ver = 0, with B_1 = sqrt(2) Z^5, C_1 = Z^6.

Run:  python helium/checks/w3c/hyd_pl1_parts.py [Z]     (about a minute; output in hyd_pl1_parts_output.txt)
Every fitted number is an estimate on a finite basis; the A's are exact.
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_pl1_parts as HP  # noqa: E402
import hyd_pl1 as H  # noqa: E402

EXPS = list(range(4, 15))            # k = 10^(e/2) Z^2, e = 4 .. 14: 10^2 .. 10^7 Z^2


def exact_parts(Z=1):
    """SymPy: <ln r>, <Q>, A_Q = 2 <(Q - <Q>) phi|p^2 phi>, A_A = -2 <dphi_A|p^2 phi> on phi = exp(-Z r) (normalized)."""
    import sympy as sp
    r = sp.symbols("r", positive=True)
    Zs = sp.Integer(Z)
    rho = Zs ** 3 / sp.pi * sp.exp(-2 * Zs * r) * 4 * sp.pi * r ** 2          # |phi|^2 d^3r, radial
    mean = lambda f: sp.simplify(sp.integrate(sp.expand(f * rho), (r, 0, sp.oo)))  # noqa: E731
    lnr = mean(sp.log(r))
    Qav = mean(-Zs / (4 * r))
    p2 = 2 * Zs / r - Zs ** 2                                                   # p^2 phi / phi
    AQ = sp.simplify(2 * mean((-Zs / (4 * r) - Qav) * p2))
    AA = sp.simplify(-2 * mean(-(Zs ** 2 / 2) * (sp.log(r) - lnr) * p2))
    assert sp.simplify(AQ + AA + 2 * Zs ** 4) == 0                              # their sum is YPP18's A_1 = -2 Z^4
    return {"lnr": lnr, "Q": Qav, "AQ": AQ, "AA": AA}


def split_y(zetas, Z, lnr):
    Z = mp.mpf(Z)
    yq, ya = [], []
    for z in zetas:
        s = z + Z
        # g_Q = Z/(4r) - Z^2/4: g' - Z g = -Z/(4 r^2) - Z^2/(4 r) + Z^3/4
        yq.append(-Z / (4 * s ** 2) - Z ** 2 / (2 * s ** 3) + 6 * (Z ** 3 / 4) / s ** 4)
        # g_A = -(Z^2/2)(ln r - <ln r>): g' - Z g = -Z^2/(2 r) + (Z^3/2) ln r - (Z^3/2) <ln r>
        ya.append(-Z ** 2 / s ** 3 + 3 * Z ** 3 / s ** 4 * (mp.mpf(11) / 6 - mp.euler - mp.log(s))
                  - 6 * (Z ** 3 / 2) * lnr / s ** 4)
    return mp.matrix(yq), mp.matrix(ya)


def main(Z=1):
    mp.mp.dps = H.DPS
    ex = exact_parts(Z)
    lnr, AQ, AA = (mp.mpf(str(ex[key].evalf(70))) for key in ("lnr", "AQ", "AA"))
    rows = H.Rows(Z, H.LADDERS[2])
    yq, ya = split_y(rows.zetas, Z, lnr)
    n = len(rows.zetas)
    worst = max(abs(yq[i] + ya[i] - rows.y[i]) / abs(rows.y[i]) for i in range(n))
    Zm = mp.mpf(Z)
    B1, C1 = mp.sqrt(2) * Zm ** 5, Zm ** 6
    print(f"hyd_pl1_parts: Z = {Z}, run 3's ladder n = {n}; exact (SymPy): <ln r> = {ex['lnr']}, <Q> = {ex['Q']},"
          f" A_Q = {ex['AQ']}, A_A = {ex['AA']} (sum -2 Z^4); B_1 = sqrt(2) Z^5, C_1 = Z^6")
    print(f"  y_Q + y_A against hyd_pl1's y: max relative difference {mp.nstr(worst, 3)}")
    ser = {"A": {}, "Q": {}, "ver": {}}
    print("  k/Z^2, then R_X = k X_N - A_X per part (P_ver: A = 0) and sqrt(k) R_X:")
    for e in EXPS:
        k = mp.mpf(10) ** (mp.mpf(e) / 2) * Zm ** 2
        x = rows.solve(k)
        tq = 8 * Zm ** 4 * sum(yq[i] * x[i] for i in range(n))
        ta = 8 * Zm ** 4 * sum(ya[i] * x[i] for i in range(n))
        _, t2 = rows.parts(k, x)
        kk = mp.nstr(k, 12)
        ser["Q"][kk], ser["A"][kk], ser["ver"][kk] = k * tq - AQ, k * ta - AA, k * t2
        print(f"    10^{e / 2:<4}: R_A = {mp.nstr(ser['A'][kk], 10):>15s}  R_Q = {mp.nstr(ser['Q'][kk], 10):>15s}"
              f"  R_ver = {mp.nstr(ser['ver'][kk], 10):>15s}   sqrt(k) R: {mp.nstr(mp.sqrt(k) * ser['A'][kk], 8):>11s}"
              f" {mp.nstr(mp.sqrt(k) * ser['Q'][kk], 8):>11s} {mp.nstr(mp.sqrt(k) * ser['ver'][kk], 8):>11s}")
    print("  fits per part (R = B/sqrt(k) + (C ln k + D)/k + (E + F ln k)/k^1.5), in units of B_1, C_1:")
    out = {}
    for X in ("A", "Q", "ver"):
        keys = sorted(ser[X], key=lambda s: mp.mpf(s))
        for lo, hi in ((3, 6), (4, 7)):
            ks = [kk for kk in keys if Zm ** 2 * 10 ** lo * 0.999 <= mp.mpf(kk) <= Zm ** 2 * 10 ** hi * 1.001]
            kv, rv = [mp.mpf(kk) for kk in ks], [ser[X][kk] for kk in ks]
            p, rms = HP.lsq(kv, rv, ("B", "C", "D", "E", "F"), {})
            q, rms2 = HP.lsq(kv, rv, ("C", "D", "E", "F"), {"B": HP.GUESS[X][0] * B1})
            out[(X, lo, hi)] = (p, q)
            print(f"    {X:>3s} k/Z^2 10^{lo}-10^{hi} ({len(ks)} k): free B/B_1 = {mp.nstr(p['B'] / B1, 8)}, C/C_1 ="
                  f" {mp.nstr(p['C'] / C1, 6)} (rms {mp.nstr(rms, 2)});  B fixed at {HP.GUESS[X][0]} B_1: C/C_1 ="
                  f" {mp.nstr(q['C'] / C1, 8)}, D = {mp.nstr(q['D'], 6)} (rms {mp.nstr(rms2, 2)})")
    dsum = mp.fsum(out[(X, 4, 7)][1]["D"] for X in ("A", "Q", "ver"))
    d1 = H.exact(Z)
    print(f"  D_A + D_Q + D_ver (B fixed, k/Z^2 10^4-10^7) = {mp.nstr(dsum, 8)};  appendix A's D_1 for one electron:"
          f" {mp.nstr(d1['D1_projected'], 8)} (p pi delta p projected onto L = 0), {mp.nstr(d1['D1_plain'], 8)} (kept)")
    return ex, out


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
