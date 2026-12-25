"""W3c run 49: where rule HE2P-E2's ω steps come from (a diagnostic after the rule's one application; not part of any
rule, and it changes nothing in the rule's value or u; NOTES.md section 62).

The rule's I2 is Q_pole + Q0 + Q12 + T (he_el2p.estimate). Q12 = sum over P1 and P2 of w [k S - sub], with sub = A +
B/sqrt k + (C ln k + D)/k from each Φ's own constants. This splits each step between two bases (r2 at ω_Φ 5 -> 6 and
6 -> 7, and r2 -> half at ω_Φ 6) into: the rows' part of Q12 (sum w k S), the constants' part (minus sum w sub, split by
A, B, C and D), and the steps of Q0, T and Q_pole as the estimator gives them; then, at four nodes of P1 and P2, the
step of the full row k P against the step of sub, to see whether the rows follow the change of Φ's own constants there.
Stored rows and constants only; seconds.

Run:  python helium/checks/w3c/he_el2p_diag.py > helium/checks/w3c/he_el2p_diag_output.txt
"""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2p  # noqa: E402


def parts(name, omega):
    d, rows = he_el2p.load(name)
    c = he_el2p.constants(omega)
    r = he_el2p.estimate(rows, c, mp.mpf(d["A_D"]), mp.mpf(d["k0"]))
    rows12, by = mp.mpf(0), {"A": mp.mpf(0), "B": mp.mpf(0), "C": mp.mpf(0), "D": mp.mpf(0)}
    for panel, _, ks, w in he_el2p.grid():
        if panel == "P0":
            continue
        k = mp.mpf(ks)
        rows12 += w * rows[ks][1]
        by["A"] += w * c["A"]
        by["B"] += w * c["B"] / mp.sqrt(k)
        by["C"] += w * c["C"] * mp.log(k) / k
        by["D"] += w * c["D"] / k
    assert abs(rows12 - sum(by.values()) - r["Q12"]) < mp.mpf("1e-25")
    return r, rows12, by, c


def main():
    mp.mp.dps = 40
    P = {n: parts(n, om) for n, om in he_el2p.BASES.items()}
    print("Rule HE2P-E2's bases: each Φ's own constants (he_2p_own_d_shared.json, run 44), and Q12 split into the rows'")
    print("part (sum over P1, P2 of w k S) and the constants' part (minus sum w sub); all in I2 (E_L2 = (4/3pi) I2).")
    for n, (r, rows12, by, c) in P.items():
        print(f"  {n:8s} A {mp.nstr(c['A'], 10)}  B {mp.nstr(c['B'], 10)}  C {mp.nstr(c['C'], 10)}  D {mp.nstr(c['D'], 10)}"
              f"  rows {mp.nstr(rows12, 12)}  constants {mp.nstr(-sum(by.values()), 12)}  Q12 {mp.nstr(r['Q12'], 12)}")
    print("Steps (later basis minus earlier):")
    for a, b in (("r2_w5", "r2_w6"), ("r2_w6", "r2_w7"), ("r2_w6", "half_w6")):
        ra, rowa, bya, _ = P[a]
        rb, rowb, byb, _ = P[b]
        cons = {x: -(byb[x] - bya[x]) for x in "ABCD"}
        print(f"  {b} - {a}: I2 {mp.nstr(rb['I2'] - ra['I2'], 6)} = Q_pole {mp.nstr(rb['Q_pole'] - ra['Q_pole'], 4)}"
              f" + Q0 {mp.nstr(rb['Q0'] - ra['Q0'], 5)} + T {mp.nstr(rb['T'] - ra['T'], 5)}"
              f" + Q12 {mp.nstr(rb['Q12'] - ra['Q12'], 6)};  Q12 = rows {mp.nstr(rowb - rowa, 6)} + constants "
              f"{mp.nstr(sum(cons.values()), 6)} (" + ", ".join(f"{x} {mp.nstr(v, 4)}" for x, v in cons.items()) + ")")
    print("Steps of the full row k P and of sub at single nodes (r2; later state minus earlier):")
    G = [g for g in he_el2p.grid() if (g[0], g[1]) in (("P1", 0), ("P1", 11), ("P2", 0), ("P2", 11))]
    for a, b in (("r2_w5", "r2_w6"), ("r2_w6", "r2_w7")):
        ca, cb = P[a][3], P[b][3]
        ra, rb = he_el2p.load(a)[1], he_el2p.load(b)[1]
        cells = []
        for _, _, ks, _ in G:
            k = mp.mpf(ks)
            sub = lambda c: c["A"] + c["B"] / mp.sqrt(k) + (c["C"] * mp.log(k) + c["D"]) / k  # noqa: E731
            cells.append(f"k {mp.nstr(k, 4)}: kP {mp.nstr(rb[ks][0] - ra[ks][0], 3)}, sub {mp.nstr(sub(cb) - sub(ca), 3)}")
        print(f"  {b} - {a}: " + ";  ".join(cells))


if __name__ == "__main__":
    main()
