"""W3c: rule HE-E2 (NOTES.md section 23), E_L2 of helium 2³S, formed from stored rows only.

THE ESTIMATOR AND ITS u ARE FIXED BY RULE HE-E2 (run 14, commit 0caed8b), pushed before any row of its bases existed.
This file implements the rule; it was written in run 14 and tested only on He⁺ (one electron), where the value is known
from rule H-E2. Every number it prints is an estimate.

    E_L2 = (4/3pi) I2,  I2 = int_0^inf dk [k P - A - B/sqrt k - (C ln k + D)/k theta(k - 1)],
    R(k) = k P - A - B/sqrt k - (C ln k + D)/k,
    Q0  = sum_P0 w (k P - A) - 2B,     Q12 = sum_(P1, P2) w R,      (G(12) of he_kgrid; K = 10^4)
    T   = 2E/sqrt K + (G + H (ln K + 1))/K + 2I/(3 K^1.5),  E, G, H, I by least squares (equal weights) of
          y = k^1.5 R = E + (G + H ln k)/sqrt k + I/k on the P2 nodes with k >= 300,
    I2  = Q0 + Q12 + T.
    Value: I2* = I2[ext] + I2[half, 7] - I2[half, 5], ext = halfx2 + (halfx2 - halfx)/3 row by row.
    u (in I2, added linearly): u_quad 1e-6; u_ladder 2|I2[halfx2] - I2[halfx]|; u_route |I2[half_x1r1] - I2[ext]|;
      u_tail max(|T_a - T|, |T_b - T|) + 0.005 |T| (T_a: P2 nodes k >= 700; T_b: 300 <= k <= 6000; ext rows);
      u_omega 2|D7| if |D7| <= |D6|/2 else max(|D6| + |D7|, 2|D7|) (D6 = I2[half,6] - I2[half,5],
      D7 = I2[half,7] - I2[half,6]); u_const 1e-5.
    Amended in run 15 (NOTES.md section 23, "Amendment"), before the rule's first application and before any integral
    of helium rows over k: u_ladder was |I2[ext] - I2[halfx2]|, a sixth of PREREGISTRATION.md section 2's "twice the
    change between the two largest bases"; u_omega gains the floor 2|D7| for the same reason.
    Guards: g1 |P_N(0) - P0_exact| < 1e-3 on every basis; g2 0.67 < q < 1.5, q = (Delta/sqrt k at k ~ 9584) /
      (Delta/sqrt k at k ~ 1334), Delta = kP_halfx2 - kP_halfx; g3 rms of the main fit < 1; g4 every radius < 1e-30.

Constants of psi (rule HE-E2): A = <a|v>/N, C = C(psi), B = -sqrt(2) C(psi) (= B2 (1 + rho) for Z = 2), D = D(psi), all
from he_own_d.d_own_of on psi at omega_psi (double precision; their errors move I2 by less than u_const).

Run:  python helium/checks/w3c/he_el2.py hep     (the estimator on He⁺, Z = 2, rows on G(12) from hyd_el2's L96; a test)
      python helium/checks/w3c/he_el2.py         (helium: needs he_el2_rows/ halfx_w5, halfx2_w5, half_w5, half_w6,
                                                  half_w7, half_x1r1_w5; prints the value, the u terms and the guards)
"""
import json
import math
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_kgrid  # noqa: E402
import he_el2_rows  # noqa: E402

K = 10000
U_QUAD = mp.mpf("1e-6")
U_CONST = mp.mpf("1e-5")


def weights():
    """{k string: (panel, weight)} of G(12), the strings as he_el2_rows.grid() makes them."""
    out = {}
    with mp.workdps(he_el2_rows.NODE_DPS):
        for p in he_kgrid.PANELS:
            for k, w in he_kgrid.nodes(p, he_el2_rows.N_GRID):
                out[mp.nstr(k, 45, strip_zeros=False)] = (p[0], w)
    return out


def fit_tail(pts):
    """Least squares of y = E + (G + H ln k)/sqrt k + I/k on [(k, y)]; returns (E, G, H, I), T beyond K, rms."""
    A = mp.matrix([[1, 1 / mp.sqrt(k), mp.log(k) / mp.sqrt(k), 1 / k] for k, _ in pts])
    y = mp.matrix([v for _, v in pts])
    sol, res = mp.qr_solve(A, y)
    E, G, H, I = sol
    Km = mp.mpf(K)
    T = 2 * E / mp.sqrt(Km) + (G + H * (mp.log(Km) + 1)) / Km + 2 * I / (3 * Km ** mp.mpf("1.5"))
    rms = res / mp.sqrt(len(pts))
    return (E, G, H, I), T, rms


def estimate(rows, c):
    """rows: {k string: k P}; c: dict A, B, C, D. Returns Q0, Q12, T, I2, the fit, rms, T_a, T_b."""
    W = weights()
    assert set(W) <= set(rows), "rows missing on the grid"
    A, B, C, D = c["A"], c["B"], c["C"], c["D"]
    Q0, Q12, tail_pts = mp.mpf(0), mp.mpf(0), []
    for ks, (panel, w) in W.items():
        k, kp = mp.mpf(ks), rows[ks]
        if panel == "P0":
            Q0 += w * (kp - A)
        else:
            R = kp - A - B / mp.sqrt(k) - (C * mp.log(k) + D) / k
            Q12 += w * R
            if panel == "P2" and k >= 300:
                tail_pts.append((k, k ** mp.mpf("1.5") * R))
    Q0 -= 2 * B
    tail_pts.sort()
    fit, T, rms = fit_tail(tail_pts)
    _, T_a, _ = fit_tail([p for p in tail_pts if p[0] >= 700])
    _, T_b, _ = fit_tail([p for p in tail_pts if p[0] <= 6000])
    return {"Q0": Q0, "Q12": Q12, "T": T, "I2": Q0 + Q12 + T, "fit": fit, "rms": rms, "T_a": T_a, "T_b": T_b,
            "n_tail": (len(tail_pts), len([p for p in tail_pts if p[0] >= 700]), len([p for p in tail_pts if p[0] <= 6000]))}


# --- He⁺: a test of this code against rule H-E2's value (one electron; no helium number) ---------------------------

def hep_test(workers=4):
    import multiprocessing as mpc
    import hyd_el2
    mp.mp.dps = 60
    rows_obj = hyd_el2.Rows(2, hyd_el2.L96)
    ks = list(weights())
    global _HEP
    _HEP = rows_obj
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_hep_kp, ks, chunksize=1)
    rows = dict(zip(ks, vals))
    ex = rows_obj.ex
    c = {"A": ex["A2"], "B": ex["B2"], "C": ex["C2"], "D": ex["D2"]}
    out = estimate(rows, c)
    ref = mp.mpf("738.92531715524")            # rule H-E2's I2 for Z = 2 (hyd_el2_output.txt), u_tail 0.038 there
    print("He+ (Z = 2), exact rows on L96 at the 36 nodes of G(12), He+'s exact A, B, C, D; rule HE-E2's estimator:")
    print(f"  Q0 {mp.nstr(out['Q0'], 15)}  Q12 {mp.nstr(out['Q12'], 15)}  T {mp.nstr(out['T'], 10)}  (fit on "
          f"{out['n_tail'][0]} nodes, rms {mp.nstr(out['rms'], 3)}; T_a {mp.nstr(out['T_a'], 8)} on {out['n_tail'][1]}, "
          f"T_b {mp.nstr(out['T_b'], 8)} on {out['n_tail'][2]})")
    u_tail = max(abs(out["T_a"] - out["T"]), abs(out["T_b"] - out["T"])) + mp.mpf("0.005") * abs(out["T"])
    print(f"  I2 {mp.nstr(out['I2'], 15)}; rule H-E2's I2 {mp.nstr(ref, 15)}; difference {mp.nstr(out['I2'] - ref, 4)}; "
          f"this rule's u_tail on these rows {mp.nstr(u_tail, 4)}")
    return out, ref, u_tail


_HEP = None


def _hep_kp(ks):
    with mp.workdps(60):
        return _HEP.kp(mp.mpf(ks))


# --- helium ----------------------------------------------------------------------------------------------------------

def load(name):
    d = json.load(open(os.path.join(he_el2_rows.OUT, f"{name}.json")))
    rows = {r["k"]: mp.mpf(r["kP"]) for r in d["rows"]}
    radmax = max(float(r["rad"]) for r in d["rows"])
    return d, rows, radmax


def psi_constants(om):
    import he_own_d
    import he_pl2
    from fractions import Fraction
    mp.mp.dps = he_pl2.DPS
    basis, xs, E = he_pl2.solve_psi(om)
    psi, _, _, _ = he_pl2.psi_functions(basis, xs)
    o = he_own_d.d_own_of(psi, Fraction(mp.nstr(E, 60)), 2, verbose=False)
    C = mp.mpf(o["C(psi)"])
    return {"A": mp.mpf(o["A2(psi)"]), "B": -mp.sqrt(2) * C, "C": C, "D": mp.mpf(o["D(psi)"])}


def helium():
    mp.mp.dps = 40
    names = ["halfx_w5", "halfx2_w5", "half_w5", "half_w6", "half_w7", "half_x1r1_w5"]
    data = {n: load(n) for n in names}
    consts = {om: psi_constants(om) for om in (5, 6, 7)}
    mp.mp.dps = 40
    g1 = {n: abs(mp.mpf(d["P_N(0)"][0]) - mp.mpf(d["P0_exact"])) for n, (d, _, _) in data.items()}
    g4 = max(r for _, _, r in data.values())
    rx, rx2 = data["halfx_w5"][1], data["halfx2_w5"][1]
    ext = {k: rx2[k] + (rx2[k] - rx[k]) / 3 for k in rx2}
    W = weights()
    p2 = sorted((mp.mpf(k), k) for k, (p, _) in W.items() if p == "P2")
    k_top, k_mid = p2[-1], min(p2, key=lambda t: abs(t[0] - 1334))
    q = ((rx2[k_top[1]] - rx[k_top[1]]) / mp.sqrt(k_top[0])) / ((rx2[k_mid[1]] - rx[k_mid[1]]) / mp.sqrt(k_mid[0]))
    res = {"ext": estimate(ext, consts[5]), "halfx2": estimate(rx2, consts[5]), "halfx": estimate(rx, consts[5]),
           "route": estimate(data["half_x1r1_w5"][1], consts[5])}
    for om in (5, 6, 7):
        res[f"half{om}"] = estimate(data[f"half_w{om}"][1], consts[om])
    I2 = res["ext"]["I2"] + res["half7"]["I2"] - res["half5"]["I2"]
    D6, D7 = res["half6"]["I2"] - res["half5"]["I2"], res["half7"]["I2"] - res["half6"]["I2"]
    geometric = abs(D7) <= abs(D6) / 2
    u = {"quad": U_QUAD, "ladder": 2 * abs(res["halfx2"]["I2"] - res["halfx"]["I2"]),
         "route": abs(res["route"]["I2"] - res["ext"]["I2"]),
         "tail": max(abs(res["ext"]["T_a"] - res["ext"]["T"]), abs(res["ext"]["T_b"] - res["ext"]["T"]))
         + mp.mpf("0.005") * abs(res["ext"]["T"]),
         "omega": 2 * abs(D7) if geometric else max(abs(D6) + abs(D7), 2 * abs(D7)), "const": U_CONST}
    pref = 4 / (3 * mp.pi)
    print("rule HE-E2: E_L2 of helium 2³S (an estimate; NOTES.md section 23)")
    for name, r in res.items():
        print(f"  {name:7s} Q0 {mp.nstr(r['Q0'], 12)}  Q12 {mp.nstr(r['Q12'], 12)}  T {mp.nstr(r['T'], 8)}  "
              f"I2 {mp.nstr(r['I2'], 12)}  (fit rms {mp.nstr(r['rms'], 3)}, T_a {mp.nstr(r['T_a'], 8)}, T_b {mp.nstr(r['T_b'], 8)})")
    print(f"  I2* = {mp.nstr(I2, 12)};  u terms: " + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in u.items())
          + ("" if geometric else "  [omega does not converge geometrically]"))
    print(f"  guards: g1 " + ", ".join(f"{n} {mp.nstr(v, 2)}" for n, v in g1.items())
          + f" -> {all(v < mp.mpf('1e-3') for v in g1.values())};  g2 q = {mp.nstr(q, 4)} -> {0.67 < q < 1.5};  "
          f"g3 rms {mp.nstr(res['ext']['rms'], 3)} -> {res['ext']['rms'] < 1};  g4 {g4:.1e} -> {g4 < 1e-30}")
    print(f"  E_L2(2³S) = {mp.nstr(pref * I2, 10)}  u = {mp.nstr(pref * sum(u.values()), 3)}  (alpha^7 m)")


if __name__ == "__main__":
    if sys.argv[1:] == ["hep"]:
        hep_test()
    else:
        helium()
