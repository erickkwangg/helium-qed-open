"""W3c: rule HE2P-E2 (NOTES.md section 59), E_L2 of helium 2³P, formed from stored rows only.

THE ESTIMATOR AND ITS u ARE FIXED BY RULE HE2P-E2 (run 45), pushed before any row of its bases on its grid existed. This
file implements the rule; in run 45 it was tested only on He⁺ (one electron) with and without a synthetic pole, where the
answer is known. Every number it prints is an estimate.

    E_L2 = (4/3pi) I2,  I2 = PV int_0^inf dk [k P - A - B/sqrt k - (C ln k + D)/k theta(k - 1)],
    P(k) = A_D/(k0 - k) + S(k)  (the 2³S pole of the 3S channel deflated, he_2p_dj / he_2p_own_d_shared.trial),
    Q_pole = PV int_0^K k A_D/(k0 - k) dk = A_D [-K - k0 ln((K - k0)/k0)]           (section 48, closed form),
    Q0  = sum_P0 w (k S - A) - 2B,     Q12 = sum_(P1, P2) w [k S - A - B/sqrt k - (C ln k + D)/k],
    T   = 2E/sqrt K + (G + H (ln K + 1))/K + 2I/(3 K^1.5),  E, G, H, I by least squares (equal weights) of
          y = k^1.5 R, R = k P - A - B/sqrt k - (C ln k + D)/k (the full row), on the 12 P2 nodes,
    I2  = Q_pole + Q0 + Q12 + T;   grid: 12 Gauss-Legendre nodes on each of P0 = [0, 1] (in ln(k + 1/25)),
          P1 = [1, 1e2] and P2 = [1e2, K] (in ln k), K = 1e3 (he_kgrid.nodes).
    A, B, C, D: the state's own, he_2p_own_d_shared.json (run 44). Bases (he_el2p_rows.py): r2 at omega 5, 6, 7; half at 6.
    Value: I2* = I2[half, 6] + I2[r2, 7] - I2[r2, 6];  E_L2(2³P) = (4/3pi) I2*.
    u (in I2, added linearly): u_quad 1e-5; u_dens 2|I2[half, 6] - I2[r2, 6]|; u_omega 2|D7| if |D7| <= |D6|/2 else
      max(|D6| + |D7|, 2|D7|) (D6 = I2[r2,6] - I2[r2,5], D7 = I2[r2,7] - I2[r2,6]); u_tail max(|T_a - T|, |T_b - T|)
      + 0.02 |T| on half at 6 (T_a: P2 nodes k >= 200; T_b: k <= 600); u_const 1e-5.
    Guards, every basis: (c) |P(0) solve - identity| < 1e-3, mixed form < 1e-20; (b) < 1e-40; (a) < 1e-40; (e) < 1e-30;
      and g6, the rms of the main fit < 1 (in y). A failed guard labels the value exploratory.

Run:  python helium/checks/w3c/he_el2p.py hep      (the estimator on He⁺ with and without a synthetic pole; a test)
      python helium/checks/w3c/he_el2p.py          (helium: needs the rule's rows in he_el2p_rows/; prints the value,
                                                    the u terms and the guards)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_kgrid  # noqa: E402

K = 1000
N_GRID = 12
NODE_DPS = 50
PANELS = (("P0", 0, 1), ("P1", 1, 100), ("P2", 100, K))
OUT = os.path.join(HERE, "he_el2p_rows")
U_QUAD = mp.mpf("1e-5")
U_CONST = mp.mpf("1e-5")
BIAS = "0.02"                  # the tail fit's bias allowance, a fraction of T (section 58's calibration); a string, so
                               # that it takes the precision of the call (he_kgrid.D0's lesson, section 27)
HEP_I2 = mp.mpf("738.92531715524")


def grid():
    """[(panel, index, k string, weight)] of the rule's grid, at NODE_DPS digits (the same strings every time)."""
    out = []
    with mp.workdps(NODE_DPS):
        for p in PANELS:
            for i, (k, w) in enumerate(he_kgrid.nodes(p, N_GRID)):
                out.append((p[0], i, mp.nstr(k, 45, strip_zeros=False), w))
    return out


def fit_tail(pts, Kt=K):
    """Least squares of y = E + (G + H ln k)/sqrt k + I/k on [(k, y)]; returns (E, G, H, I), T beyond Kt, rms."""
    A = mp.matrix([[1, 1 / mp.sqrt(k), mp.log(k) / mp.sqrt(k), 1 / k] for k, _ in pts])
    sol, res = mp.qr_solve(A, mp.matrix([v for _, v in pts]))
    E, G, H, I = sol
    Km = mp.mpf(Kt)
    T = 2 * E / mp.sqrt(Km) + (G + H * (mp.log(Km) + 1)) / Km + 2 * I / (3 * Km ** mp.mpf("1.5"))
    return (E, G, H, I), T, res / mp.sqrt(len(pts))


def estimate(rows, c, AD, k0):
    """rows: {k string: (k P, k S)} on the rule's grid (k P the full row, k S its smooth part); c: A, B, C, D of the
    state; AD, k0: the pole's residue and position on the same basis. Returns the parts of I2, the fit and T_a, T_b."""
    G = grid()
    assert {g[2] for g in G} <= set(rows), "rows missing on the grid"
    A, B, C, D = c["A"], c["B"], c["C"], c["D"]
    Km = mp.mpf(K)
    q_pole = AD * (-Km - k0 * mp.log((Km - k0) / k0))
    Q0, Q12, pts = mp.mpf(0), mp.mpf(0), []
    for panel, _, ks, w in G:
        k = mp.mpf(ks)
        kp, kS = rows[ks]
        if panel == "P0":
            Q0 += w * (kS - A)
        else:
            sub = A + B / mp.sqrt(k) + (C * mp.log(k) + D) / k
            Q12 += w * (kS - sub)
            if panel == "P2":
                pts.append((k, k ** mp.mpf("1.5") * (kp - sub)))
    Q0 -= 2 * B
    pts.sort()
    fit, T, rms = fit_tail(pts)
    _, T_a, _ = fit_tail([p for p in pts if p[0] >= 200])
    _, T_b, _ = fit_tail([p for p in pts if p[0] <= 600])
    return {"Q_pole": q_pole, "Q0": Q0, "Q12": Q12, "T": T, "I2": q_pole + Q0 + Q12 + T, "fit": fit, "rms": rms,
            "T_a": T_a, "T_b": T_b, "y": pts,
            "n": (len(pts), len([p for p in pts if p[0] >= 200]), len([p for p in pts if p[0] <= 600]))}


def u_tail(r):
    return max(abs(r["T_a"] - r["T"]), abs(r["T_b"] - r["T"])) + mp.mpf(BIAS) * abs(r["T"])


# --- He⁺: tests of this code (one electron; no helium number) --------------------------------------------------------

def hep_rows():
    """He⁺'s exact rows on rule H-E2's ladder L96 at the rule's nodes: {k string: k P}, and He⁺'s exact constants."""
    import hyd_el2
    mp.mp.dps = 40
    rows = hyd_el2.Rows(2, hyd_el2.L96)
    out = {}
    for _, _, ks, _ in grid():
        out[ks] = rows.kp(mp.mpf(ks))
    ex = rows.ex
    return out, {"A": ex["A2"], "B": ex["B2"], "C": ex["C2"], "D": ex["D2"]}


def hep_test(a=mp.mpf("0.00637"), k0=mp.mpf("0.0420652")):
    """(1) He⁺ without a pole: I2 against rule H-E2's (the tail beyond 1e3 fitted on 12 nodes of [1e2, 1e3]).
    (2) He⁺ plus a synthetic pole k a/(k0 - k), whose constants shift A by -a and D by -a k0: the estimator must move by
    PV int_0^inf [k/(k0 - k) + 1 + k0 theta(k - 1)/k] a dk = a k0 ln k0, to the size of the pole's 1/k^2 tail only."""
    kp, c = hep_rows()
    r1 = estimate({k: (v, v) for k, v in kp.items()}, c, mp.mpf(0), k0)
    rows2 = {}
    for ks, v in kp.items():
        k = mp.mpf(ks)
        rows2[ks] = (v + k * a / (k0 - k), v)
    c2 = dict(c, A=c["A"] - a, D=c["D"] - a * k0)
    r2 = estimate(rows2, c2, a, k0)
    shift = r2["I2"] - r1["I2"]
    print("He+ (Z = 2), exact rows on L96 at the 36 nodes of rule HE2P-E2's grid (K = 1e3), He+'s exact A, B, C, D:")
    print(f"  (1) Q0 {mp.nstr(r1['Q0'], 15)}  Q12 {mp.nstr(r1['Q12'], 15)}  T {mp.nstr(r1['T'], 10)} (rms "
          f"{mp.nstr(r1['rms'], 3)}; T_a {mp.nstr(r1['T_a'], 8)}, T_b {mp.nstr(r1['T_b'], 8)}); I2 {mp.nstr(r1['I2'], 12)}; "
          f"rule H-E2's {mp.nstr(HEP_I2, 12)}; difference {mp.nstr(r1['I2'] - HEP_I2, 4)}; u_tail {mp.nstr(u_tail(r1), 4)}")
    print(f"  (2) with a pole a = {mp.nstr(a, 6)} at k0 = {mp.nstr(k0, 8)}: Q_pole {mp.nstr(r2['Q_pole'], 12)}; I2 moves by "
          f"{mp.nstr(shift, 15)}, a k0 ln k0 = {mp.nstr(a * k0 * mp.log(k0), 15)}; difference "
          f"{mp.nstr(shift - a * k0 * mp.log(k0), 3)}")
    return r1, r2, shift, a * k0 * mp.log(k0)


# --- helium ----------------------------------------------------------------------------------------------------------

def load(name):
    d = json.load(open(os.path.join(OUT, f"{name}.json")))
    rows = {r["k"]: (mp.mpf(r["kP"]), mp.mpf(r["kS"])) for r in d["rows"]}
    return d, rows


def constants(omega):
    """A, B, C, D of the shared 2³P state at omega, as stored by run 44 (he_2p_own_d_shared.json)."""
    js = json.load(open(os.path.join(HERE, "he_2p_own_d_shared.json")))
    e = js[str(omega)] if str(omega) in js else js["states"][str(omega)]
    return {"A": mp.mpf(e["A2"]), "B": mp.mpf(e["B"]), "C": mp.mpf(e["C"]), "D": mp.mpf(e["D"])}


BASES = {"r2_w5": 5, "r2_w6": 6, "r2_w7": 7, "half_w6": 6}
GUARD_LIMITS = {"(c) solve": mp.mpf("1e-3"), "(b)": mp.mpf("1e-40"), "(a)": mp.mpf("1e-40"), "(e)": mp.mpf("1e-30"),
                "(c) mixed": mp.mpf("1e-20")}


def guards(d):
    """{guard: (largest |value| on this basis, limit)} from a stored rows file."""
    out = {"(c) solve": abs(mp.mpf(d["(c) solve"])), "(b)": abs(mp.mpf(d["(b)"])),
           "(c) mixed": abs(mp.mpf(d["(c) mixed"]))}
    for g in ("(a)", "(e)"):
        vals = [abs(mp.mpf(r[g])) for r in d["rows"] if g in r]
        out[g] = max(vals) if vals else mp.inf            # a missing guard fails
    return {g: (v, GUARD_LIMITS[g]) for g, v in out.items()}


def combine(res):
    """Rule HE2P-E2's value and u (in I2) from the estimates of its four bases (a dict of estimate() outputs)."""
    I2 = res["half_w6"]["I2"] + res["r2_w7"]["I2"] - res["r2_w6"]["I2"]
    D6 = res["r2_w6"]["I2"] - res["r2_w5"]["I2"]
    D7 = res["r2_w7"]["I2"] - res["r2_w6"]["I2"]
    geometric = abs(D7) <= abs(D6) / 2
    u = {"quad": U_QUAD, "density": 2 * abs(res["half_w6"]["I2"] - res["r2_w6"]["I2"]),
         "omega": 2 * abs(D7) if geometric else max(abs(D6) + abs(D7), 2 * abs(D7)),
         "tail": u_tail(res["half_w6"]), "const": U_CONST}
    return I2, u, geometric, D6, D7


def helium():
    mp.mp.dps = 40
    data = {n: load(n) for n in BASES}
    res = {}
    for n, om in BASES.items():
        d, rows = data[n]
        assert d["omega"] == om and d["ladder"] == n.split("_")[0]
        res[n] = estimate(rows, constants(om), mp.mpf(d["A_D"]), mp.mpf(d["k0"]))
    I2, u, geometric, D6, D7 = combine(res)
    pref = 4 / (3 * mp.pi)
    print("rule HE2P-E2: E_L2 of helium 2³P (an estimate; NOTES.md section 59)")
    for n, r in res.items():
        print(f"  {n:8s} Q_pole {mp.nstr(r['Q_pole'], 12)}  Q0 {mp.nstr(r['Q0'], 12)}  Q12 {mp.nstr(r['Q12'], 12)}  "
              f"T {mp.nstr(r['T'], 8)}  I2 {mp.nstr(r['I2'], 12)}  (fit rms {mp.nstr(r['rms'], 3)}, E {mp.nstr(r['fit'][0], 6)}, "
              f"T_a {mp.nstr(r['T_a'], 8)}, T_b {mp.nstr(r['T_b'], 8)})")
    print(f"  I2* = {mp.nstr(I2, 12)};  D6 {mp.nstr(D6, 4)}, D7 {mp.nstr(D7, 4)};  u terms: "
          + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in u.items())
          + ("" if geometric else "  [omega does not converge geometrically]"))
    ok = True
    for n, (d, _) in data.items():
        g = guards(d)
        ok &= all(v < lim for v, lim in g.values())
        print(f"  guards {n}: " + ", ".join(f"{k} {mp.nstr(v, 2)} -> {v < lim}" for k, (v, lim) in g.items()))
    g6 = res["half_w6"]["rms"] < 1
    ok &= g6
    print(f"  guard g6: rms of the main fit {mp.nstr(res['half_w6']['rms'], 3)} -> {g6};  all guards pass: {ok}")
    print(f"  E_L2(2³P) = {mp.nstr(pref * I2, 10)}  u = {mp.nstr(pref * sum(u.values()), 3)}  (alpha^7 m)"
          + ("" if ok else "  [a guard failed: exploratory]"))
    return I2, u, ok


if __name__ == "__main__":
    if sys.argv[1:] == ["hep"]:
        mp.mp.dps = 40
        hep_test()
    else:
        helium()
