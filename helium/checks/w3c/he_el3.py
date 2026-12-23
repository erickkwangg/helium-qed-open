"""W3c: rule HE-E3 (NOTES.md section 31), E_L3 of helium 2³S, formed from stored rows only.

THE ESTIMATOR AND ITS u ARE FIXED HERE (run 21), PUSHED BEFORE ANY ROW OF ITS BASES ON ITS GRID EXISTS. Before it only
pointwise rows at other k (he_pl3_reach_output.txt, run 18/19, and run 21's diagnostics in he_el3_diag_output.txt) and
He⁺'s exact rows (`calib`, `hep`) had been looked at; no integral of helium rows over k had been formed. Every number it
produces is an estimate (PREREGISTRATION.md section 2); u is a numerical uncertainty, its terms added linearly.

Definition (YPP18 `eqL3`; sections 2, 8, 27): E_L3 = (2/3pi) I3 in units of alpha^7 m, with
    I3 = int_0^inf dk [ k R(k)/10 - A3 - B3/sqrt(k) - (C3 ln k + D3)/k theta(k - 1) ],
k R(k)/10 = k P_L3 - G3 k^2 - F3 k exactly (section 27), theta at k = 1 hartree (as rules H-E3 and HE-E2).

psi: 2³S on R3c's pair (5/2, 4/5) at omega_psi (he_pl2.solve_psi). Main omega_psi = 7; 5 and 6 for u_omega.

Constants of each psi (its own, CONSTANTS below): A3 from he_a3_own_output.txt (run 18, H3's 3-D rule, the highest
order); B3, C3, D3 by the finite-part form of section 30 with one constant per part (he_d3_own_output.txt, grid 0):
B3 = (2 sqrt2/3) P1_X + sqrt2 P1_Y, C3 = -Lam/2, D3 = FP/N + kappa_X Lam_X + kappa_Y Lam_Y. The alternative set ALT
(A3 of he_d3_own grid 0; B3 = 2 sqrt2 S and C3 = -2 Z S, the cusp-scaled values of sections 28 and 29; D3 with one
kappa) enters only u_const.

Rows (he_el3_rows.py; k R_N(k)/10 at the 36 nodes of G(12), section 22, and at k = 0), all on the ladder densex:
    o6w7   omega_D = omega_P = 6, omega_psi 7     (the largest basis; the value)
    o5w7   omega 5, omega_psi 7                   (u_basis)
    ext    ladder ext, omega 5, omega_psi 7       (u_ladder: kappa_max 10 240 against 20 480)
    o5w5, o5w6                                    (u_omega, with o5w7)

Estimator, for one set of rows and constants. Rs(k) = k R_N/10 - A3 - B3/sqrt k - (C3 ln k + D3)/k.
  - The rows carry a basis error that is a constant delta0 in k R_N/10 for k >~ 300 (section 31: on densex at omega_psi
    7 the step omega 5 -> 6 is -2.15e-4, the same to 0.3 % from k = 1 024 to 65 536; the stored rows follow
    E + (G + H ln k)/sqrt k + I/k + delta0 k^1.5 with rms 0.008 on k = 300 to 8 192). So the fit is
      y(k) = k^1.5 Rs(k) = E + (G + H ln k)/sqrt k + I/k + delta0 k^1.5     (form EGHI + offset),
    least squares with equal weights on the 8 nodes of P2 with k >= 300 (k ~ 429 to 9 584).
  - Q0 = sum_P0 w (k R_N/10 - A3) - 2 B3;  Q12 = sum_(P1, P2) w Rs.
  - The offset is removed from k >= 1: Q12 - delta0 (K - 1), K = 10^4 (on P0 it is left in; u_onset covers that).
  - T = 2E/sqrt K + (G + H (ln K + 1))/K + 2I/(3 K^1.5), the fitted shape beyond K without the offset.
  - I3 = Q0 + Q12 - delta0 (K - 1) + T.
Value: I3* = I3[o6w7]; E_L3(2³S) = (2/3pi) I3*.

u (in I3; E_L3's u is (2/3pi) times their sum):
  - u_basis  = 2 |I3[o6w7] - I3[o5w7]| (PREREGISTRATION.md section 2: twice the change between the two largest bases);
  - u_ladder = 2 |I3[o5w7] - I3[ext]|;
  - u_omega  with D6 = I3[o5w6] - I3[o5w5], D7 = I3[o5w7] - I3[o5w6]: 2|D7| if |D7| <= |D6|/2, else
               max(|D6| + |D7|, 2|D7|) (and the output says that omega_psi does not converge geometrically);
  - u_fit    = max(|I3_a - I3|, |I3_b - I3|) on o6w7: a from the P2 nodes with k >= 700 (7 nodes), b from those
               with 300 <= k <= 8 100 (7 nodes);
  - u_onset  = 300 |delta0[o6w7]| (below k = 300 the offset is not measured; assumed to build up monotonically within
               [0, delta0], so the correction on [1, 300] is wrong by at most 300 delta0, and on P0 by at most delta0);
  - u_const  = |I3[o6w7 with ALT] - I3[o6w7]|;
  - u_cal    = U_CAL, fixed by `hep` before any helium row: twice the larger error of this estimator on He⁺'s exact
               rows, without and with an added offset 5e-4 k/(k + 6) (which is not constant on the fit window).
Guards (printed with the value; if one fails, the value is exploratory until a deviation says why it may be used):
  g1, |R_N(0)/10[o6w7] - R_N(0)/10[o5w7]| < 1e-3 (the k = 0 plateau, -F3 of section 27, agrees between bases);
  g2, the rms residual of the main fit < 1 (in y) on every set of rows;
  g3, 0 < delta0[o6w7] < delta0[o5w7] (the larger basis has the smaller offset);
  g4, every row's arb radius < 1e-30.
Assumptions, stated: the EGHI shape beyond K (calibrated on He⁺, section 31; no ln k/k^1.5 term, as for one
electron); the rows' basis error constant in k R_N/10 on the fit window; the constants of section 30 (one-electron
per-part constants carried over).
Not covered: E_L1, E_L, 2³P; the comparison (task step 6, by a script written before it is run).

Run:  python helium/checks/w3c/he_el3.py calib    (He⁺ exact rows: tail forms against the true tail; no helium number)
      python helium/checks/w3c/he_el3.py hep      (He⁺: the rule's estimator, without and with an added offset; U_CAL)
      python helium/checks/w3c/he_el3.py          (the rule, from the stored rows in he_el3_rows/)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2  # noqa: E402

K = 10000
ROWS = os.path.join(HERE, "he_el3_rows")
U_CAL = "0.033"       # from `hep` (run 21: 2 x 0.0165, rounded up), fixed before any helium row existed

# psi's own constants (strings as printed in the stored outputs named in the docstring)
CONSTANTS = {
    5: {"A3": "-49.774771862373", "B3": "375.573664", "C3": "-531.141338093623", "D3": "1174.482074"},
    6: {"A3": "-49.767856307402", "B3": "375.426793", "C3": "-530.9335777065688", "D3": "1175.135028"},
    7: {"A3": "-49.767801726755", "B3": "375.432199", "C3": "-530.941333017982", "D3": "1174.997301"},
}
ALT = {
    5: {"A3": "-49.774771859454695", "B3": "375.513364", "C3": "-531.0560928057331", "D3": "1174.532822548024"},
    6: {"A3": "-49.76785630359728", "B3": "375.430071", "C3": "-530.938298021614", "D3": "1175.1320846298277"},
    7: {"A3": "-49.76780121404293", "B3": "375.440013", "C3": "-530.9523586727574", "D3": "1174.9906809640142"},
}


def consts(om, alt=False):
    return {k: mp.mpf(v) for k, v in (ALT if alt else CONSTANTS)[om].items()}


def weights():
    """{k string: (panel, weight)} of G(12), as rule HE-E2's (he_el2.weights)."""
    return he_el2.weights()


# --- tail forms --------------------------------------------------------------------------------------------------------

def t_of(form, sol):
    """The integral over (K, inf) of y(k)/k^1.5 for y of `form` (without an offset term) with coefficients `sol`."""
    Km, L = mp.mpf(K), mp.log(K)
    if form in ("EGHI", "EGHI+d"):      # y = E + (G + H ln k)/sqrt k + I/k
        E, G, H, I = sol[:4]
        return 2 * E / mp.sqrt(Km) + (G + H * (L + 1)) / Km + 2 * I / (3 * Km ** mp.mpf("1.5"))
    if form == "EGH":                   # y = E + (G + H ln k)/sqrt k
        E, G, H = sol
        return 2 * E / mp.sqrt(Km) + (G + H * (L + 1)) / Km
    if form == "EGI":                   # y = E + G/sqrt k + I/k
        E, G, I = sol
        return 2 * E / mp.sqrt(Km) + G / Km + 2 * I / (3 * Km ** mp.mpf("1.5"))
    if form == "eFGH":                  # y = e ln k + F + (G + H ln k)/sqrt k   (rule H-E3's form)
        e, F, G, H = sol
        return 2 / mp.sqrt(Km) * (e * (L + 2) + F) + (G + H * (L + 1)) / Km
    raise ValueError(form)


def design(form, k):
    s, L = mp.sqrt(k), mp.log(k)
    return {"EGHI": [1, 1 / s, L / s, 1 / k], "EGH": [1, 1 / s, L / s], "EGI": [1, 1 / s, 1 / k],
            "eFGH": [L, 1, 1 / s, L / s], "EGHI+d": [1, 1 / s, L / s, 1 / k, k * s]}[form]


def fit_tail(pts, form="EGHI+d"):
    """Least squares (equal weights) of y on [(k, y)]; returns the coefficients, T beyond K, the rms residual."""
    A = mp.matrix([design(form, k) for k, _ in pts])
    y = mp.matrix([v for _, v in pts])
    sol, res = mp.qr_solve(A, y)
    return list(sol), t_of(form, list(sol)), res / mp.sqrt(len(pts))


def estimate(rows, c, window=(300, 10000), form="EGHI+d"):
    """rows: {k string: k R_N(k)/10}; c: dict A3, B3, C3, D3. Q0, Q12, the P2 points y = k^1.5 Rs, the fit, T, I3."""
    W = weights()
    assert set(W) <= set(rows), "rows missing on the grid"
    A, B, C, D = c["A3"], c["B3"], c["C3"], c["D3"]
    Q0, Q12, pts = mp.mpf(0), mp.mpf(0), []
    for ks, (panel, w) in W.items():
        k, kr = mp.mpf(ks), rows[ks]
        if panel == "P0":
            Q0 += w * (kr - A)
        else:
            Rs = kr - A - B / mp.sqrt(k) - (C * mp.log(k) + D) / k
            Q12 += w * Rs
            if panel == "P2":
                pts.append((k, k ** mp.mpf("1.5") * Rs))
    Q0 -= 2 * B
    pts.sort()
    sel = [p for p in pts if window[0] <= p[0] <= window[1]]
    sol, T, rms = fit_tail(sel, form)
    d0 = sol[4] if form == "EGHI+d" else mp.mpf(0)
    I3 = Q0 + Q12 - d0 * (K - 1) + T
    return {"Q0": Q0, "Q12": Q12, "T": T, "d0": d0, "I3": I3, "fit": sol, "rms": rms, "pts": pts, "n": len(sel)}


# --- He⁺: exact rows (one electron; no helium number) ---------------------------------------------------------------

_HEP = None


def _hep_kr(ks):
    with mp.workdps(60):
        return _HEP.kr(mp.mpf(ks))


def hep_rows(workers=2):
    """He⁺'s exact k R(k)/10 at the nodes of G(12) (hyd_el3 L96, 60 digits), cached in he_el3_rows/hep_z2.json."""
    import hyd_el3
    import hyd_pl3
    path = os.path.join(ROWS, "hep_z2.json")
    mp.mp.dps = hyd_pl3.DPS
    ex = hyd_el3.constants(2)
    if os.path.exists(path):
        d = json.load(open(path))
        return {k: mp.mpf(v) for k, v in d["rows"].items()}, ex
    import multiprocessing as mpc
    global _HEP
    _HEP = hyd_el3.Rows(2, hyd_el3.L96)
    ks = list(weights())
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_hep_kr, ks, chunksize=1)
    rows = dict(zip(ks, vals))
    os.makedirs(ROWS, exist_ok=True)
    with open(path, "w") as f:
        json.dump({"what": "He+ (Z = 2) exact k R(k)/10 on hyd_el3's L96 at G(12)'s nodes (60 digits)",
                   "rows": {k: mp.nstr(v, 50) for k, v in rows.items()}}, f, indent=1)
    return rows, ex


def hep_reference():
    """I3 of He⁺ by rule H-E3's scaling law from its Z = 1 value (hyd_el3.py's docstring; hyd_el3_output.txt)."""
    I31 = mp.mpf("-60.970542576217")
    C31, D31 = mp.mpf(-8), -10 + 24 * mp.log(2)
    L = mp.log(2)
    return 64 * (I31 + 2 * C31 * L ** 2 - 2 * D31 * L)


def hep_constants(ex):
    return {"A3": ex["A3"], "B3": ex["B3"], "C3": ex["C3"], "D3": ex["D3"]}


def calib(workers=2):
    rows, ex = hep_rows(workers)
    mp.mp.dps = 40
    c = hep_constants(ex)
    ref = hep_reference()
    base = estimate(rows, c, form="EGHI")
    T_true = ref - base["Q0"] - base["Q12"]
    print("He+ (Z = 2): exact rows (hyd_el3 L96) at the 36 nodes of G(12); I3 by rule H-E3's scaling law "
          f"{mp.nstr(ref, 12)}")
    print(f"  Q0 {mp.nstr(base['Q0'], 12)}  Q12 {mp.nstr(base['Q12'], 12)}  true tail beyond 1e4 {mp.nstr(T_true, 10)}")
    print("  P2 nodes, y = k^1.5 Rs: " + ", ".join(f"{mp.nstr(k, 5)}: {mp.nstr(y, 7)}" for k, y in base["pts"]))
    for form in ("EGHI", "EGH", "EGI", "eFGH"):
        for win in ((300, 10000), (700, 10000), (300, 6000), (300, 4000), (100, 4000), (100, 10000)):
            e = estimate(rows, c, win, form)
            if e["n"] < len(e["fit"]) + 1:
                continue
            print(f"  {form:5s} window {win}: n {e['n']}  T {mp.nstr(e['T'], 8)}  T - true {mp.nstr(e['T'] - T_true, 3)} "
                  f"({mp.nstr((e['T'] - T_true) / abs(T_true), 2)} rel)  rms {mp.nstr(e['rms'], 3)}  "
                  f"coefficients " + ", ".join(mp.nstr(x, 6) for x in e["fit"]))
    return rows, c, ref, T_true


def hep(workers=2, lam=6, d0=mp.mpf("5e-4")):
    """The rule's estimator on He⁺'s exact rows, without and with an added offset d0 k/(k + lam)."""
    rows, ex = hep_rows(workers)
    mp.mp.dps = 40
    c = hep_constants(ex)
    ref = hep_reference()
    out = {}
    print(f"He+ (Z = 2), exact rows at G(12); I3 by rule H-E3's scaling law {mp.nstr(ref, 12)}; rule HE-E3's estimator:")
    for lab, add in (("exact rows", lambda k: 0), (f"rows + {mp.nstr(d0, 2)} k/(k + {lam})", lambda k: d0 * k / (k + lam))):
        r2 = {ks: v + add(mp.mpf(ks)) for ks, v in rows.items()}
        e = estimate(r2, c)
        ea = estimate(r2, c, (700, 10000))
        eb = estimate(r2, c, (300, 8100))
        out[lab] = e["I3"] - ref
        print(f"  {lab}: I3 {mp.nstr(e['I3'], 12)}  I3 - ref {mp.nstr(e['I3'] - ref, 3)}  (delta0 {mp.nstr(e['d0'], 6)}, "
              f"T {mp.nstr(e['T'], 8)}, rms {mp.nstr(e['rms'], 3)}; windows a, b: I3 - ref {mp.nstr(ea['I3'] - ref, 3)}, "
              f"{mp.nstr(eb['I3'] - ref, 3)})")
    u_cal = 2 * max(abs(v) for v in out.values())
    print(f"  U_CAL = 2 x the larger |I3 - ref| = {mp.nstr(u_cal, 3)}")
    return out, u_cal


# --- helium --------------------------------------------------------------------------------------------------------

def load(name):
    d = json.load(open(os.path.join(ROWS, f"{name}.json")))
    rows = {r["k"]: mp.mpf(r["kR10"]) for r in d["rows"]}
    radmax = max(float(r["rad"]) for r in d["rows"])
    return d, rows, radmax


def helium():
    mp.mp.dps = 40
    names = {"o6w7": ("densex_o6_w7", 7), "o5w7": ("densex_o5_w7", 7), "ext": ("ext_o5_w7", 7),
             "o5w5": ("densex_o5_w5", 5), "o5w6": ("densex_o5_w6", 6)}
    data = {n: load(f) for n, (f, _) in names.items()}
    res = {n: estimate(data[n][1], consts(om)) for n, (_, om) in names.items()}
    main = res["o6w7"]
    a = estimate(data["o6w7"][1], consts(7), (700, 10000))
    b = estimate(data["o6w7"][1], consts(7), (300, 8100))
    alt = estimate(data["o6w7"][1], consts(7, alt=True))
    D6, D7 = res["o5w6"]["I3"] - res["o5w5"]["I3"], res["o5w7"]["I3"] - res["o5w6"]["I3"]
    geometric = abs(D7) <= abs(D6) / 2
    u = {"basis": 2 * abs(main["I3"] - res["o5w7"]["I3"]), "ladder": 2 * abs(res["o5w7"]["I3"] - res["ext"]["I3"]),
         "omega": 2 * abs(D7) if geometric else max(abs(D6) + abs(D7), 2 * abs(D7)),
         "fit": max(abs(a["I3"] - main["I3"]), abs(b["I3"] - main["I3"])), "onset": 300 * abs(main["d0"]),
         "const": abs(alt["I3"] - main["I3"]), "cal": mp.mpf(U_CAL)}
    pl = {n: mp.mpf(d[0]["R_N(0)/10"][0]) for n, d in data.items()}
    g1 = abs(pl["o6w7"] - pl["o5w7"]) < mp.mpf("1e-3")
    g2 = all(r["rms"] < 1 for r in res.values())
    g3 = 0 < main["d0"] < res["o5w7"]["d0"]
    g4 = max(d[2] for d in data.values()) < 1e-30
    pref = 2 / (3 * mp.pi)
    print("rule HE-E3: E_L3 of helium 2³S (an estimate; NOTES.md section 31)")
    for n, r in res.items():
        print(f"  {n:5s} Q0 {mp.nstr(r['Q0'], 12)}  Q12 {mp.nstr(r['Q12'], 12)}  delta0 {mp.nstr(r['d0'], 6)}  "
              f"T {mp.nstr(r['T'], 9)}  I3 {mp.nstr(r['I3'], 12)}  (fit rms {mp.nstr(r['rms'], 3)}; E {mp.nstr(r['fit'][0], 7)})")
    print(f"  windows on o6w7: a {mp.nstr(a['I3'], 12)}, b {mp.nstr(b['I3'], 12)};  ALT constants {mp.nstr(alt['I3'], 12)}")
    print(f"  I3* = {mp.nstr(main['I3'], 12)};  u terms: " + ", ".join(f"{k} {mp.nstr(v, 3)}" for k, v in u.items())
          + ("" if geometric else "  [omega_psi does not converge geometrically]"))
    print(f"  guards: g1 {mp.nstr(abs(pl['o6w7'] - pl['o5w7']), 3)} -> {g1};  g2 rms max "
          f"{mp.nstr(max(r['rms'] for r in res.values()), 3)} -> {g2};  g3 delta0 {mp.nstr(main['d0'], 4)} < "
          f"{mp.nstr(res['o5w7']['d0'], 4)} -> {g3};  g4 {max(d[2] for d in data.values()):.1e} -> {g4}")
    print(f"  E_L3(2³S) = {mp.nstr(pref * main['I3'], 10)}  u = {mp.nstr(pref * sum(u.values()), 3)}  (alpha^7 m)")
    return res, u


if __name__ == "__main__":
    if sys.argv[1:2] == ["calib"]:
        calib()
    elif sys.argv[1:2] == ["hep"]:
        hep()
    else:
        helium()
