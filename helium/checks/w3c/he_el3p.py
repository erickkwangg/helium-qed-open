"""W3c: rule HE2P-E3 (NOTES.md section 81), E_L3 of helium 2³P, formed from stored rows only.

THE ESTIMATOR AND ITS u ARE FIXED HERE (run 68), PUSHED BEFORE ANY ROW OF ITS BASES ON ITS GRID EXISTS. Before it, only
pointwise trial rows at other k had been made (integer k: 0, 1, 10, 100, 256 to 2^20, 1 000, 4 096, 10 000, 10^5, 10^6;
he_2p_sub_rows_output.txt, he_2p_a3_fit_output.txt, he_2p_rows_split/), and one-electron exact rows (`calib`); no
integral of 2³P rows over k has been formed. The trial rows chose the ladders, the offset model and K; they enter
nothing else. A change after the first application is a deviation, recorded with its reason. Every number this file
produces is an estimate (PREREGISTRATION.md section 2); u is a numerical uncertainty, its terms added linearly.

Definition (YPP18 `eqL3`; NOTES.md sections 2, 27, 63, 73): E_L3(2³P) = (2/3pi) I3 in units of alpha^7 m, with
    I3 = PV int_0^inf dk [ k R(k)/10 - A3 - B3/sqrt k - (C3 ln k + D3)/k theta(k - 1) ],   theta at k = 1 hartree,
    k R(k)/10 = -k Q_N(k),  Q_N = sum_L Q_L over the six channels of he_2p_sub_rows (odd: 3Fo, 3Do, 3Po with the T
    sources sigma; even: 3S, 3Pe, 3De with the W sources eta, zeta), the subtracted form (k R/10 = k P_L3 - G3 k^2 - F3 k).
    Two levels lie at or below E: the 3Po basis's own level (k_p ~ 0) and the 3S basis's 2³S level (k_s ~ 0.042). On each
    basis Q_L = A_L/(k_L - k) + Q_L,smooth (he_2p_sub_rows.SubRows: A_L = data[L]["A"], k_L = data[L]["kpole"]), and the
    principal value of the pole part has the closed form (section 75, (P1); he_el3p_pole.pole_closed)
        PV int_0^K -k A_L/(k_L - k) dk = A_L [K + k_L ln|(K - k_L)/k_L|].

Phi: the shared 2³P state at omega_Phi (states.solve_state("2^3P", omega, prec=384)), omega_Phi = 5, 6, 7.

Constants of each Phi (its own; he_2p_d3_own.json, run 64 and 65, grid 0): A3 = "A3", B3 = "B3 per part", C3 = "C3",
D3 = "D3 per part" (section 30's per-part finite parts; section 78 item 3: the omega 4 rows follow the per-part B3 to
4e-7 and reject the one-constant B3).

Rows (he_el3p_rows.py; the fast route of section 74, SubRows(fast_build=True, fprec=384) and SubRows.fast, deflated in
3Po and 3S; two jobs per set, the odd and the even channels, summed by `merge`). At every node: the full row k R_N/10,
its smooth part k S/10 = -k sum_L (Q_L - A_L/(k_L - k)), and the fast route's indicator est; per set A_L, k_L of 3Po and
3S, and the k = 0 value Q_N(0) = -R_N(0)/10. Sets (ladders of he_2p_a3_fit; kappa of the steep rungs):
    r2_w5, r2_w6, r2_w7   R2 (5, 10, 20, ..., 40 960; ratio 2) at omega_Phi 5, 6, 7     (the omega study)
    half_w6               HALF (R2 + 15 2^j, 15 to 30 720; ratio sqrt 2) at omega_Phi 6  (the main set)
    ext_w5                R2 + 81 920 + 163 840 at omega_Phi 5                            (the ladder's reach)

Grid: 12 Gauss-Legendre nodes on each of P0 = [0, 1] (in ln(k + 1/25)), P1 = [1, 1e2] and P2 = [1e2, 1e4] (in ln k)
(he_kgrid.nodes, G(12) of section 22, node strings at 45 digits as grid()), K = 1e4; and k = 0 (guard g1).

Estimator, for one set of rows and constants (`estimate`):
    Q_pole = sum_(L = 3Po, 3S) A_L [K + k_L ln|(K - k_L)/k_L|];
    Q0  = sum_P0 w (k S/10 - A3) - 2 B3;    Q12 = sum_(P1, P2) w [k S/10 - A3 - B3/sqrt k - (C3 ln k + D3)/k];
    y(k) = k^1.5 Rs(k), Rs = k R_N/10 - A3 - B3/sqrt k - (C3 ln k + D3)/k (the full row), on the 8 P2 nodes with
      k >= 300 (k ~ 429 to 9 584), least squares with equal weights as
      y = E + (G + H ln k)/sqrt k + I/k + delta0 k^1.5            (form EGHI + offset, rule HE-E3's he_el3.fit_tail);
    T  = 2E/sqrt K + (G + H (ln K + 1))/K + 2I/(3 K^1.5)   (the fitted shape beyond K, without the offset);
    I3 = Q_pole + Q0 + Q12 - delta0 (K - 1) + T   (the offset removed from k >= 1; on P0 it is left in, u_onset).
Value: I3* = I3[half_w6] + (I3[r2_w7] - I3[r2_w6]);  E_L3(2³P) = (2/3pi) I3*  (as rule HE2P-E2's combination).

u (in I3; E_L3's u is (2/3pi) times their sum):
  - u_dens  = 2 |I3[half_w6] - I3[r2_w6]|  (twice the change between the two largest bases, PREREGISTRATION.md s. 2);
  - u_omega with D6 = I3[r2_w6] - I3[r2_w5], D7 = I3[r2_w7] - I3[r2_w6]: 2|D7| if |D7| <= |D6|/2, else
              max(|D6| + |D7|, 2|D7|), and the output says when omega does not converge geometrically;
  - u_reach = 2 |I3[ext_w5] - I3[r2_w5]|;
  - u_fit   = max(|I3_a - I3|, |I3_b - I3|) on half_w6: a from the P2 nodes with k >= 700 (7 nodes), b from those
              with 300 <= k <= 8 100 (7 nodes);
  - u_onset = 300 |delta0[half_w6]|  (below k = 300 the offset is not measured; assumed to build up monotonically within
              [0, delta0]);
  - u_const = |I3(B3 (1 + 1e-5)) - I3| + |I3(C3 (1 + 1e-5)) - I3| + |I3(D3 + dD) - I3| on half_w6 with Phi 6's
              constants, dD = max(|D3 per part - D3 one kappa|, 0.11). 1e-5 is twice the larger of the rows' two checks
              of the per-part B3 (omega 4: 4.0e-7 on the dense windows; omega 5: 0.5e-5, indirect; section 78 item 3);
              0.11 is the omega 4 rows' check of D3 on the widest window (section 78 item 3); the kappa split of D3
              (0.05 at omega 6) is below the rows' resolution, so it enters whole;
  - u_cal   = 2 max(|CAL_E0|, |CAL_E0 + delta0[half_w6] CAL_EG|): CAL_E0 is this estimator's error on the exact
              one-electron rows of the product model 1s(r1) 2p(r2) at Z = 2 (the tail beyond K; section 79 item 3),
              CAL_EG its response to a unit offset that builds up as k/(k + 6) (rule HE-E3's shape of `hep`); both are
              fixed by `calib` below before any helium row (the estimator is linear in the rows);
  - u_quad  = 1e-4 (fixed: section 22's G(12) errors on 2³S were below 1e-8; the smooth parts' nearest singularities,
              3³S at k ~ -0.065, 3³P at ~ -0.075 and 3³D at ~ -0.078, map to Im s = pi as 2³S's did; P2 spans two decades).
Guards (printed with the value; if one fails, the value is exploratory until a deviation says why it may be used):
  g1, |Q_N(0)[r2_w7] - Q_N(0)[r2_w6]| < 1e-3 and |Q_N(0)[half_w6] - Q_N(0)[r2_w6]| < 1e-3 (the k = 0 plateau);
  g2, the rms residual of the main fit < 1 (in y) on every set;
  g3, |delta0[half_w6]| <= |delta0[r2_w6]| (the denser ladder does not carry the larger offset);
  g4, on every set: the fast route's indicator est < 1e-25 at every node; guard (e) at P2's node 0 (the largest k,
      k ~ 9 584), |k R_N/10 by certified (ball) solves - by the fast route| < 1e-25; guard (a) at node 6 of each panel
      (k ~ 0.126, 7.495 and 749.5), |deflated - plain| < 1e-25 (both by the fast route);
  g5, on every set: 0.0420 < k_s < 0.0421 and |k_p| < 1e-4 (the two levels are the expected ones).
Assumptions, stated: the EGHI shape beyond K (calibrated on 1s + 2p, section 79); the rows' basis error constant in
k R_N/10 on the fit window (rule HE-E3's offset model; on omega 4 the HALF - R2 step is -1.3 to -1.6e-5 from k = 256 to
65 536, section 78 item 6); the per-part constants of section 30 carried over to a P state (section 78 item 3); the fast
route equal to certified solves (section 74; guard (e)).
Not covered: E_L1 and E_L of 2³P; the comparison (task step 6, by a script written before it is run).

Compute: the rows in he_el3p_rows/ by he_el3p_rows.py, on the DGX Spark (task W3c2 in helium/TASKS.md).

Run:  python helium/checks/w3c/he_el3p.py calib   (one-electron exact rows and the offset shape: CAL_E0, CAL_EG; no helium
                                                   number; stored in he_el3p_calib_output.txt with `poles`)
      python helium/checks/w3c/he_el3p.py poles   (the estimator on pure pole rows against -A k0 ln|k0|; a test)
      python helium/checks/w3c/he_el3p.py         (the rule, from the stored rows in he_el3p_rows/; once, after all of
                                                   them exist)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el3  # noqa: E402
import he_el3p_pole  # noqa: E402
import he_kgrid  # noqa: E402

K = 10000
N_GRID = 12
NODE_DPS = 50
PANELS = (("P0", 0, 1), ("P1", 1, 100), ("P2", 100, K))
WINDOW, WINDOW_A, WINDOW_B = (300, 10000), (700, 10000), (300, 8100)
ROWS = os.path.join(HERE, "he_el3p_rows")
SETS = ("r2_w5", "r2_w6", "r2_w7", "half_w6", "ext_w5")
MAIN = "half_w6"
CONSTANTS = os.path.join(HERE, "he_2p_d3_own.json")
# strings, so that they take the precision of the call (he_kgrid.D0's lesson, section 27)
REL_B3, REL_C3, D3_CHECK = "1e-5", "1e-5", "0.11"
U_QUAD = "1e-4"
LAMBDA_G = 6
# fixed by `calib` (run 68), before any row of the rule's bases existed; tests/test_w3c_el3p_rule.py recomputes them
CAL_E0 = "0.0122968"     # 1s +0.0120451, 2p +0.0002517 (section 79 item 3 reproduced)
CAL_EG = "-57.0226"      # an offset 5e-4 gives -0.0285 (rule HE-E3's `hep`: +0.012 -> -0.0165)
GUARD_EST, GUARD_E, GUARD_A, GUARD_G1 = "1e-25", "1e-25", "1e-25", "1e-3"


def grid():
    """[(panel, index, k string, weight)] of the rule's grid, at NODE_DPS digits (the same strings every time)."""
    out = []
    with mp.workdps(NODE_DPS):
        for p in PANELS:
            for i, (k, w) in enumerate(he_kgrid.nodes(p, N_GRID)):
                out.append((p[0], i, mp.nstr(k, 45, strip_zeros=False), w))
    return out


def flagged():
    """The nodes of guards (a) and (e), by panel and index, with their k (named by index and k: section 62's lesson)."""
    G = grid()
    a = [(p, i, ks) for p, i, ks, _ in G if i == 6]
    e = [(p, i, ks) for p, i, ks, _ in G if p == "P2" and i == 0]
    return a, e


def constants(omega, which="rule"):
    d = json.load(open(CONSTANTS, encoding="utf-8"))[str(omega)]
    c = {"A3": mp.mpf(d["A3"]), "B3": mp.mpf(d["B3 per part"]), "C3": mp.mpf(d["C3"]), "D3": mp.mpf(d["D3 per part"])}
    if which == "kappa":
        c["D3"] = mp.mpf(d["D3 one kappa"])
    return c


def estimate(rows, c, poles=(), window=WINDOW):
    """rows: {k string: (k R/10 full, k S/10 smooth)} on the grid; c: A3, B3, C3, D3; poles: [(A_L, k_L)].
    Returns the parts of I3, the fit, and I3 from the two sub-windows."""
    G = grid()
    assert {g[2] for g in G} <= set(rows), "rows missing on the grid"
    A, B, C, D = c["A3"], c["B3"], c["C3"], c["D3"]
    Km = mp.mpf(K)
    q_pole = mp.mpf(0)
    for AL, kL in poles:
        q_pole += he_el3p_pole.pole_closed(mp.mpf(AL), mp.mpf(kL), Km)
    Q0, Q12, pts = mp.mpf(0), mp.mpf(0), []
    for panel, _, ks, w in G:
        k = mp.mpf(ks)
        full, sm = rows[ks]
        if panel == "P0":
            Q0 += w * (sm - A)
        else:
            sub = A + B / mp.sqrt(k) + (C * mp.log(k) + D) / k
            Q12 += w * (sm - sub)
            if panel == "P2":
                pts.append((k, k ** mp.mpf("1.5") * (full - sub)))
    Q0 -= 2 * B
    pts.sort()
    out = {"Q_pole": q_pole, "Q0": Q0, "Q12": Q12, "y": pts}
    for name, win in (("", window), ("_a", WINDOW_A), ("_b", WINDOW_B)):
        sel = [p for p in pts if win[0] <= p[0] <= win[1]]
        sol, T, rms = he_el3.fit_tail(sel, "EGHI+d")
        d0 = sol[4]
        out["I3" + name] = q_pole + Q0 + Q12 - d0 * (K - 1) + T
        out["T" + name], out["d0" + name], out["rms" + name], out["fit" + name], out["n" + name] = T, d0, rms, sol, len(sel)
    return out


# --- one-electron calibration (no helium number) ------------------------------------------------------------------------

def offset_rows(lam=LAMBDA_G):
    """g(k) = k/(k + lam) at every node, as full and smooth rows (an offset that builds up; rule HE-E3's `hep` shape)."""
    out = {}
    for _, _, ks, _ in grid():
        k = mp.mpf(ks)
        out[ks] = (k / (k + lam), k / (k + lam))
    return out


def cal_eg(lam=LAMBDA_G):
    """The estimator's response to a unit offset g(k) = k/(k + lam) with no constants: the error it leaves (ideal 0)."""
    zero = {"A3": mp.mpf(0), "B3": mp.mpf(0), "C3": mp.mpf(0), "D3": mp.mpf(0)}
    return estimate(offset_rows(lam), zero)["I3"]


def cal_e0(show=True):
    """The tail error of the estimator's fit on exact one-electron rows at Z = 2, as section 79 item 3: 1s on he_el3's
    cached He⁺ rows (hyd_el3's L96) against He⁺'s exact tail (rule H-E3's I3 by its scaling law, he_el3.hep_reference,
    minus Q0 + Q12 on the same rows, as he_el3.calib), and 2p on hyd_2p_tail.Rows (L96) against its rows' integral to
    1e10 plus the rest (hyd_2p_tail.truth). The fit is linear in y, so the product model 1s(r1) 2p(r2) has the sum.
    Returns {name: (T - delta0 (K - 1) - T_true, T_true, delta0, rms)}."""
    import sympy as sp
    import hyd_2p_tail as ht
    rows_hep, ex1 = he_el3.hep_rows()
    mp.mp.dps = 40
    base = he_el3.estimate(rows_hep, ex1, form="EGHI")
    T1 = he_el3.hep_reference() - base["Q0"] - base["Q12"]
    st2 = ht.state("2p", 2)
    c2 = {k: mp.mpf(sp.N(v, 50)) for k, v in ht.exact_constants(st2).items()}
    R2 = ht.Rows(st2)
    T2, _, _ = ht.truth([R2], c2)
    p2 = sorted((ks for p, _, ks, _ in grid() if p == "P2"), key=mp.mpf)
    ys = {"1s": [(mp.mpf(ks), mp.mpf(ks) ** mp.mpf("1.5") * ht.rs_of(rows_hep[ks], mp.mpf(ks), ex1)) for ks in p2],
          "2p": [(mp.mpf(ks), mp.mpf(ks) ** mp.mpf("1.5") * ht.rs_of(ht.to_mp(R2.kr(ks)), mp.mpf(ks), c2)) for ks in p2]}
    ys["1s+2p"] = [(a[0], a[1] + b[1]) for a, b in zip(ys["1s"], ys["2p"])]
    trues = {"1s": T1, "2p": T2, "1s+2p": T1 + T2}
    out = {}
    for name, pts in ys.items():
        sel = [q for q in pts if WINDOW[0] <= q[0] <= WINDOW[1]]
        sol, T, rms = he_el3.fit_tail(sel, "EGHI+d")
        out[name] = (T - sol[4] * (K - 1) - trues[name], trues[name], sol[4], rms)
        if show:
            print(f"  {name}: true tail beyond 1e4 {mp.nstr(trues[name], 12)}; estimator - true "
                  f"{mp.nstr(out[name][0], 8)}; fitted delta0 {mp.nstr(sol[4], 4)}; rms {mp.nstr(rms, 3)}", flush=True)
    return out


def calib():
    mp.mp.dps = 40
    print("rule HE2P-E3 calibration (one electron and a synthetic offset; no helium number):")
    e0 = cal_e0()
    eg = cal_eg()
    print(f"  CAL_E0 (1s+2p, EGHI+d, window {WINDOW}) = {mp.nstr(e0['1s+2p'][0], 8)}")
    print(f"  CAL_EG (unit offset k/(k + {LAMBDA_G})) = {mp.nstr(eg, 8)}; for an offset 5e-4: {mp.nstr(5e-4 * eg, 6)}")
    return e0, eg


def pole_test(cases=(("1", "0.0420652"), ("-3e-15", "1e-6"), ("2e-15", "-1e-6"), ("0.5", "0.3"))):
    """Pure pole rows -k A/(k0 - k) (smooth part 0), constants A3 = A and D3 = A k0 (the pole's own large-k terms):
    the exact I3 is -A k0 ln|k0|. Returns [(A, k0, estimate, exact)]."""
    mp.mp.dps = 40
    out = []
    for As, ks0 in cases:
        A, k0 = mp.mpf(As), mp.mpf(ks0)
        rows = {}
        for _, _, ks, _ in grid():
            k = mp.mpf(ks)
            rows[ks] = (-k * A / (k0 - k), mp.mpf(0))
        c = {"A3": A, "B3": mp.mpf(0), "C3": mp.mpf(0), "D3": A * k0}
        r = estimate(rows, c, poles=[(A, k0)])
        out.append((A, k0, r["I3"], -A * k0 * mp.log(abs(k0))))
    return out


# --- helium: the rule's value from the stored rows ----------------------------------------------------------------------

def load(name):
    """The merged rows of one set: {k string: (full, smooth)}, the poles [(A_L, k_L)], and the stored record."""
    d = json.load(open(os.path.join(ROWS, f"{name}.json"), encoding="utf-8"))
    rows = {r["k"]: (mp.mpf(r["kR"]), mp.mpf(r["kS"])) for r in d["rows"]}
    poles = [(mp.mpf(d["poles"][L]["A"]), mp.mpf(d["poles"][L]["k"])) for L in ("Po", "S")]
    return rows, poles, d


def u_omega(D6, D7):
    if abs(D7) <= abs(D6) / 2:
        return 2 * abs(D7), True
    return max(abs(D6) + abs(D7), 2 * abs(D7)), False


def combine(res, main_const_shifts, d0_main):
    """res: {set: estimate()}; main_const_shifts: [I3 with one constant shifted] on the main set. Returns value, u terms."""
    I = {s: res[s]["I3"] for s in res}
    value = I[MAIN] + (I["r2_w7"] - I["r2_w6"])
    D6, D7 = I["r2_w6"] - I["r2_w5"], I["r2_w7"] - I["r2_w6"]
    uo, geometric = u_omega(D6, D7)
    m = res[MAIN]
    u = {"u_dens": 2 * abs(I[MAIN] - I["r2_w6"]), "u_omega": uo, "u_reach": 2 * abs(I["ext_w5"] - I["r2_w5"]),
         "u_fit": max(abs(m["I3_a"] - m["I3"]), abs(m["I3_b"] - m["I3"])), "u_onset": 300 * abs(d0_main),
         "u_const": sum((abs(x - m["I3"]) for x in main_const_shifts), mp.mpf(0)),
         "u_cal": 2 * max(abs(mp.mpf(CAL_E0)), abs(mp.mpf(CAL_E0) + d0_main * mp.mpf(CAL_EG))),
         "u_quad": mp.mpf(U_QUAD)}
    return value, u, (D6, D7, geometric)


def guards(res, recs):
    g = {}
    q0 = {s: mp.mpf(recs[s]["Q_N(0)"]) for s in recs}
    g["g1"] = (abs(q0["r2_w7"] - q0["r2_w6"]) < mp.mpf(GUARD_G1) and abs(q0[MAIN] - q0["r2_w6"]) < mp.mpf(GUARD_G1))
    g["g2"] = all(res[s]["rms"] < 1 for s in res)
    g["g3"] = abs(res[MAIN]["d0"]) <= abs(res["r2_w6"]["d0"])
    ok4 = True
    for s, d in recs.items():
        ok4 &= all(mp.mpf(r["est"]) < mp.mpf(GUARD_EST) for r in d["rows"])
        ok4 &= all(abs(mp.mpf(r["(e)"])) < mp.mpf(GUARD_E) for r in d["rows"] if "(e)" in r)
        ok4 &= all(abs(mp.mpf(r["(a)"])) < mp.mpf(GUARD_A) for r in d["rows"] if "(a)" in r)
        ok4 &= sum(1 for r in d["rows"] if "(e)" in r) == 1 and sum(1 for r in d["rows"] if "(a)" in r) == 3
    g["g4"] = ok4
    ok5 = True
    for s, d in recs.items():
        ks, kp = mp.mpf(d["poles"]["S"]["k"]), mp.mpf(d["poles"]["Po"]["k"])
        ok5 &= (mp.mpf("0.0420") < ks < mp.mpf("0.0421")) and abs(kp) < mp.mpf("1e-4")
    g["g5"] = ok5
    return g


def helium():
    mp.mp.dps = 40
    assert CAL_E0 is not None and CAL_EG is not None, "the calibration constants are not fixed"
    omega = {"r2_w5": 5, "r2_w6": 6, "r2_w7": 7, "half_w6": 6, "ext_w5": 5}
    res, recs = {}, {}
    for s in SETS:
        rows, poles, d = load(s)
        res[s] = estimate(rows, constants(omega[s]), poles)
        recs[s] = d
    rows, poles, _ = load(MAIN)
    c6 = constants(6)
    shifted = []
    for key, rel in (("B3", REL_B3), ("C3", REL_C3)):
        c = dict(c6)
        c[key] = c6[key] * (1 + mp.mpf(rel))
        shifted.append(estimate(rows, c, poles)["I3"])
    c = dict(c6)
    dD = max(abs(c6["D3"] - constants(6, "kappa")["D3"]), mp.mpf(D3_CHECK))
    c["D3"] = c6["D3"] + dD
    shifted.append(estimate(rows, c, poles)["I3"])
    value, u, (D6, D7, geometric) = combine(res, shifted, res[MAIN]["d0"])
    g = guards(res, recs)
    pref = 2 / (3 * mp.pi)
    lines = ["rule HE2P-E3 (NOTES.md section 81): E_L3 of helium 2³P from the stored rows (an estimate)"]
    for s in SETS:
        r = res[s]
        lines.append(f"  {s}: Q_pole {mp.nstr(r['Q_pole'], 10)}  Q0 {mp.nstr(r['Q0'], 12)}  Q12 {mp.nstr(r['Q12'], 12)}  "
                     f"delta0 {mp.nstr(r['d0'], 6)}  T {mp.nstr(r['T'], 8)}  I3 {mp.nstr(r['I3'], 12)}  rms "
                     f"{mp.nstr(r['rms'], 3)}  E {mp.nstr(r['fit'][0], 8)}")
    utot = sum(u.values(), mp.mpf(0))
    lines.append(f"  I3* = {mp.nstr(value, 12)}, u {mp.nstr(utot, 6)}; E_L3(2³P) = {mp.nstr(pref * value, 10)}, u "
                 f"{mp.nstr(pref * utot, 4)} (alpha^7 m)")
    lines.append("  u terms (in I3): " + ", ".join(f"{k} {mp.nstr(v, 4)}" for k, v in u.items()))
    lines.append(f"  omega steps D6 {mp.nstr(D6, 6)}, D7 {mp.nstr(D7, 6)}: "
                 + ("geometric" if geometric else "omega does not converge geometrically"))
    lines.append("  guards: " + ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in g.items())
                 + ("" if all(g.values()) else "  -> the value is exploratory until a deviation says why it may be used"))
    print("\n".join(lines))
    return value, u, g


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "calib":
        calib()
    elif len(sys.argv) > 1 and sys.argv[1] == "poles":
        for A, k0, est, ex in pole_test():
            print(f"  A {mp.nstr(A, 4)}, k0 {mp.nstr(k0, 8)}: estimator {mp.nstr(est, 15)}, exact -A k0 ln|k0| "
                  f"{mp.nstr(ex, 15)}, difference {mp.nstr(est - ex, 3)}")
    else:
        helium()
