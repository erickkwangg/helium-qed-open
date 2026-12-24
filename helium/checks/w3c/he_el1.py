"""W3c run 33: rule HE-E1, E_L1 of helium 2³S (NOTES.md section 44). Written blind (NOTES.md section 0) and pushed
before any row of its bases on its grid existed and before any integral of helium rows over k was formed. A change
after its first application is a deviation, to be recorded with its reason. Everything it produces is an estimate
(PREREGISTRATION.md section 2); u is a numerical uncertainty, its terms added linearly.

Definition (YPP18 v3 `eqL1`; NOTES.md section 2). E_L1 = (2/3pi) I1 in units of alpha^7 m, with
    I1 = int_0^inf dk [k P_L1(k) - A_1 - B_1/sqrt(k) - (C_1 ln k + D_1)/k theta(k - 1)],
theta at k = 1 hartree, as rule H-E1 (which met JCP05 and PYP21 for one electron, sections 10 and 11).

Rows (he_el1_rows.py; stored in he_el1_rows/el1_<set>.json): k P_L1,N(k) = k [T_A,N + T_Q,N + P_ver,N], P_ver,N with
<P^2>_N = b^T S^-1 b / N (section 39), at G(12)'s 36 nodes (he_el2.weights(); P0 = [0, 1] in ln(k + 1/25), P1 = [1, 10^2]
and P2 = [10^2, 10^4] in ln k, 12 Gauss-Legendre nodes each; K = 10^4), and the parts at k = 0. Sets: x8 = psi S(7) on
`halfx` at omega 8 (N 1 066), the value; x7 = S(7) on `halfx` at omega 7 (N 976); h7s7, h7s6, h7s5 = S(7), S(6), S(5)
on `half` at omega 7 (N 848). delta psi_A on R(10; 8) + D5 for every psi (sections 34, 40).

The constants of each psi (its own, so that the integral converges for that psi; sections 39 to 43):
  A_1(psi) = A_A + A_Q, both on psi and delta psi_A directly (the row file's a1a and a1q; P_ver has no part of A_1);
  B_1(psi) = (Z^2/sqrt 2) d0 [1 - <d (psi1 + Z psi)^2>/(Z^2 <d psi^2>)],  C_1(psi) = (Z^3/2) d0 [1 + 3(c/Z - 1) - 2 rho]
      (section 42's forms, he_pl1_bown.moments; d0 = <4 pi d3(r1)> from he_d1_output.txt), as he_d1_gap.fit;
  D_1(psi) = D_1,pr(psi) + g(psi): D_1,pr is appendix A's D_1 read with its p pi d3 p term projected onto total L = 0
      (reading (a), section 41: run 30's first-order part plus the second-order term on the rows' response basis), and
      g the gap of section 43: g(S(7)) = G7 (the middle of section 43's range +0.005 to +0.012), g(S(6)) = G7 + DG6,
      g(S(5)) = G7 + DG5 with section 43's measured differences.

Estimator, for one set of rows (hep_el1_tail.estimate, form EFGHI, window (300, 10^4); section 42's calibration):
  R(k) = k P - A - B/sqrt(k) - (C ln k + D)/k;  Q0 = sum_P0 w (k P - A) - 2B;  Q12 = sum_(P1, P2) w R(k);
  T: least squares, equal weights, of y = k^1.5 R = E + F ln k + (G + H ln k)/sqrt(k) + I/k on the 8 P2 nodes with
     k >= 300 (k about 429 to 9 584); T = 2E/sqrt(K) + 2F(ln K + 2)/sqrt(K) + (G + H(ln K + 1))/K + 2I/(3K^1.5);
  I1 = Q0 + Q12 + T.
Value: I1* = I1[x8];  E_L1(2³S) = (2/3pi) I1*.

u (in I1; E_L1's u is (2/3pi) times the sum):
  u_quad   = 1e-6 (fixed, as rule HE-E2; on He+ G(12)'s Q0 + Q12 met the true integral to 6.5e-13, section 42);
  u_basis  = 2 |I1[x8] - I1[x7]|  (the ³Pᵒ basis's omega at psi = S(7): P_ver's basis error, section 43);
  u_ladder = 2 |I1[x7] - I1[h7s7]| (the ladder's reach at omega 7);
  u_omega  : D6 = I1[h7s6] - I1[h7s5], D7 = I1[h7s7] - I1[h7s6]; 2|D7| if |D7| <= |D6|/2, else max(|D6| + |D7|, 2|D7|)
             (rule HE-E2 as amended, section 23);
  u_tail   = max(|T_a - T|, |T_b - T|) on x8 (T_a on the P2 nodes with k >= 700, T_b on 300 <= k <= 6 000) + U_CAL;
             U_CAL = 2 |EFGHI's error on He+'s exact rows| on the same nodes and window (`hep` below), fixed here;
  u_BC     = |I1[x8 with the printed B_1, C_1 on psi's d0] - I1[x8]| (the change with section 42's model taken out);
  u_D      = |dI1/dD_1| U_D1, U_D1 = the largest distance from D_1(S(7)) - D_1,pr(S(7)) = G7 to the ends of section 43's
             check through He+ (-0.053 to +0.039), which holds g's own range (0.005 to 0.012); dI1/dD_1 by the estimator.
Guards, printed with the value; if one fails, the value is exploratory until a deviation says why it may be used:
  g1, |P_L1,N(0) - P_L1(0)| < 1e-3 on x8, x7 and h7s7 (P_L1(0) the closed form of section 33 on psi);
  g2, every set's EFGHI fit has rms < 1 in y;
  g3, every set's certified solve at P2's top node meets the approx solve's parts to 1e-40;
  g4, |k P[x8] - k P[x7]| < 1e-5 at every P2 node (section 43 saw about 1e-6 for the basis's error above 10^4).
Assumptions, stated: the EFGHI shape beyond K, with He+'s bias as its measure (section 42); section 42's B_1(psi) and
C_1(psi) (one-nucleus model, averages over r2 with 4 pi d3(r1)); section 43's g; delta psi_A's response basis (R(10; 8)
+ D5) not varied here (without D5 the T_A rows move by at most 1.6e-9 up to 10^6, section 40). What a skeptic should
check: that x8 and x7, whose P_ver basis errors differ, give the same I1 within u (u_basis is that test).
Not covered: E_L of 2³S (the sum with rules HE-E2 and HE-E3, a later step); 2³P; the comparison (task step 6, by a
script written before it is run).

Run:  python helium/checks/w3c/he_el1.py hep      (the estimator on He+'s exact rows: U_CAL's source; no helium row)
      python helium/checks/w3c/he_el1.py          (the rule on the stored helium rows; prints the value, u and guards)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2  # noqa: E402
import hep_el1_tail as ht  # noqa: E402

K = 10000
Z = 2
FORM, WINDOW = "EFGHI", (300, 10000)
SUBWINDOWS = ((700, 10000), (300, 6000))
SETS = ("x8", "x7", "h7s7", "h7s6", "h7s5")
PSI = {"x8": 7, "x7": 7, "h7s7": 7, "h7s6": 6, "h7s5": 5}
U_QUAD = mp.mpf("1e-6")
U_CAL = "0.175"        # from `hep` (run 33: 2 x 0.0872, rounded up), fixed before any helium row on this rule's grid
G7 = "0.0085"          # section 43: g(S(7)) = +0.005 to +0.012 (he_d1_gap_output.txt, the six models and c free)
DG = {7: "0", 6: "-0.029254", 5: "0.14482"}     # section 43: g(S(a)) - g(S(7)) (he_d1_gap_output.txt lines 243-244)
CHECK_RANGE = ("-0.053", "0.039")               # section 43: D_1 fitted, minus D_1,pr, minus He+'s bias, on S(7)
G1_TOL, G2_TOL, G3_TOL, G4_TOL = mp.mpf("1e-3"), mp.mpf(1), 1e-40, mp.mpf("1e-5")


def estimate(R, c, window=WINDOW, form=FORM):
    """The rule's estimator on rows R = {k string: (k P,)} with constants c (A1, B1, C1, D1)."""
    return ht.estimate(R, c, form, window)


def hep():
    """The estimator on He+'s exact rows (Z = 2, rule H-E1's L96, 60 digits; he_el1_rows/hep_z2_pl1.json, run 31) with
    He+'s exact constants: its error against the true I1 (rule HI-E's law), which fixes U_CAL; and the estimator's
    linear answer to each constant (the same for any rows on this grid and form)."""
    mp.mp.dps = 30
    R = ht.rows()
    c = ht.constants()
    ref = ht.reference()
    e = estimate(R, c)
    print(f"He+ (Z = 2), exact rows and constants: Q0 {mp.nstr(e['Q0'], 12)}  Q12 {mp.nstr(e['Q12'], 12)}  T "
          f"{mp.nstr(e['T'], 10)}  I1 {mp.nstr(e['I1'], 12)}  true I1 {mp.nstr(ref, 12)}  error {mp.nstr(e['I1'] - ref, 4)}"
          f"  (rms {mp.nstr(e['rms'], 3)}, {e['n']} nodes)")
    for w in SUBWINDOWS:
        s = estimate(R, c, w)
        print(f"  window {w}: I1 - true {mp.nstr(s['I1'] - ref, 4)} ({s['n']} nodes)")
    print(f"  U_CAL = 2 |error| = {mp.nstr(2 * abs(e['I1'] - ref), 4)} (the rule fixes U_CAL = {U_CAL})")
    for name, v in slopes(R, c).items():
        print(f"  dI1/d{name} = {mp.nstr(v, 6)}")
    return e["I1"] - ref


def slopes(R, c):
    base = estimate(R, c)["I1"]
    out = {}
    for name in ("A1", "B1", "C1", "D1"):
        c2 = dict(c)
        c2[name] = c[name] + 1
        out[name] = estimate(R, c2)["I1"] - base
    return out


def load(label):
    with open(os.path.join(HERE, "he_el1_rows", f"el1_{label}.json")) as fh:
        st = json.load(fh)
    R = {}
    for kk, row in st["rows"].items():
        R[kk] = (mp.mpf(row["kTA"]) + mp.mpf(row["kTQ"]) + mp.mpf(row["kPver_N"]),)
    return st, R


def psi_constants(om, st):
    """A1, B1, C1, D1 of psi = S(om) by the rule; also the printed B1, C1 on psi's d0 and D1,pr."""
    import he_d1_gap
    import he_pl1_bown
    first, d0s, t1s = he_d1_gap.printed_d1()
    sec = json.load(open(he_d1_gap.SECOND))
    m00, m01, m11, _ = he_pl1_bown.moments(om)
    mp.mp.dps = 30
    cz = -m01 / m00
    rho = m11 / (Z ** 2 * m00) - 1
    dev = (m11 + 2 * Z * m01 + Z ** 2 * m00) / (Z ** 2 * m00)
    d0 = d0s[om]
    T1 = mp.mpf(sec[str(om)]["T1"]) if str(om) in sec else t1s[om]
    dpr = first[om] + T1
    g = mp.mpf(G7) + mp.mpf(DG[om])
    return {"A1": mp.mpf(st["a1a"]) + mp.mpf(st["a1q"]), "B1": Z ** 2 / mp.sqrt(2) * d0 * (1 - dev),
            "C1": mp.mpf(Z) ** 3 / 2 * d0 * (1 + 3 * (cz / Z - 1) - 2 * rho), "D1": dpr + g,
            "B1pr": Z ** 2 / mp.sqrt(2) * d0, "C1pr": mp.mpf(Z) ** 3 / 2 * d0, "D1pr": dpr, "g": g, "d0": d0,
            "cusp": cz / Z - 1, "rho": rho}


def helium():
    mp.mp.dps = 30
    res, cons, sts, rows = {}, {}, {}, {}
    print("rule HE-E1 (he_el1.py, NOTES.md section 44): E_L1(2³S) = (2/3pi) I1; estimator EFGHI on the P2 nodes with "
          "k >= 300; rows from he_el1_rows/el1_<set>.json")
    for s in SETS:
        st, R = load(s)
        c = psi_constants(PSI[s], st)
        e = estimate(R, c)
        sts[s], rows[s], cons[s], res[s] = st, R, c, e
        sol = ", ".join(mp.nstr(v, 7) for v in e["sol"])
        print(f"  {s:5s} psi S({PSI[s]}) {st['ladder']} omega {st['omega']} N {st['N']}:  Q0 {mp.nstr(e['Q0'], 12)}  Q12 "
              f"{mp.nstr(e['Q12'], 12)}  T {mp.nstr(e['T'], 9)}  I1 {mp.nstr(e['I1'], 12)}  rms {mp.nstr(e['rms'], 3)}  "
              f"(E, F, G, H, I = {sol})")
        print(f"        A1 {mp.nstr(c['A1'], 15)}  B1 {mp.nstr(c['B1'], 12)}  C1 {mp.nstr(c['C1'], 12)}  D1 "
              f"{mp.nstr(c['D1'], 10)} (D1,pr {mp.nstr(c['D1pr'], 10)} + g {mp.nstr(c['g'], 5)})")
    I1 = {s: res[s]["I1"] for s in SETS}
    val = I1["x8"]
    u = {"u_quad": U_QUAD, "u_basis": 2 * abs(I1["x8"] - I1["x7"]), "u_ladder": 2 * abs(I1["x7"] - I1["h7s7"])}
    D6, D7 = I1["h7s6"] - I1["h7s5"], I1["h7s7"] - I1["h7s6"]
    geometric = abs(D7) <= abs(D6) / 2
    u["u_omega"] = 2 * abs(D7) if geometric else max(abs(D6) + abs(D7), 2 * abs(D7))
    subs = [estimate(rows["x8"], cons["x8"], w) for w in SUBWINDOWS]
    u["u_tail"] = max(abs(s["T"] - res["x8"]["T"]) for s in subs) + mp.mpf(U_CAL)
    cpr = dict(cons["x8"])
    cpr["B1"], cpr["C1"] = cpr["B1pr"], cpr["C1pr"]
    i_pr = estimate(rows["x8"], cpr)["I1"]
    u["u_BC"] = abs(i_pr - val)
    sl = slopes(rows["x8"], cons["x8"])
    ud1 = max(abs(mp.mpf(G7) - mp.mpf(CHECK_RANGE[0])), abs(mp.mpf(CHECK_RANGE[1]) - mp.mpf(G7)))
    u["u_D"] = abs(sl["D1"]) * ud1
    utot = mp.fsum(u.values())
    f = 2 / (3 * mp.pi)
    print(f"\n  I1* = I1[x8] = {mp.nstr(val, 12)}   u (in I1) = {mp.nstr(utot, 4)}")
    print(f"  **E_L1(2³S) = {mp.nstr(f * val, 9)} with u {mp.nstr(f * utot, 3)}** (alpha^7 m; an estimate)")
    print("  u terms (in I1, then in E_L1): " + "; ".join(f"{k} {mp.nstr(v, 3)} ({mp.nstr(f * v, 3)})" for k, v in u.items()))
    print(f"  omega_psi steps on half omega 7: D6 = {mp.nstr(D6, 6)}, D7 = {mp.nstr(D7, 6)} "
          f"({'geometric by the rule' if geometric else 'not geometric by the rule'})")
    print(f"  sub-windows on x8: T = {', '.join(mp.nstr(s['T'], 9) for s in subs)} against {mp.nstr(res['x8']['T'], 9)};"
          f"  I1 with the printed B1, C1 on psi's d0: {mp.nstr(i_pr, 12)};  dI1/dD1 = {mp.nstr(sl['D1'], 6)}, U_D1 = "
          f"{mp.nstr(ud1, 4)}")
    # readings only (not the value, not u): rule HE-E3's offset form on x8, and the fitted shape against He+'s
    for s in ("x8", "x7", "h7s7"):
        od = ht.estimate(rows[s], cons[s], "EFGHI+d", WINDOW)
        print(f"  reading: {s} with EFGHI + d0 k^1.5 (offset removed from k >= 1): I1 {mp.nstr(od['I1'], 12)}, d0 "
              f"{mp.nstr(od['d0'], 4)}, rms {mp.nstr(od['rms'], 3)} (on He+ this form errs by -0.175, section 42)")
    hp_e = estimate(ht.rows(), ht.constants())
    print(f"  reading: x8's fitted E, F = {mp.nstr(res['x8']['sol'][0], 7)}, {mp.nstr(res['x8']['sol'][1], 7)} against "
          f"He+'s {mp.nstr(hp_e['sol'][0], 7)}, {mp.nstr(hp_e['sol'][1], 7)} (ratios "
          f"{mp.nstr(res['x8']['sol'][0] / hp_e['sol'][0], 4)}, {mp.nstr(res['x8']['sol'][1] / hp_e['sol'][1], 4)})")
    # guards
    g1 = {}
    for s in ("x8", "x7", "h7s7"):
        k0 = sts[s]["k0"]
        p0 = mp.mpf(k0["TA"]) + mp.mpf(k0["TQ"]) + mp.mpf(k0["Pver_N"])
        g1[s] = p0 - mp.mpf(sts[s]["PL1_0_closed"])
    g2 = {s: res[s]["rms"] for s in SETS}
    g3 = {s: sts[s]["check"]["max_diff"] for s in SETS}
    g4 = max(abs(rows["x8"][k][0] - rows["x7"][k][0]) for k, (p, _) in he_el2.weights().items() if p == "P2")
    ok = {"g1": all(abs(v) < G1_TOL for v in g1.values()), "g2": all(v < G2_TOL for v in g2.values()),
          "g3": all(v < G3_TOL for v in g3.values()), "g4": g4 < G4_TOL}
    print(f"  guard g1 (k = 0, |P_L1,N(0) - P_L1(0)| < 1e-3): {', '.join(f'{s} {mp.nstr(v, 4)}' for s, v in g1.items())}"
          f" -> {'pass' if ok['g1'] else 'FAIL'}")
    print(f"  guard g2 (fit rms < 1 in y): {', '.join(f'{s} {mp.nstr(v, 3)}' for s, v in g2.items())} -> "
          f"{'pass' if ok['g2'] else 'FAIL'}")
    print(f"  guard g3 (certified against approx solve < 1e-40): {', '.join(f'{s} {v:.1e}' for s, v in g3.items())} -> "
          f"{'pass' if ok['g3'] else 'FAIL'}")
    print(f"  guard g4 (|kP[x8] - kP[x7]| < 1e-5 on P2): largest {mp.nstr(g4, 3)} -> {'pass' if ok['g4'] else 'FAIL'}")
    print(f"  all guards {'pass' if all(ok.values()) else 'do NOT all pass: the value is exploratory'}")
    return {"I1": val, "u": utot, "E_L1": f * val, "u_E": f * utot, "terms": u, "guards": ok, "I1_sets": I1}


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "hep":
        hep()
    else:
        helium()
