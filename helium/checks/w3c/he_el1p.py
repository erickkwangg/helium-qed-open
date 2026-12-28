"""W3c run 113: the estimator of rule HE2P-E1 (E_L1 of helium 2³P), A DRAFT (NOTES.md sections 128 and 129).

Since W3c run 124 this file's estimator, pole parts and U_CAL are rule HE2P-E1's (he_el1p_rule.py; NOTES.md section
140), unchanged: the words "a draft" and "not the rule" here describe the file before then, and a change to them is now a
deviation. Before run 124:
NOT THE RULE. Rule HE2P-E1 is fixed only when a later blind run pushes its full text and code (Phi's omega, the bases,
the sets, the u terms, the guards) before any row of its bases on its grid exists (section 128). Until then any line
here may change without a deviation. This file holds the parts that none of section 128's open items 1 to 5 and 7
touch: the closed forms of the pole parts (open item 6), derived and checked by SymPy; the estimator on rows with the
2³S poles split off; its calibration on He⁺'s exact rows (U_CAL, section 119 item 1, recomputed here) and its linear
answer to each constant; and its test on pure pole rows (`poles`). No helium row exists for it and no integral of
helium rows over k is formed here. Every number it prints is an estimate (PREREGISTRATION.md section 2) or an exact
check (`sympy`).

Definition (rule HE-E1's, section 44; YPP18 v3 `eqL1`; section 2): E_L1 = (2/3pi) I1 in units of alpha^7 m,
    I1 = int_0^inf dk [k P_L1(k) - A1 - B1/sqrt k - (C1 ln k + D1)/k theta(k - 1)],   theta at k = 1 hartree.
For 2³P the ³S channels hold 2³S below 2³P, a pole at k0 = E(2³P) - E(2³S) > 0 (k0 about 0.042). The integral there is
the limit of the real part with the causal +i0: Cauchy's principal value at the simple pole and Hadamard's finite part
at the double pole (section 48, (c1) and (c2)); the double pole is P_ver's (sections 48 and 87).

Rows (for a row driver not yet written): at every node k of G(12) and for each part p (T_A and T_Q of P_pwf, P_ver;
sections 83 to 87), the full row k P_p,N(k) and the part's 2³S pole on its own ³S basis, in section 48's convention
    P_p,N(k) = alpha'_p/(k0_p - k) + beta'_p/(k0_p - k)^2 + R_p(k)      (beta'_p = 0 for P_pwf's two parts),
with its smooth row k R_p(k) = k P_p,N(k) - k alpha'_p/(k0_p - k) - k beta'_p/(k0_p - k)^2 (the factor k kept in the
pole parts, as (P1) and (P2) below take it). For P_ver, alpha' = -alpha W_S/N and beta' = beta W_S/N of
he_2p_verk.Laurent; for P_pwf's part u, alpha' = 2 sgn_u W_S (s^T u)(s^T b)/N (he_2p_pwf.rows). Each part takes k0,
alpha' and beta' from its own basis's matrices (section 48 item 2): the draft gives P_pwf and P_ver different ³S bases
(790 and 842 functions at omega 4), so their k0 differ in the last digits, and `estimate` takes one pole per part.

Pole parts (`sympy_checks`), for real k0 other than 0 and K:
    (P1) PV int_0^K k/(k0 - k) dk   = -K - k0 ln|(K - k0)/k0|,
    (P2) FP int_0^K k/(k0 - k)^2 dk = ln|(K - k0)/k0| - K/(K - k0)
(section 48 (d); for k0 < 0 both are ordinary integrals), so Q_pole = sum_p [alpha'_p (P1) + beta'_p (P2)] at k0_p.
Pure pole rows and their exact I1 (`sympy_checks`, checks 6 to 9):
    k alpha/(k0 - k):   A1 = -alpha, D1 = -alpha k0 (B1 = C1 = 0),   I1 = alpha k0 ln|k0|;
    k beta/(k0 - k)^2:  D1 = beta (A1 = B1 = C1 = 0),                I1 = -beta (1 + ln|k0|).

Estimator (section 128's draft: rule HE-E1's grid and window with section 119's tail form EFGHI+d, all four constants
fixed; `estimate`), on the sums over the parts of the full rows F(k) and the smooth rows S(k):
    Q0  = sum_P0 w (S - A1) - 2 B1;    Q12 = sum_(P1, P2) w [S - A1 - B1/sqrt k - (C1 ln k + D1)/k];
    y   = k^1.5 [F - A1 - B1/sqrt k - (C1 ln k + D1)/k] on the 8 P2 nodes with 300 <= k <= 10^4 (k about 429 to 9 584),
          least squares with equal weights as y = E + F' ln k + (G + H ln k)/sqrt k + I/k + d0 k^1.5
          (hep_el1_tail.FORMS["EFGHI+d"]);
    T   = 2E/sqrt K + 2F'(ln K + 2)/sqrt K + (G + H(ln K + 1))/K + 2I/(3K^1.5)   (the shape beyond K, without d0);
    I1  = Q_pole + Q0 + Q12 - d0 (K - 1) + T     (rule HE-E3's convention: the offset removed from k >= 1);
also I1 on the sub-windows (700, 10^4) and (300, 6 000) (rule HE-E1's u_tail windows). G(12): 12 Gauss-Legendre nodes
on each of P0 = [0, 1] in ln(k + 1/25), P1 = [1, 10^2] and P2 = [10^2, 10^4] in ln k (he_el2.weights), K = 10^4.
Above K the full rows, with 2³S's share in them, go to the tail; the large-k constants are the full rows' (section 48
item 3). The smooth rows carry the pole parts' own large-k terms with the opposite sign, -alpha' - (alpha' k0 - beta')/k
+ ..., which (P1) and (P2) add back on [0, K]: Q12 integrates them on [1, K], where they are smooth.

U_CAL (`calib`): twice this estimator's error on He⁺'s exact rows (Z = 2; hep_el1_tail.rows, rule H-E1's L96 at 60
digits) with He⁺'s exact constants, against He⁺'s exact I1 by rule HI-E's law (hep_el1_tail.reference). Section 118 had
the +d form's error at -0.175 and section 119 item 1 proposed U_CAL = 0.35; `calib` recomputes both, with the estimator's
answer to a unit change of each constant (the same for any rows on this grid and form; u_D needs dI1/dD1).

Run:  python helium/checks/w3c/he_el1p.py sympy    (the exact checks of (P1), (P2) and the pure pole values)
      python helium/checks/w3c/he_el1p.py calib    (He⁺'s exact rows: the estimator's error, U_CAL and dI1/dc)
      python helium/checks/w3c/he_el1p.py poles    (the estimator on pure pole rows against the exact I1)
      python helium/checks/w3c/he_el1p.py          (all three; output kept in he_el1p_output.txt)
"""
import os
import sys

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2  # noqa: E402
import hep_el1_tail as ht  # noqa: E402

K = 10000
FORM = "EFGHI+d"
WINDOW = (300, 10000)
SUBWINDOWS = (("_a", (700, 10000)), ("_b", (300, 6000)))
U_CAL_DRAFT = "0.35"     # section 119 item 1 (twice section 118's -0.175); `calib` recomputes it
# (alpha', beta', k0) of the pure pole test: 2³S's k0 at unit and at helium-like sizes (P_ver's alpha' about +0.0446
# and beta' about -0.00224 at omega 4 and 5, section 87), a second positive pole, and poles below 0, off the path
POLE_CASES = (("1", "0", "0.0420652"), ("0", "1", "0.0420652"), ("0.0446", "-2.24e-3", "0.0420652"),
              ("-0.5", "2", "0.5"), ("1", "1", "-0.3"), ("2e-3", "-5e-4", "-1e-3"))


# --- (S): the closed forms, by SymPy ------------------------------------------------------------------------------------

def sympy_checks():
    """Residuals that must each be exactly 0: (P1) and (P2) as principal value and finite part for 0 < k0 < K, as
    ordinary integrals for k0 < 0, the finite part as minus the k0-derivative of the principal value (section 48 (c2)),
    and the exact I1 of the two pure pole rows for k0 > 0 and k0 < 0. Returns [(name, residual)]."""
    k, K_, eps, Lam = sp.symbols("k K epsilon Lambda", positive=True)
    k0p = sp.symbols("k_0", positive=True)            # a pole on the path, 0 < k0 < K
    m = sp.symbols("m", positive=True)                  # k0 = -m < 0, off the path
    al, be = sp.symbols("alpha beta", real=True)

    def p1(K0, k0):
        return -K0 - k0 * sp.log(sp.Abs((K0 - k0) / k0))

    def p2(K0, k0):
        return sp.log(sp.Abs((K0 - k0) / k0)) - K0 / (K0 - k0)

    def excised(f, k0, K0):
        """int over [0, k0 - eps] and [k0 + eps, K0] of f, for 0 < k0 < K0 and small eps (antiderivative on each)."""
        F = sp.integrate(f, k)
        return (F.subs(k, k0 - eps) - F.subs(k, 0)) + (F.subs(k, K0) - F.subs(k, k0 + eps))

    out = []
    Kp = k0p + K_                                       # any K > k0
    f1, f2 = k / (k0p - k), k / (k0p - k) ** 2
    pv = sp.limit(sp.simplify(excised(f1, k0p, Kp)), eps, 0, "+")
    out.append(("(P1) as PV, 0 < k0 < K", sp.simplify(sp.expand_log(pv - p1(Kp, k0p), force=True))))
    fp = sp.limit(sp.simplify(excised(f2, k0p, Kp) - 2 * k0p / eps), eps, 0, "+")
    out.append(("(P2) as FP (c3), 0 < k0 < K", sp.simplify(sp.expand_log(fp - p2(Kp, k0p), force=True))))
    Kf = sp.symbols("K_f", positive=True)              # K held fixed in the derivative, then any K > k0
    dp1 = -sp.diff(-Kf - k0p * sp.log((Kf - k0p) / k0p), k0p)
    out.append(("(P2) = -d/dk0 (P1) at fixed K", sp.simplify(sp.expand_log((dp1 - p2(Kf, k0p)).subs(Kf, Kp),
                                                                             force=True))))
    kn = -m
    g1 = sp.integrate(k / (kn - k), (k, 0, K_))
    g2 = sp.integrate(k / (kn - k) ** 2, (k, 0, K_))
    out.append(("(P1), k0 < 0", sp.simplify(sp.expand_log(g1 - p1(K_, kn), force=True))))
    out.append(("(P2), k0 < 0", sp.simplify(sp.expand_log(g2 - p2(K_, kn), force=True))))
    # the exact I1 of the pure pole rows: (P1) or (P2) at K = Lam, minus the constants' integrals, as Lam -> oo
    for name, k0, absk0 in (("k0 > 0", k0p, k0p), ("k0 < 0", kn, m)):
        Lk = Lam + 2 * absk0                            # past the pole and past 1 for large Lam
        simple = al * p1(Lk, k0) - (-al) * Lk - (-al * k0) * sp.log(Lk)    # minus int_0^L A1 and int_1^L D1/k
        double = be * p2(Lk, k0) - be * sp.log(Lk)
        ls = sp.limit(sp.expand_log(sp.simplify(simple.rewrite(sp.log)), force=True), Lam, sp.oo)
        ld = sp.limit(sp.expand_log(sp.simplify(double.rewrite(sp.log)), force=True), Lam, sp.oo)
        out.append((f"simple pole I1 = alpha k0 ln|k0|, {name}", sp.simplify(ls - al * k0 * sp.log(absk0))))
        out.append((f"double pole I1 = -beta (1 + ln|k0|), {name}", sp.simplify(ld + be * (1 + sp.log(absk0)))))
    return out


def p1_num(k0, Km=K):
    k0, Km = mp.mpf(k0), mp.mpf(Km)
    return -Km - k0 * mp.log(abs((Km - k0) / k0))


def p2_num(k0, Km=K):
    k0, Km = mp.mpf(k0), mp.mpf(Km)
    return mp.log(abs((Km - k0) / k0)) - Km / (Km - k0)


def pole_part(alpha, beta, k0, Km=K):
    """Q_pole of one part: alpha' (P1) + beta' (P2) at its own k0 (0 for alpha' = beta' = 0)."""
    alpha, beta = mp.mpf(alpha), mp.mpf(beta)
    out = mp.mpf(0)
    if alpha != 0:
        out += alpha * p1_num(k0, Km)
    if beta != 0:
        out += beta * p2_num(k0, Km)
    return out


def pole_quad(k0, Km=K):
    """(P1) and (P2) by mpmath quadrature, a check of the closed forms by other code: for 0 < k0 < K the pole is paired
    symmetrically on [0, 2 k0] (f(k0 + t) + f(k0 - t) is -2 for (P1) and 2 k0/t^2 for (P2), whose finite part on
    [0, k0] is -2), plus the ordinary integral on [2 k0, K]; for k0 < 0, the ordinary integrals on [0, K]."""
    k0, Km = mp.mpf(k0), mp.mpf(Km)
    f1 = lambda k: k / (k0 - k)          # noqa: E731
    f2 = lambda k: k / (k0 - k) ** 2     # noqa: E731
    if k0 < 0:
        pts = [0, 1, 100, Km]
        return mp.quad(f1, pts), mp.quad(f2, pts)
    pts = [2 * k0] + [p for p in (1, 100) if p > 2 * k0] + [Km]
    return -2 * k0 + mp.quad(f1, pts), -2 + mp.quad(f2, pts)


# --- the estimator --------------------------------------------------------------------------------------------------

def grid():
    """{k string: (panel, weight)} of G(12) (he_el2.weights: the 45-digit node strings of every W3c rule's rows)."""
    return he_el2.weights()


def subtracted(k, c):
    return c["A1"] + c["B1"] / mp.sqrt(k) + (c["C1"] * mp.log(k) + c["D1"]) / k


def estimate(rows, c, poles=(), window=WINDOW):
    """rows: {k string: (full F, smooth S)}, each the sum over the parts, on G(12); c: A1, B1, C1, D1 (fixed);
    poles: [(alpha', beta', k0)], one per part with a pole. Returns the parts of I1, the fit and I1 on the windows."""
    W = grid()
    assert set(W) <= set(rows), "rows missing on the grid"
    q_pole = mp.mpf(0)
    for alpha, beta, k0 in poles:
        q_pole += pole_part(alpha, beta, k0)
    Q0, Q12, pts = mp.mpf(0), mp.mpf(0), []
    for ks, (panel, w) in W.items():
        k = mp.mpf(ks)
        full, sm = rows[ks]
        if panel == "P0":
            Q0 += w * (sm - c["A1"])
        else:
            sub = subtracted(k, c)
            Q12 += w * (sm - sub)
            if panel == "P2":
                pts.append((k, k ** mp.mpf("1.5") * (full - sub)))
    Q0 -= 2 * c["B1"]
    pts.sort()
    out = {"Q_pole": q_pole, "Q0": Q0, "Q12": Q12, "y": pts}
    for name, win in (("", window),) + SUBWINDOWS:
        sel = [p for p in pts if win[0] <= p[0] <= win[1]]
        sol, rms = ht.fit(sel, FORM)
        T = ht.t_beyond(FORM, sol, K)
        d0 = sol[-1]
        out["I1" + name] = q_pole + Q0 + Q12 - d0 * (K - 1) + T
        out["T" + name], out["d0" + name], out["rms" + name], out["n" + name] = T, d0, rms, len(sel)
    return out


def slopes(rows, c, poles=()):
    """dI1/dc for each constant (the estimator is linear: the same for any rows on this grid and form)."""
    base = estimate(rows, c, poles)["I1"]
    out = {}
    for name in ("A1", "B1", "C1", "D1"):
        c2 = dict(c)
        c2[name] = c[name] + 1
        out[name] = estimate(rows, c2, poles)["I1"] - base
    return out


# --- calibration on He⁺ (one electron; no helium number) ----------------------------------------------------------

def hep_rows():
    """He⁺'s exact rows (Z = 2; the direct form) as (full, smooth) pairs (no pole), its exact constants and true I1."""
    R = ht.rows()
    rows = {ks: (v[0], v[0]) for ks, v in R.items()}
    return rows, ht.constants(), ht.reference()


def calib(show=True):
    mp.mp.dps = 30
    rows, c, ref = hep_rows()
    e = estimate(rows, c)
    same = ht.estimate({ks: (v[0],) for ks, v in rows.items()}, c, FORM, WINDOW)["I1"]
    res = {"error": e["I1"] - ref, "error_a": e["I1_a"] - ref, "error_b": e["I1_b"] - ref, "d0": e["d0"],
           "rms": e["rms"], "n": e["n"], "same_as_hep_el1_tail": e["I1"] - same, "slopes": slopes(rows, c)}
    res["U_CAL"] = 2 * abs(res["error"])
    if show:
        print(f"He⁺ (Z = 2), exact rows and constants, form {FORM}, window {WINDOW} ({e['n']} nodes):")
        print(f"  Q0 {mp.nstr(e['Q0'], 12)}  Q12 {mp.nstr(e['Q12'], 12)}  T {mp.nstr(e['T'], 10)}  d0 "
              f"{mp.nstr(e['d0'], 6)}  I1 {mp.nstr(e['I1'], 12)}  true {mp.nstr(ref, 12)}  rms {mp.nstr(e['rms'], 3)}")
        print(f"  error {mp.nstr(res['error'], 6)}; window (700, 1e4) {mp.nstr(res['error_a'], 6)} ({e['n_a']} nodes); "
              f"window (300, 6000) {mp.nstr(res['error_b'], 6)} ({e['n_b']} nodes)")
        print(f"  the same estimate by hep_el1_tail.estimate: difference {mp.nstr(res['same_as_hep_el1_tail'], 3)}")
        print(f"  U_CAL = 2 |error| = {mp.nstr(res['U_CAL'], 6)} (section 119 item 1's draft value {U_CAL_DRAFT})")
        for name, v in res["slopes"].items():
            print(f"  dI1/d{name} = {mp.nstr(v, 8)}")
    return res


# --- the pure pole test ---------------------------------------------------------------------------------------------

def pole_rows(alpha, beta, k0):
    """Full rows k alpha/(k0 - k) + k beta/(k0 - k)^2, smooth rows 0, and their constants (module docstring)."""
    alpha, beta, k0 = mp.mpf(alpha), mp.mpf(beta), mp.mpf(k0)
    rows = {}
    for ks in grid():
        k = mp.mpf(ks)
        rows[ks] = (k * alpha / (k0 - k) + k * beta / (k0 - k) ** 2, mp.mpf(0))
    c = {"A1": -alpha, "B1": mp.mpf(0), "C1": mp.mpf(0), "D1": -alpha * k0 + beta}
    return rows, c


def pole_exact(alpha, beta, k0):
    alpha, beta, k0 = mp.mpf(alpha), mp.mpf(beta), mp.mpf(k0)
    L = mp.log(abs(k0))
    return alpha * k0 * L - beta * (1 + L)


def pole_tail_exact(alpha, beta, k0, Km=K):
    """int_K^inf of the pure pole rows minus their constants, exactly: alpha k0 ln((K - k0)/K) + beta [k0/(K - k0) -
    ln((K - k0)/K)] (the antiderivatives of `sympy_checks`, from K to infinity). With it in place of the fitted tail,
    the estimator's grid part tests (P1), (P2) and the quadrature of the constants alone."""
    alpha, beta, k0, Km = mp.mpf(alpha), mp.mpf(beta), mp.mpf(k0), mp.mpf(Km)
    L = mp.log((Km - k0) / Km)
    return alpha * k0 * L + beta * (k0 / (Km - k0) - L)


def pole_test(cases=POLE_CASES, show=True):
    """Each case alone, then all cases as parts of one set of rows (one pole per part, each at its own k0).
    Returns [(name, estimate, exact)]."""
    mp.mp.dps = 40
    out = []
    tot_rows, tot_c, tot_poles, tot_exact, tot_tail = None, None, [], mp.mpf(0), mp.mpf(0)
    for a, b, k0 in cases:
        rows, c = pole_rows(a, b, k0)
        r = estimate(rows, c, poles=[(a, b, k0)])
        ex = pole_exact(a, b, k0)
        r["grid_exact_tail"] = r["Q_pole"] + r["Q0"] + r["Q12"] + pole_tail_exact(a, b, k0)
        tot_tail += pole_tail_exact(a, b, k0)
        out.append((f"alpha' {a}, beta' {b}, k0 {k0}", r, ex))
        if tot_rows is None:
            tot_rows, tot_c = dict(rows), dict(c)
        else:
            tot_rows = {ks: (tot_rows[ks][0] + v[0], tot_rows[ks][1] + v[1]) for ks, v in rows.items()}
            tot_c = {n: tot_c[n] + c[n] for n in c}
        tot_poles.append((a, b, k0))
        tot_exact += ex
    r = estimate(tot_rows, tot_c, poles=tot_poles)
    r["grid_exact_tail"] = r["Q_pole"] + r["Q0"] + r["Q12"] + tot_tail
    out.append(("all cases, one pole per part", r, tot_exact))
    if show:
        print(f"pure pole rows (full k alpha'/(k0 - k) + k beta'/(k0 - k)^2, smooth 0), form {FORM}, window {WINDOW}:")
        for name, r, ex in out:
            print(f"  {name}: I1 {mp.nstr(r['I1'], 15)}  exact {mp.nstr(ex, 15)}  difference {mp.nstr(r['I1'] - ex, 3)}"
                  f"  (d0 {mp.nstr(r['d0'], 3)}; windows a, b: {mp.nstr(r['I1_a'] - ex, 3)}, {mp.nstr(r['I1_b'] - ex, 3)});"
                  f" with the exact tail beyond K: {mp.nstr(r['grid_exact_tail'] - ex, 3)}")
    return out


def main(argv):
    what = argv[1] if len(argv) > 1 else "all"
    if what in ("sympy", "all"):
        print("(S) SymPy residuals, each must be 0:")
        for name, res in sympy_checks():
            print(f"  {name}: {res}")
        mp.mp.dps = 40
        print("(P1), (P2) by closed form against mpmath quadrature (other code), K = 1e4:")
        for k0 in ("0.0420652", "0.5", "-0.3", "-1e-3"):
            q1, q2 = pole_quad(k0)
            print(f"  k0 {k0}: (P1) {mp.nstr(p1_num(k0), 20)} (difference {mp.nstr(p1_num(k0) - q1, 3)}); "
                  f"(P2) {mp.nstr(p2_num(k0), 20)} (difference {mp.nstr(p2_num(k0) - q2, 3)})")
    if what in ("calib", "all"):
        calib()
    if what in ("poles", "all"):
        pole_test()


if __name__ == "__main__":
    main(sys.argv)
