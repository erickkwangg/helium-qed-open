"""W3c (blind checker), run 31: the tail of E_L1's integrand beyond K = 10^4, calibrated on He⁺ (Z = 2).

For rule HE-E1 (E_L1 of helium 2³S, not yet written). One electron only: no helium number, no integral of helium rows.
He⁺'s rows are those of rule H-E1's code (hyd_el1.Rows on the ladder L96 = (96, 0.01 Z, 1.22), 60 digits; the direct
form of the p^4 term, and its second form as a check), so they are exact to far below anything printed here
(NOTES.md sections 9 and 10). Every number is an estimate (PREREGISTRATION.md section 2).

Definition (YPP18 `eqL1`; NOTES.md sections 2 and 10): E_L1 = (2/3pi) I1,
    I1 = int_0^inf dk [k P_L1 - A1 - B1/sqrt k - (C1 ln k + D1)/k theta(k - 1)],
He⁺ exact: A1 = -2 Z^4, B1 = sqrt2 Z^5, C1 = Z^6, D1 = Z^6 (-11/2 + 7 ln 2 - 2 ln Z) (hyd_pl1.exact, the projected D1).

The estimator under test is rule HE-E2's and HE-E3's, on the grid G(12) of he_kgrid (K = 10^4):
    Q0 = sum_P0 w (k P - A1) - 2 B1,  Q12 = sum_(P1, P2) w R,  R = k P - A1 - B1/sqrt k - (C1 ln k + D1)/k,
    T = int_K^inf R dk from a least-squares fit (equal weights) of y = k^1.5 R on the P2 nodes of a window.
Forms of y (coefficients in this order):
    EGHI   E + (G + H ln k)/sqrt k + I/k               (F = 0; rules HE-E2 and HE-E3)
    EFGH   E + F ln k + (G + H ln k)/sqrt k             (rule H-E1's form for R, (e ln k + f) k^-1.5 + (g ln k + h) k^-2)
    EFGHI  E + F ln k + (G + H ln k)/sqrt k + I/k
    EFGI   E + F ln k + G/sqrt k + I/k
    EFG    E + F ln k + G/sqrt k
    EGH    E + (G + H ln k)/sqrt k
The true tail beyond K, two ways:
    (a) ref - Q0 - Q12, ref = I1(2) by rule HI-E's law from rule H-E1's stored I1(1) (hyd_el1_output.txt):
        I1(Z) = Z^6 [I1(1) + 2 c ln^2 Z - 2 d ln Z], c = 1, d = -11/2 + 7 ln 2;
    (b) direct: int_K^(10^6 Z^2) R dk on He⁺'s rows by Gauss-Legendre in ln k (24 nodes on each of
        [10^4, 4 10^4], [4 10^4, 4 10^5], [4 10^5, 4 10^6]), plus the part beyond 4 10^6 = 10^6 Z^2 by rule H-E1's
        own model fitted on k = 10^(m/4) Z^2, m = 16 .. 24 (exactly Z^6 times rule H-E1's T, since R(k; Z) dk =
        Z^6 R(k/Z^2; 1) d(k/Z^2) for k > Z^2: the ln Z of D1 cancels the one of C1 ln k).
Also: F from fits of y on He⁺'s high rows (whether P_L1's tail has a ln k/k^1.5 term, unlike P_L2's, NOTES.md
section 18); and how the estimator answers errors in D1 and B1 (dI1/dD1, dI1/dB1), which a helium rule needs for its u.

Run:  python helium/checks/w3c/hep_el1_tail.py         (computes or reads he_el1_rows/hep_z2_*.json; prints the tables)
"""
import json
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import he_el2  # noqa: E402
import hyd_el1  # noqa: E402
import hyd_el2  # noqa: E402

K = 10000
Z = 2
ROWS = os.path.join(HERE, "he_el1_rows")
I1_Z1 = "-4.9023495691618"          # rule H-E1's I1 for Z = 1 (hyd_el1_output.txt, line "Z = 1: I1 = ...")
I1_Z1_INWARD = "-4.9024076667072"   # the same with its tail from 10^5.5 (rule H-E1's u_tail variant)

FORMS = {
    "EGHI": lambda k, s, L: [1, 1 / s, L / s, 1 / k],
    "EFGH": lambda k, s, L: [1, L, 1 / s, L / s],
    "EFGHI": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k],
    "EFGI": lambda k, s, L: [1, L, 1 / s, 1 / k],
    "EFG": lambda k, s, L: [1, L, 1 / s],
    "EGH": lambda k, s, L: [1, 1 / s, L / s],
    "EFGHI+d": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, k * s],         # with rule HE-E3's offset term d0 k^1.5
    "EFGH+d": lambda k, s, L: [1, L, 1 / s, L / s, k * s],
    "EFGHJI": lambda k, s, L: [1, L, 1 / s, L / s, L ** 2 / s, 1 / k],      # high-k F table only
    "EFGHIK": lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, L / k],           # high-k F table only
}
TAIL_FORMS = ("EGHI", "EFGH", "EFGHI", "EFGI", "EFG", "EGH", "EFGHI+d", "EFGH+d")
# int_K^inf of each basis function of y times k^-1.5
TERMS = {
    "1": lambda Km, L: 2 / mp.sqrt(Km),
    "L": lambda Km, L: 2 * (L + 2) / mp.sqrt(Km),
    "1/s": lambda Km, L: 1 / Km,
    "L/s": lambda Km, L: (L + 1) / Km,
    "1/k": lambda Km, L: 2 / (3 * Km ** mp.mpf("1.5")),
}
NAMES = {"EGHI": ["1", "1/s", "L/s", "1/k"], "EFGH": ["1", "L", "1/s", "L/s"], "EFGHI": ["1", "L", "1/s", "L/s", "1/k"],
         "EFGI": ["1", "L", "1/s", "1/k"], "EFG": ["1", "L", "1/s"], "EGH": ["1", "1/s", "L/s"],
         "EFGHI+d": ["1", "L", "1/s", "L/s", "1/k"], "EFGH+d": ["1", "L", "1/s", "L/s"]}   # the offset is not tail


def constants():
    ex = hyd_el1.constants(Z)
    return {"A1": ex["A1"], "B1": ex["B1"], "C1": ex["C1"], "D1": ex["D1"]}


def reference(i1_z1=I1_Z1):
    """I1(2) by rule HI-E's law from rule H-E1's I1(1)."""
    L = mp.log(Z)
    d = -mp.mpf(11) / 2 + 7 * mp.log(2)
    return Z ** 6 * (mp.mpf(i1_z1) + 2 * L ** 2 - 2 * d * L)


# --- rows ------------------------------------------------------------------------------------------------------------

_ROWS = None


def _kp(ks):
    with mp.workdps(60):
        return [mp.nstr(v, 50) for v in _ROWS.kp(mp.mpf(ks))]


def high_nodes():
    """[(k string, weight)] for int_K^(10^6 Z^2) f dk by 24 Gauss-Legendre nodes in ln k per interval."""
    with mp.workdps(60):            # the k strings must not depend on the caller's precision (they key the rows)
        edges = [mp.log(K), mp.log(4 * 10 ** 4), mp.log(4 * 10 ** 5), mp.log(4 * 10 ** 6)]
        x, w = hyd_el2.gl(24)
        out = []
        for a, b in zip(edges[:-1], edges[1:]):
            for xi, wi in zip(x, w):
                u = (b - a) / 2 * xi + (a + b) / 2
                k = mp.exp(u)
                out.append((mp.nstr(k, 45, strip_zeros=False), wi * (b - a) / 2 * k))
    return out


def fit_points():
    """k = 10^(m/4) Z^2 for m = 12 .. 28 (rule H-E1's tail window is m = 16 .. 24), as strings."""
    with mp.workdps(60):
        return [mp.nstr(mp.mpf(10) ** (mp.mpf(m) / 4) * Z ** 2, 45, strip_zeros=False) for m in range(12, 29)]


def rows(workers=4):
    """{k string: (k P direct, k P eom)} at G(12)'s nodes, the high nodes and the fit points; cached."""
    path = os.path.join(ROWS, "hep_z2_pl1.json")
    mp.mp.dps = 60
    if os.path.exists(path):
        d = json.load(open(path))
        return {k: (mp.mpf(a), mp.mpf(b)) for k, (a, b) in d["rows"].items()}
    import multiprocessing as mpc
    global _ROWS
    _ROWS = hyd_el1.Rows(Z, hyd_el1.L96)
    ks = list(he_el2.weights()) + [k for k, _ in high_nodes()] + fit_points()
    with mpc.get_context("fork").Pool(workers) as pool:
        vals = pool.map(_kp, ks, chunksize=1)
    out = dict(zip(ks, vals))
    os.makedirs(ROWS, exist_ok=True)
    with open(path, "w") as f:
        json.dump({"what": "He+ (Z = 2) exact k P_L1(k) on hyd_el1's L96 (60 digits): [direct p^4 form, eom form], at "
                           "G(12)'s 36 nodes, 72 Gauss-Legendre nodes in ln k on [1e4, 4e6] and k = 10^(m/4) Z^2, "
                           "m = 12..28 (W3c run 31, hep_el1_tail.py)",
                   "rows": out}, f, indent=0)
    return {k: (mp.mpf(a), mp.mpf(b)) for k, (a, b) in out.items()}


# --- the estimator ---------------------------------------------------------------------------------------------------

def R_of(k, kp, c):
    return kp - c["A1"] - c["B1"] / mp.sqrt(k) - (c["C1"] * mp.log(k) + c["D1"]) / k


def fit(pts, form):
    A = mp.matrix([FORMS[form](k, mp.sqrt(k), mp.log(k)) for k, _ in pts])
    y = mp.matrix([v for _, v in pts])
    sol, res = mp.qr_solve(A, y)
    return list(sol), res / mp.sqrt(len(pts))


def t_beyond(form, sol, Kb):
    Km, L = mp.mpf(Kb), mp.log(Kb)
    return sum(s * TERMS[n](Km, L) for s, n in zip(sol, NAMES[form]))


def grid_parts(R, c, which=0):
    """Q0, Q12 and the P2 points (k, y) on G(12)."""
    W = he_el2.weights()
    Q0, Q12, pts = mp.mpf(0), mp.mpf(0), []
    for ks, (panel, w) in W.items():
        k, kp = mp.mpf(ks), R[ks][which]
        if panel == "P0":
            Q0 += w * (kp - c["A1"])
        else:
            r = R_of(k, kp, c)
            Q12 += w * r
            if panel == "P2":
                pts.append((k, k ** mp.mpf("1.5") * r))
    pts.sort()
    return Q0 - 2 * c["B1"], Q12, pts


def estimate(R, c, form, window, which=0):
    Q0, Q12, pts = grid_parts(R, c, which)
    sel = [p for p in pts if window[0] <= p[0] <= window[1]]
    sol, rms = fit(sel, form)
    T = t_beyond(form, sol, K)
    d0 = sol[-1] if form.endswith("+d") else mp.mpf(0)      # rule HE-E3's convention: the offset removed from k >= 1
    return {"Q0": Q0, "Q12": Q12, "T": T, "d0": d0, "I1": Q0 + Q12 - d0 * (K - 1) + T, "sol": sol, "rms": rms,
            "n": len(sel), "pts": pts}


def estimate_fixedF(R, c, form, window, F):
    """As estimate, with y - F ln k fitted by `form` and F ln k's own tail added."""
    Q0, Q12, pts = grid_parts(R, c)
    sel = [(k, y - F * mp.log(k)) for k, y in pts if window[0] <= k <= window[1]]
    sol, rms = fit(sel, form)
    T = t_beyond(form, sol, K) + F * TERMS["L"](mp.mpf(K), mp.log(K))
    return {"T": T, "I1": Q0 + Q12 + T, "sol": sol, "rms": rms, "n": len(sel)}


D_FORMS = {"EFGHI+D": ("EFGHI", lambda k, s, L: [1, L, 1 / s, L / s, 1 / k, s]),
           "EFGH+D": ("EFGH", lambda k, s, L: [1, L, 1 / s, L / s, s]),
           "EFGI+D": ("EFGI", lambda k, s, L: [1, L, 1 / s, 1 / k, s]),
           "EFG+D": ("EFG", lambda k, s, L: [1, L, 1 / s, s])}


def estimate_fitD(R, c, name, window):
    """D1's error fitted with the tail: y = (form) + dD sqrt k; dD/k removed from [1, K] (as the offset of rule HE-E3)."""
    base, f = D_FORMS[name]
    Q0, Q12, pts = grid_parts(R, c)
    sel = [p for p in pts if window[0] <= p[0] <= window[1]]
    A = mp.matrix([f(k, mp.sqrt(k), mp.log(k)) for k, _ in sel])
    sol, res = mp.qr_solve(A, mp.matrix([v for _, v in sel]))
    sol = list(sol)
    T = t_beyond(base, sol[:-1], K)
    return {"dD": sol[-1], "I1": Q0 + Q12 - sol[-1] * mp.log(K) + T, "rms": res / mp.sqrt(len(sel)), "n": len(sel)}


def true_tail_direct(R, c, which=0):
    """int_K^(4e6) R dk on the high nodes, plus rule H-E1's model beyond 4e6 (window m = 16 .. 24)."""
    mid = sum(w * R_of(mp.mpf(ks), R[ks][which], c) for ks, w in high_nodes())
    A, b = [], []
    for ks in fit_points()[4:13]:          # m = 16 .. 24
        k = mp.mpf(ks)
        L = mp.log(k)
        A.append([L / mp.sqrt(k), 1 / mp.sqrt(k), L / k, 1 / k])
        b.append(k * R_of(k, R[ks][which], c))
    e, f, g, h = mp.qr_solve(mp.matrix(A), mp.matrix(b))[0]
    Kt = mp.mpf(4 * 10 ** 6)
    Lt = mp.log(Kt)
    beyond = 2 / mp.sqrt(Kt) * (e * (Lt + 2) + f) + (g * (Lt + 1) + h) / Kt
    return mid + beyond, mid, beyond


TOP = 4 * 10 ** 6       # 10^6 Z^2: above it the two forms of the p^4 term part in y (main's table), so no fit uses it


def high_fit(R, c, form, lo, hi, which=0):
    """Fit y = k^1.5 R of `form` on every stored row with lo <= k <= min(hi, TOP) (high nodes and fit points)."""
    pts = []
    for ks in R:
        k = mp.mpf(ks)
        if lo * (1 - mp.mpf(10) ** -9) <= k <= min(hi, TOP) * (1 + mp.mpf(10) ** -9):
            pts.append((k, k ** mp.mpf("1.5") * R_of(k, R[ks][which], c)))
    return fit(pts, form), len(pts)


def main():
    R = rows()
    mp.mp.dps = 40
    c = constants()
    ref = reference()
    Q0, Q12, pts = grid_parts(R, c)
    Ta = ref - Q0 - Q12
    Tb, mid, beyond = true_tail_direct(R, c)
    Tb_eom = true_tail_direct(R, c, which=1)[0]
    print(f"He+ (Z = 2), exact rows (hyd_el1 L96, 60 digits); constants A1 {mp.nstr(c['A1'], 8)}, B1 {mp.nstr(c['B1'], 12)}, "
          f"C1 {mp.nstr(c['C1'], 8)}, D1 {mp.nstr(c['D1'], 12)}")
    print(f"  on G(12): Q0 {mp.nstr(Q0, 14)}  Q12 {mp.nstr(Q12, 14)};  I1(2) by the law {mp.nstr(ref, 14)}")
    print(f"  true tail beyond 1e4: (a) law - Q0 - Q12 = {mp.nstr(Ta, 12)};  (b) direct {mp.nstr(Tb, 12)} "
          f"(1e4 .. 4e6: {mp.nstr(mid, 12)}, beyond 4e6 by rule H-E1's model: {mp.nstr(beyond, 8)});  (a) - (b) "
          f"{mp.nstr(Ta - Tb, 3)};  (b) with the eom form of p^4: {mp.nstr(Tb_eom, 12)}")
    ref_in = reference(I1_Z1_INWARD)
    print(f"  (a) with rule H-E1's inward tail variant: {mp.nstr(ref_in - Q0 - Q12, 12)} (moves by "
          f"{mp.nstr(ref_in - ref, 3)}, which bounds the true tail's error from rule H-E1's model)")
    T_true = Tb
    print("  y = k^1.5 R in the two forms of the p^4 term (they part above 10^6 Z^2 = 4e6, so no fit here uses k > 4e6):")
    print("   " + ";  ".join(f"{mp.nstr(mp.mpf(ks), 3)}: {mp.nstr(mp.mpf(ks) ** mp.mpf('1.5') * (R_of(mp.mpf(ks), R[ks][1], c) - R_of(mp.mpf(ks), R[ks][0], c)), 2)}"
                           for ks in fit_points()[::2]))
    for lo in (4e4, 1e5):
        (sol, rms), n = high_fit(R, c, "EFGHI", lo, TOP)
        b2 = t_beyond("EFGHI", sol, TOP)
        print(f"  the part beyond 4e6 by EFGHI fitted on k = {lo:.0e} .. 4e6 instead ({n} rows, rms {mp.nstr(rms, 2)}): "
              f"{mp.nstr(b2, 8)} (rule H-E1's model {mp.nstr(beyond, 8)}; difference {mp.nstr(b2 - beyond, 3)})")
    print("  P2 nodes, y = k^1.5 R: " + ", ".join(f"{mp.nstr(k, 5)}: {mp.nstr(y, 8)}" for k, y in pts))
    print("\n  tail forms on the P2 nodes (T - true and its relative size; rms of the fit in y; coefficients). For the +d forms "
          "T includes -d0 (K - 1), the offset removed from k >= 1 as in rule HE-E3:")
    wins = [(300, 10000), (700, 10000), (300, 6000), (100, 10000), (1000, 10000)]
    table = {}
    for form in TAIL_FORMS:
        for win in wins:
            e = estimate(R, c, form, win)
            if e["n"] < len(e["sol"]) + 1:
                continue
            err = e["T"] - e["d0"] * (K - 1) - T_true            # = I1 - I1(true); for forms without d0, T - true
            table[(form, win)] = err
            print(f"  {form:7s} {str(win):14s} n {e['n']:2d}  T {mp.nstr(e['T'] - e['d0'] * (K - 1), 9):>13s}  T - true "
                  f"{mp.nstr(err, 3):>10s} ({mp.nstr(err / abs(T_true), 2):>9s})  rms "
                  f"{mp.nstr(e['rms'], 2):>8s}  " + ", ".join(mp.nstr(x, 6) for x in e["sol"]))
    (solF, _), _ = high_fit(R, c, "EFGHI", 1e5, TOP)
    Ffix = solF[1]
    print(f"\n  with F fixed at the high-k fit's {mp.nstr(Ffix, 8)} (EFGHI on 1e5 .. 4e6): y - F ln k fitted by EGHI, EGH")
    for form in ("EGHI", "EGH"):
        for win in wins:
            e = estimate_fixedF(R, c, form, win, Ffix)
            if e["n"] < len(e["sol"]) + 1:
                continue
            print(f"  F* + {form:5s} {str(win):14s} n {e['n']:2d}  T {mp.nstr(e['T'], 9):>13s}  T - true "
                  f"{mp.nstr(e['T'] - T_true, 3):>10s} ({mp.nstr((e['T'] - T_true) / abs(T_true), 2):>9s})  rms "
                  f"{mp.nstr(e['rms'], 2):>8s}")
    print("\n  F of y (the ln k term) from fits on He+'s high rows, k = 10^(m/4) Z^2 inside the window:")
    for form in ("EFGH", "EFGHI", "EFGHJI", "EFGHIK"):
        for lo in (4e3, 1e4, 4e4, 1e5):
            (sol, rms), n = high_fit(R, c, form, lo, TOP)
            (sol_e, _), _ = high_fit(R, c, form, lo, TOP, which=1)
            print(f"  {form:7s} [{lo:.0e}, 4e6] n {n:2d}: E {mp.nstr(sol[0], 8)}  F {mp.nstr(sol[1], 8)}  F/Z^7 "
                  f"{mp.nstr(sol[1] / Z ** 7, 6)} (eom form {mp.nstr(sol_e[1] / Z ** 7, 6)})  rms {mp.nstr(rms, 2)}")
    print(f"  (-2 sqrt2 = {mp.nstr(-2 * mp.sqrt(2), 7)}: a candidate for F/Z^7, not shown)")
    Km, LK = mp.mpf(K), mp.log(K)
    explicit = {"A1": -Km, "B1": -2 * mp.sqrt(Km), "C1": -LK ** 2 / 2, "D1": -LK}
    print("\n  how the estimator answers an error in a subtracted constant, dI1/dX (X raised by 1; the estimator is linear "
          "in each), window (300, 1e4).\n  The subtraction below K alone gives " + ", ".join(
              f"{n} {mp.nstr(v, 6)}" for n, v in explicit.items()) + " (-K, -2 sqrt K, -(ln K)^2/2, -ln K); the rest "
          "is the tail fit's answer to the k, sqrt k ln k and sqrt k it cannot hold:")
    sens = {}
    for form in ("EGHI", "EFGH", "EFGHI", "EFGI", "EFGHI+d", "EFGH+d"):
        base = estimate(R, c, form, (300, 10000))["I1"]
        out = []
        for name in ("A1", "B1", "C1", "D1"):
            c2 = dict(c)
            c2[name] = c[name] + 1
            d = estimate(R, c2, form, (300, 10000))["I1"] - base
            sens[(form, name)] = d
            out.append(f"d/d{name} {mp.nstr(d, 6)}")
        print(f"  {form:7s} " + ";  ".join(out))
    print("\n  D1 fitted with the tail instead (a sqrt k term in y; its dD/k removed from [1, K]); on these exact rows the "
          "true dD is 0:")
    ref_I1 = Q0 + Q12 + T_true
    for name in D_FORMS:
        for win in ((300, 10000), (100, 10000)):
            e = estimate_fitD(R, c, name, win)
            print(f"  {name:8s} {str(win):14s} n {e['n']:2d}  fitted dD {mp.nstr(e['dD'], 4):>9s}  I1 - true "
                  f"{mp.nstr(e['I1'] - ref_I1, 3):>7s}  rms {mp.nstr(e['rms'], 2)}")
    return table, sens


if __name__ == "__main__":
    main()
