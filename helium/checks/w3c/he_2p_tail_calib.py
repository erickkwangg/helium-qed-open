"""W3c (blind checker), run 45: how well a tail fitted on rows below a lower cut K predicts the k integral above it
(NOTES.md section 58). A calibration for rule HE2P-E2 (E_L2 of 2³P), whose steep bases follow P_L2 only to about
k = 3e3 (section 57), so that its integral may have to be cut near K = 1e3 instead of rule HE-E2's 1e4. No 2³P number.

Estimator, as rule HE-E2's (he_el2.estimate) but with panel P2 = [1e2, K] (12 Gauss-Legendre nodes in ln k):
    R(k) = k P - A - B/sqrt k - (C ln k + D)/k,   y = k^1.5 R,
    T(K) = 2E/sqrt K + (G + H (ln K + 1))/K + 2I/(3 K^1.5) from the least-squares fit y = E + (G + H ln k)/sqrt k + I/k
           (form EGHI, section 18) on the P2 nodes with k >= kmin.

Part 1, He⁺ (Z = 2, one electron): exact rows on rule H-E2's ladder L96 with He⁺'s exact A, B, C, D. The true tail beyond
K is rule H-E2's I2 (738.925317155, hyd_el2_output.txt; u_tail 0.038 there) minus Q0 + Q1 + Q2 on [0, K]; so the fitted
tail's error is printed for K = 1e3 and 10^3.5 and three choices of kmin. (He⁺'s rows are exact on L96 to far above 1e4.)

Part 2, helium 2³S: rule HE-E2's stored rows (he_el2_rows/, G(12) with P2 = [1e2, 1e4]; rule HE-E2 was applied in run 15,
so this changes nothing there). The integral of R over [1e2, 1e3] is taken from the degree-11 interpolant of the P2
integrand in s = ln k through its 12 nodes (weights by exact integration of the Lagrange basis), so that
    truth(K = 1e3) = [Q2 - int_{1e2}^{1e3} R dk] + T_rule(1e4)
is what the rows and rule HE-E2's own tail give above 1e3, and the estimate is T(1e3) fitted on the P2 nodes below 1e3
(six nodes, k = 104 to 750: four parameters on six points). Printed on the ext rows (rule HE-E2's main rows) and on half at
omega_psi 5, 6, 7. This is a check of the estimator on our own rows, not a comparison with W3 or a published value.

Run:  python helium/checks/w3c/he_2p_tail_calib.py      (output he_2p_tail_calib_output.txt; about a minute)
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import mpmath as mp  # noqa: E402

import he_kgrid  # noqa: E402

HEP_I2 = mp.mpf("738.92531715524")       # rule H-E2's I2 for Z = 2 (hyd_el2_output.txt)


def fit(pts, K):
    """EGHI least squares on [(k, y)]; returns (E, G, H, I), T beyond K, rms."""
    A = mp.matrix([[1, 1 / mp.sqrt(k), mp.log(k) / mp.sqrt(k), 1 / k] for k, _ in pts])
    sol, res = mp.qr_solve(A, mp.matrix([v for _, v in pts]))
    E, G, H, I = sol
    Km = mp.mpf(K)
    T = 2 * E / mp.sqrt(Km) + (G + H * (mp.log(Km) + 1)) / Km + 2 * I / (3 * Km ** mp.mpf("1.5"))
    return (E, G, H, I), T, res / mp.sqrt(len(pts))


def hep(n=12):
    import hyd_el2
    mp.mp.dps = 40
    rows = hyd_el2.Rows(2, hyd_el2.L96)
    ex = rows.ex
    A, B, C, D = ex["A2"], ex["B2"], ex["C2"], ex["D2"]
    print("Part 1. He+ (Z = 2): exact rows on L96 (rule H-E2's ladder) and He+'s exact A, B, C, D; true I2 = rule H-E2's "
          f"{mp.nstr(HEP_I2, 15)}", flush=True)
    q0 = sum(w * (rows.kp(k) - A) for k, w in he_kgrid.nodes(("P0", 0, 1), n)) - 2 * B
    q1 = sum(w * rows.R(k) for k, w in he_kgrid.nodes(("P1", 1, 100), n))
    print(f"  Q0 {mp.nstr(q0, 15)}  Q1 {mp.nstr(q1, 15)}  (G({n}))", flush=True)
    for K in (mp.mpf(1000), 10 ** mp.mpf("3.5"), mp.mpf(10000)):
        pts = he_kgrid.nodes(("P2", 100, K), n)
        Rk = [(k, w, rows.R(k)) for k, w in pts]
        q2 = sum(w * r for _, w, r in Rk)
        t_true = HEP_I2 - q0 - q1 - q2
        line = f"  K = {mp.nstr(K, 6):>7s}: Q2 {mp.nstr(q2, 12)}; true tail beyond K {mp.nstr(t_true, 10)}"
        print(line, flush=True)
        for kmin in (100, 200, 300):
            sel = [(k, k ** mp.mpf("1.5") * r) for k, _, r in Rk if k >= kmin]
            (E, G, H, I), T, rms = fit(sel, K)
            print(f"      fit on {len(sel):2d} nodes k >= {kmin}: T {mp.nstr(T, 10)}, T - true {mp.nstr(T - t_true, 4)} "
                  f"({mp.nstr(100 * (T - t_true) / t_true, 3)} %); E {mp.nstr(E, 8)}, rms {mp.nstr(rms, 3)}", flush=True)
        ys = ", ".join(f"{mp.nstr(k, 5)}: {mp.nstr(k ** mp.mpf('1.5') * r, 7)}" for k, _, r in Rk[::3])
        print(f"      y = k^1.5 R at some nodes: {ys}", flush=True)
    return q0, q1


def lagrange_weights(xs, a, b):
    """Weights w_j with int_a^b p(x) dx = sum w_j p(x_j) for every polynomial p of degree < len(xs)."""
    n = len(xs)
    out = []
    for j in range(n):
        # coefficients of l_j(x) = prod_{m != j} (x - x_m)/(x_j - x_m)
        coef = [mp.mpf(1)]
        den = mp.mpf(1)
        for m in range(n):
            if m == j:
                continue
            new = [mp.mpf(0)] * (len(coef) + 1)
            for i, c in enumerate(coef):
                new[i] -= c * xs[m]
                new[i + 1] += c
            coef = new
            den *= xs[j] - xs[m]
        out.append(sum(c * (b ** (i + 1) - a ** (i + 1)) / (i + 1) for i, c in enumerate(coef)) / den)
    return out


def helium():
    import he_el2
    mp.mp.dps = 40
    W = he_el2.weights()
    p2 = sorted((mp.mpf(k), k, w) for k, (p, w) in W.items() if p == "P2")
    s = [mp.log(k) for k, _, _ in p2]
    sa, sm = mp.log(100), mp.log(1000)
    lw = lagrange_weights(s, sa, sm)
    # check: the interpolant's integral of a smooth test function k R_model(k) = k^-0.5 (in s: f = e^(s/2))
    f = [mp.exp(x / 2) for x in s]
    test = sum(a * b for a, b in zip(lw, f)) - 2 * (mp.sqrt(1000) - mp.sqrt(100))
    print(f"\nPart 2. helium 2³S, rule HE-E2's stored rows (G(12), P2 = [1e2, 1e4]); interpolation weights on [1e2, 1e3] "
          f"checked on int k^-0.5 dk: error {mp.nstr(test, 3)}", flush=True)
    data = {n: he_el2.load(n)[1] for n in ("halfx_w5", "halfx2_w5", "half_w5", "half_w6", "half_w7")}
    rx, rx2 = data["halfx_w5"], data["halfx2_w5"]
    data = {"ext": {k: rx2[k] + (rx2[k] - rx[k]) / 3 for k in rx2}, "half_w5": data["half_w5"],
            "half_w6": data["half_w6"], "half_w7": data["half_w7"]}
    consts = {5: he_el2.psi_constants(5), 6: he_el2.psi_constants(6), 7: he_el2.psi_constants(7)}
    mp.mp.dps = 40
    for name, rows in data.items():
        c = consts[int(name[-1]) if name != "ext" else 5]
        A, B, C, D = c["A"], c["B"], c["C"], c["D"]
        R = {ks: rows[ks] - A - B / mp.sqrt(k) - (C * mp.log(k) + D) / k for k, ks, _ in p2}
        q2 = sum(w * R[ks] for _, ks, w in p2)
        pts = [(k, k ** mp.mpf("1.5") * R[ks]) for k, ks, _ in p2]
        _, T_rule, rms_rule = fit([p for p in pts if p[0] >= 300], 10000)
        low = sum(lw[j] * R[ks] * k for j, (k, ks, _) in enumerate(p2))      # int_{1e2}^{1e3} R dk = int f ds, f = R k
        truth = q2 - low + T_rule
        print(f"  {name}: Q2 {mp.nstr(q2, 10)}, int_1e2^1e3 R dk {mp.nstr(low, 10)}, rule's T(1e4) {mp.nstr(T_rule, 8)} "
              f"(rms {mp.nstr(rms_rule, 3)}); so the part above 1e3 is {mp.nstr(truth, 10)}", flush=True)
        lo_pts = [p for p in pts if p[0] < 1000]
        for kmin in (100, 150):
            sel = [p for p in lo_pts if p[0] >= kmin]
            (E, G, H, I), T, rms = fit(sel, 1000)
            print(f"      EGHI on {len(sel)} nodes {mp.nstr(sel[0][0], 4)} to {mp.nstr(sel[-1][0], 4)}: T(1e3) "
                  f"{mp.nstr(T, 10)}, minus the above {mp.nstr(T - truth, 4)} ({mp.nstr(100 * (T - truth) / truth, 3)} %); "
                  f"E {mp.nstr(E, 8)}", flush=True)
        ys = ", ".join(f"{mp.nstr(k, 5)}: {mp.nstr(v, 7)}" for k, v in pts)
        print(f"      y at the P2 nodes: {ys}", flush=True)


if __name__ == "__main__":
    hep()
    helium()
