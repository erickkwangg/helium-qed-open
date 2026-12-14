"""RV1 area E (reviewer's own code): first-order 1/Z coefficients for 1s2s 3S by the reviewer's own method.

Method (independent code; a different discretization from the project's exact rational Galerkin solve in
pair_function.py, which is not imported): sum over one-electron pseudo-states.
  * one-electron radial basis: N orthonormal Laguerre functions chi_n(r) = r e^(-r/2) L_n^(2)(r)/sqrt((n+1)(n+2));
    the exact 2s is in the span, the exact 1s converges geometrically ((1/3)^N);
  * h = p^2/2 - 1/r is diagonalized in this basis (Gauss-Laguerre quadrature, exact for these integrands);
  * the s-wave part of the first-order pair function, psi1 = sum_ab C_ab |ab>,
    C_ab = -<ab|1/r_>|psi0>/(e_a + e_b - E0), the two degenerate pairs (1s2s, 2s1s) excluded;
  * Slater integrals by a smooth 2D quadrature (r2 = t r1 folding, no kink);
  * A_1 = 2 <psi0|A|psi1> for A = f(r1) g(r2) (YPP23's per-electron convention, state antisymmetrized).
Only operators that need the s-wave pair function alone are covered (all of these are products of scalar
one-body operators).  Results are ESTIMATES in double precision; the change with N is the error guide.
Project values: helium/derivation/c1-coefficient/pair_function_output.txt (largest basis 'estimate').
"""
import numpy as np


def eval_genlaguerre(n, alpha, x):
    """Generalized Laguerre polynomial L_n^(alpha)(x) by the three-term recurrence (own code, no scipy)."""
    x = np.asarray(x, float)
    if n < 0:
        return np.zeros_like(x)
    lm, l = np.ones_like(x), 1 + alpha - x
    if n == 0:
        return lm
    for k in range(1, n):
        lm, l = l, ((2 * k + 1 + alpha - x) * l - (k + alpha) * lm) / (k + 1)
    return l

PROJECT2 = {"Q1_1 via F1(0)": -0.4229672606, "cusp F1'(0)/F1(0)": -2.0, "Qt57_0": 4 * np.log(2) - 67 / 16,
            "Qt57_1": 0.332534, "Qt57_1c": 0.332534, "Q22_0": 37 / 32, "Q22_1": -0.2752380901, "P4_0": 93 / 32,
            "P4_1": float("nan"), "E4_1 (A)": 0.07693531}
PROJECT = {"E1": 137 / 729, "E2_ss": -0.0453207517, "Q53_1": -137 / 1458, "Q11_1": -0.1909074942,
           "Q12_1": -0.1232547057, "Q15_1": -0.1756238298, "Q1_1": -0.4229669419, "Q3_1": -0.3317900253,
           "Q21_1": -0.1492935006, "Q4_1": -0.2123466940, "p2_1": -137 / 729}


def chi(n, x):
    return x * np.exp(-x / 2) * eval_genlaguerre(n, 2, x) / np.sqrt((n + 1) * (n + 2))


def dchi(n, x):
    lag = eval_genlaguerre(n, 2, x)
    dlag = -eval_genlaguerre(n - 1, 3, x) if n > 0 else np.zeros_like(x)
    return np.exp(-x / 2) * ((1 - x / 2) * lag + x * dlag) / np.sqrt((n + 1) * (n + 2))


def p1s(x):
    return 2 * x * np.exp(-x)


def p2s(x):
    return x * (1 - x / 2) * np.exp(-x / 2) / np.sqrt(2)


def panels(edges, n):
    xg, wg = np.polynomial.legendre.leggauss(n)
    xs = np.concatenate([0.5 * (b - a) * xg + 0.5 * (a + b) for a, b in zip(edges[:-1], edges[1:])])
    ws = np.concatenate([0.5 * (b - a) * wg for a, b in zip(edges[:-1], edges[1:])])
    return xs, ws


def run(N):
    # one-electron matrices: composite Gauss-Legendre on [0, 400] (integrands are polynomial x e^(-r))
    x, w = panels(np.concatenate([np.linspace(0, 40, 81), np.linspace(40, 400, 181)[1:]]), 20)
    C = np.array([chi(n, x) for n in range(N)])
    D = np.array([dchi(n, x) for n in range(N)])
    S = (C * w) @ C.T
    T = 0.5 * (D * w) @ D.T
    V1 = (C * w / x) @ C.T
    V2 = (C * w / x**2) @ C.T
    assert np.max(np.abs(S - np.eye(N))) < 1e-10, np.max(np.abs(S - np.eye(N)))
    eps, U = np.linalg.eigh(T - V1)
    i1, i2 = int(np.argmin(np.abs(eps + 0.5))), int(np.argmin(np.abs(eps + 0.125)))
    c1s, c2s = (C * w) @ p1s(x), (C * w) @ p2s(x)
    for i, c in ((i1, c1s), (i2, c2s)):
        if U[:, i] @ c < 0:
            U[:, i] *= -1
    err_orb = max(np.max(np.abs(U[:, i1] - c1s)), np.max(np.abs(U[:, i2] - c2s)))
    # Slater integrals I_nm = <chi_n(1) chi_m(2)| 1/r_> |1s(1) 2s(2)>
    r, wr = panels(np.linspace(0, 70, 141), 16)
    tg, wt = panels(np.array([0.0, 0.5, 1.0]), 40)
    rt = np.outer(r, tg)
    a_r = np.array([chi(n, r) for n in range(N)]) * p1s(r)                 # (N, ni)
    b_r = np.array([chi(n, r) for n in range(N)]) * p2s(r)
    a_rt = np.array([chi(n, rt) for n in range(N)]) * p1s(rt)              # (N, ni, nt)
    b_rt = np.array([chi(n, rt) for n in range(N)]) * p2s(rt)
    I = (a_r * wr) @ (b_rt @ wt).T + ((a_rt @ wt) * wr) @ b_r.T
    It = U.T @ I @ U                                                       # <a b| 1/r_> |1s 2s>
    Sab = (It - It.T) / np.sqrt(2)                                         # <a b| V |psi0>
    E0 = -0.625
    E1 = It[i1, i2] - It[i2, i1]
    den = eps[:, None] + eps[None, :] - E0
    Cab = np.zeros_like(Sab)
    mask = np.ones_like(Sab, bool)
    mask[i1, i2] = mask[i2, i1] = False
    Cab[mask] = -Sab[mask] / den[mask]
    out = {"E1": E1, "E2_ss": float(np.sum(Cab * Sab))}
    # one-electron operator matrices in the pseudo-state basis
    inv_r = U.T @ V1 @ U
    inv_r2 = U.T @ V2 @ U
    one = np.eye(N)
    d0 = np.array([1 / np.sqrt((n + 1) * (n + 2)) * eval_genlaguerre(n, 2, 0.0) for n in range(N)]) @ U   # P_a'(0) = R_a(0)
    delta = np.outer(d0, d0)                                               # 4 pi delta^3(r)
    psq = 2 * (U.T @ T @ U)                                                # p^2

    def first_order(f, g):
        return float(2 * np.sum(Cab * (np.outer(f[i1], g[i2]) - np.outer(f[i2], g[i1]))) / np.sqrt(2))

    out["Q53_1"] = first_order(inv_r, one)
    out["p2_1"] = first_order(psq, one)
    out["Q11_1"] = first_order(inv_r2, one)
    out["Q12_1"] = first_order(inv_r, inv_r)
    out["Q15_1"] = first_order(inv_r2, inv_r)
    out["Q1_1"] = first_order(delta, one)
    out["Q3_1"] = first_order(delta, inv_r)
    out["Q21_1"] = first_order(inv_r2, psq)
    out["Q4_1"] = first_order(delta, psq)
    # ---- one-body quantities through the first-order per-electron density F1(r) = R1s G_u + R2s G_v --------
    # A_1 = Int F1(r) f(r) r^2 dr for a one-body f; F1(0) = Q1_1.
    gu, gv = U @ (np.sqrt(2) * Cab[:, i2]), U @ (-np.sqrt(2) * Cab[:, i1])
    edges = np.concatenate([[0.0], 10.0 ** np.arange(-10, -1), np.linspace(0.1, 2, 20), np.linspace(2, 90, 177)[1:]])
    rr, ww = panels(edges, 20)

    def basis_derivs(x):
        r0, r1_, r2_ = [], [], []
        for n in range(N):
            nrm = np.sqrt((n + 1) * (n + 2))
            L, L1, L2 = eval_genlaguerre(n, 2, x), -eval_genlaguerre(n - 1, 3, x), eval_genlaguerre(n - 2, 4, x)
            e = np.exp(-x / 2)
            r0.append(e * L / nrm)
            r1_.append(e * (-L / 2 + L1) / nrm)
            r2_.append(e * (L / 4 - L1 + L2) / nrm)
        return np.array(r0), np.array(r1_), np.array(r2_)

    def orbitals(x):
        e1, e2 = np.exp(-x), np.exp(-x / 2) / np.sqrt(2)
        return ((2 * e1, -2 * e1, 2 * e1), ((1 - x / 2) * e2, (-1 + x / 4) * e2, (0.75 - x / 8) * e2))

    def density_parts(x):
        b0, b1, b2 = basis_derivs(x)
        (a0, a1, a2), (c0, c1, c2) = orbitals(x)
        Gu, Gu1, Gu2, Gv, Gv1, Gv2 = gu @ b0, gu @ b1, gu @ b2, gv @ b0, gv @ b1, gv @ b2
        F = a0 * Gu + c0 * Gv
        F1 = a1 * Gu + a0 * Gu1 + c1 * Gv + c0 * Gv1
        F2 = a2 * Gu + 2 * a1 * Gu1 + a0 * Gu2 + c2 * Gv + 2 * c1 * Gv1 + c0 * Gv2
        return F, F1, F2, (a0, a1, c0, c1, Gu1, Gu2, Gv1, Gv2)

    EULER = 0.5772156649015329
    F, F1, F2, (a0, a1, c0, c1, Gu1, Gu2, Gv1, Gv2) = density_parts(rr)
    Fz, F1z, _, _ = density_parts(np.array([0.0]))
    out["Q1_1 via F1(0)"] = float(Fz[0])
    out["cusp F1'(0)/F1(0)"] = float(F1z[0] / Fz[0])
    log_int = float(np.sum(ww * F2 * np.log(rr)))
    out["Qt57_1"] = float(F1z[0]) * (1 + EULER) - log_int                  # slope from the basis
    out["Qt57_1c"] = -2 * out["Q1_1"] * (1 + EULER) - log_int              # slope from the exact cusp condition
    # leading-order check of the same functional: f0 = (R1s^2 + R2s^2)/2, f0'(0) = -2 f0(0) = -9/2
    f0_2 = (2 * a1**2 + 2 * a0 * (2 * np.exp(-rr)) + 2 * c1**2 + 2 * c0 * ((0.75 - rr / 8) * np.exp(-rr / 2) / np.sqrt(2))) / 2
    out["Qt57_0"] = -4.5 * (1 + EULER) - float(np.sum(ww * f0_2 * np.log(rr)))
    out["Q22_0"] = float(np.sum(ww * (a1**2 + c1**2))) / 2
    out["Q22_1"] = float(np.sum(ww * (a1 * Gu1 + c1 * Gv1)))
    # <p1^4>: (p^2 P_x)(p^2 P_a), p^2 P_x = 2 (e_x + 1/r) P_x, p^2 P_a = -(2 R_a' + r R_a'')
    k1, k2 = 2 * (-0.5 + 1 / rr) * rr * a0, 2 * (-0.125 + 1 / rr) * rr * c0
    out["P4_0"] = float(np.sum(ww * (k1**2 + k2**2))) / 2
    out["P4_1"] = float(np.sum(ww * (k1 * (-(2 * Gu1 + rr * Gu2)) + k2 * (-(2 * Gv1 + rr * Gv2)))))
    out["E4_1 (A)"] = -out["P4_1"] / 4 + out["Q1_1"] / 4                   # + orbit-orbit at leading order (0 for 2^3S, project)
    out["orbital error"] = err_orb
    out["eps_1s+0.5"] = eps[i1] + 0.5
    return out


if __name__ == "__main__":
    Ns = (30, 40, 50, 60, 70, 80)
    res = {N: run(N) for N in Ns}
    print("Reviewer's first-order 1/Z coefficients, 1s2s 3S, pseudo-state sum (ESTIMATES, double precision)")
    print("orbital error (max coefficient difference, eigenvector vs exact 1s/2s):",
          ", ".join(f"N={N}: {res[N]['orbital error']:.1e}" for N in Ns))
    print(f"{'quantity':8s} " + " ".join(f"{'N=' + str(N):>16s}" for N in Ns) + f" {'project':>16s} {'last - project':>15s} {'last N step':>12s}")
    for k in PROJECT:
        vals = [res[N][k] for N in Ns]
        print(f"{k:8s} " + " ".join(f"{v:16.10f}" for v in vals) + f" {PROJECT[k]:16.10f} {vals[-1] - PROJECT[k]:15.1e} {vals[-1] - vals[-2]:12.1e}")
    print()
    print("One-body quantities through the first-order per-electron density (same pseudo-state psi1):")
    for k in PROJECT2:
        vals = [res[N][k] for N in Ns]
        print(f"{k:18s} " + " ".join(f"{v:15.9f}" for v in vals) + f" {PROJECT2[k]:15.9f} {vals[-1] - PROJECT2[k]:12.1e} {vals[-1] - vals[-2]:12.1e}")
    print("  Qt57_1  : regularized <1/r1^4> functional R[F1] = F1'(0)(1 + gamma) - Int F1'' ln r, slope from the basis;")
    print("  Qt57_1c : the same with the slope from the exact cusp condition F1'(0) = -2 F1(0);")
    print("  Qt57_0  : the functional applied to the leading-order density; exact value 4 ln 2 - 67/16 (project, NOTES 4c);")
    print("  E4_1 (A): -P4_1/4 + Q1_1/4 (+ orbit-orbit at leading order, 0 for 2^3S); project route B 0.07693531, route A")
    print("            0.076935151; YP10 (arXiv:1001.0406v2 Table tab:E4) 0.07693523.")
    print("Notes: E1 = 137/729, Q53_1 = -E1/2 (Hellmann-Feynman) and p2_1 = -E1 (virial) are exact identities;")
    print("Q1_1: the project's run-1 Dalgarno-Lewis value is -0.4229672606 (2 delta_1; Drake's delta_1 = -0.211484).")
