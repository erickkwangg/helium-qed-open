"""N2, run 2: the two-body-current cross term of E_L2 at leading order in 1/Z, for 2^3S (pseudo-state sums).

Exploratory (DEVIATIONS.md D-007). ESTIMATE (finite pseudo-state basis; u from basis changes). This is ONE piece of
T_L,cross, the piece that carries 10/11 of the three-body logarithm (n2_cross_logs.py). It is not T_N.

Term (vertex label, RBL22 normalisation P_L2 = 2 <delta j G P>): the current of electron a carries -(1/2) O_ab p_b
(RBL22 eq:10), and the photon is absorbed by electron b:
    P_B(k) = - sum_{a != b} < O_ab^ij p_b^j G(k) p_b^i >,     E_L2,B = (2/(3 pi)) int dk [k P_B - A_B - D_B theta(k-1)/k].
At leading order psi = (1s 2s - 2s 1s)/sqrt2 (hydrogenic, Z-scaled, Z = 1) and G = (E0 - h1 - h2 - k)^-1. Electron a
enters only through the averaged tensor O-bar^ij(r) = int rho(r1) O^ij(r1 - r) d^3r1, with rho = |1s|^2, |2s|^2 or
1s 2s (exchange). With O^ij = 2 delta^ij/r - d^i d^j r (checked in SymPy),
    O-bar^ij = 2 delta^ij Phi - d^i d^j Psi,  Phi = int rho/|r1 - r|,  Psi = int rho |r1 - r|,
and only its longitudinal part W(r) = rhat^i rhat^j O-bar^ij = 2 Phi - Psi'' enters (the outer electron goes s -> p -> s).
Then
    P_B = -[M(2s; W_1s; 2s) - M(2s; W_ex; 1s) - M(1s; W_ex; 2s) + M(1s; W_2s; 1s)],
    M(L; W; R)(k) = int r^2 dr W(r) R_L'(r) U_R(r; k),   U_R = (E_R - h_(l=1) - k)^-1 R_R',
for both pairs (a, b) together. With p-channel pseudo-states chi_m (H2 run 7's bethe_log_ps.py, Slater basis with
the sources in the span), M = sum_m c_m/(-Delta_m - k), c_m = <chi_m|W R_L'><chi_m|R_R'>, Delta_m = e_m - E_R, and the
subtracted k integral of each term is -sum_m c_m Delta_m ln Delta_m (theta(k - 1) cutoff, Z-scaled units).
Check (sum rule): D_B = -sum_t s_t sum_m c_m Delta_m must equal the exact leading-order D_2b,cross = -(4/3) Q3_0 - Q62_0
(n2_cross_logs.py; Q3_0 = 49/108 and Q62_0 from H2).

Run: python helium/derivation/n2/n2_l2b_cross.py [--quick]
"""

import argparse
import pathlib
import sys
import time

import mpmath as mp
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "helium" / "derivation" / "c1-coefficient"))
import bethe_log_ps as bl  # noqa: E402  (H2 run 7: p-channel pseudo-states, exact Slater integrals)
import c1_parts as cp  # noqa: E402
import e70_parts as e70  # noqa: E402

mp.mp.dps = 40
rs, r1s = sp.symbols("r r1", positive=True)
R10 = 2 * sp.exp(-rs)
R20 = (1 - rs / 2) * sp.exp(-rs / 2) / sp.sqrt(2)
RAD = {"1s": R10, "2s": R20}
EPS = {"1s": -sp.Rational(1, 2), "2s": -sp.Rational(1, 8)}


def potentials(Ra, Rb):
    """Phi, Psi and W = 2 Phi - Psi'' for the density rho = Ra Rb / (4 pi) (spherical)."""
    rho_r2 = (Ra * Rb).subs(rs, r1s) * r1s**2  # 4 pi rho r1^2 = Ra Rb r1^2
    inner = sp.integrate(rho_r2, (r1s, 0, rs))
    phi = sp.simplify(inner / rs + sp.integrate(rho_r2 / r1s, (r1s, rs, sp.oo)))
    psi = sp.simplify(sp.integrate(rho_r2 * (rs + r1s**2 / (3 * rs)), (r1s, 0, rs))
                      + sp.integrate(rho_r2 * (r1s + rs**2 / (3 * r1s)), (r1s, rs, sp.oo)))
    W = sp.simplify(2 * phi - sp.diff(psi, rs, 2))
    return phi, psi, W


def check_identity():
    """O^ij = 2 delta^ij/r - d^i d^j r and laplacian(Psi) = 2 Phi for the 1s density."""
    x, y, z = sp.symbols("x y z", real=True)
    rr = sp.sqrt(x**2 + y**2 + z**2)
    v = (x, y, z)
    ok = all(sp.simplify(sp.KroneckerDelta(i, j) / rr + v[i] * v[j] / rr**3
                         - (2 * sp.KroneckerDelta(i, j) / rr - sp.diff(rr, v[i], v[j]))) == 0
             for i in range(3) for j in range(3))
    phi, psi, _ = potentials(R10, R10)
    lap = sp.simplify(sp.diff(psi, rs, 2) + 2 / rs * sp.diff(psi, rs) - 2 * phi)
    return ok, lap


def run(kmin, kmax, sub, Wf):
    """Pseudo-state sums for the four terms; returns (E_L2B, D_B, A_B)."""
    basis = bl.channel_basis(1, kmin, kmax, sub)
    E, C = bl.pseudo_states(basis, 1)
    src = {"1s": bl.STATES["1s"]["sources"][1], "2s": bl.STATES["2s"]["sources"][1]}
    eps = {"1s": -mp.mpf(1) / 2, "2s": -mp.mpf(1) / 8}
    ovR = {s: bl.overlaps(basis, src[s]) for s in src}

    def dsrc(s):
        return lambda r: mp.fsum(c * r**j * mp.exp(-a * r) for (c, j, a) in src[s])

    ovL = {}
    for (L, wname) in (("2s", "1s"), ("2s", "ex"), ("1s", "ex"), ("1s", "2s")):
        f = dsrc(L)
        w = Wf[wname]
        vals = []
        for (n, zeta) in basis:
            g = lambda r, n=n, zeta=zeta: r ** (n + 2) * mp.exp(-zeta * r) * w(r) * f(r)
            pts = [0] + [mp.mpf(t) / zeta for t in (0.5, 2, 8)] + [mp.mpf(t) for t in (1, 4, 16, 64)] + [mp.inf]
            pts = sorted(set(pts))
            vals.append(mp.quad(g, pts))
        ovL[(L, wname)] = vals
    terms = ((+1, "2s", "1s", "2s"), (-1, "2s", "ex", "1s"), (-1, "1s", "ex", "2s"), (+1, "1s", "2s", "1s"))
    EL = D = A = mp.mpf(0)
    per_term = []
    for (s_t, L, wname, R) in terms:
        el_t = d_t = mp.mpf(0)
        for m in range(len(E)):
            left = mp.fsum(C[i, m] * ovL[(L, wname)][i] for i in range(len(basis)))
            right = mp.fsum(C[i, m] * ovR[R][i] for i in range(len(basis)))
            c = left * right
            dlt = E[m] - eps[R]
            A += s_t * c  # A_B = -(-sum s_t c) ... sign handled below
            D += -s_t * c * dlt
            d_t += -s_t * c * dlt
            if abs(dlt) > mp.mpf(10) ** -25:
                EL += s_t * c * dlt * mp.log(dlt)
                el_t += s_t * c * dlt * mp.log(dlt)
        per_term.append((f"{s_t:+d} M({L}; W_{wname}; {R})", 2 / (3 * mp.pi) * el_t, d_t))
    run.per_term = per_term
    return 2 / (3 * mp.pi) * EL, D, A, len(basis)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    out = []
    w = out.append
    t0 = time.time()
    w("N2 run 2: two-body-current cross term of E_L2 at leading order, 2^3S. Exploratory (D-007); ESTIMATE.")
    ok, lap = check_identity()
    w(f"identity O^ij = 2 delta^ij/r - d^i d^j r: {ok}; laplacian(Psi_1s) - 2 Phi_1s = {lap}")
    Ws = {}
    for name, (a, b) in (("1s", ("1s", "1s")), ("2s", ("2s", "2s")), ("ex", ("1s", "2s"))):
        phi, psi, W = potentials(RAD[a], RAD[b])
        Ws[name] = W
        w(f"W_{name}(r) = {W}")
        w(f"   W_{name}(0) = {sp.limit(W, rs, 0)};  large r: {sp.limit(W * rs, rs, sp.oo)}/r")
    Wf = {k: sp.lambdify(rs, v, "mpmath") for k, v in Ws.items()}
    lo = cp.leading_values()["S"]
    q3, q62 = lo[e70.S["Q3"]], lo[e70.S["Q62"]]
    d_exact = float(-sp.Rational(4, 3) * q3 - q62)
    w(f"exact D_2b,cross(LO) = -(4/3) Q3_0 - Q62_0 = {d_exact:.12f}")
    grid = [(-2, 6, 2), (-2, 8, 2)] if args.quick else [(-2, 8, 2), (-2, 10, 2), (-2, 12, 2), (-2, 14, 2),
                                                       (-2, 12, 3), (-2, 14, 3), (-2, 12, 4)]
    res = []
    for (kmin, kmax, sub) in grid:
        EL, D, A, nb = run(kmin, kmax, sub, Wf)
        res.append(EL)
        if (kmin, kmax, sub) == (-2, 14, 3):
            terms_14_3 = list(run.per_term)
        w(f"basis zeta = 2^(k/{sub}), k/{sub} in [{kmin}, {kmax}] ({nb} functions): E_L2,B = {mp.nstr(EL, 12)}; "
          f"D_B = {mp.nstr(D, 12)} (exact {d_exact:.12f}, diff {mp.nstr(D - d_exact, 3)}); sum s_t c = {mp.nstr(A, 8)}"
          f"  [{time.time() - t0:.0f} s]")
    w(f"spread of E_L2,B over the bases: {mp.nstr(max(res) - min(res), 3)}")
    if not args.quick:
        # Two convergence directions. Range: the tail beyond k ~ zeta_max^2 behaves as k^(-3/2) in k P_B, so the
        # truncation error goes as 1/zeta_max: E(kmax) = E_inf - c 2^(-kmax); kmax 12 -> 14 multiplies zeta_max by 4.
        # Spacing: sub = 2 -> 3 -> 4 (the sum rule shows sub = 2 is too coarse: its D_B misses by 1.5e-5).
        # Central value: sub = 3, range-extrapolated from kmax 12 and 14. u = |range shift| + |sub 3 -> 4 change at
        # kmax 12| (ESTIMATE; the sub = 2 values are shown for the trend only).
        e12s3, e14s3, e12s4 = res[4], res[5], res[6]
        einf = e14s3 + (e14s3 - e12s3) / 3
        u = abs(einf - e14s3) + abs(e12s4 - e12s3)
        w(f"central (sub = 3, range-extrapolated): E_L2,B = {mp.nstr(einf, 8)}, u = {mp.nstr(u, 2)} (ESTIMATE); "
          f"sub 3 -> 4 at kmax 12: {mp.nstr(e12s4 - e12s3, 3)}; range shift {mp.nstr(einf - e14s3, 3)}")
        w("per term at zeta = 2^(k/3), k/3 in [-2, 14] (sign s_t; absorber state R; W from the other electron's density):")
        for lab, el_t, d_t in terms_14_3:
            w(f"   {lab:24s}: E part {mp.nstr(el_t, 8):>12s}; D part {mp.nstr(d_t, 8):>12s}")
    text = "\n".join(out) + "\n"
    if not args.quick:
        (HERE / "n2_l2b_cross_output.txt").write_text(text)
    print(text, end="")


if __name__ == "__main__":
    main()
