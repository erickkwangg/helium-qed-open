"""H2 run 7: the nonrelativistic Bethe logarithm from one-electron pseudo-states (spectral method), leading order.

Exploratory (D-003). First step of the Bethe-logarithm machinery that the relativistic Bethe logarithm beta_L needs
(NOTES.md section 6 (e)); it is the leading order of the warm-up suggested there: the 1/Z expansion of the
nonrelativistic Bethe logarithm, ln(k0/Z^2) = l0 + l1/Z + ..., whose published coefficients are in YP10 =
arXiv:1001.0406v2, Table `tab:bethelog` (helike8.tex lines 1220-1262; the row "c_0" is from hydrogen theory, the row
"c_1" from fits of their Z = 2..12 values).

Definition (RBL22 = arXiv:2207.04722v1 eq:5; YP10 eq. `bethe`): ln k0 = <P (H-E) ln[2(H-E)/E_h] P> / <P (H-E) P>, with
P = sum_a p_a, in Z-scaled atomic units. For a hydrogenic state nl the standard normalisation is
ln k0(nl) = N(nl) / (2/n^3), with N(nl) = sum_m |<m|grad phi_nl>|^2 x_m ln|2 x_m| and x_m = e_m - eps_nl (the
denominator <p (h-eps) p> = 2 pi <delta^3(r)> equals 2/n^3 for s states and 0 for l > 0, where the s-state value is
used by convention).

Method. For each angular channel l' that grad phi_nl reaches, the one-electron Hamiltonian h = p^2/2 - 1/r is
diagonalised (Rayleigh-Ritz, mpmath) in a basis of Slater functions r^n exp(-zeta r) with even-tempered zeta =
2^(k/sub); the pseudo-states m give a discrete spectral representation. Exact matrix elements: all integrals are
int_0^inf r^k exp(-s r) dr = k!/s^(k+1).

Lesson built into the basis (found in this run, trials not committed): the source functions D_l'(r) (the radial
parts of grad phi_nl) must lie EXACTLY in the span of the basis. If they do not, the L2 projection error spreads over
all pseudo-states, including those with energies up to ~zeta_max^2, and sum_m w_m x_m does not converge to
<D|h - eps|D> = 2/n^3 but grows without bound as the basis range grows (seen: 2.0 -> 2.4 -> 122 for 1s as zeta_max
went 1e4 -> 1e6 -> 1e8 with functions r e^(-zeta r)). With D in the span, sum_m w_m = <D|D> and sum_m w_m x_m =
<D|h - eps|D> hold to the working precision for every basis, and they are printed as checks. A second lesson: the
p-channel basis uses r^0 exp(-zeta r) (finite at r = 0), because grad of an s state is finite at the nucleus.

Gradient formulas (checked in tests/test_h2_run7.py with SymPy): for phi = R(r) Y_l0 the radial parts with the
angular weights absorbed are D_(l+1) = sqrt((l+1)/(2l+1)) (R' - l R/r) and D_(l-1) = sqrt(l/(2l+1)) (R' + (l+1) R/r),
with sum over l' of int D_l'^2 r^2 dr = <p^2> = 1/n^2.

Usage: python bethe_log_ps.py [--quick]. Output: bethe_log_ps_output.txt (about 6 minutes).
"""

import argparse
import time

import mpmath as mp

mp.mp.dps = 50

# Published targets, YP10 = arXiv:1001.0406v2, helike8.tex Table `tab:bethelog` (lines 1220-1262), ln(k0/Z^2).
# Row "c_0" (from hydrogen theory): 1^1S 2.984 128 56, 2^3S 2.964 977 59, 2^3P 2.980 376 47 (the printed numbers
# carry a stray "x" between digit groups in the LaTeX source, e.g. "2.984\,1x28\,56"; it is not a digit).
# Row "c_1" (fits, Z = 2..12): 2^3S 0.027 759 43, 2^3P 0.009 627 97. Hand transcription; no blind checker yet.
YP10_C0 = {"1s (1^1S row)": "2.98412856", "2^3S": "2.96497759", "2^3P": "2.98037647"}
YP10_C1 = {"2^3S": "0.02775943", "2^3P": "0.00962797"}


def I(k, s):
    """int_0^inf r^k exp(-s r) dr for integer k >= 0."""
    return mp.factorial(k) / s ** (k + 1)


def matrices(basis, l):
    """Overlap S and h = p^2/2 - 1/r for radial functions r^n exp(-z r) in channel l (measure r^2 dr)."""
    nb = len(basis)
    S = mp.matrix(nb, nb)
    H = mp.matrix(nb, nb)
    for i, (n1, z1) in enumerate(basis):
        for j, (n2, z2) in enumerate(basis):
            s = z1 + z2
            N = n1 + n2
            S[i, j] = I(N + 2, s)
            kin = (n1 * n2 * I(N, s) if n1 * n2 else 0) - (n1 * z2 + n2 * z1) * I(N + 1, s) + z1 * z2 * I(N + 2, s)
            kin += l * (l + 1) * I(N, s)
            H[i, j] = kin / 2 - I(N + 1, s)
    return S, H


def pseudo_states(basis, l):
    """Rayleigh-Ritz pseudo-states: energies e_m and coefficient columns C (C^T S C = 1)."""
    S, H = matrices(basis, l)
    L = mp.cholesky(S)
    Li = mp.inverse(L)
    A = Li * H * Li.T
    A = (A + A.T) / 2
    E, Q = mp.eigsy(A)
    return [E[i] for i in range(len(basis))], Li.T * Q


def overlaps(basis, terms):
    """<r^n e^(-z r) | sum c r^j e^(-a r)> with measure r^2 dr."""
    return [mp.fsum(c * I(n + j + 2, z + a) for (c, j, a) in terms) for (n, z) in basis]


def source_norms(terms):
    return mp.fsum(c1 * c2 * I(j1 + j2 + 2, a1 + a2) for (c1, j1, a1) in terms for (c2, j2, a2) in terms)


HALF = mp.mpf(1) / 2
S2 = mp.sqrt(2)

# Hydrogenic orbitals (Z = 1): R_1s = 2 e^-r, R_2s = (1/sqrt2)(1 - r/2) e^(-r/2), R_2p = (1/(2 sqrt6)) r e^(-r/2).
# Sources D_l' = radial parts of grad phi (angular weights absorbed), as lists of (c, j, a) for c r^j e^(-a r):
STATES = {
    "1s": dict(n=1, eps=-HALF, sources={1: [(-2, 0, 1)]}),
    "2s": dict(n=2, eps=-HALF / 4, sources={1: [(-1 / S2, 0, HALF), (1 / (4 * S2), 1, HALF)]}),
    "2p": dict(n=2, eps=-HALF / 4, sources={0: [(3 / (6 * S2), 0, HALF), (-1 / (12 * S2), 1, HALF)],
                                            2: [(-mp.mpf(1) / 12, 1, HALF)]}),
}
# Channel bases: r^n0 e^(-zeta r) with n0 = 0 (s, p) or 1 (d), zeta = 2^(k/sub) for k = kmin*sub..kmax*sub, plus
# extra functions so that every source above (and 1s, 2s in the s channel, 2p in the p channel) is in the span.
N0 = {0: 0, 1: 0, 2: 1}
EXTRA = {0: [(1, HALF)], 1: [(1, HALF)], 2: []}


def channel_basis(l, kmin, kmax, sub):
    b = [(N0[l], mp.mpf(2) ** (mp.mpf(k) / sub)) for k in range(kmin * sub, kmax * sub + 1)]
    return b + EXTRA[l]


def bethe_hydrogen(kmin, kmax, sub):
    """N(nl) = sum_m w_m x_m ln|2 x_m| and the checks sum w = <p^2>, sum w x = 2/n^3 (s) or 0 (p)."""
    ps = {l: pseudo_states(channel_basis(l, kmin, kmax, sub), l) + (channel_basis(l, kmin, kmax, sub),)
          for l in (0, 1, 2)}
    out = {}
    for name, st in STATES.items():
        p2 = D = N = 0
        for lp, terms in st["sources"].items():
            E, C, b = ps[lp]
            ov = overlaps(b, terms)
            for m in range(len(E)):
                w = mp.fsum(C[i, m] * ov[i] for i in range(len(b))) ** 2
                x = E[m] - st["eps"]
                p2 += w
                D += w * x
                if abs(x) > mp.mpf(10) ** -30:  # the degenerate 2s/2p state has w = 0 (velocity form)
                    N += w * x * mp.log(2 * abs(x))
        exact_p2 = mp.fsum(source_norms(t) for t in st["sources"].values())
        out[name] = dict(p2_err=p2 - exact_p2, D=D, lnk0=N / (2 / mp.mpf(st["n"]) ** 3), nbasis=len(ps[1][2]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    print("H2 run 7: nonrelativistic Bethe logarithm from pseudo-states, leading order (exploratory, D-003)")
    print("Basis per channel: r^n e^(-zeta r), zeta = 2^(k/sub), k/sub in [kmin, kmax], plus extras so the sources")
    print("are in the span. Columns: p2err = sum_m w_m - <D|D>; D = sum_m w_m x_m (exact: 2, 1/4, 0); ln k0.")
    # Spacing study at [-5, 16] (sub = 1, 2, 3) and range study (sub = 2, 3 at [-6, 22]).
    plan = [(-5, 16, 1), (-5, 16, 2)] if args.quick else [(-5, 16, 1), (-5, 16, 2), (-5, 16, 3), (-6, 22, 2),
                                                           (-6, 22, 3)]
    results = {}
    for (kmin, kmax, sub) in plan:
        t0 = time.time()
        r = bethe_hydrogen(kmin, kmax, sub)
        results[(kmin, kmax, sub)] = r
        print(f"\nkmin={kmin} kmax={kmax} sub={sub} (p-channel size {r['1s']['nbasis']}; {time.time() - t0:.0f} s)")
        for name, v in r.items():
            print(f"  {name}: p2err {mp.nstr(v['p2_err'], 2):>9}  D {mp.nstr(v['D'], 20):>24}  "
                  f"ln k0 {mp.nstr(v['lnk0'], 12)}")
    if args.quick:
        return
    # Final values: widest range, finest spacing. Uncertainty rule (stated; an estimate): u = |change from sub = 2 to
    # 3 at [-6, 22]| + |change from [-5, 16] to [-6, 22] at sub = 3|. The range, not the spacing, dominates for s
    # states (the high-energy tail x^(-3/2) needs large zeta).
    print("\nFinal values ([-6, 22], sub = 3) with u = |sub 2 -> 3 change| + |range change at sub = 3|:")
    best, unc = {}, {}
    for name in STATES:
        v3 = results[(-6, 22, 3)][name]["lnk0"]
        dsp = v3 - results[(-6, 22, 2)][name]["lnk0"]
        drg = v3 - results[(-5, 16, 3)][name]["lnk0"]
        best[name], unc[name] = v3, abs(dsp) + abs(drg)
        print(f"  {name}: ln k0 = {mp.nstr(v3, 12)}  (spacing change {mp.nstr(dsp, 2)}, range change {mp.nstr(drg, 2)}, "
              f"u = {mp.nstr(unc[name], 2)})")
    # Helium-like leading order (Z-scaled): N = N_1s + N_nl and D0 = 2 + 2/n^3 (S) or 2 (P). For 2^3S there are no
    # cross terms (all overlaps between the s orbitals' gradients and the other orbital vanish). For 2^3P the exchange
    # cross terms remove the Pauli-forbidden 1s1s intermediate state and part of the 2p2p one; their x ln|2x|
    # contributions cancel exactly in N (+/- 3/8 with equal weight), so N = N_1s + N_2p (NOTES section 4g).
    print("\nHelium-like leading order l0 = ln(k0/Z^2) at Z -> infinity, from these hydrogenic values:")
    l0S = (2 * best["1s"] + best["2s"] / 4) / (2 + mp.mpf(1) / 4)
    uS = (2 * unc["1s"] + unc["2s"] / 4) / (2 + mp.mpf(1) / 4)
    l0P = (2 * best["1s"] + best["2p"] / 4) / 2
    uP = (2 * unc["1s"] + unc["2p"] / 4) / 2
    print(f"  2^3S: l0 = (2 ln k0(1s) + ln k0(2s)/4)/(9/4) = {mp.nstr(l0S, 10)} (u = {mp.nstr(uS, 2)});  "
          f"YP10 c_0: {YP10_C0['2^3S']}")
    print(f"  2^3P: l0 = ln k0(1s) + ln k0(2p)/8         = {mp.nstr(l0P, 10)} (u = {mp.nstr(uP, 2)});  "
          f"YP10 c_0: {YP10_C0['2^3P']}")
    print(f"  1s:   ln k0(1s) = {mp.nstr(best['1s'], 10)};  YP10 c_0 (1^1S column): {YP10_C0['1s (1^1S row)']}")
    print("Targets for the next step (first order in 1/Z; 2^3S in bethe_log_1z.py): YP10 c_1 =", YP10_C1)


if __name__ == "__main__":
    main()
