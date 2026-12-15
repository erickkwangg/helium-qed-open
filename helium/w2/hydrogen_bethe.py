#!/usr/bin/env python3
"""Task R3 (W2): the Bethe logarithm of hydrogen-like 1s and 2s states from a pseudostate sum.

Purpose: (1) test the pseudostate method of bethe_log.py where the answer is known,
(2) choose the exponent ladder for helium, (3) give this project's own value of ln k0(1s), which
the He+ subtraction of the helium m alpha^5 ionization energy needs.

One electron, charge Z, p-wave radial basis R_i(r) = r^(1+a_i) exp(-alpha_i r) (times Y_1m), with
alpha_i on a geometric ladder. With G(n, lam) = n!/lam^(n+1) and N = n_i + n_j (n = 1 + a):
  S_ij = G(N+2),  T_ij = 1/2 [n_i n_j G(N) - (n_i al_j + n_j al_i) G(N+1) + al_i al_j G(N+2)] + G(N),
  V_ij = -Z G(N+1),   b_i = int R_i psi'(r) r^2 dr   (psi the normalized radial s function;
  d_z [psi Y_00] = psi' Y_10 / sqrt(3), and the three m give (int R_n psi' r^2 dr)^2 in total).
Sum rule: D = sum w omega = Z psi(0)^2 / 2 (2 Z^4 for 1s, Z^4/4 for 2s).
All numbers are **estimates**; reference values: Drake and Swainson, Phys. Rev. A 41, 1243 (1990),
ln k0(1s) = 2.984 128 555 765 498, ln k0(2s) = 2.811 769 893 120 563 (in units of Z^2 Ry).
"""

import argparse
import math
import pathlib
import sys

import flint

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from bethe_log import bethe_sums, spectral_weights  # noqa: E402
from lanczos import bethe_sums_tridiagonal, lanczos_tridiagonal  # noqa: E402

REFERENCE = {"1s": "2.984128555765498", "2s": "2.811769893120563"}


def _G(n, lam):
    return flint.fmpq(math.factorial(n)) / lam ** (n + 1)


def hydrogen_bethe(state, Z, alpha0, ratio, steps, powers, prec=512, solver="qr"):
    """ln k0 (in units of Z^2 Ry) of the 1s or 2s state from the ladder alpha0 * ratio^j, j < steps.

    solver "qr": eigen-decomposition (bethe_log.py). solver "lanczos": tridiagonal reduction and the
    integral over k (lanczos.py); 1s only, because it needs every excitation energy positive."""
    if solver == "lanczos" and state != "1s":
        raise ValueError("the lanczos solver needs every omega_n > 0; 2s is degenerate with 2p")
    Z = flint.fmpq(Z)
    ratio = flint.fmpq(*ratio) if isinstance(ratio, tuple) else flint.fmpq(ratio)
    alpha0 = flint.fmpq(*alpha0) if isinstance(alpha0, tuple) else flint.fmpq(alpha0)
    basis = [(1 + a, alpha0 * ratio**j) for j in range(steps) for a in range(powers)]
    n = len(basis)
    S, H = flint.fmpq_mat(n, n), flint.fmpq_mat(n, n)
    for i, (ni, ai) in enumerate(basis):
        for j, (nj, aj) in enumerate(basis):
            lam, N = ai + aj, ni + nj
            S[i, j] = _G(N + 2, lam)
            kin = (ni * nj * _G(N, lam) - (ni * aj + nj * ai) * _G(N + 1, lam) + ai * aj * _G(N + 2, lam)) / 2
            H[i, j] = kin + _G(N, lam) - Z * _G(N + 1, lam)
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        # b_i = int R_i psi' r^2 dr, psi' as a list of (coefficient, power, exponent)
        if state == "1s":
            E0 = -Z * Z / 2
            norm2 = 4 * Z**3                                   # psi = sqrt(norm2) exp(-Z r)
            dpsi = [(-Z, 0, Z)]
            D_exact = 2 * Z**4
        else:
            E0 = -Z * Z / 8
            norm2 = Z**3 / 8                                   # psi = sqrt(norm2) (2 - Z r) exp(-Z r/2)
            dpsi = [(-2 * Z, 0, Z / 2), (Z * Z / 2, 1, Z / 2)]
            D_exact = Z**4 / 4
        b = flint.arb_mat([[sum((c * _G(ni + 2 + p, ai + lam) for c, p, lam in dpsi), flint.fmpq(0))]
                           for ni, ai in basis]) * flint.arb(norm2).sqrt()
        K = H - E0 * S
        tridiagonal = None
        if solver == "lanczos":
            alphas, betas, norm2, checks = lanczos_tridiagonal(K, S, b, prec=prec)
            Nsum, D, P2, more = bethe_sums_tridiagonal(alphas, betas, norm2, prec=prec)
            checks.update(more)
            omega_max = None
            tridiagonal = (alphas, betas, norm2)          # for response.py (run 3): J(k) of this ladder
        else:
            omegas, weights, checks = spectral_weights(K, S, b, prec=prec)
            Nsum, D, P2 = bethe_sums(omegas, weights, prec=prec)
            omega_max = max(float(o) for o in omegas)
        lnk0 = Nsum / D - flint.arb(Z * Z).log()
        return {"lnk0": lnk0, "D": D, "D_exact": flint.arb(D_exact), "P2": P2, "n": n,
                "omega_max": omega_max, "checks": checks, "tridiagonal": tridiagonal}
    finally:
        flint.ctx.prec = old


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prec", type=int, default=512)
    args = ap.parse_args()
    print("Hydrogen-like Bethe logarithm from the pseudostate sum (estimates), Z = 1")
    print("state ratio steps powers  n  omega_max      ln k0                 minus reference   1 - D/D_exact")
    for state, alpha0 in (("1s", (1, 2)), ("2s", (1, 4))):
        ref = float(REFERENCE[state])
        for ratio, steps, powers in (((4, 1), 8, 3), ((3, 1), 12, 3), ((3, 1), 12, 5), ((2, 1), 18, 4),
                                     ((2, 1), 24, 4), ((2, 1), 30, 4), ((3, 2), 40, 3)):
            r = hydrogen_bethe(state, 1, alpha0, ratio, steps, powers, prec=args.prec)
            print(f"{state}   {ratio[0]}/{ratio[1]}   {steps:3d}   {powers}   {r['n']:3d}  {r['omega_max']:.3e}  "
                  f"{float(r['lnk0']):.15f}  {float(r['lnk0']) - ref:+.3e}   {1 - float(r['D'] / r['D_exact']):.3e}"
                  f"   checks {r['checks']['closure_rel']:.1e} {r['checks']['first_moment_rel']:.1e}")


if __name__ == "__main__":
    main()
