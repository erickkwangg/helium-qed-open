#!/usr/bin/env python3
"""Task W5, run 4: exact matrices for the singlet 1P^o family, for the 2^3P spin rows of Table 3 (a tool).

    python helium/w5/singlet_p.py              # lowest 1P^o and 3P^o eigenvalues at Omega = 4, 6, 8

PYP21 Table 3's Q_C rows of 2^3P (1P^o and 1D^o intermediate states) need singlet odd-parity
families (NOTES 11e item 1, 13f item 2). For L = 1 this is the basis of helium/wavefunctions/
pstate.py with the other exchange sign:

    Phi_m = r1_m phi(r1, r2, r12) + sigma' r2_m phi(r2, r1, r12),

symmetric in space (spin singlet) for sigma' = +1 and pstate's antisymmetric triplet for sigma' = -1.
For an exchange-symmetric operator O, <Phi_f|O|Phi_g> = 2[<z1 phi_f|O|z1 phi_g> + sigma'
<z1 phi_f|O|z2 phi_g'>] (pstate.py's docstring with the sign kept), so the matrices are pstate's
direct pair plus sigma' times its exchange pair. Everything else (the integrals, the kinetic kernel
derived in SymPy, the normalization 2 pi^2 x^T S x of one component) is pstate's, unchanged.

Checks (tests/test_w5_singlet_p.py): sigma' = -1 gives pstate.build_components_p exactly; for
sigma' = +1 the lowest eigenvalue is a variational upper bound for the lowest 1P^o state, so it must
fall with Omega, and it must lie above the lowest 3P^o eigenvalue of the same basis (2^3P lies below
2^1P) and below the He+ threshold -2. Nothing here is compared with a published number. Exact
matrices; the eigenvalues are arb balls.
"""

import pathlib
import sys

import flint

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
import pstate  # noqa: E402
from solver import lowest_eigenvalue  # noqa: E402
from states import STATE_SETUPS, build_basis  # noqa: E402


def build_components_p_sigma(basis, sigma):
    """Exact (S, T, V, W) as fmpq_mat for Phi_m = r1_m phi + sigma r2_m phi~ (sigma = +1 singlet,
    -1 triplet, which is pstate.build_components_p). V is 1/r1 + 1/r2, W is 1/r12."""
    if sigma not in (1, -1):
        raise ValueError("sigma must be +1 (singlet) or -1 (triplet)")
    elements = pstate._PElements(max(f.a + f.b + f.c for f in basis))
    n = len(basis)
    S, T, V, W = (flint.fmpq_mat(n, n) for _ in range(4))
    for i, f in enumerate(basis):
        for j in range(i, n):
            g = basis[j]
            d = elements.pair(f, g, "direct")
            e = elements.pair(f, g.swapped(), "exchange")
            for M, x, y in zip((S, T, V, W), d, e):
                M[i, j] = M[j, i] = x + sigma * y
    return S, T, V, W


def lowest(omega, sigma, shift, prec=256):
    """Lowest eigenvalue near `shift` of H = T - 2V + W in the 2^3P basis (exponent sets of
    states.STATE_SETUPS['2^3P']) with exchange sign sigma; returns (energy, N)."""
    basis = build_basis("P", STATE_SETUPS["2^3P"]["sets"], omega)
    S, T, V, W = build_components_p_sigma(basis, sigma)
    energy, _ = lowest_eigenvalue(T - 2 * V + W, S, shift, prec=prec)
    return energy, len(basis)


def main():
    print("W5 run 4: lowest 1P^o (sigma = +1) and 3P^o (sigma = -1) eigenvalues in the 2^3P basis (exact matrices)")
    for omega in (4, 6, 8):
        es, n = lowest(omega, 1, -2.1238)
        et, _ = lowest(omega, -1, -2.1331)
        print(f"  Omega {omega} (N = {n}): 1P^o {es.str(16, radius=False)}, 3P^o {et.str(16, radius=False)}")


if __name__ == "__main__":
    main()
