#!/usr/bin/env python3
"""Task W5, run 5: exact matrices for the singlet odd-parity families 1D^o and 1P^o (a tool, for the 2^3P
spin rows of PYP21 Table 3).

    python helium/w5/singlet_odd.py            # lowest 1D^o and 3D^o eigenvalues of two small helium bases

PYP21 Table 3's Q_C rows of 2^3P have 1P^o and 1D^o intermediate states (NOTES 11e item 1, 13f item 2).
Run 4 built 1P^o for pstate.py's kind of function (singlet_p.py). This file does the same for any family
of W3's helium/w3/odd_states.py (3D^o kind 'n1'; 3P^o kinds '1' and 'q1'), with the other exchange sign:

    triplet (odd_states.py):   B = T_X phi - SIGN[X] T_Xbar phi~,   <B_f|O|B_g> ~ K_XY(f, g) - SIGN[Y] K_XYbar(f, g~)
    singlet (here, sigma = +1): B = T_X phi + SIGN[X] T_Xbar phi~,  <B_f|O|B_g> ~ K_XY(f, g) + SIGN[Y] K_XYbar(f, g~)

for an operator O that is symmetric under exchange (odd_states.py's docstring, with the sign kept). The
kernels K, the integrals and the dropped factor 2 pi^2 are odd_states.py's, unchanged; each matrix element is
summed over all Cartesian components, as there.

Checks (tests/test_w5_singlet_odd.py): sigma = -1 gives odd_states.build_components exactly; without the
electron repulsion, symmetrized products of hydrogen-like orbitals are exact eigenfunctions, (T - Z V - E S) c
= 0 in every row (exact rationals; the energies are those of the orbitals, the same as for the triplet); with
the repulsion, the lowest 1D^o eigenvalue of a small helium basis lies where a screened 2p3d picture puts it,
and the singlet's basis functions are spatially symmetric (checked on the kernels' exchange sign). Nothing
here is compared with a published number.
"""

import pathlib
import sys

import flint

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import odd_states as od  # noqa: E402
from integrals import to_fmpq  # noqa: E402


def build_components_sigma(basis, sigma):
    """Exact (S, T, V, W) as fmpq_mat for a list of (kind, primitive) of one odd_states family with exchange
    sign sigma: +1 spin singlet (spatially symmetric), -1 spin triplet (odd_states.build_components). V is
    1/r1 + 1/r2, W is 1/r12; H(Z) = T - Z V + W."""
    if sigma not in (1, -1):
        raise ValueError("sigma must be +1 (singlet) or -1 (triplet)")
    family = od.family_of(basis)
    el = od._Elements(family, max(f.a + f.b + f.c for _, f in basis))
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    for i, (X, f) in enumerate(basis):
        for j in range(i, n):
            Y, g = basis[j]
            d = el.pair(X, f, Y, g)
            e = el.pair(X, f, od.SWAPPED[Y], g.swapped())
            for M, x, y in zip(mats, d, e):
                M[i, j] = M[j, i] = x + sigma * od.SIGN[Y] * y
    return mats


def residual_sigma(basis, coefficients, Z, energy, sigma):
    """(T - Z V - E S) c without the electron repulsion, exactly, for exchange sign sigma."""
    S, T, V, _ = build_components_sigma(basis, sigma)
    Z, energy = to_fmpq(Z), to_fmpq(energy)
    n = len(basis)
    c = [to_fmpq(coefficients.get(i, 0)) for i in range(n)]
    return [sum((T[i, j] - Z * V[i, j] - energy * S[i, j]) * c[j] for j in range(n) if c[j] != 0) for i in range(n)]


def lowest(basis, sigma, charge=2, dps=40):
    """Lowest eigenvalue of H = T - charge V + W (mpmath, dps digits; an estimate)."""
    import mpmath as mp
    S, T, V, W = build_components_sigma(basis, sigma)
    n = len(basis)
    mp.mp.dps = dps
    to = lambda M: mp.matrix([[mp.mpf(int(M[i, j].p)) / int(M[i, j].q) for j in range(n)] for i in range(n)])  # noqa: E731
    H = to(T) - charge * to(V) + to(W)
    Li = mp.inverse(mp.cholesky(to(S)))
    return mp.eigsy(Li * H * Li.T, eigvals_only=True)[0]


def main():
    print("W5 run 5: lowest 1D^o (sigma = +1) and 3D^o (sigma = -1) eigenvalues of small helium bases (exact "
          "matrices, mpmath eigenvalues; estimates)")
    for label, basis in (("2p3d-like, Omega 2", od.odd_set(2, "1/3", "1", "n1") + od.odd_set(2, "1", "1/3", "n1")),
                         ("2p3d-like, Omega 3", od.odd_set(3, "1/3", "1", "n1") + od.odd_set(3, "1", "1/3", "n1"))):
        es = lowest(basis, 1)
        et = lowest(basis, -1)
        print(f"  {label} (N = {len(basis)}): 1D^o {float(es):.10f}, 3D^o {float(et):.10f}")


if __name__ == "__main__":
    main()
