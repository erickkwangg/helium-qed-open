"""Exact Rayleigh quotient with the nuclear charge as a parameter (task S9).

For a symmetrized Hylleraas basis and a rational coefficient vector x, the
Rayleigh quotient of H(Z) = T − Z V + W (kinetic energy, nuclear attraction
1/r₁ + 1/r₂, electron repulsion 1/r₁₂) is

    R(Z) = (t − Z v + w) / s,   t = xᵀTx, v = xᵀVx, w = xᵀWx, s = xᵀSx,

and every one of t, v, w, s is an exact rational. By the variational principle,
R(Z) is a rigorous upper bound on the lowest energy of that symmetry for every
Z, with no rounding anywhere. This is the tool task R1 needs; this module does
not compute the critical-charge bound itself.
"""

from fractions import Fraction

import flint

from integrals import to_fmpq
from solver import _Elements

__all__ = ["Components", "build_components", "RayleighQuotient", "rayleigh_quotient"]


class Components:
    """Exact matrices T, V, W and S (flint.fmpq_mat) for one symmetrized basis."""

    def __init__(self, T, V, W, S):
        self.T, self.V, self.W, self.S = T, V, W, S

    def hamiltonian(self, Z):
        return self.T - to_fmpq(Z) * self.V + self.W


def build_components(basis, triplet):
    sign = -1 if triplet else 1
    elements = _Elements(max(f.a + f.b + f.c for f in basis))
    n = len(basis)
    T, V, W, S = (flint.fmpq_mat(n, n) for _ in range(4))
    for i, f in enumerate(basis):
        for j in range(i, n):
            g = basis[j]
            s1, t1, v1, w1 = elements.pair(f, g)
            s2, t2, v2, w2 = elements.pair(f, g.swapped())
            for M, direct, exchange in ((S, s1, s2), (T, t1, t2), (V, v1, v2), (W, w1, w2)):
                M[i, j] = M[j, i] = direct + sign * exchange
    return Components(T, V, W, S)


class RayleighQuotient:
    """R(Z) = (t − Z v + w) / s with exact rational t, v, w, s."""

    def __init__(self, t, v, w, s):
        if s <= 0:
            raise ValueError("the trial function has zero norm")
        self.t, self.v, self.w, self.s = t, v, w, s

    def at(self, Z):
        return (self.t - to_fmpq(Z) * self.v + self.w) / self.s


def _as_column(x):
    entries = []
    for value in x:
        if isinstance(value, float):
            value = Fraction(value)  # exact binary value of the float
        entries.append([to_fmpq(value)])
    return flint.fmpq_mat(entries)


def rayleigh_quotient(components, x):
    """Exact RayleighQuotient for the coefficient vector x (exact rationals or floats)."""
    col = _as_column(x)
    if col.nrows() != components.S.nrows():
        raise ValueError("vector length does not match the basis")
    row = col.transpose()

    def form(M):
        return (row * M * col)[0, 0]

    return RayleighQuotient(form(components.T), form(components.V), form(components.W), form(components.S))
