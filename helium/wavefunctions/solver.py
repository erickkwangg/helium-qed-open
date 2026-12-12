"""Variational solver for S states of helium in a Hylleraas basis (task S8).

Units are atomic units with an infinitely heavy nucleus of charge Z. The basis
functions are symmetrized Hylleraas functions

    Φ = φ(1, 2) ± φ(2, 1),   φ = r₁^a r₂^b r₁₂^c exp(−α r₁ − β r₂),

with + for singlet (spatially symmetric) and − for triplet states. A basis may
combine several exponent pairs (α, β) ("double basis", as in Drake's helium
calculations), which captures both the outer and the short-range parts of the
wave function.

Matrix elements are exact rationals built from the integrals in integrals.py
(the common factor 2π² is dropped from all of them, which leaves the eigenvalues
unchanged). For functions of r₁, r₂ and r₁₂ only, the kinetic energy is

    T = ½ ∫ (∇₁f·∇₁g + ∇₂f·∇₂g),
    ∇₁f·∇₁g = f₁g₁ + f₁₂g₁₂ + (f₁g₁₂ + f₁₂g₁) (r₁² − r₂² + r₁₂²) / (2 r₁ r₁₂),

where f₁ = ∂f/∂r₁ and f₁₂ = ∂f/∂r₁₂ (and the same for electron 2 with r₁ and r₂
swapped). The eigenproblem H x = E S x is solved by inverse iteration in
arbitrary-precision ball arithmetic (python-flint arb), and the energy is the
Rayleigh quotient of the converged vector. The energies are numerical
estimates: their uncertainty comes from basis-size convergence, see
convergence.md.
"""

from dataclasses import dataclass
from fractions import Fraction

import flint

from integrals import IntegralTable, to_fmpq

__all__ = ["Primitive", "hylleraas_set", "build_matrices", "lowest_eigenvalue", "solve"]


@dataclass(frozen=True)
class Primitive:
    """One unsymmetrized function r₁^a r₂^b r₁₂^c exp(−α r₁ − β r₂)."""

    a: int
    b: int
    c: int
    alpha: flint.fmpq
    beta: flint.fmpq

    def swapped(self):
        return Primitive(self.b, self.a, self.c, self.beta, self.alpha)


def hylleraas_set(omega, alpha, beta, triplet):
    """All functions with a + b + c <= omega for one exponent pair.

    When alpha == beta, φ_abc and φ_bac give the same symmetrized function, so only
    a <= b is kept (a < b for triplets, where a == b gives zero).
    """
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    functions = []
    for total in range(omega + 1):
        for c in range(total + 1):
            for a in range(total - c + 1):
                b = total - c - a
                if alpha == beta and (a > b or (triplet and a == b)):
                    continue
                functions.append(Primitive(a, b, c, alpha, beta))
    return functions


class _Elements:
    """Exact matrix elements between primitives; caches one integral table per exponent pair."""

    def __init__(self, max_power):
        self.max_index = 2 * max_power + 6
        self.tables = {}

    def table(self, p, q):
        key = (p, q)
        table = self.tables.get(key)
        if table is None:
            table = self.tables[key] = IntegralTable(p, q, self.max_index)
        return table

    def pair(self, f, g):
        """Return (overlap, kinetic, nuclear, repulsion) for primitives f and g.

        nuclear is <1/r1 + 1/r2>; repulsion is <1/r12>.
        """
        I = self.table(f.alpha + g.alpha, f.beta + g.beta).value
        A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
        a, b, c, al, be = f.a, f.b, f.c, f.alpha, f.beta
        a2, b2, c2, al2, be2 = g.a, g.b, g.c, g.alpha, g.beta

        overlap = I(A, B, C)
        nuclear = I(A - 1, B, C) + I(A, B - 1, C)
        repulsion = I(A, B, C - 1)

        # Electron 1.
        k1 = al * al2 * overlap - (a * al2 + a2 * al) * I(A - 1, B, C)
        if a * a2:
            k1 += a * a2 * I(A - 2, B, C)
        # Electron 2.
        k2 = be * be2 * overlap - (b * be2 + b2 * be) * I(A, B - 1, C)
        if b * b2:
            k2 += b * b2 * I(A, B - 2, C)
        if c or c2:
            if c * c2:
                k1 += 2 * c * c2 * I(A, B, C - 2)  # f12 g12, once for each electron
            m1 = a * c2 + a2 * c
            if m1:
                k1 += flint.fmpq(m1, 2) * (I(A, B, C - 2) - I(A - 2, B + 2, C - 2) + I(A - 2, B, C))
            n1 = al * c2 + al2 * c
            k1 -= n1 / 2 * (I(A + 1, B, C - 2) - I(A - 1, B + 2, C - 2) + I(A - 1, B, C))
            m2 = b * c2 + b2 * c
            if m2:
                k2 += flint.fmpq(m2, 2) * (I(A, B, C - 2) - I(A + 2, B - 2, C - 2) + I(A, B - 2, C))
            n2 = be * c2 + be2 * c
            k2 -= n2 / 2 * (I(A, B + 1, C - 2) - I(A + 2, B - 1, C - 2) + I(A, B - 1, C))
        kinetic = (k1 + k2) / 2
        return overlap, kinetic, nuclear, repulsion


def build_matrices(basis, Z, triplet):
    """Exact Hamiltonian and overlap matrices (flint.fmpq_mat) for a symmetrized basis."""
    Z = to_fmpq(Z)
    sign = -1 if triplet else 1
    max_power = max(f.a + f.b + f.c for f in basis)
    elements = _Elements(max_power)
    n = len(basis)
    H = flint.fmpq_mat(n, n)
    S = flint.fmpq_mat(n, n)
    for i, f in enumerate(basis):
        for j in range(i, n):
            g = basis[j]
            s1, t1, v1, w1 = elements.pair(f, g)
            s2, t2, v2, w2 = elements.pair(f, g.swapped())
            overlap = s1 + sign * s2
            hamiltonian = (t1 + sign * t2) - Z * (v1 + sign * v2) + (w1 + sign * w2)
            S[i, j] = S[j, i] = overlap
            H[i, j] = H[j, i] = hamiltonian
    return H, S


def _rayleigh(H, S, x):
    xt = x.transpose()
    return (xt * H * x)[0, 0] / (xt * S * x)[0, 0]


def lowest_eigenvalue(H, S, shift, prec=512, tol=1e-40, max_iter=60):
    """Eigenvalue of H x = E S x nearest to `shift`, by inverse iteration.

    H and S are exact fmpq matrices. Work is done in `prec`-bit arb arithmetic;
    midpoints are kept after each step, so this is high-precision floating point,
    not a certified enclosure.
    """
    old_prec = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        Ha, Sa = flint.arb_mat(H), flint.arb_mat(S)
        if isinstance(shift, float):
            shift = Fraction(str(shift))
        shifted = flint.arb_mat(H - to_fmpq(shift) * S)
        inverse = shifted.inv().mid()
        n = H.nrows()
        x = flint.arb_mat([[1] for _ in range(n)])
        energy = None
        for _ in range(max_iter):
            y = (inverse * (Sa * x)).mid()
            norm = max(abs(y[k, 0]) for k in range(n))
            x = flint.arb_mat([[y[k, 0] / norm] for k in range(n)]).mid()
            new_energy = _rayleigh(Ha, Sa, x).mid()
            if energy is not None and abs(new_energy - energy) < tol:
                energy = new_energy
                break
            energy = new_energy
        return energy, x
    finally:
        flint.ctx.prec = old_prec


def solve(exponent_sets, omega, Z, triplet, shift, prec=512):
    """Build the basis from [(alpha, beta), ...] with a + b + c <= omega and return (E, N)."""
    basis = []
    for alpha, beta in exponent_sets:
        basis += hylleraas_set(omega, alpha, beta, triplet)
    H, S = build_matrices(basis, Z, triplet)
    energy, _ = lowest_eigenvalue(H, S, shift, prec=prec)
    return energy, len(basis)
