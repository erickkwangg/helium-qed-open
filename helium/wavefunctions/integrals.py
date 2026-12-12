"""Exact Hylleraas-type two-electron integrals (task S7).

The integral is

    I(i, j, k; α, β) = ∫ d³r₁ d³r₂  r₁^i r₂^j r₁₂^k exp(−α r₁ − β r₂)

for integers i, j ≥ −1 and k ≥ −1 and rational α, β > 0. Its value is π² times a
rational number. `hylleraas` returns that rational number exactly, as a
`flint.fmpq`, so I = π² · hylleraas(i, j, k, α, β).

These are all the integrals needed for S states in a Hylleraas basis
r₁^a r₂^b r₁₂^c exp(−α r₁ − β r₂): overlap, nuclear attraction (1/r₁, 1/r₂),
electron repulsion (1/r₁₂) and kinetic energy never need i, j or k below −1.

Method
------
1. Angular average. The integrand depends on the angle between r₁ and r₂ only
   through r₁₂. With x the cosine of that angle and n = k + 2 ≥ 1,

       ½ ∫₋₁¹ (r₁² + r₂² − 2 r₁ r₂ x)^(k/2) dx = [(r₁ + r₂)^n − |r₁ − r₂|^n] / (2 n r₁ r₂).

   This is the monopole (L = 0) term of Sack's expansion of r₁₂^k
   [R. A. Sack, J. Math. Phys. 5, 245 (1964)]; it also follows by direct
   integration. The other angles give 8π², so

       I = (8π² / n) ∫₀^∞ ∫₀^∞ r₁^p r₂^q [(r₁ + r₂)^n − |r₁ − r₂|^n] e^(−α r₁ − β r₂) dr₁ dr₂,

   with p = i + 1 ≥ 0 and q = j + 1 ≥ 0.

2. The (r₁ + r₂)^n part. Expand binomially. Each term factorizes into
   G_α(a) G_β(b), where G_α(a) = ∫₀^∞ r^a e^(−α r) dr = a! / α^(a+1).

3. The |r₁ − r₂|^n part. Split the plane into r₁ > r₂ and r₁ < r₂ and expand
   (r₁ − r₂)^n binomially. Each term is an ordered integral

       W_{α,β}(a, b) = ∫₀^∞ r₂^b e^(−β r₂) ∫_{r₂}^∞ r₁^a e^(−α r₁) dr₁ dr₂.

   Integrating the inner integral by parts gives the exact recurrence

       W(0, b) = b! / (α s^(b+1)),
       W(a, b) = [(a + b)! / s^(a+b+1) + a W(a−1, b)] / α,   with s = α + β,

   so every W is rational when α and β are.

Putting it together, with C(n, m) the binomial coefficients:

    I / π² = (8 / n) Σ_m C(n, m) [ G_α(p+n−m) G_β(q+m)
                                   − (−1)^m ( W_{α,β}(p+n−m, q+m) + W_{β,α}(q+n−m, p+m) ) ].

Tests in tests/test_integrals.py check this against closed forms, numerical
quadrature in mpmath, and symmetry and scaling relations.
"""

from functools import lru_cache
from math import comb, factorial

import flint

__all__ = ["hylleraas", "IntegralTable", "to_fmpq"]


def to_fmpq(value):
    """Convert an int, a Fraction, a 'p/q' string or an fmpq to flint.fmpq."""
    if isinstance(value, flint.fmpq):
        return value
    if isinstance(value, int):
        return flint.fmpq(value)
    if isinstance(value, str):
        num, _, den = value.partition("/")
        return flint.fmpq(int(num), int(den or 1))
    numerator = getattr(value, "numerator", None)
    denominator = getattr(value, "denominator", None)
    if numerator is not None and denominator is not None:
        return flint.fmpq(int(numerator), int(denominator))
    raise TypeError(f"exponents must be exact rationals, not {type(value).__name__}")


class IntegralTable:
    """All integrals I(i, j, k) / π² for one pair of exponents (α, β), computed exactly.

    Precomputes G and W up to the largest index that the requested i, j, k can
    reach, then evaluates each integral as a short sum. Results are cached.
    """

    def __init__(self, alpha, beta, max_index):
        self.alpha = to_fmpq(alpha)
        self.beta = to_fmpq(beta)
        if self.alpha <= 0 or self.beta <= 0:
            raise ValueError("exponents must be positive")
        self.max_index = int(max_index)
        top = self.max_index
        self._g_alpha = self._gamma_table(self.alpha, top)
        self._g_beta = self._gamma_table(self.beta, top)
        self._w_ab = self._ordered_table(self.alpha, self.beta, top)
        self._w_ba = self._ordered_table(self.beta, self.alpha, top)
        self._cache = {}

    @staticmethod
    def _gamma_table(a, top):
        table = []
        power = a  # a^(m+1)
        for m in range(top + 1):
            table.append(flint.fmpq(factorial(m)) / power)
            power *= a
        return table

    @staticmethod
    def _ordered_table(a, b, top):
        s = a + b
        # f[m] = m! / s^(m+1) for m up to 2*top
        f = []
        power = s
        for m in range(2 * top + 1):
            f.append(flint.fmpq(factorial(m)) / power)
            power *= s
        w = [[flint.fmpq(0)] * (top + 1) for _ in range(top + 1)]
        for col in range(top + 1):
            w[0][col] = f[col] / a
            for row in range(1, top + 1):
                w[row][col] = (f[row + col] + row * w[row - 1][col]) / a
        return w

    def value(self, i, j, k):
        """I(i, j, k; α, β) / π², exactly."""
        key = (i, j, k)
        cached = self._cache.get(key)
        if cached is not None:
            return cached
        if i < -1 or j < -1 or k < -1:
            raise ValueError("indices must satisfy i, j, k >= -1")
        p, q, n = i + 1, j + 1, k + 2
        if max(p, q) + n > self.max_index:
            raise ValueError(f"index too large for this table (max_index={self.max_index})")
        ga, gb, wab, wba = self._g_alpha, self._g_beta, self._w_ab, self._w_ba
        total = flint.fmpq(0)
        for m in range(n + 1):
            c = comb(n, m)
            direct = ga[p + n - m] * gb[q + m]
            ordered = wab[p + n - m][q + m] + wba[q + n - m][p + m]
            total += c * (direct - ordered) if m % 2 == 0 else c * (direct + ordered)
        result = 8 * total / n
        self._cache[key] = result
        return result


@lru_cache(maxsize=64)
def _table(alpha, beta, max_index):
    return IntegralTable(alpha, beta, max_index)


def hylleraas(i, j, k, alpha, beta):
    """Return I(i, j, k; α, β) / π² as an exact flint.fmpq.

    i, j, k are integers >= -1; alpha and beta are positive exact rationals
    (int, fractions.Fraction, 'p/q' string or flint.fmpq).
    """
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    need = max(i, j) + 1 + k + 2
    size = 16
    while size < need:
        size *= 2
    return _table(alpha, beta, size).value(i, j, k)
