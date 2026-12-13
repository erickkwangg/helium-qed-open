"""Variational solver for ³P (natural parity, L = 1) states of helium in a Hylleraas basis (task H3).

Units are atomic units with an infinitely heavy nucleus of charge Z. The basis functions are

    Φ_m = r1_m φ(r1, r2, r12) − r2_m φ(r2, r1, r12),   φ = r1^a r2^b r12^c exp(−α r1 − β r2),

where m = x, y, z is a Cartesian component. The three components span the L = 1, odd-parity
multiplet, and the minus sign makes the spatial function antisymmetric under exchange (spin
triplet). Every ³P° state can be written as r1 f + r2 g with scalar f, g; antisymmetry forces
g(r1, r2, r12) = −f(r2, r1, r12), which is the form above. The solver works with m = z.

Matrix elements
---------------
For an exchange-symmetric operator O, ⟨Φ_f|O|Φ_g⟩ = 2[⟨z1 φ_f|O|z1 φ_g⟩ − ⟨z1 φ_f|O|z2 φ_g'⟩],
where g' is g with (a, α) and (b, β) swapped. Every integrand is (a polynomial of degree two in the
Cartesian components z1, z2) times a function of r1, r2, r12 only. By rotational invariance,

    ∫ z1² F = ⅓ ∫ r1² F,   ∫ z2² F = ⅓ ∫ r2² F,   ∫ z1 z2 F = ⅙ ∫ (r1² + r2² − r12²) F,

which reduces everything to the S-state integrals of integrals.py. The kinetic-energy kernel,
½ Σ_i ∇_i(z1 φ_f)·∇_i(z_k φ_g), is derived by `_kinetic_terms` in SymPy: gradients are written in
the basis of vectors {r⃗1, r⃗2, ẑ} and dotted with their Gram matrix. Nothing in it is typed by hand.
As in solver.py, the common factor 2π² is dropped from all matrix elements, so the physical norm
of Ψ = Σ x_f Φ_f (any one component m) is 2π² xᵀSx.
"""

from functools import lru_cache

import flint
import sympy as sp

from integrals import IntegralTable, to_fmpq
from solver import Primitive, lowest_eigenvalue

__all__ = ["pstate_set", "build_matrices_p", "solve_p", "kinetic_terms"]


# ---------------------------------------------------------------------------------------------
# Symbolic derivation of the kernels

_r1, _r2, _r12, _z1, _z2 = sp.symbols("r1 r2 r12 z1 z2", positive=True)
_SYM = sp.symbols("a b c al be ap bp cp alp bep")


def _dot(u, v):
    """Dot product of vectors given as dicts over the basis {'R1', 'R2', 'Z'} (r⃗1, r⃗2, ẑ)."""
    gram = {
        ("R1", "R1"): _r1**2,
        ("R2", "R2"): _r2**2,
        ("R1", "R2"): (_r1**2 + _r2**2 - _r12**2) / 2,
        ("Z", "R1"): _z1,
        ("Z", "R2"): _z2,
        ("Z", "Z"): sp.Integer(1),
    }
    total = sp.Integer(0)
    for ku, cu in u.items():
        for kv, cv in v.items():
            g = gram.get((ku, kv), gram.get((kv, ku)))
            total += cu * cv * g
    return total


def _add(*vectors):
    out = {}
    for vec in vectors:
        for k, c in vec.items():
            out[k] = out.get(k, 0) + c
    return out


def _scale(s, vec):
    return {k: s * c for k, c in vec.items()}


def _gradients(prefactor, a, b, c, al, be):
    """(∇1, ∇2) of prefactor·φ, divided by φ, with φ = r1^a r2^b r12^c e^(−al r1 − be r2).

    prefactor is 'z1' or 'z2'. ∇1 r1 = r⃗1/r1, ∇1 r12 = (r⃗1 − r⃗2)/r12, ∇2 r2 = r⃗2/r2,
    ∇2 r12 = −(r⃗1 − r⃗2)/r12, ∇1 z1 = ẑ, ∇2 z2 = ẑ.
    """
    d1 = a / _r1 - al  # (∂φ/∂r1)/φ
    d2 = b / _r2 - be
    d12 = c / _r12
    rel = {"R1": sp.Integer(1), "R2": sp.Integer(-1)}  # r⃗1 − r⃗2
    grad1_phi = _add(_scale(d1 / _r1, {"R1": 1}), _scale(d12 / _r12, rel))
    grad2_phi = _add(_scale(d2 / _r2, {"R2": 1}), _scale(-d12 / _r12, rel))
    z = _z1 if prefactor == "z1" else _z2
    g1 = _scale(z, grad1_phi)
    g2 = _scale(z, grad2_phi)
    if prefactor == "z1":
        g1 = _add(g1, {"Z": 1})
    else:
        g2 = _add(g2, {"Z": 1})
    return g1, g2


def _angular_average(expr):
    """Replace z1², z1 z2, z2² by their rotational averages; z-free terms are unchanged."""
    poly = sp.Poly(sp.expand(expr), _z1, _z2)
    avg = {
        (2, 0): _r1**2 / 3,
        (0, 2): _r2**2 / 3,
        (1, 1): (_r1**2 + _r2**2 - _r12**2) / 6,
        (0, 0): sp.Integer(1),
    }
    total = sp.Integer(0)
    for monom, coeff in poly.terms():
        if monom not in avg:
            raise ValueError(f"unexpected angular structure z1^{monom[0]} z2^{monom[1]}")
        total += coeff * avg[monom]
    return sp.expand(total)


def _monomial_terms(expr):
    """Split a Laurent polynomial in r1, r2, r12 into [(coefficient, p, q, s)]."""
    expr = sp.expand(expr)
    out = {}
    for term in sp.Add.make_args(expr):
        powers = term.as_powers_dict()
        p, q, s = (int(powers.get(v, 0)) for v in (_r1, _r2, _r12))
        coeff = sp.simplify(term / (_r1**p * _r2**q * _r12**s))
        if coeff.has(_r1, _r2, _r12, _z1, _z2):
            raise ValueError(f"could not separate {term}")
        out[(p, q, s)] = out.get((p, q, s), 0) + coeff
    return [(sp.expand(c), p, q, s) for (p, q, s), c in out.items() if sp.expand(c) != 0]


@lru_cache(maxsize=None)
def kinetic_terms(kind):
    """Kinetic kernel ½ Σ_i ∇_i(z1 φ_f)·∇_i(z_k φ_g) / (φ_f φ_g), rotationally averaged.

    kind = 'direct' (z_k = z1) or 'exchange' (z_k = z2). Returns a tuple of
    (coefficient, p, q, s): the kernel is Σ coefficient · r1^p r2^q r12^s, with coefficients
    polynomials in the symbols a, b, c, al, be (for f) and ap, bp, cp, alp, bep (for g).
    """
    a, b, c, al, be, ap, bp, cp, alp, bep = _SYM
    f1, f2 = _gradients("z1", a, b, c, al, be)
    g1, g2 = _gradients("z1" if kind == "direct" else "z2", ap, bp, cp, alp, bep)
    integrand = (_dot(f1, g1) + _dot(f2, g2)) / 2
    return tuple(_monomial_terms(_angular_average(integrand)))


@lru_cache(maxsize=None)
def angular_factor_terms(kind):
    """Rotational average of z1·z_k as [(coefficient, p, q, s)] (overlap-type kernel)."""
    expr = _z1 * (_z1 if kind == "direct" else _z2)
    return tuple(_monomial_terms(_angular_average(expr)))


@lru_cache(maxsize=None)
def _compiled(kind):
    """Exact evaluators (fmpq arithmetic) for the coefficients of kinetic_terms(kind)."""
    return [(_exactify(coeff), p, q, s) for coeff, p, q, s in kinetic_terms(kind)]


def _exactify(coeff):
    """Return a callable evaluating the polynomial coeff exactly (fmpq arithmetic)."""
    poly = sp.Poly(coeff, *_SYM)
    terms = [(tuple(m), flint.fmpq(int(sp.fraction(cf)[0]), int(sp.fraction(cf)[1]))) for m, cf in poly.terms()]

    def evaluate(values):
        total = flint.fmpq(0)
        for powers, cf in terms:
            t = cf
            for v, e in zip(values, powers):
                if e:
                    t = t * v**e
                    if t == 0:
                        break
            total += t
        return total

    return evaluate


# ---------------------------------------------------------------------------------------------
# Basis and matrices


def pstate_set(omega, alpha, beta):
    """All functions with a + b + c <= omega for one exponent pair.

    For P states φ_abc and φ_bac with α = β are independent (the factor r1_m breaks the
    symmetry), so nothing is removed.
    """
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    functions = []
    for total in range(omega + 1):
        for c in range(total + 1):
            for a in range(total - c + 1):
                functions.append(Primitive(a, total - c - a, c, alpha, beta))
    return functions


class _PElements:
    def __init__(self, max_power):
        self.max_index = 2 * max_power + 10
        self.tables = {}
        self.kin = {kind: _compiled(kind) for kind in ("direct", "exchange")}
        self.ang = {kind: [(flint.fmpq(int(sp.fraction(c)[0]), int(sp.fraction(c)[1])), p, q, s)
                           for c, p, q, s in angular_factor_terms(kind)] for kind in ("direct", "exchange")}

    def table(self, p, q):
        key = (p, q)
        t = self.tables.get(key)
        if t is None:
            t = self.tables[key] = IntegralTable(p, q, self.max_index)
        return t

    def pair(self, f, g, kind):
        """(overlap, kinetic, nuclear, repulsion) for ⟨z1 φ_f| ... |z_k φ_g⟩ / π² (k = 1 or 2)."""
        I = self.table(f.alpha + g.alpha, f.beta + g.beta).value
        A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
        overlap = nuclear = repulsion = flint.fmpq(0)
        for coeff, p, q, s in self.ang[kind]:
            overlap += coeff * I(A + p, B + q, C + s)
            nuclear += coeff * (I(A + p - 1, B + q, C + s) + I(A + p, B + q - 1, C + s))
            repulsion += coeff * I(A + p, B + q, C + s - 1)
        values = (f.a, f.b, f.c, f.alpha, f.beta, g.a, g.b, g.c, g.alpha, g.beta)
        kinetic = flint.fmpq(0)
        for evaluate, p, q, s in self.kin[kind]:
            coeff = evaluate(values)
            if coeff != 0:
                kinetic += coeff * I(A + p, B + q, C + s)
        return overlap, kinetic, nuclear, repulsion


def build_components_p(basis):
    """Exact matrices (S, T, V, W) as fmpq_mat for the antisymmetrized ³P basis.

    V is the matrix of 1/r1 + 1/r2 and W of 1/r12; H(Z) = T − Z V + W.
    """
    elements = _PElements(max(f.a + f.b + f.c for f in basis))
    n = len(basis)
    S, T, V, W = (flint.fmpq_mat(n, n) for _ in range(4))
    for i, f in enumerate(basis):
        for j in range(i, n):
            g = basis[j]
            d = elements.pair(f, g, "direct")
            e = elements.pair(f, g.swapped(), "exchange")
            for M, x, y in zip((S, T, V, W), d, e):
                M[i, j] = M[j, i] = x - y
    return S, T, V, W


def build_matrices_p(basis, Z):
    S, T, V, W = build_components_p(basis)
    return T - to_fmpq(Z) * V + W, S


def solve_p(exponent_sets, omega, Z, shift, prec=512):
    """Lowest ³P eigenvalue near `shift` for the basis [(alpha, beta), ...], a + b + c <= omega."""
    basis = []
    for alpha, beta in exponent_sets:
        basis += pstate_set(omega, alpha, beta)
    H, S = build_matrices_p(basis, Z)
    energy, _ = lowest_eigenvalue(H, S, shift, prec=prec)
    return energy, len(basis)
