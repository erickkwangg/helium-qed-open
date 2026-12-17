"""R3c (blind checker), run 2: exact overlap and Hamiltonian matrices for even-parity P states of helium.

Basis (my construction for E_B and E_C of P06; see derive_pe.py):

    F_k = (r1 x r2) [phi_k(1, 2) + s phi_k(2, 1)],   phi = r1^a r2^b r^c exp(-alpha r1 - beta r2),

with s = +1 for spatially antisymmetric states (3P-even: (r1 x r2) is odd under exchange) and s = -1
for spatially symmetric ones (1P-even). Matrix elements are summed over the three Cartesian
components of F (the second-order sums of E_B, E_C need exactly that sum).

By derive_pe.py, identity (1): H [(r1 x r2) f] = (r1 x r2) K f, with
K f = -(1/2)(lap1 f + lap2 f) + V f - f_1/r1 - f_2/r2 - 2 f_r/r (lap_a in the S form of ops.py), so

    <(r1 x r2) phi | H | (r1 x r2) phi'> = Int w phi K phi',   <..|..> = Int w phi phi',
    w = |r1 x r2|^2 = r1^2 r2^2 - (r1^2 + r2^2 - r^2)^2 / 4,

and every term is a Hylleraas integral of task S7 (helium/wavefunctions/integrals.py). The matrices
are exact rationals: the true integrals are pi^2 times them (the S7 convention). The Hamiltonian
comes out of a non-symmetric formula, so its exact symmetry is a test of the implementation.
"""
import os
import sys

import flint

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

from integrals import IntegralTable, to_fmpq  # noqa: E402
from solver import Primitive, hylleraas_set  # noqa: E402

Q = flint.fmpq
HALF = Q(1, 2)
W = {(2, 2, 0): HALF, (4, 0, 0): Q(-1, 4), (0, 4, 0): Q(-1, 4), (0, 0, 4): Q(-1, 4),
     (2, 0, 2): HALF, (0, 2, 2): HALF}                       # |r1 x r2|^2
C1 = {(1, 0, -1): HALF, (-1, 2, -1): -HALF, (-1, 0, 1): HALF}   # (r1^2 - r2^2 + r^2)/(2 r1 r)
C2 = {(2, -1, -1): HALF, (0, 1, -1): -HALF, (0, -1, 1): -HALF}  # (r1^2 - r2^2 - r^2)/(2 r2 r)


def _add(acc, key, val):
    if val != 0:
        acc[key] = acc.get(key, Q(0)) + val


def mono(p, q, s):
    return {(p, q, s): Q(1)}


def d1(f, al):
    out = {}
    for (p, q, s), v in f.items():
        _add(out, (p - 1, q, s), v * p)
        _add(out, (p, q, s), -v * al)
    return out


def d2(f, be):
    out = {}
    for (p, q, s), v in f.items():
        _add(out, (p, q - 1, s), v * q)
        _add(out, (p, q, s), -v * be)
    return out


def dr(f):
    out = {}
    for (p, q, s), v in f.items():
        _add(out, (p, q, s - 1), v * s)
    return out


def mul(f, g):
    out = {}
    for (p, q, s), v in f.items():
        for (p2, q2, s2), v2 in g.items():
            _add(out, (p + p2, q + q2, s + s2), v * v2)
    return out


def lin(*terms):
    out = {}
    for c, f in terms:
        for k, v in f.items():
            _add(out, k, v * c)
    return out


def K_action(prim, Z):
    """K phi as monomials r1^p r2^q r^s (times phi's exponential)."""
    al, be = prim.alpha, prim.beta
    f = mono(prim.a, prim.b, prim.c)
    f1, f2, fr = d1(f, al), d2(f, be), dr(f)
    lap1 = lin((1, d1(f1, al)), (2, mul(f1, mono(-1, 0, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (2, mul(C1, dr(f1))))
    lap2 = lin((1, d2(f2, be)), (2, mul(f2, mono(0, -1, 0))), (1, dr(fr)), (2, mul(fr, mono(0, 0, -1))),
               (-2, mul(C2, dr(f2))))
    V = lin((-Z, mono(-1, 0, 0)), (-Z, mono(0, -1, 0)), (1, mono(0, 0, -1)))
    return lin((-HALF, lap1), (-HALF, lap2), (1, mul(V, f)), (-1, mul(f1, mono(-1, 0, 0))),
               (-1, mul(f2, mono(0, -1, 0))), (-2, mul(fr, mono(0, 0, -1))))


C12 = {(1, -1, 0): HALF, (-1, 1, 0): HALF, (-1, -1, 2): -HALF}  # (r1^2 + r2^2 - r^2)/(2 r1 r2)


def MP_action(prim):
    """Run 24: p1.p2 phi as monomials (times phi's exponential), on the P-even space. By derive_eii.py (6) and (6s),
    p1.p2 [(r1 x r2) f] = -grad1.grad2 [(r1 x r2) f] = (r1 x r2) [-grad1.grad2 f + 2 f_r/r], with
    grad1.grad2 f = C12 f_12 - f_rr - 2 f_r/r - C1 f_1r + C2 f_2r; so the bracket is
    -C12 f_12 + f_rr + 4 f_r/r + C1 f_1r - C2 f_2r."""
    al, be = prim.alpha, prim.beta
    f = mono(prim.a, prim.b, prim.c)
    f1, f2, fr = d1(f, al), d2(f, be), dr(f)
    return lin((-1, mul(C12, d2(f1, be))), (1, dr(fr)), (4, mul(fr, mono(0, 0, -1))), (1, mul(C1, dr(f1))),
               (-1, mul(C2, dr(f2))))


class Elements:
    def __init__(self, max_power):
        self.max_index = 2 * max_power + 14
        self.tables = {}

    def table(self, al, be):
        key = (al, be)
        if key not in self.tables:
            self.tables[key] = IntegralTable(al, be, self.max_index)
        return self.tables[key]

    def integral(self, bra, ket_monos, ket):
        """Int w * bra * (monomials times ket's exponential), / pi^2."""
        I = self.table(bra.alpha + ket.alpha, bra.beta + ket.beta).value
        tot = Q(0)
        for (p, q, s), v in mul(W, ket_monos).items():
            tot += v * I(bra.a + p, bra.b + q, bra.c + s)
        return tot

    def pair(self, f, g, Z):
        return (self.integral(f, mono(g.a, g.b, g.c), g), self.integral(f, K_action(g, Z), g))


def build_matrices(basis, Z, sign):
    """Exact S and H (flint.fmpq_mat, divided by pi^2) for F_k = (r1 x r2)[phi_k +/- swapped]."""
    Z = to_fmpq(Z)
    el = Elements(max(f.a + f.b + f.c for f in basis))
    n = len(basis)
    S = flint.fmpq_mat(n, n)
    H = flint.fmpq_mat(n, n)
    Hupper = {}
    for i, f in enumerate(basis):
        for j, g in enumerate(basis):
            s1, h1 = el.pair(f, g, Z)
            s2, h2 = el.pair(f, g.swapped(), Z)
            S[i, j] = 2 * (s1 + sign * s2)
            H[i, j] = 2 * (h1 + sign * h2)
    return H, S


def build_mp(basis, sign):
    """Run 24: the exact matrix of p1.p2 (flint.fmpq_mat, divided by pi^2) on F_k = (r1 x r2)[phi_k +/- swapped], summed
    over the three components as S and H are. From a non-symmetric formula, so its exact symmetry tests it."""
    el = Elements(max(f.a + f.b + f.c for f in basis))
    n = len(basis)
    M = flint.fmpq_mat(n, n)
    for i, f in enumerate(basis):
        for j, g in enumerate(basis):
            m1 = el.integral(f, MP_action(g), g)
            m2 = el.integral(f, MP_action(g.swapped()), g.swapped())
            M[i, j] = 2 * (m1 + sign * m2)
    return M


def pe_set(omega, alpha, beta, spatial_sign):
    """Primitives for F = (r1 x r2)[phi + s phi_swapped]: s = +1 needs phi(1,2) + phi(2,1) (the
    symmetric combination), which hylleraas_set gives with triplet=False; s = -1 the antisymmetric."""
    return hylleraas_set(omega, alpha, beta, triplet=(spatial_sign < 0))
