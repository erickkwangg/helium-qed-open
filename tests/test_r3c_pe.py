"""R3c (blind checker): tests of the exact P-even matrices (helium/checks/r3c/pe.py).

(1) H comes from a non-symmetric formula (derive_pe.py, identity (1)); exact symmetry for both
    exchange signs and two exponent pairs tests the monomial bookkeeping as a whole.
(2) Single elements of S and of the K form of H against my own quadrature (ops.rule), with the
    derivatives of the primitive written out directly, not through pe.py's monomials.
"""
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import ops  # noqa: E402
import pe  # noqa: E402
from solver import Primitive  # noqa: E402
from integrals import to_fmpq  # noqa: E402


def two_pair_basis(sign):
    return pe.pe_set(2, "5/2", "4/5", sign) + pe.pe_set(2, "1", "1", sign)


def test_hamiltonian_exactly_symmetric():
    for sign in (+1, -1):
        basis = two_pair_basis(sign)
        H, S = pe.build_matrices(basis, 2, sign)
        n = len(basis)
        for i in range(n):
            for j in range(i):
                assert H[i, j] == H[j, i]
                assert S[i, j] == S[j, i]


def _values(p, r1, r2, r, Z=2.0):
    """phi and K phi at points, written out directly (no monomials)."""
    a, b, c = p.a, p.b, p.c
    al, be = float(p.alpha.p) / float(p.alpha.q), float(p.beta.p) / float(p.beta.q)
    g = r1 ** a * r2 ** b * r ** c * np.exp(-al * r1 - be * r2)
    L1, L2, Lr = a / r1 - al, b / r2 - be, c / r
    g1, g2, gr = L1 * g, L2 * g, Lr * g
    g11 = (L1 * L1 - a / r1 ** 2) * g
    g22 = (L2 * L2 - b / r2 ** 2) * g
    grr = (Lr * Lr - c / r ** 2) * g
    g1r, g2r = L1 * Lr * g, L2 * Lr * g
    c1 = (r1 ** 2 - r2 ** 2 + r ** 2) / (2 * r1 * r)
    c2 = (r1 ** 2 - r2 ** 2 - r ** 2) / (2 * r2 * r)
    lap1 = g11 + 2 * g1 / r1 + grr + 2 * gr / r + 2 * c1 * g1r
    lap2 = g22 + 2 * g2 / r2 + grr + 2 * gr / r - 2 * c2 * g2r
    V = -Z / r1 - Z / r2 + 1 / r
    K = -0.5 * (lap1 + lap2) + V * g - g1 / r1 - g2 / r2 - 2 * gr / r
    return g, K


def test_elements_against_quadrature():
    f = Primitive(1, 0, 1, to_fmpq("5/2"), to_fmpq("4/5"))
    g = Primitive(0, 2, 2, to_fmpq("1"), to_fmpq("3/2"))
    el = pe.Elements(6)
    s_exact, h_exact = el.pair(f, g, to_fmpq(2))
    r1q, r2q, rq, wq = ops.rule(nR=16, nq=16, nr=32)
    s_num = h_num = 0.0
    for A1, A2 in ((r1q, r2q), (r2q, r1q)):
        w = A1 ** 2 * A2 ** 2 - (A1 ** 2 + A2 ** 2 - rq ** 2) ** 2 / 4
        ff, _ = _values(f, A1, A2, rq)
        gg, Kg = _values(g, A1, A2, rq)
        s_num += float(np.dot(wq, w * ff * gg))
        h_num += float(np.dot(wq, w * ff * Kg))
    pi2 = math.pi ** 2
    assert abs(s_num / pi2 - float(s_exact)) < 1e-10 * abs(float(s_exact))
    assert abs(h_num / pi2 - float(h_exact)) < 1e-9 * max(1.0, abs(float(h_exact)))
