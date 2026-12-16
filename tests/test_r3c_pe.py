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


def test_ebc_b_vector_reproduces_exact_overlap(monkeypatch):
    """run_ebc.b_vector with G replaced by one basis function f_l gives pi^2 times column l of pe.py's
    exact S (tests the basis values, the exchange sign and the weight |r1 x r2|^2 of run_ebc)."""
    import run_ebc
    for sign in (+1, -1):
        basis = pe.pe_set(2, "5/2", "4/5", sign)
        H, S = pe.build_matrices(basis, 2, sign)
        l = len(basis) - 1
        f = basis[l]
        al, be = float(f.alpha.p) / float(f.alpha.q), float(f.beta.p) / float(f.beta.q)

        def fake_g(state, r1, r2, r, which):
            return (r1 ** f.a * r2 ** f.b * r ** f.c * np.exp(-al * r1 - be * r2)
                    + sign * r2 ** f.a * r1 ** f.b * r ** f.c * np.exp(-al * r2 - be * r1))
        monkeypatch.setattr(run_ebc, "g_values", fake_g)
        b = run_ebc.b_vector(None, basis, sign, ops.rule(nR=16, nq=16, nr=32), "B")
        for k in range(len(basis)):
            assert abs(b[k] / math.pi ** 2 - float(S[k, l])) < 1e-10 * abs(float(S[l, l]))


def test_g_functions_against_cartesian_operators():
    """i Q_B psi = (r1 x r2) G_B and i Q_C psi = (r1 x r2) G_C (P06's operators applied in Cartesian
    coordinates with finite-difference gradients) for a triplet test state, at two points."""
    import run_ebc
    C = np.zeros((3, 3, 3))
    C[0, 0, 0], C[0, 1, 0], C[1, 0, 1] = 1.0, -1.0, 0.3
    state = {"groups": [(2.0, 1.0, C)], "norm": 1.0}

    def psi(v1, v2):
        r1, r2, r = np.linalg.norm(v1), np.linalg.norm(v2), np.linalg.norm(v1 - v2)
        F = lambda x, y, z: (1 - y + 0.3 * x * z) * math.exp(-2 * x - y)  # noqa: E731
        return F(r1, r2, r) - F(r2, r1, r)

    def grad(fun, v, h=1e-5):
        g = np.zeros(3)
        for k in range(3):
            e = np.zeros(3)
            e[k] = h
            g[k] = (fun(v + e) - fun(v - e)) / (2 * h)
        return g
    Z = run_ebc.Z
    for v1, v2 in ((np.array([0.3, -0.2, 0.5]), np.array([-0.4, 0.9, 0.1])),
                   (np.array([1.1, 0.4, -0.3]), np.array([0.2, -0.5, 0.8]))):
        g1 = grad(lambda v: psi(v, v2), v1)
        g2 = grad(lambda v: psi(v1, v), v2)
        r1, r2, rv = np.linalg.norm(v1), np.linalg.norm(v2), v1 - v2
        r = np.linalg.norm(rv)
        iQB = (Z / 4) * (np.cross(v1 / r1 ** 3, g1) + np.cross(v2 / r2 ** 3, g2)) - 0.75 * np.cross(rv / r ** 3, g1 - g2)
        iQC = (Z / 4) * (np.cross(v1 / r1 ** 3, g1) - np.cross(v2 / r2 ** 3, g2)) + 0.25 * np.cross(rv / r ** 3, g1 + g2)
        cr = np.cross(v1, v2)
        a1, a2, a3 = np.array([r1]), np.array([r2]), np.array([r])
        GB = run_ebc.g_values(state, a1, a2, a3, "B")[0]
        GC = run_ebc.g_values(state, a1, a2, a3, "C")[0]
        assert np.allclose(iQB, cr * GB, rtol=1e-6, atol=1e-8)
        assert np.allclose(iQC, cr * GC, rtol=1e-6, atol=1e-8)
