"""R3c (blind checker), run 24: tests of the exact p1.p2 matrix on the P-even space (helium/checks/r3c/pe.py, build_mp and
MP_action; derive_eii.py (6), (6s)), the matrix the p1.p2 parts D_B and D_C of PYP16's E_ii and E_iii need (NOTES.md 8au).

(1) build_mp is exactly symmetric for both exchange signs and two exponent sets (it comes from a non-symmetric formula).
(2) Single elements against my quadrature (ops.rule) of the symmetric form <F|p1.p2|G> = Int sum_{i,m} d1m F_i d2m G_i, with
    F_i = (r1 x r2)_i phi and the Cartesian gradients written out in a frame at each point (not through derive_eii's identity);
    a wrong sign of the 2 f_r/r term of (6) fails.
(3) For phi without r dependence (a pure p x p function) the diagonal element is 0 (<p|p|p> = 0 by parity).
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


def test_mp_exactly_symmetric():
    for sign in (+1, -1):
        basis = pe.pe_set(3, "5/2", "4/5", sign) + pe.pe_set(2, "3", "1/2", sign)
        M = pe.build_mp(basis, sign)
        n = len(basis)
        for i in range(n):
            for j in range(i):
                assert M[i, j] == M[j, i]
        assert M[0, 0] == 0          # (3): basis[0] is (r1 x r2) times exponentials only


def _phi(p, r1, r2, r):
    a, b, c = p.a, p.b, p.c
    al, be = float(p.alpha.p) / float(p.alpha.q), float(p.beta.p) / float(p.beta.q)
    g = r1 ** a * r2 ** b * r ** c * np.exp(-al * r1 - be * r2)
    return g, (a / r1 - al) * g, (b / r2 - be) * g, (c / r) * g


def _num_element(f, g, quad):
    r1q, r2q, rq, wq = quad
    tot = 0.0
    eps = np.zeros((3, 3, 3))
    eps[0, 1, 2] = eps[1, 2, 0] = eps[2, 0, 1] = 1
    eps[0, 2, 1] = eps[2, 1, 0] = eps[1, 0, 2] = -1
    for A1, A2 in ((r1q, r2q), (r2q, r1q)):
        cos = np.clip((A1 ** 2 + A2 ** 2 - rq ** 2) / (2 * A1 * A2), -1, 1)
        v1 = np.stack([np.zeros_like(A1), np.zeros_like(A1), A1], axis=1)
        v2 = np.stack([A2 * np.sqrt(1 - cos ** 2), np.zeros_like(A1), A2 * cos], axis=1)
        vr = v1 - v2
        cr = np.cross(v1, v2)
        F, F1, F2, Fr = _phi(f, A1, A2, rq)
        G, G1, G2, Gr = _phi(g, A1, A2, rq)
        gradF1 = v1 / A1[:, None] * F1[:, None] + vr / rq[:, None] * Fr[:, None]       # grad1 phi_f
        gradG2 = v2 / A2[:, None] * G2[:, None] - vr / rq[:, None] * Gr[:, None]       # grad2 phi_g
        # d1m F_i = eps_imk v2_k phi_f + cr_i d1m phi_f ;  d2m G_i = eps_ijm v1_j phi_g + cr_i d2m phi_g
        dF = np.einsum("imk,pk->pim", eps, v2) * F[:, None, None] + cr[:, :, None] * gradF1[:, None, :]
        dG = np.einsum("ijm,pj->pim", eps, v1) * G[:, None, None] + cr[:, :, None] * gradG2[:, None, :]
        tot += float(np.dot(wq, np.einsum("pim,pim->p", dF, dG)))
    return tot / math.pi ** 2


def test_mp_elements_against_quadrature():
    quad = ops.rule(nR=16, nq=16, nr=32)
    el = pe.Elements(6)
    pairs = [(Primitive(1, 0, 1, to_fmpq("5/2"), to_fmpq("4/5")), Primitive(0, 2, 2, to_fmpq("1"), to_fmpq("3/2"))),
             (Primitive(0, 1, 2, to_fmpq("2"), to_fmpq("1")), Primitive(2, 0, 1, to_fmpq("3/2"), to_fmpq("1/2"))),
             (Primitive(0, 0, 0, to_fmpq("5/2"), to_fmpq("4/5")), Primitive(0, 0, 1, to_fmpq("5/2"), to_fmpq("4/5")))]
    for f, g in pairs:
        exact = float(el.integral(f, pe.MP_action(g), g))
        num = _num_element(f, g, quad)
        assert abs(num - exact) < 1e-9 * max(1.0, abs(exact)), (f, g, num, exact)
        assert abs(exact) > 1e-6
    # control: the 2 f_r/r term of identity (6) with the wrong sign changes the element
    f, g = pairs[0]
    wrong = pe.lin((1, pe.MP_action(g)), (-4, pe.mul(pe.dr(pe.mono(g.a, g.b, g.c)), pe.mono(0, 0, -1))))
    assert abs(float(el.integral(f, wrong, g)) - _num_element(f, g, quad)) > 1e-4
