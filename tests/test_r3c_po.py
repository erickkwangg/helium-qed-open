"""R3c (blind checker), run 15: the odd-parity P basis of the Bethe logarithm (helium/checks/r3c/po.py) and
the SymPy identities behind it (derive_po.py)."""
import os
import sys

import flint
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
R3C = os.path.join(HERE, "..", "helium", "checks", "r3c")
sys.path.insert(0, R3C)
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import derive_po  # noqa: E402
import po  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq


def test_identities_hold():
    for name, lhs, rhs in derive_po.identities():
        derive_po.check2(name, lhs, rhs)


def test_wrong_variant_rejected():
    """Dropping the x2 term of lap1 (x1 A) must fail the check (a control on the method)."""
    r1, r2, r = derive_po.D
    A = derive_po.d(0, 0, 0)
    lap_a = derive_po.s_lap(A, 1, derive_po.d)
    j = 0
    lhs = derive_po.lap(derive_po.R1v[j] * A, 1)
    wrong = derive_po.R1v[j] * (lap_a + 2 * derive_po.d(1, 0, 0) / r1 + 2 * derive_po.d(0, 0, 1) / r)
    with pytest.raises(AssertionError):
        derive_po.check2("wrong", lhs, wrong)


def _small_basis():
    return (po.po_set(2, "1/2", "2") + po.po_set(2, "2", "1/2") + po.po_set(1, "3", "7/10"))


def test_hamiltonian_exactly_symmetric():
    basis = _small_basis()
    H, S = po.build_matrices(basis, 2, sign=-1, lam=1)
    n = len(basis)
    for i in range(n):
        for j in range(i + 1, n):
            assert H[i, j] == H[j, i]
            assert S[i, j] == S[j, i]


def test_upper_only_equals_full():
    basis = po.po_set(1, "1/2", "2") + po.po_set(1, "2", "1/2")
    H1, S1 = po.build_matrices(basis, 2)
    H2, S2 = po.build_matrices(basis, 2, upper_only=True)
    assert H1 == H2 and S1 == S2


def test_noninteracting_1s2p_is_exact_eigenstate():
    """lam = 0, Z = 2: x1 exp(-r1 - 2 r2) - x2 exp(-2 r1 - r2) is 2p(1)1s(2) antisymmetrized, E = -Z^2/2 - Z^2/8."""
    basis = [Primitive(0, 0, 0, Q(1), Q(2))] + po.po_set(2, "1/2", "2")[1:] + po.po_set(1, "3", "1")
    H, S = po.build_matrices(basis, 2, sign=-1, lam=0)
    E = Q(-5, 2)
    for i in range(len(basis)):
        assert H[i, 0] == E * S[i, 0]
    # and with the repulsion on it is not an eigenstate (the switch acts)
    H1, _ = po.build_matrices(basis, 2, sign=-1, lam=1)
    assert any(H1[i, 0] != E * S[i, 0] for i in range(len(basis)))


def _div_formula(basis, psi_prims, psi_x, s_psi=-1):
    """b_k = <F_k|grad psi> = -2 Int [(grad1 + grad2) . (x1 phi_k)] psi, with (grad1 + grad2) . (x1 phi) =
    3 phi + r1 phi_1 + d phi_2/r2 (derive_po identity (1) traced with the product rule): the divergence acts on
    the bra, so this is a second, independent route to b."""
    el = po.Elements(max(f.a + f.b + f.c for f in basis + psi_prims) + 2)
    out = []
    for f in basis:
        div = po.lin((3, po.mono(f.a, f.b, f.c)), (1, po.p_action(f)))
        tot = Q(0)
        for xm, g in zip(psi_x, psi_prims):
            tot += xm * (el.integral(g, div, f) + s_psi * el.integral(g.swapped(), div, f))
        out.append(-2 * tot)
    return out


def test_b_vector_two_routes_agree():
    basis = _small_basis()
    psi_prims = [Primitive(0, 0, 0, Q(2), Q(1, 2)), Primitive(0, 1, 0, Q(2), Q(1, 2)),
                 Primitive(1, 0, 1, Q(5, 2), Q(4, 5))]
    psi_x = [Q(1), Q(-1, 3), Q(2, 7)]
    b1 = po.b_vector(basis, psi_prims, psi_x)
    b2 = _div_formula(basis, psi_prims, psi_x)
    assert b1 == b2
    assert any(x != 0 for x in b1)


def test_lowest_3p_odd_level_is_sensible():
    """Variational 2³P on a small basis: above the exact level and below 1s2p without screening (-2 - 1/8)."""
    basis = po.po_set(4, "1/2", "2") + po.po_set(2, "2", "1/2")
    H, S = po.build_matrices(basis, 2, upper_only=True)
    n = len(basis)
    h = np.array([[float(H[i, j]) for j in range(n)] for i in range(n)])
    s = np.array([[float(S[i, j]) for j in range(n)] for i in range(n)])
    L = np.linalg.cholesky(s)
    Li = np.linalg.inv(L)
    e = np.linalg.eigvalsh(Li @ h @ Li.T)
    assert -2.1332 < e[0] < -2.13
