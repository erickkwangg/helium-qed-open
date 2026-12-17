"""R3c (blind checker), run 19: tests of p1.p2 in the odd-parity P basis (helium/checks/r3c/po_mpol.py, derive_po_mpol.py).

Known answers only; no helium value is used or seen here.
- derive_po_mpol: identities (4) and (5) hold in SymPy; the two wrong variants fail.
- The antisymmetrized product a(1) b(2) - a(2) b(1), a = x e^{-Z r/2}, b = e^{-Z r} (one basis function, sign -1):
  <p1.p2>/<F|F> = -|<a|d/dx|b>|^2 / (|a|^2 |b|^2), computed exactly in SymPy (the direct term vanishes by parity).
- On a basis with powers of r up to 2 and two exponent pairs, the matrix (built from a non-symmetric form) is exactly
  symmetric, for both exchange signs.
"""
import os
import sys

import flint
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import derive_po_mpol  # noqa: E402
import po  # noqa: E402
import po_mpol  # noqa: E402
from integrals import to_fmpq  # noqa: E402
from solver import Primitive  # noqa: E402


def test_identities():
    rejected = derive_po_mpol.check()
    assert len(rejected) == 2


def _exact_ratio(Z):
    r, th = sp.symbols("r theta", positive=True)
    x = r * sp.cos(th)
    a = x * sp.exp(-Z * r / 2)
    b = sp.exp(-Z * r)
    vol = 2 * sp.pi * r ** 2 * sp.sin(th)
    dxb = sp.cos(th) * sp.diff(b, r)                 # d/dx of a radial function, x along the polar axis
    m = sp.integrate(sp.integrate(a * dxb * vol, (th, 0, sp.pi)), (r, 0, sp.oo))
    na = sp.integrate(sp.integrate(a * a * vol, (th, 0, sp.pi)), (r, 0, sp.oo))
    nb = sp.integrate(sp.integrate(b * b * vol, (th, 0, sp.pi)), (r, 0, sp.oo))
    return sp.nsimplify(sp.simplify(-m ** 2 / (na * nb)))


def test_product_state_against_exact():
    for Z in (2, 3):
        basis = [Primitive(0, 0, 0, to_fmpq(sp.Rational(Z, 2)), to_fmpq(Z))]
        _, S = po.build_matrices(basis, Z, sign=-1, lam=0)
        P = po_mpol.build_P(basis, sign=-1)
        ratio = P[0, 0] / S[0, 0]
        ex = _exact_ratio(sp.Integer(Z))
        assert ratio == flint.fmpq(int(sp.numer(ex)), int(sp.denom(ex))), (Z, ratio, ex)
        assert ex == -sp.Rational(512, 6561) * Z ** 2


def test_symmetry():
    basis = po.po_set(2, "5/2", "4/5") + po.po_set(1, "1", "3")
    for sign in (-1, 1):
        P = po_mpol.build_P(basis, sign=sign)
        n = P.nrows()
        assert all(P[i, j] == P[j, i] for i in range(n) for j in range(i + 1, n))
        assert any(P[i, j] != 0 for i in range(n) for j in range(n))
