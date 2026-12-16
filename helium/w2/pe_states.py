#!/usr/bin/env python3
"""Task R3 (W2): exact matrices for P^e states (L = 1, even parity) of helium in a Hylleraas basis.

These are the intermediate states of the second-order terms E_B (3P^e) and E_C (1P^e) of
P06 (arXiv:physics/0610122v3): the operators Q_B and Q_C turn the S state into the vector
n = r1 x r2 times a scalar function (spin_second_order.py).

Basis, three components j = x, y, z:

    Phi^j = n^j [phi(r1, r2, r12) + sigma phi(r2, r1, r12)],   n = r1 x r2,
    phi = r1^a r2^b r12^c exp(-alpha r1 - beta r2).

n changes sign when the electrons are exchanged, so sigma = +1 is the spatially antisymmetric
function (spin triplet, 3P^e) and sigma = -1 the symmetric one (spin singlet, 1P^e).

Matrix elements. Every matrix element is summed over the three components j. For an
exchange-symmetric operator O, <Phi_f|O|Phi_g> = 2 [K(f, g) + sigma K(f, g')], g' = g with
(a, alpha) and (b, beta) swapped, K(f, g) = sum_j <n^j phi_f|O|n^j phi_g>. The kernels are derived
here in SymPy, nothing is typed by hand:
  - overlap: n.n = r1^2 r2^2 - (r1.r2)^2, a polynomial in r1, r2, r12;
  - kinetic: (1/2) sum_j [grad1(n^j phi_f).grad1(n^j phi_g) + grad2(...).grad2(...)], with
    grad1 phi = (d phi/d r1) r1/|r1| + (d phi/d r12) (r1 - r2)/r12 (chain rule) and the Jacobian of
    n taken by SymPy; the result is evaluated in a frame (r1 along z, r2 in the xz plane), which
    loses nothing because the sum over j is rotation invariant (the code checks that the sine of
    the angle appears in even powers only).
Everything reduces to the S-state integrals of helium/wavefunctions/integrals.py (exact rationals).
As in solver.py and pstate.py the common factor 2 pi^2 is dropped: the physical matrix element,
summed over j, is 2 pi^2 times the stored one.

Test with a known answer (tests/test_w2_r3.py): without the electron repulsion the lowest 3P^e
state is 2p2p with energy -Z^2/4, and its function n exp(-Z (r1 + r2)/2) is one basis function.
"""

import pathlib
import sys
from functools import lru_cache

import flint
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
from integrals import IntegralTable, to_fmpq  # noqa: E402
from pstate import _SYM, _exactify, _monomial_terms, _r1, _r2, _r12  # noqa: E402
from solver import Primitive  # noqa: E402

__all__ = ["pe_set", "build_components_pe", "kernels", "N2_TERMS"]

_X1 = sp.symbols("x1 y1 z1", real=True)
_X2 = sp.symbols("x2 y2 z2", real=True)
_SIN = sp.Symbol("sin12", real=True)
_COS = (_r1**2 + _r2**2 - _r12**2) / (2 * _r1 * _r2)
_FRAME = {_X1[0]: 0, _X1[1]: 0, _X1[2]: _r1, _X2[0]: _r2 * _SIN, _X2[1]: 0, _X2[2]: _r2 * _COS}


def _in_frame(expr):
    """Put r1 along z and r2 in the xz plane; only even powers of sin(theta12) may remain."""
    poly = sp.Poly(sp.expand(expr.subs(_FRAME)), _SIN)
    total = sp.Integer(0)
    for (power,), coeff in poly.terms():
        if power % 2:
            raise ValueError("odd power of the sine: the expression is not rotation invariant")
        total += coeff * (1 - _COS**2) ** (power // 2)
    return sp.expand(total)


def _vectors():
    v1, v2 = sp.Matrix(_X1), sp.Matrix(_X2)
    return v1, v2, v1.cross(v2)


def _log_gradients(a, b, c, al, be):
    """(grad1 phi)/phi and (grad2 phi)/phi for phi = r1^a r2^b r12^c exp(-al r1 - be r2)."""
    v1, v2, _ = _vectors()
    d1, d2, d12 = a / _r1 - al, b / _r2 - be, c / _r12
    rel = v1 - v2
    return d1 / _r1 * v1 + d12 / _r12 * rel, d2 / _r2 * v2 - d12 / _r12 * rel


@lru_cache(maxsize=None)
def kernels():
    """(n.n, kinetic kernel) as tuples of (coefficient, p, q, s): sum coefficient r1^p r2^q r12^s.

    The kinetic kernel is (1/2) sum_j sum_i grad_i(n^j phi_f).grad_i(n^j phi_g)/(phi_f phi_g); its
    coefficients are polynomials in a, b, c, al, be (f) and ap, bp, cp, alp, bep (g)."""
    a, b, c, al, be, ap, bp, cp, alp, bep = _SYM
    v1, v2, n = _vectors()
    total = sp.Integer(0)
    for params_f, params_g in [((a, b, c, al, be), (ap, bp, cp, alp, bep))]:
        f1, f2 = _log_gradients(*params_f)
        g1, g2 = _log_gradients(*params_g)
        for j in range(3):
            for k in range(3):
                jac1, jac2 = sp.diff(n[j], _X1[k]), sp.diff(n[j], _X2[k])
                total += (jac1 + n[j] * f1[k]) * (jac1 + n[j] * g1[k])
                total += (jac2 + n[j] * f2[k]) * (jac2 + n[j] * g2[k])
    kinetic = tuple(_monomial_terms(_in_frame(total / 2)))
    nn = tuple(_monomial_terms(_in_frame(n.dot(n))))
    return nn, kinetic


def _fmpq(value):
    num, den = sp.fraction(sp.nsimplify(value))
    return flint.fmpq(int(num), int(den))


def N2_TERMS():
    """n.n as [(rational, p, q, s)]: -(r1^4 + r2^4 + r12^4)/4 + (r1^2 r2^2 + r1^2 r12^2 + r2^2 r12^2)/2."""
    return [(_fmpq(coeff), p, q, s) for coeff, p, q, s in kernels()[0]]


def pe_set(omega, alpha, beta, sigma):
    """All functions with a + b + c <= omega for one exponent pair. For alpha == beta, phi_abc and
    phi_bac give the same function up to the sign sigma, so only a <= b is kept (a < b for sigma = -1,
    where a == b gives zero)."""
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    functions = []
    for total in range(omega + 1):
        for c in range(total + 1):
            for a in range(total - c + 1):
                b = total - c - a
                if alpha == beta and (a > b or (sigma < 0 and a == b)):
                    continue
                functions.append(Primitive(a, b, c, alpha, beta))
    return functions


class _PeElements:
    def __init__(self, max_power):
        self.max_index = 2 * max_power + 12
        self.tables = {}
        nn, kinetic = kernels()
        self.nn = [(_fmpq(coeff), p, q, s) for coeff, p, q, s in nn]
        self.kin = [(_exactify(coeff), p, q, s) for coeff, p, q, s in kinetic]

    def table(self, p, q):
        key = (p, q)
        t = self.tables.get(key)
        if t is None:
            t = self.tables[key] = IntegralTable(p, q, self.max_index)
        return t

    def pair(self, f, g):
        """(overlap, kinetic, nuclear, repulsion) of sum_j <n^j phi_f| ... |n^j phi_g> / pi^2."""
        I = self.table(f.alpha + g.alpha, f.beta + g.beta).value
        A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
        overlap = nuclear = repulsion = flint.fmpq(0)
        for coeff, p, q, s in self.nn:
            overlap += coeff * I(A + p, B + q, C + s)
            nuclear += coeff * (I(A + p - 1, B + q, C + s) + I(A + p, B + q - 1, C + s))
            repulsion += coeff * I(A + p, B + q, C + s - 1)
        values = (f.a, f.b, f.c, f.alpha, f.beta, g.a, g.b, g.c, g.alpha, g.beta)
        kinetic = flint.fmpq(0)
        for evaluate, p, q, s in self.kin:
            coeff = evaluate(values)
            if coeff != 0:
                kinetic += coeff * I(A + p, B + q, C + s)
        return overlap, kinetic, nuclear, repulsion


def build_components_pe(basis, sigma):
    """Exact matrices (S, T, V, W) as fmpq_mat; V is 1/r1 + 1/r2, W is 1/r12; H(Z) = T - Z V + W."""
    if sigma not in (1, -1):
        raise ValueError("sigma is +1 (3P^e) or -1 (1P^e)")
    elements = _PeElements(max(f.a + f.b + f.c for f in basis))
    n = len(basis)
    S, T, V, W = (flint.fmpq_mat(n, n) for _ in range(4))
    for i, f in enumerate(basis):
        for j in range(i, n):
            g = basis[j]
            d = elements.pair(f, g)
            e = elements.pair(f, g.swapped())
            for M, x, y in zip((S, T, V, W), d, e):
                M[i, j] = M[j, i] = x + sigma * y
    return S, T, V, W
