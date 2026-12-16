#!/usr/bin/env python3
"""Task R3 (W2): exact matrices for D^e states (L = 2, even parity) of helium in a Hylleraas basis.

These are the intermediate states of the second-order term E_D of P06 (arXiv:physics/0610122v3):
Q_D^ij = (delta^ij/r^3 - 3 r^i r^j/r^5)/2 turns the S state into a traceless symmetric tensor
times a scalar function (ed_second_order.py).

Tensors. For vectors u, v: T^ij(u, v) = (u^i v^j + u^j v^i)/2 - delta^ij (u.v)/3. Every D^e function
of two electrons is T(r1, r1) F11 + T(r2, r2) F22 + T(r1, r2) F12 with scalar F(r1, r2, r12).
Kinds '11', '22', '12' name the three tensors; exchange of the electrons maps 11 <-> 22, 12 -> 12.

Basis, five independent components (all nine ij are summed in every matrix element):

    Phi^ij = T_X^ij phi(r1, r2, r12) + sigma T_Xbar^ij phi(r2, r1, r12),   X = '11' or '12',
    phi = r1^a r2^b r12^c exp(-alpha r1 - beta r2),

sigma = -1 for the spatially antisymmetric function (spin triplet, 3D^e), +1 for 1D^e.

Matrix elements. For an exchange-symmetric operator O,
<Phi_f|O|Phi_g> = 2 [K_{X_f X_g}(f, g) + sigma K_{X_f Xbar_g}(f, g')], g' = g with (a, alpha) and
(b, beta) swapped, K_XY(f, g) = sum_ij <T_X^ij phi_f|O|T_Y^ij phi_g>. The kernels are derived here in
SymPy, nothing is typed by hand:
  - contraction: sum_ij T_X^ij T_Y^ij, a polynomial in r1, r2, r12;
  - kinetic: (1/2) sum_ij [grad1(T_X^ij phi_f).grad1(T_Y^ij phi_g) + grad2(...).grad2(...)], with the
    chain rule of pe_states._log_gradients, evaluated in the frame of pe_states (the sum is
    rotation invariant; the code checks that the sine of the angle appears in even powers only).
Everything reduces to the S-state integrals of helium/wavefunctions/integrals.py (exact rationals).
As in solver.py, pstate.py and pe_states.py the common factor 2 pi^2 is dropped.

Tests with known answers (tests/test_w2_ed.py): without the electron repulsion the 1s3d 3D^e state
T(r2, r2) exp(-Z r1 - Z r2/3) - (1 <-> 2) is one basis function and has exactly -5 Z^2/9; the 2p3p
3D^e state is a combination of two functions of kind '12' and has exactly -13 Z^2/72.
"""

import pathlib
import sys
from functools import lru_cache

import flint
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
import pe_states as pe  # noqa: E402
from integrals import IntegralTable, to_fmpq  # noqa: E402
from pstate import _SYM, _exactify, _r1, _r2, _r12  # noqa: E402
from solver import Primitive  # noqa: E402

__all__ = ["KINDS", "SWAPPED", "tensor", "laurent_terms", "kernels", "de_set", "de_basis", "build_components_de"]

KINDS = ("11", "22", "12")
SWAPPED = {"11": "22", "22": "11", "12": "12"}


def tensor(kind):
    """T(u, v) as a 3 x 3 SymPy matrix in the Cartesian symbols of pe_states; kind names u and v:
    '1' = r1, '2' = r2, 'r' = r1 - r2 (so 'rr', 'r1', 'r2' are also allowed)."""
    v1, v2, _ = pe._vectors()
    vec = {"1": v1, "2": v2, "r": v1 - v2}
    u, v = vec[kind[0]], vec[kind[1]]
    return (u * v.T + v * u.T) / 2 - sp.eye(3) * u.dot(v) / 3


def laurent_terms(expr, extra=(), shift=14):
    """[(coefficient, p, q, s, ...)] of a Laurent polynomial in r1, r2, r12 that is polynomial in
    the symbols `extra`; coefficients may hold other symbols."""
    gens = (_r1, _r2, _r12) + tuple(extra)
    poly = sp.Poly(sp.expand(sp.expand(expr) * (_r1 * _r2 * _r12) ** shift), *gens)
    out = []
    for monom, coeff in poly.terms():
        coeff = sp.expand(coeff)
        if coeff != 0:
            out.append((coeff, monom[0] - shift, monom[1] - shift, monom[2] - shift) + tuple(monom[3:]))
    return out


def _frame(expr):
    return sp.expand(expr.subs(pe._FRAME))


@lru_cache(maxsize=None)
def kernels():
    """{(X, Y): (contraction terms, kinetic terms)}, each a tuple of (coefficient, p, q, s):
    sum coefficient r1^p r2^q r12^s. The kinetic coefficients are polynomials in a, b, c, al, be (f)
    and ap, bp, cp, alp, bep (g)."""
    a, b, c, al, be, ap, bp, cp, alp, bep = _SYM
    f1, f2 = pe._log_gradients(a, b, c, al, be)
    g1, g2 = pe._log_gradients(ap, bp, cp, alp, bep)

    def gradient_factors(T, l1, l2):
        """d(T^ij phi)/phi for both electrons and all Cartesian directions, in the frame."""
        out = []
        for i in range(3):
            for j in range(3):
                for k in range(3):
                    out.append(_frame(sp.diff(T[i, j], pe._X1[k]) + T[i, j] * l1[k]))
                    out.append(_frame(sp.diff(T[i, j], pe._X2[k]) + T[i, j] * l2[k]))
        return out

    tensors = {X: tensor(X) for X in KINDS}
    left = {X: gradient_factors(tensors[X], f1, f2) for X in KINDS}
    right = {X: gradient_factors(tensors[X], g1, g2) for X in KINDS}
    out = {}
    for X in KINDS:
        for Y in KINDS:
            kinetic = sum(u * v for u, v in zip(left[X], right[Y])) / 2
            contraction = sum(tensors[X][i, j] * tensors[Y][i, j] for i in range(3) for j in range(3))
            out[(X, Y)] = (tuple(laurent_terms(pe._in_frame(contraction))),
                           tuple(laurent_terms(pe._in_frame(kinetic))))
    return out


def de_set(omega, alpha, beta, kind, sigma=-1):
    """All functions (kind, primitive) with a + b + c <= omega for one exponent pair. Kind '12' with
    alpha == beta: phi_abc and phi_bac give the same function up to the sign sigma, so only a <= b
    is kept (a < b for sigma = -1, where a == b gives zero). Kind '11' keeps every (a, b): the
    tensor distinguishes the electrons."""
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    functions = []
    for total in range(omega + 1):
        for c in range(total + 1):
            for a in range(total - c + 1):
                b = total - c - a
                if kind == "12" and alpha == beta and (a > b or (sigma < 0 and a == b)):
                    continue
                functions.append((kind, Primitive(a, b, c, alpha, beta)))
    return functions


def de_basis(omega, sigma=-1, sets=None):
    """The D^e basis used for E_D: the S state's exponent pairs, (5/2, 4/5) and (4, 4). Kind '11'
    (the d electron is electron 1 in the first term) takes both orders of the unequal pair; kind
    '12' needs one order only (the other gives the same functions)."""
    sets = sets or [("11", "5/2", "4/5"), ("11", "4/5", "5/2"), ("11", "4", "4"),
                    ("12", "5/2", "4/5"), ("12", "4", "4")]
    basis = []
    for kind, alpha, beta in sets:
        basis += de_set(omega, alpha, beta, kind, sigma)
    return basis


class _DeElements:
    def __init__(self, max_power):
        self.max_index = 2 * max_power + 12
        self.tables = {}
        self.con, self.kin = {}, {}
        for key, (con, kin) in kernels().items():
            self.con[key] = [(pe._fmpq(coeff), p, q, s) for coeff, p, q, s in con]
            self.kin[key] = [(_exactify(coeff), p, q, s) for coeff, p, q, s in kin]

    def table(self, p, q):
        key = (p, q)
        t = self.tables.get(key)
        if t is None:
            t = self.tables[key] = IntegralTable(p, q, self.max_index)
        return t

    def pair(self, X, f, Y, g):
        """(overlap, kinetic, nuclear, repulsion) of sum_ij <T_X^ij phi_f| ... |T_Y^ij phi_g> / pi^2."""
        I = self.table(f.alpha + g.alpha, f.beta + g.beta).value
        A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
        overlap = nuclear = repulsion = flint.fmpq(0)
        for coeff, p, q, s in self.con[(X, Y)]:
            overlap += coeff * I(A + p, B + q, C + s)
            nuclear += coeff * (I(A + p - 1, B + q, C + s) + I(A + p, B + q - 1, C + s))
            repulsion += coeff * I(A + p, B + q, C + s - 1)
        values = (f.a, f.b, f.c, f.alpha, f.beta, g.a, g.b, g.c, g.alpha, g.beta)
        kinetic = flint.fmpq(0)
        for evaluate, p, q, s in self.kin[(X, Y)]:
            coeff = evaluate(values)
            if coeff != 0:
                kinetic += coeff * I(A + p, B + q, C + s)
        return overlap, kinetic, nuclear, repulsion


def build_components_de(basis, sigma=-1):
    """Exact matrices (S, T, V, W) as fmpq_mat for a list of (kind, primitive); V is 1/r1 + 1/r2,
    W is 1/r12; H(Z) = T - Z V + W."""
    if sigma not in (1, -1):
        raise ValueError("sigma is -1 (3D^e) or +1 (1D^e)")
    elements = _DeElements(max(f.a + f.b + f.c for _, f in basis))
    n = len(basis)
    S, T, V, W = (flint.fmpq_mat(n, n) for _ in range(4))
    for i, (X, f) in enumerate(basis):
        for j in range(i, n):
            Y, g = basis[j]
            d = elements.pair(X, f, Y, g)
            e = elements.pair(X, f, SWAPPED[Y], g.swapped())
            for M, x, y in zip((S, T, V, W), d, e):
                M[i, j] = M[j, i] = x + sigma * y
    return S, T, V, W
