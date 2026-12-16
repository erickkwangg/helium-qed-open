"""Task R3 (W2), run 13: exact matrices of the mass-polarization operator p1.p2.

    S, T, V, W, M = mass_polarization.components_p(p_basis, workers=1)   # 3P basis of pstate.py
    M_s = mass_polarization.matrix_s(s_basis, comp)                      # 2^3S basis: P^2/2 - T

Why: the m alpha^5 recoil row needs y, the change of the Bethe logarithm per unit of p1.p2
(NOTES.md 18a, 18h): H(kappa) = H + kappa p1.p2, in the S state and in the P space alike.

Kernel. p1.p2 = -grad1.grad2, and one integration by parts gives
    <F| p1.p2 |G> = int grad1 F . grad2 G = int grad2 F . grad1 G          (real F, G).
The code uses the mean of the two forms ("sym"); the two forms themselves ("12", "21") must give
the same matrix element, exactly, which tests the terms with r12 (grad1 r12 = -grad2 r12).
For the P basis F = z1 phi_f and G = z_k phi_g (k = 1: "direct"; k = 2: "exchange"), the gradients
and the rotational average are those of pstate.py (_gradients, _dot, _angular_average): nothing
is typed by hand. For a scalar pair ("scalar": F = phi_f, G = phi_g) the same route must give
P^2/2 - T of the S basis, where P^2 is run 3's kernel (response.p2_terms) and T the solver's
hand-typed kinetic kernel: an exact test of the route against two older, independent codes.

Checks (tests/test_w2_recoil_y.py): the two forms agree; the scalar kernel equals P^2/2 - T on
primitives with every power of r12; for functions without r12 the exchange element equals a
product of one-electron radial integrals done in SymPy, and the direct element is zero by parity.
Normalization as in pstate.py: every element is divided by pi^2, and M[i, j] = direct - exchange.
"""

import pathlib
import sys
from functools import lru_cache

import flint

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[0] / "wavefunctions"))
from pstate import (_SYM, _PElements, _angular_average, _dot, _exactify, _gradients,  # noqa: E402
                    _monomial_terms, _z1, _z2)

__all__ = ["p1p2_terms", "P1P2Elements", "components_p", "matrix_s", "scalar_pair"]


def _scalar_gradients(a, b, c, al, be):
    """(grad1 phi, grad2 phi) / phi, read off pstate._gradients: with the prefactor z2 the first
    gradient is z2 grad1 phi, and with z1 the second is z1 grad2 phi (no unit-vector term)."""
    g1, _ = _gradients("z2", a, b, c, al, be)
    _, h2 = _gradients("z1", a, b, c, al, be)
    if "Z" in g1 or "Z" in h2:
        raise ValueError("unexpected unit-vector term")
    return {k: v / _z2 for k, v in g1.items()}, {k: v / _z1 for k, v in h2.items()}


@lru_cache(maxsize=None)
def p1p2_terms(kind, form="sym"):
    """Kernel of <F| p1.p2 |G> / (phi_f phi_g), rotationally averaged, as ((coefficient, p, q, s), ...):
    a sum of coefficient * r1^p r2^q r12^s; the coefficients are polynomials in pstate._SYM.

    kind: "direct" (F = z1 phi_f, G = z1 phi_g), "exchange" (G = z2 phi_g), "scalar" (F = phi_f,
    G = phi_g). form: "12" = grad1 F . grad2 G, "21" = grad2 F . grad1 G, "sym" = their mean."""
    a, b, c, al, be, ap, bp, cp, alp, bep = _SYM
    if kind == "scalar":
        f1, f2 = _scalar_gradients(a, b, c, al, be)
        g1, g2 = _scalar_gradients(ap, bp, cp, alp, bep)
    else:
        f1, f2 = _gradients("z1", a, b, c, al, be)
        g1, g2 = _gradients("z1" if kind == "direct" else "z2", ap, bp, cp, alp, bep)
    if form == "12":
        integrand = _dot(f1, g2)
    elif form == "21":
        integrand = _dot(f2, g1)
    elif form == "sym":
        integrand = (_dot(f1, g2) + _dot(f2, g1)) / 2
    else:
        raise ValueError(form)
    return tuple(_monomial_terms(_angular_average(integrand)))


@lru_cache(maxsize=None)
def _compiled(kind, form="sym"):
    return [(_exactify(coeff), p, q, s) for coeff, p, q, s in p1p2_terms(kind, form)]


def _element(table, f, g, terms):
    I = table(f.alpha + g.alpha, f.beta + g.beta).value
    A, B, C = f.a + g.a, f.b + g.b, f.c + g.c
    values = (f.a, f.b, f.c, f.alpha, f.beta, g.a, g.b, g.c, g.alpha, g.beta)
    total = flint.fmpq(0)
    for evaluate, p, q, s in terms:
        coeff = evaluate(values)
        if coeff != 0:
            total += coeff * I(A + p, B + q, C + s)
    return total


class P1P2Elements:
    """<z1 phi_f| p1.p2 |z_k phi_g> / pi^2, exactly. `elements` is a pstate._PElements (or any object
    with .table(p, q)): its integral tables are shared, so the element costs no new table."""

    def __init__(self, elements, form="sym"):
        self.elements = elements
        self.terms = {kind: _compiled(kind, form) for kind in ("direct", "exchange")}

    def pair(self, f, g, kind):
        return _element(self.elements.table, f, g, self.terms[kind])


def scalar_pair(elements, f, g, form="sym"):
    """<phi_f| p1.p2 |phi_g> / pi^2 for two scalar primitives, by the same route (the S-basis check)."""
    return _element(elements.table, f, g, _compiled("scalar", form))


# ---------------------------------------------------------------------------------------------
# The P basis: (S, T, V, W, M) in one pass over the integral tables (serial or forked workers)

def _rows(span):
    import parallel_build
    basis, el, mp = parallel_build._STATE["p"], parallel_build._STATE["pel"], parallel_build._STATE["mp"]
    el.tables.clear()
    out = []
    for i in range(*span):
        f, row = basis[i], []
        for j in range(i, len(basis)):
            g = basis[j]
            gs = g.swapped()
            d = el.pair(f, g, "direct") + (mp.pair(f, g, "direct"),)
            e = el.pair(f, gs, "exchange") + (mp.pair(f, gs, "exchange"),)
            row.append(tuple(parallel_build._pq(x - y) for x, y in zip(d, e)))
        out.append((i, row))
    return out


def components_p(basis, workers=1):
    """(S, T, V, W, M) as fmpq_mat for the antisymmetrized 3P basis: the first four equal
    pstate.build_components_p(basis); M is the matrix of p1.p2 in the same normalization."""
    import parallel_build
    state = parallel_build._STATE
    state.clear()
    el = _PElements(max(f.a + f.b + f.c for f in basis))
    state.update({"p": basis, "pel": el, "mp": P1P2Elements(el)})
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(5))
    try:
        for i, row in parallel_build._run(_rows, parallel_build.row_groups(basis), workers):
            for offset, entry in enumerate(row):
                j = i + offset
                for M, (p, q) in zip(mats, entry):
                    M[i, j] = M[j, i] = flint.fmpq(p, q)
    finally:
        state.clear()
    return mats


# ---------------------------------------------------------------------------------------------
# The S basis: p1.p2 = P^2/2 - T, both exact already

def matrix_s(basis, comp):
    """Exact matrix of p1.p2 in the antisymmetrized S basis whose solver matrices are `comp`
    (rayleigh.Components): P^2/2 - T, with P^2 from run 3's kernel (recoil_e5.p2_matrix)."""
    from recoil_e5 import p2_matrix
    S, P2 = p2_matrix(basis)
    if S != comp.S:
        raise ValueError("the overlap matrix of the P^2 kernel differs from the solver's")
    return P2 / 2 - comp.T
