#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P, E_L3), run 16 (2026-12-22): exact matrices for 3D^o and 3F^o states of helium in
a Hylleraas basis. The symmetric part of P_L3 of a 3P^o reference state has intermediate states 3P^o, 3D^o and
3F^o (YPP18 = arXiv:1808.00806v3, the identity of label `30`; NOTES.md 20h, 20i). The project had exact
matrices for 3P^o (pstate.py) only. This file adds the other two families. It forms no response, no source
vector and no value of E_L3, and it compares nothing with a published number.

Tensors (Cartesian, in the six coordinates of pe_states.py; n = r1 x r2):

    3D^o   'n1': n^i r1^j + n^j r1^i        'n2': n^i r2^j + n^j r2^i          (9 components; n.r = 0, so traceless)
    3F^o   '111', '112', '122', '222': the symmetric traceless part of u^i v^j w^k   (27 components)

The forms are those of YPP18's appendix (lines 1124-1160 of bethe_rel_v4.tex, read in run 12: the D^o
functions (n^i r1^j + n^j r1^i) F, the F^o functions from (r1, r1, r1) and (r1, r1, r2), each with its exchange
partner). The projection to the symmetric traceless part is done here, and `tensor_checks` verifies in SymPy
that every tensor is symmetric and traceless, harmonic in each electron's coordinates, and what the exchange
of the electrons does to it:  T_X(r2, r1) = SIGN[X] T_SWAPPED[X](r1, r2)  (n changes sign, so SIGN = -1 for
the two D^o tensors).

Basis (spin triplet: spatially antisymmetric), every Cartesian component with the same coefficient:

    B = T_X phi - SIGN[X] T_Xbar phi~,      phi = r1^a r2^b r12^c exp(-alpha r1 - beta r2),  phi~ = phi(1 <-> 2).

Kind 'n2' with phi is kind 'n1' with phi~, and '122', '222' are '112', '111' with phi~, so a basis needs only
'n1' (3D^o) or '111' and '112' (3F^o), with both orders of every unequal exponent pair and every (a, b).

Matrix elements, summed over all Cartesian components (as de_states.py does for 3D^e). For an operator O that
is symmetric under exchange,  <B_f|O|B_g> = 2 [K_{X Y}(f, g) - SIGN[Y] K_{X Ybar}(f, g~)],  with
K_XY(f, g) = sum_components <T_X phi_f|O|T_Y phi_g>. The kernels are derived here in SymPy; nothing is typed
by hand:
  - contraction: sum T_X T_Y, a polynomial in r1, r2, r12;
  - kinetic: (1/2) sum [grad_1(T_X phi_f).grad_1(T_Y phi_g) + grad_2(...).grad_2(...)]. With the chain rule of
    pe_states._log_gradients, grad_1 phi/phi = D1 r1/|r1| + D12 r/|r| and grad_2 phi/phi = D2 r2/|r2| - D12 r/|r|
    (r = r1 - r2; D1 = a/r1 - alpha, D2 = b/r2 - beta, D12 = c/r12), the sum is bilinear in (1, D1, D2, D12) of f
    and of g. Each of its coefficients has no exponent in it; SymPy evaluates it in the frame of pe_states (r1
    along z, r2 in the xz plane; only even powers of the sine may remain), and D is put back at the end. This
    is de_states.kernels' sum in another order of work, which keeps the rank-3 case quick.
Everything reduces to the S-state integrals of helium/wavefunctions/integrals.py (exact rationals). As in
solver.py, pstate.py, pe_states.py and de_states.py the common factor 2 pi^2 is dropped.

Addendum (same run): the 3P^o family in the same routine, kinds '1' (r1^i, with partner '2': pstate.py's
functions r1^i phi - r2^i phi~) and 'q1' (the d-wave vector [r1 r1]^(2).r2 = r1^i (r1.r2) - r2^i r1^2/3, with
partner 'q2'). Kind '1' alone gives pstate.py's exact matrices again, times 3 (all three components are
summed here, one is stored there). Kind 'q1' is new: a plain Hylleraas 3P^o function can form this vector
only with the second power of r12, which the steep rungs of a response basis lack (NOTES.md 24e).

Tests (tests/test_w3_odd_states.py):
  - the general kernel routine applied to de_states.py's three 3D^e tensors gives de_states.kernels() again,
    term for term (exact);
  - every kernel of the two new families against the direct Cartesian derivative of T phi at a point, with
    all powers and exponents different from zero (40 digits);
  - known answers without the electron repulsion, exact: products of hydrogen-like orbitals are single basis
    functions or sums of two, and (T - Z V - E S) c must vanish in every row of a larger basis:
        3D^o:  3d2p  -13 Z^2/72,   3d3p  -Z^2/9,   4d2p  -5 Z^2/32;
        3F^o:  4f1s  -17 Z^2/32,   4f2s  -5 Z^2/32,   3d2p  -13 Z^2/72,   3d3p  -Z^2/9;
        3P^o:  2p1s  -5 Z^2/8 (kind '1'),   3d2p  -13 Z^2/72 (kind 'q1');
  - kind '1' against pstate.build_components_p: all four matrices equal, times 3 (exact);
  - with the repulsion (helium, an estimate): the lowest 3F^o eigenvalue lies near the screened hydrogen-like
    value -2 - 1/32 of 1s4f, and the lowest 3D^o eigenvalue near -1/2 - 1/18 of 2p3d.

    python helium/w3/odd_states.py --selftest
"""
import itertools
import pathlib
import sys
from functools import lru_cache

import flint
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import de_states as de  # noqa: E402
import parallel_build  # noqa: E402
import pe_states as pe  # noqa: E402
from integrals import IntegralTable, to_fmpq  # noqa: E402
from pstate import _SYM, _exactify, _r1, _r2, _r12  # noqa: E402
from solver import Primitive  # noqa: E402

__all__ = ["FAMILIES", "BASIS_KINDS", "SWAPPED", "SIGN", "tensor", "tensor_checks", "kernels", "odd_set",
           "build_components", "cartesian_kernel", "kernel_value"]

# every tensor of a family (the kernels need the exchange partners too)
FAMILIES = {"Do": ("n1", "n2"), "Fo": ("111", "112", "122", "222"), "De": ("11", "22", "12"),
            "Po": ("1", "2", "q1", "q2")}
# the kinds a basis needs (the others are these with the electrons swapped)
BASIS_KINDS = {"Do": ("n1",), "Fo": ("111", "112"), "De": ("11", "12"), "Po": ("1", "q1")}
SWAPPED = {"n1": "n2", "n2": "n1", "111": "222", "222": "111", "112": "122", "122": "112",
           "11": "22", "22": "11", "12": "12", "1": "2", "2": "1", "q1": "q2", "q2": "q1"}
SIGN = {"n1": -1, "n2": -1, "111": 1, "222": 1, "112": 1, "122": 1, "11": 1, "22": 1, "12": 1,
        "1": 1, "2": 1, "q1": 1, "q2": 1}
RANK = {"n1": 2, "n2": 2, "111": 3, "222": 3, "112": 3, "122": 3, "11": 2, "22": 2, "12": 2,
        "1": 1, "2": 1, "q1": 1, "q2": 1}
_D = sp.symbols("D1 D2 D12")
_E = sp.symbols("E1 E2 E12")


def _symmetric_traceless_3(u, v, w):
    """The symmetric traceless part of u^i v^j w^k: S^ijk - (1/5)(d^ij S^llk + d^ik S^llj + d^jk S^lli) with S
    the mean over the six orders. `tensor_checks` verifies that the result is symmetric and traceless."""
    vecs = (u, v, w)
    idx = list(itertools.product(range(3), repeat=3))
    S = {ijk: sum(vecs[p[0]][ijk[0]] * vecs[p[1]][ijk[1]] * vecs[p[2]][ijk[2]]
                  for p in itertools.permutations(range(3))) / 6 for ijk in idx}
    trace = [sum(S[(m, m, k)] for m in range(3)) for k in range(3)]
    d = lambda i, j: 1 if i == j else 0                                             # noqa: E731
    return tuple(sp.expand(S[(i, j, k)] - sp.Rational(1, 5) * (d(i, j) * trace[k] + d(i, k) * trace[j]
                                                               + d(j, k) * trace[i])) for i, j, k in idx)


@lru_cache(maxsize=None)
def tensor(kind):
    """All Cartesian components of T_kind (9 or 27 SymPy polynomials in pe_states' six coordinates), in the
    order of itertools.product over the indices."""
    v1, v2, n = pe._vectors()
    vec = {"1": v1, "2": v2}
    if kind in ("n1", "n2"):
        u = vec[kind[1]]
        return tuple(sp.expand(n[i] * u[j] + n[j] * u[i]) for i in range(3) for j in range(3))
    if kind in ("1", "2"):                               # 3P^o: pstate.py's vector
        return tuple(vec[kind])
    if kind in ("q1", "q2"):                             # 3P^o: a d wave on one electron, a p wave on the other
        u, v = (v1, v2) if kind == "q1" else (v2, v1)
        return tuple(sp.expand(u[i] * u.dot(v) - v[i] * u.dot(u) / 3) for i in range(3))
    if kind in ("11", "22", "12"):
        T = de.tensor(kind)
        return tuple(sp.expand(T[i, j]) for i in range(3) for j in range(3))
    if kind in ("111", "112", "122", "222"):
        return _symmetric_traceless_3(*(vec[ch] for ch in kind))
    raise ValueError(f"unknown kind {kind}")


def tensor_checks(kind):
    """SymPy residuals that must all be zero: symmetry under every exchange of two indices, every trace, the
    Laplacian in each electron's coordinates, and T_X(r2, r1) - SIGN[X] T_Xbar(r1, r2)."""
    T, rank = tensor(kind), RANK[kind]
    idx = list(itertools.product(range(3), repeat=rank))
    at = dict(zip(idx, T))
    out = {"symmetry": [], "trace": [], "laplacian": [], "exchange": []}
    for p, q in itertools.combinations(range(rank), 2):
        for ijk in idx:
            swapped = list(ijk)
            swapped[p], swapped[q] = swapped[q], swapped[p]
            out["symmetry"].append(sp.expand(at[ijk] - at[tuple(swapped)]))
        rest = [m for m in range(rank) if m not in (p, q)]
        for free in itertools.product(range(3), repeat=len(rest)):
            total = 0
            for m in range(3):
                ijk = [0] * rank
                ijk[p] = ijk[q] = m
                for position, value in zip(rest, free):
                    ijk[position] = value
                total += at[tuple(ijk)]
            out["trace"].append(sp.expand(total))
    for t in T:
        out["laplacian"].append(sp.expand(sum(sp.diff(t, x, 2) for x in pe._X1)))
        out["laplacian"].append(sp.expand(sum(sp.diff(t, x, 2) for x in pe._X2)))
    swap = dict(zip(pe._X1 + pe._X2, pe._X2 + pe._X1))
    for t, s in zip(T, tensor(SWAPPED[kind])):
        out["exchange"].append(sp.expand(t.subs(swap, simultaneous=True) - SIGN[kind] * s))
    return out


def _directions():
    """For each electron: its coordinates and the two directions of grad phi/phi with the index of their D."""
    v1, v2, _ = pe._vectors()
    rel = v1 - v2
    return {1: (pe._X1, ((0, v1 / _r1), (2, rel / _r12))), 2: (pe._X2, ((1, v2 / _r2), (2, -rel / _r12)))}


def _kernel_pair(tx, ty):
    """(contraction, kinetic) of two tensors given by their components; SymPy expressions in r1, r2, r12 and the
    exponent symbols of pstate._SYM."""
    a, b, c, al, be, ap, bp, cp, alp, bep = _SYM
    contraction = pe._in_frame(sum(s * t for s, t in zip(tx, ty)))
    total = sp.Integer(0)
    for coords, dirs in _directions().values():
        gx = [[sp.diff(s, x) for x in coords] for s in tx]
        gy = [[sp.diff(t, x) for x in coords] for t in ty]
        total += pe._in_frame(sum(u * v for p, q in zip(gx, gy) for u, v in zip(p, q)))
        for m, w in dirs:
            # T_X (l_f . grad T_Y), the part with D_m of f; and T_Y (l_g . grad T_X), the part with E_m of g
            total += _D[m] * pe._in_frame(sum(s * sum(w[k] * q[k] for k in range(3)) for s, q in zip(tx, gy)))
            total += _E[m] * pe._in_frame(sum(t * sum(w[k] * p[k] for k in range(3)) for t, p in zip(ty, gx)))
            for mp, wp in dirs:
                total += _D[m] * _E[mp] * sp.expand(contraction * pe._in_frame(w.dot(wp)))
    put = {_D[0]: a / _r1 - al, _D[1]: b / _r2 - be, _D[2]: c / _r12,
           _E[0]: ap / _r1 - alp, _E[1]: bp / _r2 - bep, _E[2]: cp / _r12}
    return contraction, sp.expand((total / 2).subs(put))


@lru_cache(maxsize=None)
def kernels(family):
    """{(X, Y): (contraction terms, kinetic terms)} for every pair of tensors of a family, each a tuple of
    (coefficient, p, q, s): sum coefficient r1^p r2^q r12^s. The kinetic coefficients are polynomials in
    a, b, c, al, be (f) and ap, bp, cp, alp, bep (g). The format of de_states.kernels()."""
    out = {}
    for X in FAMILIES[family]:
        for Y in FAMILIES[family]:
            contraction, kinetic = _kernel_pair(tensor(X), tensor(Y))
            out[(X, Y)] = (tuple(de.laurent_terms(contraction)), tuple(de.laurent_terms(kinetic)))
    return out


def kernel_value(family, X, Y, f, g, r1, r2, r12):
    """The kinetic kernel K_XY(f, g) at given distances, from the stored terms; f, g = (a, b, c, alpha, beta)."""
    values = dict(zip(_SYM, tuple(f) + tuple(g)))
    return sum(sp.sympify(coeff).subs(values) * r1**p * r2**q * r12**s
               for coeff, p, q, s in kernels(family)[(X, Y)][1])


def cartesian_kernel(X, Y, f, g, point):
    """The same number by direct differentiation of T_X phi_f and T_Y phi_g in the six Cartesian coordinates
    (SymPy), at `point` (six numbers): (1/2) sum grad(T_X phi_f).grad(T_Y phi_g)/(phi_f phi_g). Also returns
    (r1, r2, r12) at the point."""
    x = pe._X1 + pe._X2
    r1 = sp.sqrt(sum(u**2 for u in pe._X1))
    r2 = sp.sqrt(sum(u**2 for u in pe._X2))
    r12 = sp.sqrt(sum((u - v) ** 2 for u, v in zip(pe._X1, pe._X2)))

    def phi(params):
        a, b, c, al, be = params
        return r1**a * r2**b * r12**c * sp.exp(-al * r1 - be * r2)

    pf, pg = phi(f), phi(g)
    at = dict(zip(x, point))
    total = sp.Integer(0)
    for s, t in zip(tensor(X), tensor(Y)):
        for xx in x:
            total += (sp.diff(s * pf, xx) / pf).subs(at) * (sp.diff(t * pg, xx) / pg).subs(at)
    return total / 2, tuple(v.subs(at) for v in (r1, r2, r12))


def odd_set(omega, alpha, beta, kind):
    """All functions (kind, primitive) with a + b + c <= omega for one exponent pair. Every (a, b) is kept:
    the tensors of both new families distinguish the electrons."""
    if kind not in SWAPPED:
        raise ValueError(f"unknown kind {kind}")
    alpha, beta = to_fmpq(alpha), to_fmpq(beta)
    functions = []
    for total in range(omega + 1):
        for c in range(total + 1):
            for a in range(total - c + 1):
                functions.append((kind, Primitive(a, total - c - a, c, alpha, beta)))
    return functions


class _Elements:
    def __init__(self, family, max_power):
        self.max_index = 2 * max_power + 16
        self.tables = {}
        self.con, self.kin = {}, {}
        for key, (con, kin) in kernels(family).items():
            self.con[key] = [(pe._fmpq(coeff), p, q, s) for coeff, p, q, s in con]
            self.kin[key] = [(_exactify(coeff), p, q, s) for coeff, p, q, s in kin]

    def table(self, p, q):
        key = (p, q)
        t = self.tables.get(key)
        if t is None:
            t = self.tables[key] = IntegralTable(p, q, self.max_index)
        return t

    def pair(self, X, f, Y, g):
        """(overlap, kinetic, nuclear, repulsion) of sum over components <T_X phi_f| ... |T_Y phi_g> / pi^2."""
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


_STATE = {}


def _rows(span):
    basis, el = _STATE["basis"], _STATE["el"]
    out = []
    for i in range(*span):
        X, f = basis[i]
        row = []
        for j in range(i, len(basis)):
            Y, g = basis[j]
            d = el.pair(X, f, Y, g)
            e = el.pair(X, f, SWAPPED[Y], g.swapped())
            row.append(tuple((int((x - SIGN[Y] * y).p), int((x - SIGN[Y] * y).q)) for x, y in zip(d, e)))
        out.append((i, row))
    return out


def family_of(basis):
    """The family of a basis (all its kinds must belong to one)."""
    kinds = {X for X, _ in basis}
    for family, members in FAMILIES.items():
        if kinds <= set(members):
            return family
    raise ValueError(f"kinds {sorted(kinds)} do not belong to one family")


def build_components(basis, workers=1):
    """Exact matrices (S, T, V, W) as fmpq_mat for a list of (kind, primitive) of one family, spin triplet;
    V is 1/r1 + 1/r2, W is 1/r12; H(Z) = T - Z V + W. Each matrix element is summed over all Cartesian
    components and drops 2 pi^2."""
    family = family_of(basis)
    _STATE.clear()
    _STATE.update(basis=basis, el=_Elements(family, max(f.a + f.b + f.c for _, f in basis)))
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    spans = [(i, min(i + 12, n)) for i in range(0, n, 12)]
    try:
        for i, row in parallel_build._run(_rows, spans, workers):
            for offset, entry in enumerate(row):
                for M, (p, q) in zip(mats, entry):
                    M[i, i + offset] = M[i + offset, i] = flint.fmpq(p, q)
    finally:
        _STATE.clear()
    return mats


def residual(basis, coefficients, Z, energy):
    """(T - Z V - E S) c without the electron repulsion, exactly: the list of its entries. For an exact
    eigenfunction of the two hydrogen-like Hamiltonians every entry is zero."""
    S, T, V, _ = build_components(basis)
    Z, energy = to_fmpq(Z), to_fmpq(energy)
    n = len(basis)
    c = [to_fmpq(coefficients.get(i, 0)) for i in range(n)]
    return [sum((T[i, j] - Z * V[i, j] - energy * S[i, j]) * c[j] for j in range(n) if c[j] != 0) for i in range(n)]


def _selftest():
    import time
    for family in ("Do", "Fo"):
        t0 = time.time()
        k = kernels(family)
        print(f"{family}: kernels in {time.time() - t0:.1f} s; terms (contraction, kinetic):",
              {key: (len(v[0]), len(v[1])) for key, v in k.items()})
        for kind in FAMILIES[family]:
            checks = tensor_checks(kind)
            print(f"  {kind}:", {name: all(v == 0 for v in vals) for name, vals in checks.items()})


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        _selftest()
    else:
        print(__doc__)
