#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P), run 12 (2026-12-22): the three families of intermediate states of a 3P^o
reference state, and the two source vectors of P_L2 over each of them. Every number from this file is an
**estimate** (double-precision quadrature). This file forms no value of E_L2 and compares nothing with a
published number: it is the machinery that the response drivers of 2^3P need (NOTES.md 19i item 1), with
tests of every convention.

Why three families. The reference state has three Cartesian components psi_m = r1_m F - r2_m F~
(pstate.py). A vector operator O_i (here d_i = (d_1 + d_2)_i, i.e. i P_i, and D_i of el2_helium.py, i.e.
i delta j_i) makes from them the nine functions t_im = O_i psi_m, a Cartesian tensor of even parity:

    trace               delta_im (t_kk/3)          3S^e    basis  delta_im [phi - phi~]
    antisymmetric part  (t_im - t_mi)/2            3P^e    basis  A_im [phi + phi~],  A_im = r1_i r2_m - r1_m r2_i
    symmetric traceless the rest                   3D^e    basis  T_X,im phi - T_Xbar,im phi~,  X = '11', '12'

with phi = r1^a r2^b r^c exp(-alpha r1 - beta r2), phi~ the same with the electrons swapped, and T_X the
tensors of de_states.py. A_im = eps_imj n_j with n = r1 x r2, so the second line is pe_states.py's basis
(sigma = +1) written as a tensor. Every basis function is  B_im = T_X,im phi + sigma T_Xbar,im phi~.

The response. H is a scalar, so (E - H - k) u_im = t_im is solved by u_im = sum_N c_N B_N,im with the same
coefficients for all nine (i, m), family by family. With the full contractions
    S_NM = sum_im <B_N,im|B_M,im>,  H_NM likewise,  a_N = sum_im <B_N,im|D_i psi_m>,  b_N = sum_im <B_N,im|d_i psi_m>
the sum over i and m of <D_i psi_m| G(k) |d_i psi_m> is  sum over the families of a^T [(E - k) S - H]^-1 b,
and P_L2 is that divided by the norm summed over m (an average over the magnetic sublevels).

Conventions of the stored exact matrices (each drops 2 pi^2; `FAMILIES[..]["contraction"]` is the ratio
of the full contraction to the stored matrix, measured by quadrature in tests/test_w3_pfam.py and not
assumed): 3S^e, rayleigh.build_components(triplet): <Phi|Phi> for one scalar function, so the contraction
with delta_im delta_im is 3 times it; 3P^e, pe_states (summed over the three n_j): A_im A_im = 2 n.n, so 2;
3D^e, de_states (summed over all nine ij): 1. With a' = a/(2 pi^2), b' = b/(2 pi^2), s = x^T S x of the
reference state (one component, 2 pi^2 dropped):

    P_L2(k) = (1/(3 s)) sum_f  (1/c_f) a'_f^T [(E - k) S_f - H_f]^-1 b'_f,      c_S = 3, c_Pe = 2, c_D = 1,
    J(k)    = (1/(3 s)) sum_f  (1/c_f) b'_f^T [H_f - (E - k) S_f]^-1 b'_f       (the dipole response),

with the sum rules (2/3) J(0) = 2 (Thomas-Reiche-Kuhn; the 3S^e family holds 2^3S below the reference
state, a negative term) and  lim k J(k) = <P^2>.

The source vectors, lean (the design of el2_lean.py). For a primitive f = phi or phi~,
    d_1i f = f [u1 r1_i + c r_i/r^2],   d_2i f = f [u2 r2_i - c r_i/r^2],
    phi:  u1 = a/r1^2 - alpha/r1, u2 = b/r2^2 - beta/r2;      phi~: u1 = b/r1^2 - beta/r1, u2 = a/r2^2 - alpha/r2,
so with L_e,m = lap_e psi_m and the divergences div_e,m = d_e,i T_im (SymPy, `tensor_functions`),
    sum_e sum_im d_e,i (T_im f) L_e,m = f { div_1.L_1 + div_2.L_2 + u1 (r1 T L_1) + u2 (r2 T L_2)
                                            + (c/r^2) (r T (L_1 - L_2)) },        (x T L) = x_i T_im L_m,
    a_N = -(1/2) sum_e <d_e,i B_N,im| lap_e psi_m> - (1/2) <B_N,im| K_ij d_j psi_m>     (one integration by parts),
    b_N = <B_N,im| d_i psi_m>.
`divergence_forms` checks the bracket in SymPy for every tensor; nothing is typed from a paper.

    python helium/w3/pfam.py --selftest
"""
import math
import multiprocessing
import pathlib
import sys
from functools import lru_cache

import flint
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import de_states as de  # noqa: E402
import pe_states as pe  # noqa: E402
import quadrature as qd  # noqa: E402
from el2_helium import _k_apply  # noqa: E402
from el2_p_a2 import psi_fields_p  # noqa: E402
from hessian import Evaluator2  # noqa: E402
from rayleigh import build_components  # noqa: E402
from solver import hylleraas_set  # noqa: E402

KINDS = ("d", "A", "11", "22", "12")
SWAPPED = {"d": "d", "A": "A", "11": "22", "22": "11", "12": "12"}
FAMILIES = {"S": {"kinds": ("d",), "sigma": -1, "contraction": 3},
            "Pe": {"kinds": ("A",), "sigma": 1, "contraction": 2},
            "D": {"kinds": ("11", "12"), "sigma": -1, "contraction": 1}}
_X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)


def tensor_sympy(kind):
    """T_im (3 x 3 SymPy matrix; first index i, second m) of a kind, in the six Cartesian coordinates."""
    v1, v2 = sp.Matrix(_X[:3]), sp.Matrix(_X[3:])
    if kind == "d":
        return sp.eye(3)
    if kind == "A":
        return v1 * v2.T - v2 * v1.T
    u, v = {"1": v1, "2": v2}[kind[0]], {"1": v1, "2": v2}[kind[1]]
    return (u * v.T + v * u.T) / 2 - sp.eye(3) * u.dot(v) / 3


@lru_cache(maxsize=None)
def tensor_functions(kind):
    """Numerical T (9 entries, row by row), div_1 and div_2 (3 entries each, index m) of a kind, as one
    lambdified function of the six coordinates. The divergences are taken by SymPy."""
    T = tensor_sympy(kind)
    div1 = [sum(sp.diff(T[i, m], _X[i]) for i in range(3)) for m in range(3)]
    div2 = [sum(sp.diff(T[i, m], _X[3 + i]) for i in range(3)) for m in range(3)]
    return sp.lambdify(_X, list(T) + div1 + div2, "numpy")


def tensor_fields(kind, v1, v2):
    """T (n, 3, 3), div_1 (n, 3), div_2 (n, 3) at the points with position vectors v1, v2 (n, 3)."""
    n = v1.shape[0]
    vals = tensor_functions(kind)(*v1.T, *v2.T)
    arr = np.stack([np.broadcast_to(np.asarray(v, float), (n,)) for v in vals], axis=1)
    return arr[:, :9].reshape(n, 3, 3), arr[:, 9:12], arr[:, 12:15]


def divergence_forms(kind):
    """SymPy: for T of this kind and a Hylleraas primitive phi, d_1i (T_im phi) and d_2i (T_im phi) minus the
    forms of the docstring. Returns the six residuals (each must simplify to 0)."""
    a, b, c = sp.symbols("a b c", integer=True, nonnegative=True)
    al, be = sp.symbols("alpha beta", positive=True)
    c1, c2 = _X[:3], _X[3:]
    r1 = sp.sqrt(sum(u**2 for u in c1))
    r2 = sp.sqrt(sum(u**2 for u in c2))
    rv = [u - v for u, v in zip(c1, c2)]
    r = sp.sqrt(sum(u**2 for u in rv))
    phi = r1**a * r2**b * r**c * sp.exp(-al * r1 - be * r2)
    T = tensor_sympy(kind)
    u1, u2 = a / r1**2 - al / r1, b / r2**2 - be / r2
    out = []
    for m in range(3):
        d1 = sum(sp.diff(T[i, m] * phi, c1[i]) for i in range(3))
        d2 = sum(sp.diff(T[i, m] * phi, c2[i]) for i in range(3))
        f1 = phi * (sum(sp.diff(T[i, m], c1[i]) for i in range(3))
                    + sum((u1 * c1[i] + c * rv[i] / r**2) * T[i, m] for i in range(3)))
        f2 = phi * (sum(sp.diff(T[i, m], c2[i]) for i in range(3))
                    + sum((u2 * c2[i] - c * rv[i] / r**2) * T[i, m] for i in range(3)))
        out += [sp.simplify((d1 - f1) / phi), sp.simplify((d2 - f2) / phi)]
    return out


# ------------------------------------------------------------------------------------------------
# Bases and exact matrices

def family_set(family, omega, alpha, beta, kind=None):
    """[(kind, Primitive)] of one exponent pair: solver.hylleraas_set (triplet) for 'S', pe_states.pe_set
    (sigma = +1) for 'Pe', de_states.de_set (sigma = -1; kind '11' or '12') for 'D'."""
    if family == "S":
        return [("d", f) for f in hylleraas_set(omega, alpha, beta, triplet=True)]
    if family == "Pe":
        return [("A", f) for f in pe.pe_set(omega, alpha, beta, 1)]
    return de.de_set(omega, alpha, beta, kind, -1)


_PE = {}


def _rows_pe(span):
    basis, el = _PE["basis"], _PE["el"]
    el.tables.clear()
    out = []
    for i in range(*span):
        f, row = basis[i], []
        for j in range(i, len(basis)):
            g = basis[j]
            dd = el.pair(f, g)
            ee = el.pair(f, g.swapped())
            row.append(tuple((int((x + y).p), int((x + y).q)) for x, y in zip(dd, ee)))
        out.append((i, row))
    return out


def components_pe(prims, workers=1):
    """(S, T, V, W) as fmpq_mat, equal to pe_states.build_components_pe(prims, sigma=+1), on several cores
    (the design of el3_pl3.components_d: rows in spans of one exponent pair, at most 24 rows each)."""
    import parallel_build
    _PE.clear()
    _PE.update(basis=prims, el=pe._PeElements(max(f.a + f.b + f.c for f in prims)))
    n = len(prims)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    spans, start = [], 0
    for i in range(1, n + 1):
        if i == n or (prims[i].alpha, prims[i].beta) != (prims[start].alpha, prims[start].beta) or i - start >= 24:
            spans.append((start, i))
            start = i
    try:
        for i, row in parallel_build._run(_rows_pe, spans, workers):
            for offset, entry in enumerate(row):
                for M, (pp, qq) in zip(mats, entry):
                    M[i, i + offset] = M[i + offset, i] = flint.fmpq(pp, qq)
    finally:
        _PE.clear()
    return mats


def exact_components(family, basis, workers=1):
    """(S, T, V, W) as fmpq_mat in the convention of the family's own module; H = T - Z V + W.
    workers > 1 (added at the end of run 12): the 3P^e and 3D^e matrices on several cores, entry for entry
    the serial ones (tests/test_w3_pfam_parallel.py); the 3S^e matrices are quick and stay serial."""
    if family == "S":
        comp = build_components([f for _, f in basis], triplet=True)
        return comp.S, comp.T, comp.V, comp.W
    if family == "Pe":
        if workers > 1:
            return components_pe([f for _, f in basis], workers)
        return pe.build_components_pe([f for _, f in basis], 1)
    if workers > 1:
        import el3_pl3
        return el3_pl3.components_d(basis, workers)
    return de.build_components_de(basis, -1)


# ------------------------------------------------------------------------------------------------
# The exact dipole vector b (rational Hylleraas integrals; the design of bethe_log.gradient_vector)
#
# Every basis function is B = (1 - P12)(T_X phi) and psi_m = (1 - P12)(r1_m f), P12 the exchange of the
# electrons (P12 A = -A, so sigma = +1 for 3P^e is the same antisymmetry). d_i commutes with P12, hence
#     <B_im| d_i psi_m> = 2 [<T_X,im phi| d_i (r1_m f)> - <T_X,im phi| d_i (r2_m f~)>].
# d = d_1 + d_2 has no r12 derivative: d_i f = f [u1 r1_i + u2 r2_i], u1 = a/r1^2 - alpha/r1, u2 = b/r2^2 - beta/r2, so
#     T_im d_i (r1_m f) = f K1,   K1 = T_ii + u1 (r1 T r1) + u2 (r2 T r1),
#     T_im d_i (r2_m f) = f K2,   K2 = T_ii + u1 (r1 T r2) + u2 (r2 T r2),      (x T y) = x_i T_im y_m,
# and the second bracket above is K2 of the primitive f.swapped(). K1 and K2 are Laurent polynomials in
# r1, r2, r12 (`dipole_terms`, SymPy; `dipole_forms` checks them against the Cartesian derivative).

@lru_cache(maxsize=None)
def dipole_terms(kind):
    """(K1, K2) of the comment above as tuples of (coefficient, p, q, s): sum coefficient r1^p r2^q r12^s,
    the coefficients polynomials in the primed symbols of pstate._SYM (the primitive f of the state)."""
    from pstate import _SYM, _r1, _r2
    _, _, _, _, _, ap, bp, _, alp, bep = _SYM
    T = tensor_sympy(kind)
    v1, v2 = sp.Matrix(_X[:3]), sp.Matrix(_X[3:])
    u1, u2 = ap / _r1**2 - alp / _r1, bp / _r2**2 - bep / _r2

    def form(x, y):
        return pe._in_frame((x.T * T * y)[0, 0])

    trace = sp.Integer(T.trace())
    k1 = trace + u1 * form(v1, v1) + u2 * form(v2, v1)
    k2 = trace + u1 * form(v1, v2) + u2 * form(v2, v2)
    return tuple(de.laurent_terms(k1)), tuple(de.laurent_terms(k2))


def dipole_forms(kind, powers=((0, 0, 0), (1, 2, 1), (2, 1, 3))):
    """SymPy: sum_im T_im (d_1 + d_2)_i (r_e,m f) / f in Cartesian coordinates minus K_e in the frame of
    pe_states, for e = 1, 2 and primitives f with the given powers (a, b, c) and symbolic exponents. K_e is
    linear in a and b and does not hold c, so three triples that are not on a line prove it for all powers.
    Returns the residuals (each must be 0). (A first version kept the powers symbolic; SymPy then could
    not simplify one of the ten residuals.)"""
    from pstate import _SYM, _r1, _r2, _r12
    _, _, _, _, _, ap, bp, cp, alp, bep = _SYM
    c1, c2 = _X[:3], _X[3:]
    d1 = sp.sqrt(sum(u**2 for u in c1))
    d2 = sp.sqrt(sum(u**2 for u in c2))
    d12 = sp.sqrt(sum((u - v)**2 for u, v in zip(c1, c2)))
    T = tensor_sympy(kind)
    sin2 = 1 - pe._COS**2
    out = []
    for a, b, c in powers:
        f = d1**a * d2**b * d12**c * sp.exp(-alp * d1 - bep * d2)
        for e, terms in zip((c1, c2), dipole_terms(kind)):
            cart = sum(T[i, m] * (sp.diff(e[m] * f, c1[i]) + sp.diff(e[m] * f, c2[i]))
                       for i in range(3) for m in range(3)) / f
            closed = sum(co * _r1**p * _r2**q * _r12**s for co, p, q, s in terms).subs({ap: a, bp: b, cp: c})
            diff = sp.simplify(cart.subs(pe._FRAME) - closed)
            diff = sp.simplify(sp.expand(diff).subs(pe._SIN**2, sin2).subs(pe._SIN, sp.sqrt(sin2)))
            out.append(sp.simplify(diff))
    return out


def dipole_matrix_exact(basis, state_basis):
    """G[N, f] = sum_im <B_N,im| d_i (1 - P12)(r1_m phi_f)> / (2 pi^2), exactly (fmpq_mat)."""
    from integrals import IntegralTable
    from pstate import _exactify
    top = max(f.a + f.b + f.c for _, f in basis) + max(f.a + f.b + f.c for f in state_basis) + 12
    compiled = {k: tuple([(_exactify(c), p, q, s) for c, p, q, s in terms] for terms in dipole_terms(k))
                for k in {k for k, _ in basis}}
    tables = {}
    G = flint.fmpq_mat(len(basis), len(state_basis))
    for i, (kind, g) in enumerate(basis):
        for j, f in enumerate(state_basis):
            total = flint.fmpq(0)
            for sign, terms, prim in ((1, compiled[kind][0], f), (-1, compiled[kind][1], f.swapped())):
                key = (g.alpha + prim.alpha, g.beta + prim.beta)
                if key not in tables:
                    tables[key] = IntegralTable(key[0], key[1], top)
                I = tables[key].value
                A, B, C = g.a + prim.a, g.b + prim.b, g.c + prim.c
                values = (0, 0, 0, 0, 0, prim.a, prim.b, prim.c, prim.alpha, prim.beta)
                for evaluate, p, q, s in terms:
                    coeff = evaluate(values)
                    if coeff != 0:
                        total += sign * coeff * I(A + p, B + q, C + s)
            G[i, j] = total
    return G


def dipole_vector_exact(basis, state, prec=512):
    """b'_N of the docstring from exact matrix elements and the state's coefficients (a list of arb)."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        col = flint.arb_mat(dipole_matrix_exact(basis, state.basis)) * flint.arb_mat([[v] for v in state.x])
        return [col[i, 0] for i in range(len(basis))]
    finally:
        flint.ctx.prec = old


# ------------------------------------------------------------------------------------------------
# Quadrature

def _arrays(prims):
    a = np.array([f.a for f in prims], float)
    b = np.array([f.b for f in prims], float)
    c = np.array([f.c for f in prims], float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in prims])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in prims])
    return a, b, c, al, be


def _phi(arrays, r1, r2, r):
    """phi (n, N) and phi with the electrons swapped (n, N)."""
    a, b, c, al, be = arrays
    l1, l2, lr = np.log(r1)[:, None], np.log(r2)[:, None], np.log(r)[:, None]
    R1, R2 = r1[:, None], r2[:, None]
    return (np.exp(a * l1 + b * l2 + c * lr - al * R1 - be * R2),
            np.exp(a * l2 + b * l1 + c * lr - al * R2 - be * R1))


def point_scalars(kind, v1, v2, vr, r1, r2, r, w, L1, L2, g, kg):
    """The eight point vectors of a tensor kind, times the weights: (n, 8). L1, L2: lap_e psi_m (n, 3);
    g, kg: d_i psi_m and K_ij d_j psi_m as (n, m, i)."""
    T, div1, div2 = tensor_fields(kind, v1, v2)
    s0 = np.einsum("nm,nm->n", div1, L1) + np.einsum("nm,nm->n", div2, L2)
    t1 = np.einsum("ni,nim,nm->n", v1, T, L1)
    t2 = np.einsum("ni,nim,nm->n", v2, T, L2)
    t3 = np.einsum("ni,nim,nm->n", vr, T, L1 - L2)
    s6 = np.einsum("nim,nmi->n", T, g)
    s7 = np.einsum("nim,nmi->n", T, kg)
    return w[:, None] * np.stack([s0, t1 / r1**2, t1 / r1, t2 / r2**2, t2 / r2, t3 / r**2, s6, s7], axis=1)


_W = {}


def _worker(span):
    ev, groups, rule, chunk = _W["ev"], _W["groups"], _W["rule"], _W["chunk"]
    r1, r2, r, w = rule
    out = {kind: [np.zeros((arr[0].size, 8)), np.zeros((arr[0].size, 8))] for kind, arr in groups.items()}
    for s in range(span[0], span[1], chunk):
        sl = slice(s, min(s + chunk, span[1]))
        a1, a2, a12 = r1[sl], r2[sl], r[sl]
        _, _, g, L1, L2, _ = psi_fields_p(ev, a1, a2, a12)
        kg = np.stack([_k_apply(g[:, m], a1, a2, a12) for m in range(3)], axis=1)
        v1, v2, vr = qd.frame(a1, a2, a12)
        cache = {}
        for kind, arr in groups.items():
            for k in (kind, SWAPPED[kind]):
                if k not in cache:
                    cache[k] = point_scalars(k, v1, v2, vr, a1, a2, a12, w[sl], L1, L2, g, kg)
            P, Q = _phi(arr, a1, a2, a12)
            out[kind][0] += P.T @ cache[kind]
            out[kind][1] += Q.T @ cache[SWAPPED[kind]]
    return out


def source_vectors(state, family, basis, rule, chunk=2000, workers=1):
    """a_N, its two parts and b_N of the docstring over one family's basis [(kind, Primitive)], each divided
    by 2 pi^2, for a P reference state. rule: (r1, r2, r12, w)."""
    sigma = FAMILIES[family]["sigma"]
    kinds = sorted({k for k, _ in basis})
    index = {k: [i for i, (kk, _) in enumerate(basis) if kk == k] for k in kinds}
    groups = {k: _arrays([basis[i][1] for i in index[k]]) for k in kinds}
    r1, r2, r, w = rule[:4]
    _W.update(ev=Evaluator2(state.float_coefficients()), groups=groups, rule=(r1, r2, r, w), chunk=chunk)
    n = r1.size
    if workers <= 1:
        parts = [_worker((0, n))]
    else:
        edges = np.linspace(0, n, 4 * workers + 1).astype(int)
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_worker, [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])])
    N = len(basis)
    a_p3, a_k, bq = np.zeros(N), np.zeros(N), np.zeros(N)
    for k in kinds:
        MP = sum(p[k][0] for p in parts)
        MQ = sum(p[k][1] for p in parts)
        a, b, c, al, be = groups[k]
        direct = MP[:, 0] + a * MP[:, 1] - al * MP[:, 2] + b * MP[:, 3] - be * MP[:, 4] + c * MP[:, 5]
        swapped = MQ[:, 0] + b * MQ[:, 1] - be * MQ[:, 2] + a * MQ[:, 3] - al * MQ[:, 4] + c * MQ[:, 5]
        a_p3[index[k]] = -0.5 * (direct + sigma * swapped)
        a_k[index[k]] = -0.5 * (MP[:, 7] + sigma * MQ[:, 7])
        bq[index[k]] = MP[:, 6] + sigma * MQ[:, 6]
    scale = 1 / (2 * math.pi**2)
    return {"a": (a_p3 + a_k) * scale, "b": bq * scale, "a_p3": a_p3 * scale, "a_K": a_k * scale, "points": int(n)}


def brute_force(state, family, basis, rule, step=1e-5):
    """For tests, on few points and functions: the overlap matrix sum_im <B_N,im|B_M,im>, b_N, and a_N with
    the divergences of B taken by central differences of B itself (so it tests the bracket, the swapped
    term, sigma and the lean sums at once). All divided by 2 pi^2."""
    sigma = FAMILIES[family]["sigma"]
    r1, r2, r, w = rule[:4]
    ev = Evaluator2(state.float_coefficients())
    _, _, g, L1, L2, _ = psi_fields_p(ev, r1, r2, r)
    kg = np.stack([_k_apply(g[:, m], r1, r2, r) for m in range(3)], axis=1)
    v1, v2, _ = qd.frame(r1, r2, r)

    def values(p1, p2):
        """B (n, N, i, m) at the points with position vectors p1, p2."""
        d1, d2 = np.linalg.norm(p1, axis=1), np.linalg.norm(p2, axis=1)
        d12 = np.linalg.norm(p1 - p2, axis=1)
        out = np.empty((p1.shape[0], len(basis), 3, 3))
        for j, (kind, f) in enumerate(basis):
            P, Q = _phi(_arrays([f]), d1, d2, d12)
            out[:, j] = (tensor_fields(kind, p1, p2)[0] * P[:, :, None]
                         + sigma * tensor_fields(SWAPPED[kind], p1, p2)[0] * Q[:, :, None])
        return out

    B = values(v1, v2)
    S = np.einsum("n,nNim,nMim->NM", w, B, B)
    b = np.einsum("n,nNim,nmi->N", w, B, g)
    a = -0.5 * np.einsum("n,nNim,nmi->N", w, B, kg)
    for i in range(3):
        e = np.zeros(3)
        e[i] = step
        dB1 = (values(v1 + e, v2) - values(v1 - e, v2))[:, :, i, :] / (2 * step)      # d_1i B_im: (n, N, m)
        dB2 = (values(v1, v2 + e) - values(v1, v2 - e))[:, :, i, :] / (2 * step)
        a += -0.5 * (np.einsum("n,nNm,nm->N", w, dB1, L1) + np.einsum("n,nNm,nm->N", w, dB2, L2))
    scale = 1 / (2 * math.pi**2)
    return {"S": S * scale, "a": a * scale, "b": b * scale}


def quadrature_overlap(family, basis, rule, chunk=20000):
    """sum_im <B_N,im|B_M,im> / (2 pi^2) by quadrature (for the tests of the conventions; small bases)."""
    sigma = FAMILIES[family]["sigma"]
    r1, r2, r, w = rule[:4]
    arrays = [_arrays([f]) for _, f in basis]
    S = np.zeros((len(basis), len(basis)))
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        v1, v2, _ = qd.frame(r1[sl], r2[sl], r[sl])
        tens = {k: tensor_fields(k, v1, v2)[0] for k in KINDS}
        B = np.empty((v1.shape[0], len(basis), 3, 3))
        for j, (kind, _) in enumerate(basis):
            P, Q = _phi(arrays[j], r1[sl], r2[sl], r[sl])
            B[:, j] = tens[kind] * P[:, :, None] + sigma * tens[SWAPPED[kind]] * Q[:, :, None]
        S += np.einsum("n,nNim,nMim->NM", w[sl], B, B)
    return S / (2 * math.pi**2)


def channel_norms(state, rule, chunk=20000):
    """sum_im int |t_im|^2 of t_im = d_i psi_m split into the trace, the antisymmetric and the symmetric
    traceless part, each divided by the norm summed over m: what (1/c_f) b'^T S^-1 b' / (3 s) of a family
    tends to from below as its basis grows. Their sum is <P^2>."""
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, w = rule[:4]
    tot = np.zeros(4)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, _, g, *_ = psi_fields_p(ev, r1[sl], r2[sl], r[sl])
        t = np.swapaxes(g, 1, 2)                                   # t[n, i, m]
        tr = np.einsum("nii->n", t)
        full = np.einsum("nim,nim->n", t, t)
        cross = np.einsum("nim,nmi->n", t, t)
        ww = w[sl]
        tot += [np.sum(ww * tr**2 / 3), np.sum(ww * (full - cross) / 2),
                np.sum(ww * ((full + cross) / 2 - tr**2 / 3)), np.sum(ww[:, None] * psi**2)]
    return {"S": tot[0] / tot[3], "Pe": tot[1] / tot[3], "D": tot[2] / tot[3], "P2": float(np.sum(tot[:3]) / tot[3])}


# ------------------------------------------------------------------------------------------------
# The dipole response of a P state from the three families (a test of the machinery; no value)

def dipole_weights(state, bases, rule, Z=2, prec=512, workers=1):
    """For each family: the pseudostate energies omega_n = E_n - E and the weights w_n of
    J(k) = sum w_n/(omega_n + k), from the quadrature b (double precision) and the exact matrices.
    bases: {'S': [...], 'Pe': [...], 'D': [...]}. Returns {family: (omegas, weights, closure)}."""
    import el2_pl2
    s = float(state.s.mid())
    out = {}
    for family, basis in bases.items():
        S, T, V, W = exact_components(family, basis)
        vec = source_vectors(state, family, basis, rule, workers=workers)
        omegas, (beta,), _ = el2_pl2.spectrum(T - Z * V + W, S, state.energy, [list(vec["b"])], prec=prec)
        w = beta**2 / (FAMILIES[family]["contraction"] * 3 * s)
        out[family] = (omegas, w, float(np.sum(w)))
    return out


def selftest():
    from states import solve_state
    for kind in KINDS:
        print(kind, "SymPy residuals of the divergence forms:", set(divergence_forms(kind)))
    st = solve_state("2^3P", 4)
    rule = qd.symmetric_rule(8)[:4]
    norms = channel_norms(st, rule)
    print("channel norms of d psi (their sum is <P^2>):", norms)
    bases = {"S": family_set("S", 4, "3/5", "2") + family_set("S", 4, "5/2", "5/2"),
             "Pe": family_set("Pe", 3, "3/5", "2") + family_set("Pe", 3, "5/2", "5/2"),
             "D": (family_set("D", 3, "3/5", "2", "11") + family_set("D", 3, "2", "3/5", "11")
                   + family_set("D", 3, "5/2", "5/2", "11") + family_set("D", 3, "3/5", "2", "12")
                   + family_set("D", 3, "5/2", "5/2", "12"))}
    res = dipole_weights(st, bases, rule)
    trk = 0.0
    for fam, (om, w, closure) in res.items():
        trk += (2 / 3) * float(np.sum(w / om))
        print(f"{fam}: N = {len(bases[fam])}, lowest omega {om.min():+.6f}, closure {closure:.6f} of {norms[fam]:.6f}")
    print("Thomas-Reiche-Kuhn (2/3) J(0) =", trk, "(2 for complete families)")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
