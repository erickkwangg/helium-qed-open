#!/usr/bin/env python3
"""W3 step 4 (helium 2^3P, E_L3), run 16 (2026-12-22): the symmetric source of P_L3 of a 3P^o state on its
three families of intermediate states, 3P^o, 3D^o and 3F^o, with a closure test. Every number from this file
is an **estimate** (double-precision quadrature) and a **diagnostic**: it forms no response at any k, no
E0(K), no fit and no value of E_L3, and it compares nothing with a published number.

What is tested. The symmetric part of P_L3 is (3 k^2/10) <t|G|t> with the rank-3 source
    X^ijk = t^ij[psi_k],     t^ij = [sum_a r_a^j d_a^i]^(2)   (el3_a3.pieces; symmetric and traceless in i, j),
k the Cartesian component of the P state (pstate.py). YPP18's identity of label `30` (arXiv:1808.00806v3;
checked in SymPy, el3_p_identity.py) splits a tensor of this kind into a vector T^i, a symmetric traceless
T^ij and a symmetric traceless T^ijk, with
    sum_ijk (X^ijk)^2 = (20/3) sum (T^i)^2 + 6 sum (T^ij)^2 + sum (T^ijk)^2,
so that  <t|G|t> = (20/3) <T^i|G|T^i> + 6 <T^ij|G|T^ij> + <T^ijk|G|T^ijk>,  one term per family:
    3P^o   basis r1^i phi - r2^i phi~            (pstate.py; its matrices are those of one component, so the
                                                  full contraction over i is 3 times the stored matrix)
    3D^o   basis T_n1^ij phi + T_n2^ij phi~      (odd_states.py; all nine components summed)
    3F^o   basis T_X^ijk phi - T_Xbar^ijk phi~   (odd_states.py; all 27 components summed)
`parts` forms T^i, T^ij, T^ijk at the quadrature points with the formulas of el3_p_identity.rank3_norms.
The source vector of a family is s_N = sum_components <B_N|T>, a lean sum over the points: the tensor of the
basis function contracted with the source at each point, times the primitive.

The closure. For each family, with G_NM the full contraction of the overlap (2 pi^2 times c times the stored
exact matrix; c = 3, 1, 1),  s^T G^-1 s  is the squared norm of the part of the source that the basis holds.
It lies below the directly integrated norm of that part, int sum T^2, and must rise toward it as the basis
grows. With the factors 20/3, 6, 1 the three closures add up toward <t|t>. This tests, at once: the exact
overlap matrices of the two new families and their exchange signs, the convention of the contractions, the
three factors, and the source vectors. The same is done for the commutator source S = (H - E) t (the source of
the response that E_L3 uses), whose closure converges more slowly, and for the mixed closure <t|S>.

The Hamiltonian of each family, in place. Within a basis, <t|(H - E)|t> is s_t^T G^-1 (H - E G) G^-1 s_t (the
sum over its pseudostates of omega_n times the weight of t), stored as `tHt`. For an exact state it tends to
the directly integrated <t|S>, S = (H - E) t, as the mixed closure does, but from the other matrices: it uses
the exact kinetic, nuclear and repulsion matrices of the family and the state's energy. The same for the
vector sources: `wHd` tends to <w|v> (and to <u|d>). This is the first use of the new families' Hamiltonian
with the repulsion on the state it is meant for.

`gram_check` compares the exact overlap matrix of a small basis with the same contraction done by quadrature.

    python helium/w3/el3_p_sym.py closure --omega-state 4 --omega 3 --order 8
    python helium/w3/el3_p_sym.py closure --omega-state 4 --omega 3 --order 8 --rungs 5 10 20 40 80 160 --rung-omega 1
    python helium/w3/el3_p_sym.py refweight --omega-states 4 6 --out helium/w3/el3_p_sym_refweight.json
The rows of one family alone (S4_O*_n8_rungs_Po_r*.json) were made with closure_row(..., families=("Po",), rungs=..., rung_omega=...),
and those with the d-wave vector on the 3P^o rungs (..._Po_r1_d*.json) with po_d_omega = 0 or 1 besides.
"""
import argparse
import json
import math
import pathlib
import sys
import time

import flint
import numpy as np
import sympy as sp

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import de_states as de  # noqa: E402
import el3_a3  # noqa: E402
import odd_states as od  # noqa: E402
import pe_states as pe  # noqa: E402
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from pstate import build_components_p, pstate_set  # noqa: E402
from rayleigh import build_components as build_components_s  # noqa: E402
from solver import hylleraas_set  # noqa: E402

TWO_PI2 = 2 * math.pi**2
FACTOR = {"Po": 20.0 / 3.0, "Do": 6.0, "Fo": 1.0}        # el3_p_identity.rank3_norms
EVEN = ("Se", "Pe", "De")                                # the families of the vector sources (pfam.py)
# full contraction / stored exact matrix: the odd families by gram_check here, the even ones as pfam.py measured
CONTRACTION = {"Po": 3, "Do": 1, "Fo": 1, "Se": 3, "Pe": 2, "De": 1}
# B = T_K phi - sign T_Kbar phi~ :  kind -> (Kbar, sign)
PARTNER = {"1": ("2", 1), "2": ("1", 1), "d": ("d", 1), "A": ("A", -1)}
PARTNER.update({k: (od.SWAPPED[k], od.SIGN[k]) for k in od.SWAPPED})
EPS = np.zeros((3, 3, 3))
for _i, _j, _k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[_i, _j, _k], EPS[_i, _k, _j] = 1.0, -1.0


SYMMETRIC_PAIRS = {"tt": ("t", "t"), "SS": ("S", "S"), "tS": ("t", "S")}
VECTOR_PAIRS = {"wd": ("w", "d"), "wv": ("w", "v"), "uv": ("u", "v"), "ud": ("u", "d")}


def parts(X):
    """T^i (n, 3), T^ij (n, 3, 3), T^ijk (n, 3, 3, 3) of X (n, 3, 3, 3), which is symmetric and traceless in its
    first two indices: the formulas of el3_p_identity.rank3_norms."""
    T1 = (3 * np.einsum("nill->ni", X) - np.einsum("nlli->ni", X)) / 10
    A = np.einsum("jlm,nilm->nij", EPS, X)
    T2 = (A + A.transpose(0, 2, 1)) / 6
    S = (X + np.einsum("nikj->nijk", X) + np.einsum("njki->nijk", X)) / 3
    V = np.einsum("nllk->nk", S)
    eye = np.eye(3)
    T3 = S - (np.einsum("ij,nk->nijk", eye, V) + np.einsum("ik,nj->nijk", eye, V)
              + np.einsum("jk,ni->nijk", eye, V)) / 5
    return T1, T2, T3


def rebuild(T1, T2, T3):
    """X from its three parts (identity `30` with T' = -(2/3) T, el3_p_identity.rank3_identity)."""
    eye = np.eye(3)
    return (T3 + np.einsum("ikl,nlj->nijk", EPS, T2) + np.einsum("jkl,nli->nijk", EPS, T2)
            + np.einsum("ik,nj->nijk", eye, T1) + np.einsum("jk,ni->nijk", eye, T1)
            - (2.0 / 3.0) * np.einsum("ij,nk->nijk", eye, T1))


_LAMBDA = {}


def tensor_at(kind, x1, x2):
    """The components of a basis tensor at the points, (n, 3), (n, 9) or (n, 27)."""
    if kind == "1":
        return x1
    if kind == "2":
        return x2
    if kind == "d":                                      # delta_im
        return np.broadcast_to(np.eye(3).reshape(1, 9), (x1.shape[0], 9))
    if kind == "A":                                      # r1_i r2_m - r1_m r2_i  (pfam.py)
        outer = np.einsum("ni,nm->nim", x1, x2)
        return (outer - outer.transpose(0, 2, 1)).reshape(x1.shape[0], 9)
    f = _LAMBDA.get(kind)
    if f is None:
        f = _LAMBDA[kind] = sp.lambdify(pe._X1 + pe._X2, list(od.tensor(kind)), "numpy")
    n = x1.shape[0]
    vals = f(*x1.T, *x2.T)
    return np.stack([np.broadcast_to(np.asarray(v, float), (n,)) for v in vals], axis=1)


def primitives_at(prims, r1, r2, r):
    """phi and phi~ of every primitive at the points: two (n, N) arrays."""
    a = np.array([f.a for f in prims], float)
    b = np.array([f.b for f in prims], float)
    c = np.array([f.c for f in prims], float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in prims])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in prims])
    l1, l2, lr = np.log(r1)[:, None], np.log(r2)[:, None], np.log(r)[:, None]
    phi = np.exp(a * l1 + b * l2 + c * lr - al * r1[:, None] - be * r2[:, None])
    phit = np.exp(a * l2 + b * l1 + c * lr - al * r2[:, None] - be * r1[:, None])
    return phi, phit


def family_basis(family, omega, pairs=(("3/5", "2"), ("5/2", "5/2")), rungs=(), rung_omega=1,
                 spectators=("3/5", "2"), po_d_omega=None):
    """A plain trial basis on the state's exponent pairs: every kind a basis needs, both orders of an unequal
    pair, a + b + c <= omega. A list of (kind, Primitive). `rungs` (a first look, run 16): for every steep
    exponent kappa and each spectator exponent, the same sets on the pair (kappa, spectator) with
    a + b + c <= rung_omega."""
    out = []

    def add(alpha, beta, om):
        orders = [(alpha, beta)] if alpha == beta else [(alpha, beta), (beta, alpha)]
        if family == "Se":                               # phi - phi~: the other order gives the same functions
            return [("d", f) for f in hylleraas_set(om, alpha, beta, triplet=True)]
        if family == "Pe":                               # A (phi + phi~): likewise
            return [("A", f) for f in pe.pe_set(om, alpha, beta, 1)]
        new = []
        if family == "De":                               # as de_states.de_basis: '11' in both orders, '12' in one
            for al, be in orders:
                new += de.de_set(om, al, be, "11")
            return new + de.de_set(om, alpha, beta, "12")
        for al, be in orders:
            if family == "Po":
                new += [("1", f) for f in pstate_set(om, al, be)]
            else:
                for kind in od.BASIS_KINDS[family]:
                    new += od.odd_set(om, al, be, kind)
        return new

    for alpha, beta in pairs:
        out += add(alpha, beta, omega)
    for kappa in rungs:
        for other in spectators:
            out += add(str(kappa), other, rung_omega)
            if family == "Po" and po_d_omega is not None:
                # addendum of run 16: the d-wave vector of odd_states.py (kind 'q1') with the steep exponent on
                # its d electron, a + b + c <= po_d_omega
                out += od.odd_set(po_d_omega, str(kappa), other, "q1")
    return out


def exact_components(family, basis, workers=1):
    """(S, T, V, W) of a family's basis, exact, in the stored convention of its module."""
    prims = [f for _, f in basis]
    if family == "Po" and any(k != "1" for k, _ in basis):
        return od.build_components(basis, workers=workers)       # all three components summed: contraction 1
    if family == "Po":
        return build_components_p(prims)
    if family == "Se":
        comp = build_components_s(prims, triplet=True)
        return comp.S, comp.T, comp.V, comp.W
    if family == "Pe":
        return pe.build_components_pe(prims, 1)
    if family == "De":
        return de.build_components_de(basis, sigma=-1)
    return od.build_components(basis, workers=workers)


def exact_overlap(family, basis, workers=1):
    return exact_components(family, basis, workers)[0]


def vector_parts(M):
    """The trace, antisymmetric and symmetric traceless parts of M (n, 3, 3), each (n, 9): the 3S^e, 3P^e and
    3D^e parts of a vector operator on a P state (el3_p_identity.vector_identity)."""
    n = M.shape[0]
    tr = np.einsum("nii->n", M)[:, None, None] * np.eye(3)[None] / 3
    anti = (M - M.transpose(0, 2, 1)) / 2
    return {"Se": tr.reshape(n, 9), "Pe": anti.reshape(n, 9), "De": (M - tr - anti).reshape(n, 9)}


def _sources(family, T1, T2, T3):
    return {"Po": T1, "Do": T2.reshape(T2.shape[0], 9), "Fo": T3.reshape(T3.shape[0], 27)}[family]


def _project(basis, x1, x2, phi, phit, src, w):
    """sum over points of w [phi q_K - sign phi~ q_Kbar] for every basis function; src (n, components)."""
    kinds = sorted({k for k, _ in basis})
    q = {}
    for k in kinds:
        kb, sign = PARTNER[k]
        q[k] = (w * np.einsum("nc,nc->n", tensor_at(k, x1, x2), src),
                sign * w * np.einsum("nc,nc->n", tensor_at(kb, x1, x2), src))
    out = np.zeros(len(basis))
    for k in kinds:
        cols = [i for i, (kk, _) in enumerate(basis) if kk == k]
        out[cols] = q[k][0] @ phi[:, cols] - q[k][1] @ phit[:, cols]
    return out


def source_rows(state, bases, order=8, chunk=20000, limit=None, rule=None):
    """The norm, the directly integrated norms of the three parts of t and of S (with their factors), and the
    source vectors of t and S on each family's basis. `bases`: {family: [(kind, Primitive)]}.
    rule (run 17, for el3_p_pl3.py): the points and weights (r1, r2, r12, w) in place of
    quadrature.symmetric_rule(order), e.g. el2_helium.steep_rule or a slice of one. Also new in run 17: the
    vector of the reference state itself on the 3P^o basis, vectors['psi']['Po'] = sum_m <B_N,m|psi_m>."""
    ev = Evaluator2(state.float_coefficients())
    if rule is None:
        r1, r2, r, wq, *_ = qd.symmetric_rule(order)
    else:
        r1, r2, r, wq = rule[:4]
    if limit:
        r1, r2, r, wq = r1[:limit], r2[:limit], r[:limit], wq[:limit]
    out = {"norm": 0.0, "points": int(r1.size), "tt": 0.0, "SS": 0.0, "tS": 0.0, "split_error": 0.0,
           "wd": 0.0, "wv": 0.0, "uv": 0.0, "ud": 0.0, "L2": 0.0}
    direct = {name: dict.fromkeys(FACTOR, 0.0) for name in ("tt", "SS", "tS")}
    direct.update({name: dict.fromkeys(EVEN, 0.0) for name in VECTOR_PAIRS})
    vec = {name: {fam: np.zeros(len(b)) for fam, b in bases.items() if (fam in FACTOR) == (name in ("t", "S"))}
           for name in ("t", "S", "w", "d", "u", "v")}
    if "Po" in bases:
        vec["psi"] = {"Po": np.zeros(len(bases["Po"]))}
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, hess = cartesian_derivatives(ev, "P", r1[sl], r2[sl], r[sl])
        x1, x2, _ = qd.frame(r1[sl], r2[sl], r[sl])
        dV = el3_a3.potential_gradients(x1, x2)
        ww = wq[sl]
        n = x1.shape[0]
        Xt, XS = np.zeros((n, 3, 3, 3)), np.zeros((n, 3, 3, 3))
        V = {name: np.zeros((n, 3, 3)) for name in ("w", "u", "d", "v")}       # index (i, m)
        for m in range(3):
            t, S, w, u, d, v = el3_a3.pieces(psi[:, m], grad[:, m], hess[:, m], x1, x2, *dV)
            Xt[:, :, :, m], XS[:, :, :, m] = t, S
            for name, val in (("w", w), ("u", u), ("d", d), ("v", v)):
                V[name][:, :, m] = val
            lp = np.cross(x1, grad[:, m, :3]) + np.cross(x2, grad[:, m, 3:])
            out["L2"] += float(np.sum(ww * np.einsum("ni,ni->n", lp, lp)))
        vp = {name: vector_parts(val) for name, val in V.items()}
        for pair in VECTOR_PAIRS:
            out[pair] += float(np.sum(ww * np.einsum("nim,nim->n", V[pair[0]], V[pair[1]])))
            for fam in EVEN:
                direct[pair][fam] += float(np.sum(ww * np.einsum("nc,nc->n", vp[pair[0]][fam], vp[pair[1]][fam])))
        out["norm"] += float(np.sum(ww * np.einsum("nm,nm->n", psi, psi)))
        out["tt"] += float(np.sum(ww * np.einsum("nijk,nijk->n", Xt, Xt)))
        out["SS"] += float(np.sum(ww * np.einsum("nijk,nijk->n", XS, XS)))
        out["tS"] += float(np.sum(ww * np.einsum("nijk,nijk->n", Xt, XS)))
        pt, pS = parts(Xt), parts(XS)
        out["split_error"] = max(out["split_error"], float(np.max(np.abs(rebuild(*pt) - Xt))),
                                 float(np.max(np.abs(rebuild(*pS) - XS)) / (1 + np.max(np.abs(XS)))))
        for fam in FACTOR:
            a, b = _sources(fam, *pt), _sources(fam, *pS)
            direct["tt"][fam] += FACTOR[fam] * float(np.sum(ww * np.einsum("nc,nc->n", a, a)))
            direct["SS"][fam] += FACTOR[fam] * float(np.sum(ww * np.einsum("nc,nc->n", b, b)))
            direct["tS"][fam] += FACTOR[fam] * float(np.sum(ww * np.einsum("nc,nc->n", a, b)))
        for fam, basis in bases.items():
            phi, phit = primitives_at([f for _, f in basis], r1[sl], r2[sl], r[sl])
            if fam in FACTOR:
                vec["t"][fam] += _project(basis, x1, x2, phi, phit, _sources(fam, *pt), ww)
                vec["S"][fam] += _project(basis, x1, x2, phi, phit, _sources(fam, *pS), ww)
                if fam == "Po":
                    vec["psi"][fam] += _project(basis, x1, x2, phi, phit, psi, ww)
            else:                                       # the basis tensor picks its own part of the 3 x 3 source
                for name in ("w", "d", "u", "v"):
                    vec[name][fam] += _project(basis, x1, x2, phi, phit, V[name].reshape(n, 9), ww)
    out["direct"] = direct
    out["vectors"] = vec
    return out


def contraction_of(family, basis):
    """Full contraction / stored exact matrix for this basis: CONTRACTION, except for a 3P^o basis with the
    d-wave vector, whose matrices come from odd_states.py (all components summed)."""
    return 1 if family == "Po" and any(k != "1" for k, _ in basis) else CONTRACTION[family]


def closures(family, overlap, vectors, pairs, prec=512, shifted=None, weighted=None, contraction=None):
    """{pair: a G^-1 b} times the family's factor, for the named pairs of source vectors, with
    G = 2 pi^2 c (stored exact overlap); solved at `prec` bits. With `shifted` = the exact H - E S (an arb_mat)
    and `weighted` = {name: (left, right)}: also the energy-weighted sums a G^-1 (H - E) G^-1 b, which are
    <a|(H - E)|b> within the basis: sum over the pseudostates of omega_n times the two weights."""
    old = flint.ctx.prec
    flint.ctx.prec = prec
    try:
        n = overlap.nrows()
        G = flint.arb_mat(overlap)
        solved = {}
        needed = {right for _, right in pairs.values()}
        if weighted:
            needed |= {x for pair in weighted.values() for x in pair}
        for name in needed:
            solved[name] = G.solve(flint.arb_mat([[flint.arb(float(x))] for x in vectors[name]]))
        scale = FACTOR.get(family, 1.0) / (TWO_PI2 * (contraction or CONTRACTION[family]))
        out = {name: scale * float(sum(float(vectors[left][i]) * solved[right][i, 0] for i in range(n)).mid())
               for name, (left, right) in pairs.items()}
        for name, (left, right) in (weighted or {}).items():
            out[name] = scale * float((solved[left].transpose() * shifted * solved[right])[0, 0].mid())
        return out
    finally:
        flint.ctx.prec = old


def gram_check(family, basis, order=6, chunk=20000):
    """The largest relative difference between the full contraction of the overlap by quadrature and
    2 pi^2 c times the stored exact matrix, over all pairs of a (small) basis."""
    S = exact_overlap(family, basis)
    r1, r2, r, wq, *_ = qd.symmetric_rule(order)
    n = len(basis)
    G = np.zeros((n, n))
    prims = [f for _, f in basis]
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        x1, x2, _ = qd.frame(r1[sl], r2[sl], r[sl])
        phi, phit = primitives_at(prims, r1[sl], r2[sl], r[sl])
        tens = {}
        for k in {k for k, _ in basis}:
            kb, sign = PARTNER[k]
            tens[k] = (tensor_at(k, x1, x2), sign * tensor_at(kb, x1, x2))
        # B (points, components, functions)
        B = np.stack([tens[k][0] * phi[:, [i]] - tens[k][1] * phit[:, [i]] for i, (k, _) in enumerate(basis)], axis=2)
        G += np.einsum("n,nci,ncj->ij", wq[sl], B, B, optimize=True)
    exact = np.array([[float(S[i, j].p) / float(S[i, j].q) for j in range(n)] for i in range(n)])
    exact *= TWO_PI2 * CONTRACTION[family]
    scale = np.sqrt(np.outer(np.diag(exact), np.diag(exact)))
    return float(np.max(np.abs(G - exact) / scale))


def constants(tt, tS, SS, wd, wv, uv, L2=2.0):
    """(G_3, F_3, A_3) from the six numbers (el3_p_a3.py's docstring; <L^2> = 2 for a P state)."""
    return {"G3": -(3 * tt - 2 * wd) / 10 - L2 / 4, "F3": (3 * tS - 2 * wv) / 10, "A3": -(3 * SS - 2 * uv) / 10}


def closure_row(omega_state, omega, order=8, workers=1, limit=None, pairs=(("3/5", "2"), ("5/2", "5/2")),
                families=tuple(FACTOR) + EVEN, rungs=(), rung_omega=1, po_d_omega=None):
    from states import solve_state
    t0 = time.time()
    state = solve_state("2^3P", omega_state)
    bases = {fam: family_basis(fam, omega, pairs, rungs, rung_omega, po_d_omega=po_d_omega) for fam in families}
    rows = source_rows(state, bases, order=order, limit=limit)
    norm = rows["norm"]
    exact_norm = 3 * TWO_PI2 * float(state.s.mid())
    names = tuple(SYMMETRIC_PAIRS) + tuple(VECTOR_PAIRS)
    out = {"state": "2^3P", "omega_state": omega_state, "omega": omega, "order": order, "points": rows["points"],
           "pairs": [list(p) for p in pairs], "rungs": [str(k) for k in rungs], "rung_omega": rung_omega,
           "po_d_omega": po_d_omega,
           "norm_check": norm / exact_norm - 1,
           "split_error": rows["split_error"], "L2": rows["L2"] / norm,
           "total": {k: rows[k] / norm for k in names}, "families": {}}
    for fam, basis in bases.items():
        S, T, V, W = exact_components(fam, basis, workers=workers)
        which = SYMMETRIC_PAIRS if fam in FACTOR else VECTOR_PAIRS
        weighted = {"tHt": ("t", "t")} if fam in FACTOR else {"wHd": ("w", "d")}
        vectors = {name: rows["vectors"][name][fam] for name in {x for pair in which.values() for x in pair}}
        old = flint.ctx.prec
        flint.ctx.prec = 512
        try:
            shifted = flint.arb_mat(T) - 2 * flint.arb_mat(V) + flint.arb_mat(W) - state.energy * flint.arb_mat(S)
            found = closures(fam, S, vectors, which, shifted=shifted, weighted=weighted,
                             contraction=contraction_of(fam, basis))
        finally:
            flint.ctx.prec = old
        out["families"][fam] = {"N": len(basis),
                                "direct": {k: rows["direct"][k][fam] / norm for k in which},
                                "closure": {k: v / norm for k, v in found.items()}}
    if set(families) == set(FACTOR) | set(EVEN):
        total = {k: sum(f["closure"][k] for f in out["families"].values() if k in f["closure"]) for k in names}
        out["closure_total"] = total
        out["constants_direct"] = constants(*(out["total"][k] for k in ("tt", "tS", "SS", "wd", "wv", "uv")))
        out["constants_closure"] = constants(*(total[k] for k in ("tt", "tS", "SS", "wd", "wv", "uv")))
    out["seconds"] = time.time() - t0
    return out


def reference_weight(omega_state, order=8, chunk=20000):
    """The weight of the reference state itself in the 3P^o part of the sources t and S. The 3P^o family holds
    the 2^3P state, a pseudostate at omega = 0; for an exact state <psi_i|T^i[t]> and <psi_i|T^i[S]> vanish.
    Returns the two overlaps over the norm, and (20/3) times their squares beside the 3P^o parts of <t|t> and
    <S|S> (direct integrals)."""
    from states import solve_state
    state = solve_state("2^3P", omega_state)
    ev = Evaluator2(state.float_coefficients())
    r1, r2, r, wq, *_ = qd.symmetric_rule(order)
    acc = dict.fromkeys(("norm", "t", "S", "tt", "SS"), 0.0)
    for s in range(0, r1.size, chunk):
        sl = slice(s, s + chunk)
        psi, grad, hess = cartesian_derivatives(ev, "P", r1[sl], r2[sl], r[sl])
        x1, x2, _ = qd.frame(r1[sl], r2[sl], r[sl])
        dV = el3_a3.potential_gradients(x1, x2)
        n = x1.shape[0]
        Xt, XS = np.zeros((n, 3, 3, 3)), np.zeros((n, 3, 3, 3))
        for m in range(3):
            t, S, *_ = el3_a3.pieces(psi[:, m], grad[:, m], hess[:, m], x1, x2, *dV)
            Xt[:, :, :, m], XS[:, :, :, m] = t, S
        T1t, T1S = parts(Xt)[0], parts(XS)[0]
        ww = wq[sl]
        acc["norm"] += float(np.sum(ww * np.einsum("nm,nm->n", psi, psi)))
        acc["t"] += float(np.sum(ww * np.einsum("ni,ni->n", psi, T1t)))
        acc["S"] += float(np.sum(ww * np.einsum("ni,ni->n", psi, T1S)))
        acc["tt"] += float(np.sum(ww * np.einsum("ni,ni->n", T1t, T1t)))
        acc["SS"] += float(np.sum(ww * np.einsum("ni,ni->n", T1S, T1S)))
    N = acc["norm"]
    return {"omega_state": omega_state, "order": order, "points": int(r1.size),
            "overlap_t": acc["t"] / N, "overlap_S": acc["S"] / N,
            "weight_t": FACTOR["Po"] * (acc["t"] / N) ** 2, "part_tt": FACTOR["Po"] * acc["tt"] / N,
            "weight_S": FACTOR["Po"] * (acc["S"] / N) ** 2, "part_SS": FACTOR["Po"] * acc["SS"] / N}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    w = sub.add_parser("refweight")
    w.add_argument("--omega-states", type=int, nargs="+", default=[4, 6])
    w.add_argument("--order", type=int, default=8)
    w.add_argument("--out")
    c = sub.add_parser("closure")
    c.add_argument("--omega-state", type=int, default=4)
    c.add_argument("--omega", type=int, default=3)
    c.add_argument("--order", type=int, default=8)
    c.add_argument("--workers", type=int, default=1)
    c.add_argument("--rungs", nargs="*", default=[], help="steep exponents, a first look (run 16)")
    c.add_argument("--rung-omega", type=int, default=1)
    c.add_argument("--po-d-omega", type=int, default=None,
                   help="the d-wave vector 'q1' on the 3P^o rungs, a + b + c <= this (NOTES.md 24i)")
    c.add_argument("--out")
    args = ap.parse_args()
    if args.cmd == "refweight":
        rows = [reference_weight(om, args.order) for om in args.omega_states]
        print(json.dumps(rows, indent=1))
        if args.out:
            pathlib.Path(args.out).write_text(json.dumps(rows, indent=1) + "\n")
        return
    row = closure_row(args.omega_state, args.omega, args.order, args.workers, rungs=tuple(args.rungs),
                      rung_omega=args.rung_omega, po_d_omega=args.po_d_omega)
    print(json.dumps(row, indent=1))
    if args.out:
        pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        pathlib.Path(args.out).write_text(json.dumps(row, indent=1) + "\n")


if __name__ == "__main__":
    main()
