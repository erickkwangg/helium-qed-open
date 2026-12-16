"""R3c: P06's explicit H'_A psi (arXiv:physics/0610122v3, eq. label `11`) as one function, for a triplet S state.

h = -(1/2)(E - V)^2 psi - (1/2) p1^i (delta^ij/r + r^i r^j/r^3) p2^j psi + (1/4) lap1 lap2 psi
    - (Z/4)(r1/r1^3).grad1 psi - (Z/4)(r2/r2^3).grad2 psi          (second Z term read as electron 2)

with p1 O p2 psi = -O^ij d1i d2j psi (O is divergence-free away from r = 0). lap1 lap2 psi is
derived here in SymPy for a generic psi(r1, r2, r): lap2 psi = psi_22 + psi_rr - 2 c2 psi_2r
+ 2 psi_2/r2 + 2 psi_r/r with c2 = (r1^2 - r2^2 - r^2)/(2 r2 r), and lap1 G = G_11 + G_rr
+ 2 c1 G_1r + 2 G_1/r1 + 2 G_r/r with c1 = (r1^2 - r2^2 + r^2)/(2 r1 r) (the chain rule for a
function of the three distances; the same formulas are used, and tested, in ops.py / run_ea.py).

Status (end of R3c run 1): written and run, not yet validated beyond <psi|h> ~ E^(4); see NOTES.md
section 4 before using a number from it.
"""
import math
from functools import lru_cache
from math import comb

import numpy as np
import sympy as sp

import ops

MULTI = [(i, j, k) for i in range(5) for j in range(5) for k in range(5) if i + j + k <= 4]


@lru_cache(maxsize=1)
def lap1lap2_function():
    r1, r2, r = sp.symbols("r1 r2 r", positive=True)
    f = sp.Function("psi")(r1, r2, r)
    c1 = (r1 ** 2 - r2 ** 2 + r ** 2) / (2 * r1 * r)
    c2 = (r1 ** 2 - r2 ** 2 - r ** 2) / (2 * r2 * r)
    G = (sp.diff(f, r2, 2) + sp.diff(f, r, 2) - 2 * c2 * sp.diff(f, r2, r)
         + 2 * sp.diff(f, r2) / r2 + 2 * sp.diff(f, r) / r)
    L = (sp.diff(G, r1, 2) + sp.diff(G, r, 2) + 2 * c1 * sp.diff(G, r1, r)
         + 2 * sp.diff(G, r1) / r1 + 2 * sp.diff(G, r) / r)
    syms = {}
    for (i, j, k) in MULTI:
        s = sp.Symbol(f"d{i}{j}{k}")
        args = []
        if i:
            args.append((r1, i))
        if j:
            args.append((r2, j))
        if k:
            args.append((r, k))
        d = sp.Derivative(f, *args) if args else f
        syms[s] = d
    rev = {v: k for k, v in syms.items()}
    # replace derivatives, highest order first
    items = sorted(rev.items(), key=lambda kv: -(sum(n for _, n in kv[0].variable_count) if
                                                   isinstance(kv[0], sp.Derivative) else 0))
    expr = sp.expand(L)
    for d, s in items:
        if isinstance(d, sp.Derivative):
            expr = expr.subs(d, s)
    expr = expr.subs(f, sp.Symbol("d000"))
    args = [r1, r2, r] + [sp.Symbol(f"d{i}{j}{k}") for (i, j, k) in MULTI]
    return sp.lambdify(args, expr, "numpy")


def F_partials_general(state, r1, r2, r):
    """All partials of F up to total order 4: dict (i, j, k) -> array."""
    out = {m: np.zeros_like(r1) for m in MULTI}
    for al, be, C in state["groups"]:
        # derivative tensors of the polynomial part
        cache = {}

        def dpoly(i, j, k):
            if (i, j, k) not in cache:
                T = C
                for _ in range(i):
                    T = ops._dtensor(T, 0)
                for _ in range(j):
                    T = ops._dtensor(T, 1)
                for _ in range(k):
                    T = ops._dtensor(T, 2)
                cache[(i, j, k)] = T
            return cache[(i, j, k)]
        keys = MULTI
        P = dict(zip(keys, ops._poly_eval(np.stack([dpoly(*m) for m in keys]), r1, r2, r)))
        E = np.exp(-al * r1 - be * r2)
        for (i, j, k) in MULTI:
            acc = np.zeros_like(r1)
            for i2 in range(i + 1):
                for j2 in range(j + 1):
                    coef = comb(i, i2) * comb(j, j2) * (-al) ** (i - i2) * (-be) ** (j - j2)
                    acc = acc + coef * P[(i2, j2, k)]
            out[(i, j, k)] += E * acc
    return out


def psi_partials_general(state, r1, r2, r):
    A = F_partials_general(state, r1, r2, r)
    B = F_partials_general(state, r2, r1, r)
    return {(i, j, k): A[(i, j, k)] - B[(j, i, k)] for (i, j, k) in MULTI}


def h_values(state, r1, r2, r, Z=2.0):
    """h = H'_A psi (P06 eq. label 11) at the points; psi normalized."""
    d = psi_partials_general(state, r1, r2, r)
    nrm = 1.0 / math.sqrt(state["norm"])
    L = lap1lap2_function()(r1, r2, r, *[d[m] for m in MULTI])
    p = {"0": d[(0, 0, 0)], "1": d[(1, 0, 0)], "2": d[(0, 1, 0)], "r": d[(0, 0, 1)],
         "11": d[(2, 0, 0)], "22": d[(0, 2, 0)], "rr": d[(0, 0, 2)], "12": d[(1, 1, 0)],
         "1r": d[(1, 0, 1)], "2r": d[(0, 1, 1)]}
    psi, g, H, v1, v2, vr = ops.cartesian(p, r1, r2, r)
    A = H[:, 0:3, 3:6]
    n = vr / r[:, None]
    trA = A[:, 0, 0] + A[:, 1, 1] + A[:, 2, 2]
    nAn = np.einsum("mi,mij,mj->m", n, A, n)
    E = state["E"]
    V = -Z / r1 - Z / r2 + 1 / r
    c1 = (r1 * r1 - r2 * r2 + r * r) / (2 * r1 * r)
    c2 = (r1 * r1 - r2 * r2 - r * r) / (2 * r2 * r)
    h = (-0.5 * (E - V) ** 2 * psi + 0.5 * (trA + nAn) / r + 0.25 * L
         - Z / 4 * ((p["1"] + c1 * p["r"]) / r1 ** 2 + (p["2"] - c2 * p["r"]) / r2 ** 2))
    return h * nrm
