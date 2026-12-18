"""R3c (blind checker), run 30: the source of E_i's derivative (NOTES.md 8bp, 8bq; step (2) of 8bo), PYP16 = arXiv:1610.04060v1.

By 8bp (derive_ei_7c.py), d/dlambda (H_R^lambda phi_lambda) = D62 phi + R phi1, with
  D62 phi = PYP16's eq. label `62` on phi (the S form proved in derive_ei.py; k = <P^2/2> = d_M E), and
  R phi1  = the expression `61` (P06's `11`, p06form.h_values) on phi1 = G'(P^2/2 - k) phi, with phi's E and normalization.
So b1_i = <chi_i| D62 phi + R phi1> on E'_A's response basis, by the quadrature and long-double integration of
ea_p06c.b_vectors (only the function h changes).

  d62_values(state, r1, r2, r, k)      D62 phi at the points (phi normalized by state["norm"])
  state1_from(state, x1)                the ops-style state of phi1 (coefficients x1 on phi's primitives, phi's E and norm)
  h1_values(state, state1, r1, r2, r, k)
  b_vectors(state, prims, quad, which="h1", state1=None, k=None)     b1 ("h1"), or E'_A's b ("h", the plumbing check)
  kphi_values(state, r1, r2, r, k)      g = (P^2/2 - k) phi at the points (no delta term: phi has only cusps)
  bl_vectors(state, prims, quad, gfun, parts=1)  <chi_i| L0 g>, L0 = (T + E - V)/2 + 2Q (8bp), for the other reading of 7c:
                                        E_i(`59` in the middle) - E_i(`61`) = 2<H_R G' L0 (P^2/2 - d_M E) phi> = 2 b_L^T c.
                                        T in hermitian form, -(1/4) Int (lap1 + lap2) chi_i g: g ~ 1/r1 at a nucleus, so a
                                        pointwise T g would miss its delta term; chi_i is in T's domain, so the form is exact.
  b_all(state, state1, prims, quad, k, parts)   b, b1 and b_L in one pass (the basis values once per chunk), the chunk ranges
                                        split over `parts` processes; equal to the three serial functions within rounding of the
                                        order of summation (tested).

Tests: tests/test_r3c_ei_source.py (D62 against derive_ei_7c's Cartesian form of `62` on a made-up state; the plumbing;
bl_vectors and kphi_values against exact matrices).
No helium number here.
"""
import math
import os
import sys
from functools import lru_cache

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "..", "wavefunctions"))

import derive_ei  # noqa: E402
import derive_pe as dp  # noqa: E402
import ops  # noqa: E402
import p06form  # noqa: E402
import run_ea  # noqa: E402

DT = np.longdouble
D62_KEYS = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (2, 0, 0), (0, 2, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1), (0, 0, 2)]


@lru_cache(maxsize=1)
def d62_function():
    """derive_ei.s_form() with the three distances as plain symbols, lambdified."""
    r1, r2, r = sp.symbols("r1 r2 r", positive=True)
    saved = dp.D
    try:
        dp.D = [r1, r2, r]
        expr = derive_ei.s_form()
    finally:
        dp.D = saved
    if expr.free_symbols & set(dp.X):
        raise RuntimeError("Cartesian symbols left in the S form")
    unused = {s for s in expr.free_symbols if derive_pe_name(s) and tuple(int(ch) for ch in s.name[1:]) not in D62_KEYS}
    if unused:
        raise RuntimeError(f"partials outside D62_KEYS: {unused}")
    args = [r1, r2, r, derive_ei.Z, derive_ei.E, derive_ei.PM] + [dp.d(*m) for m in D62_KEYS]
    return sp.lambdify(args, expr, "numpy")


def derive_pe_name(s):
    return isinstance(s, sp.Symbol) and len(s.name) == 4 and s.name[0] == "d" and s.name[1:].isdigit()


def d62_values(state, r1, r2, r, k, Z=2.0):
    d = p06form.psi_partials_general(state, r1, r2, r)
    nrm = 1.0 / math.sqrt(state["norm"])
    return nrm * d62_function()(r1, r2, r, Z, state["E"], k, *[d[m] for m in D62_KEYS])


def state1_from(state, x1):
    """phi1 = x1 on phi's primitives, with phi's energy and normalization (x1 is relative to phi's unnormalized x)."""
    groups = {}
    omega = state["omega"]
    for (a, b, c, al, be), v in zip(state["prims"], x1):
        key = (al, be)
        if key not in groups:
            groups[key] = np.zeros((omega + 1, omega + 1, omega + 1))
        groups[key][a, b, c] += float(v)
    return {"groups": [(ops._frac(al), ops._frac(be), C) for (al, be), C in groups.items()],
            "E": state["E"], "norm": state["norm"], "omega": omega, "prims": state["prims"]}


def h1_values(state, state1, r1, r2, r, k, Z=2.0):
    return d62_values(state, r1, r2, r, k, Z) + p06form.h_values(state1, r1, r2, r, Z)


def b_vectors(state, prims, quad, which="h1", state1=None, k=None, chunk=1500, Z=2.0):
    """<chi_i|h> on the primitives prims (antisymmetrized), h = h1 or E'_A's h; ea_p06c.b_vectors' integration."""
    run_ea.DT = DT
    N = len(prims)
    idx, sg, a, bb, c, al, be = run_ea.prim_arrays(prims)
    r1q, r2q, rq, wq = quad
    b = np.zeros(N, dtype=DT)
    for order in (0, 1):
        A1, A2 = (r1q, r2q) if order == 0 else (r2q, r1q)
        for s in range(0, len(wq), chunk):
            sl = slice(s, s + chunk)
            r1, r2, r, w = A1[sl], A2[sl], rq[sl], wq[sl]
            if which == "h1":
                h = h1_values(state, state1, r1, r2, r, k, Z)
            elif which == "h":
                h = p06form.h_values(state, r1, r2, r, Z)
            else:
                raise ValueError(which)
            x1, x2, x3 = (np.asarray(v, dtype=DT) for v in (r1, r2, r))
            f = sg[:, None] * np.exp(a[:, None] * np.log(x1) + bb[:, None] * np.log(x2) + c[:, None] * np.log(x3)
                                     - al[:, None] * x1 - be[:, None] * x2)
            f = f[0::2] + f[1::2]
            b += f @ (np.asarray(w, dtype=DT) * np.asarray(h, dtype=DT))
    return b


def kphi_values(state, r1, r2, r, k):
    """g = (P^2/2 - k) phi = -(1/2)(grad1 + grad2)^2 phi - k phi at the points (phi normalized; derive_ei's identity (1))."""
    p = ops.psi_partials(state, r1, r2, r)
    c12 = (r1 * r1 + r2 * r2 - r * r) / (2 * r1 * r2)
    sq = p["11"] + p["22"] + 2 * p["1"] / r1 + 2 * p["2"] / r2 + 2 * c12 * p["12"]
    return (-0.5 * sq - k * p["0"]) / math.sqrt(state["norm"])


def _bl_range(state, prims, quad, gfun, chunk, Z, lo, hi):
    """<chi_i| L0 g> summed over the chunks [lo, hi) of both orderings (bl_vectors' arithmetic)."""
    run_ea.DT = DT
    N = len(prims)
    P = run_ea.prim_arrays(prims)
    E = DT(state["E_str"]) if "E_str" in state else DT(state["E"])
    r1q, r2q, rq, wq = quad
    b = np.zeros(N, dtype=DT)
    M = len(wq)
    for order in (0, 1):
        A1, A2 = (r1q, r2q) if order == 0 else (r2q, r1q)
        for s in range(lo * chunk, min(hi * chunk, M), chunk):
            sl = slice(s, s + chunk)
            r1, r2, r, w = A1[sl], A2[sl], rq[sl], wq[sl]
            g = np.asarray(gfun(r1, r2, r), dtype=DT)
            x1, x2, x3 = (np.asarray(v, dtype=DT) for v in (r1, r2, r))
            f, _, _, _, lap1, lap2 = run_ea.basis_scalars(P, N, x1, x2, x3)
            V = -DT(Z) / x1 - DT(Z) / x2 + 1 / x3
            Qv = -DT(Z) / 4 * (1 / x1 + 1 / x2) + 1 / (2 * x3)
            wg = np.asarray(w, dtype=DT) * g
            b += (-(lap1 + lap2) / 4) @ wg + f @ (((E - V) / 2 + 2 * Qv) * wg)
    return b


_BL_JOB = None          # (state, prims, quad, gfun, chunk, Z), set before the fork so the workers inherit gfun


def _bl_worker(lohi):
    return _bl_range(*_BL_JOB, *lohi)


def bl_vectors(state, prims, quad, gfun, chunk=1500, Z=2.0, parts=1):
    """<chi_i| L0 g> on the primitives prims, L0 = (T + E - V)/2 + 2Q, T in hermitian form; long double.
    parts > 1 (run 34): the chunk ranges split over `parts` processes (fork; gfun is inherited, not pickled); equal to
    parts = 1 up to the order of summation (tested)."""
    nch = -(-len(quad[3]) // chunk)
    if parts == 1:
        return _bl_range(state, prims, quad, gfun, chunk, Z, 0, nch)
    import multiprocessing as mp
    global _BL_JOB
    _BL_JOB = (state, prims, quad, gfun, chunk, Z)
    edges = [round(i * nch / parts) for i in range(parts + 1)]
    try:
        with mp.get_context("fork").Pool(parts) as pool:
            res = pool.map(_bl_worker, [(edges[i], edges[i + 1]) for i in range(parts)])
    finally:
        _BL_JOB = None
    tot = np.zeros_like(res[0])
    for r in res:
        tot += r
    return tot


def _b_all_range(args):
    state, state1, prims, quad, k, lo, hi, chunk, Z, with_bl = args
    run_ea.DT = DT
    N = len(prims)
    P = run_ea.prim_arrays(prims)
    idx, sg, a, bb, c, al, be = P
    E = DT(state["E_str"]) if "E_str" in state else DT(state["E"])
    r1q, r2q, rq, wq = quad
    out = np.zeros((3, N), dtype=DT)
    M = len(wq)
    for order in (0, 1):
        A1, A2 = (r1q, r2q) if order == 0 else (r2q, r1q)
        for s in range(lo * chunk, min(hi * chunk, M), chunk):
            sl = slice(s, s + chunk)
            r1, r2, r, w = A1[sl], A2[sl], rq[sl], wq[sl]
            h = np.asarray(p06form.h_values(state, r1, r2, r, Z), dtype=DT)
            h1 = np.asarray(h1_values(state, state1, r1, r2, r, k, Z), dtype=DT)
            x1, x2, x3 = (np.asarray(v, dtype=DT) for v in (r1, r2, r))
            wl = np.asarray(w, dtype=DT)
            if with_bl:
                g = np.asarray(kphi_values(state, r1, r2, r, k), dtype=DT)
                f, _, _, _, lap1, lap2 = run_ea.basis_scalars(P, N, x1, x2, x3)
                V = -DT(Z) / x1 - DT(Z) / x2 + 1 / x3
                Qv = -DT(Z) / 4 * (1 / x1 + 1 / x2) + 1 / (2 * x3)
                out[2] += (-(lap1 + lap2) / 4) @ (wl * g) + f @ (((E - V) / 2 + 2 * Qv) * wl * g)
            else:            # values only (b_vectors' arithmetic), a quarter of the cost; b_L stays zero
                f = sg[:, None] * np.exp(a[:, None] * np.log(x1) + bb[:, None] * np.log(x2) + c[:, None] * np.log(x3)
                                         - al[:, None] * x1 - be[:, None] * x2)
                f = f[0::2] + f[1::2]
            out[0] += f @ (wl * h)
            out[1] += f @ (wl * h1)
    return out


def b_all(state, state1, prims, quad, k, parts=4, chunk=1500, Z=2.0, with_bl=True, lo=0, hi=None):
    """(b, b1, b_L) on prims in one pass per chunk; the chunk ranges [lo, hi) split over `parts` processes (fork).
    with_bl=False: b and b1 from the basis values alone (b_L returned as zeros); lo, hi: a part of the chunks, for stores
    split over runs (the parts' vectors add up to the whole)."""
    import multiprocessing as mp
    p06form.lap1lap2_function()          # the SymPy forms once, before the fork, so the workers inherit them
    d62_function()
    nch = -(-len(quad[3]) // chunk) if hi is None else hi
    edges = [lo + round(i * (nch - lo) / parts) for i in range(parts + 1)]
    jobs = [(state, state1, prims, quad, k, edges[i], edges[i + 1], chunk, Z, with_bl) for i in range(parts)]
    if parts == 1:
        res = [_b_all_range(jobs[0])]
    else:
        with mp.get_context("fork").Pool(parts) as pool:
            res = pool.map(_b_all_range, jobs)
    tot = np.zeros_like(res[0])
    for r in res:
        tot += r
    return tot[0], tot[1], tot[2]
