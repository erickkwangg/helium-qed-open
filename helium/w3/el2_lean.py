#!/usr/bin/env python3
"""W3 step 3 (helium 2^3S, E_L2), run 3: a lean evaluator for the source vectors of el2_helium.py.
Every number from this file is an **estimate** (double-precision quadrature).

Why. `el2_helium.source_vectors` calls H5's `second_order.basis_fields`, which builds the full gradients
(n, N, 3, 3) and the Laplacians of every 3P basis function; a_N and b_N need only scalars. Run 2 measured
1.3 s per basis function (NOTES.md section 10e), too slow for a production basis.

What a_N needs (el2_helium.py's docstring; Phi_N = r1 phi - r2 phi~, phi~ = phi with the electrons swapped,
phi = r1^a r2^b r^c exp(-alpha r1 - beta r2), r = r12, u_r = (r1 - r2)/r as vectors):

    a_N = (1/3) [-(1/2) sum_e <div_e Phi_N| lap_e psi> - (1/2) <Phi_N,i| K^ij d^j psi>] / (2 pi^2),
    b_N = (1/3) <Phi_N,i| d^i psi> / (2 pi^2),          d = d_1 + d_2.

With s1 = r1.u_r = (r1^2 + r^2 - r2^2)/(2 r), s2 = r2.u_r = (r1^2 - r2^2 - r^2)/(2 r) and
t = r1.r2 = (r1^2 + r2^2 - r^2)/2 (`divergence_forms` derives these in SymPy; nothing is typed from a paper):

    div_1 Phi = phi  [3 + a - alpha r1 + c s1/r]          - phi~ [(b/r1 - beta) t/r1 + c s2/r],
    div_2 Phi = phi  [(b/r2 - beta) t/r2 - c s1/r]        - phi~ [3 + a - alpha r2 - c s2/r],
    Phi . v   = phi (r1 . v) - phi~ (r2 . v)              for a vector field v (d psi, or K d psi).

So every sum over the points is a product of the matrices phi (n, N), phi~ (n, N) with a few point vectors
(weights times fields of psi), followed by a combination with the integers a, b, c and the exponents of each
function. The fields of psi (psi, d psi, the two Laplacians) and K are el2_helium's, unchanged.

Test (tests/test_w3_el2_lean.py): a_N, its two parts and b_N equal `el2_helium.source_vectors` on the same
rule to rounding, for a basis with every kind of function; and the two divergences against SymPy.

    python helium/w3/el2_lean.py --selftest
"""
import math
import multiprocessing
import os
import pathlib
import sys

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/checks/h5", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import el2_helium as el2  # noqa: E402
import quadrature as qd  # noqa: E402
from hessian import Evaluator2  # noqa: E402


def divergence_forms():
    """SymPy: div_1 and div_2 of Phi = r1 phi(r1, r2, r) - r2 phi(r2, r1, r) for a Hylleraas primitive, minus
    the forms of the docstring. Returns the two residuals (each must simplify to 0)."""
    import sympy as sp
    x1, y1, z1, x2, y2, z2 = X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    a, b, c = sp.symbols("a b c", integer=True, nonnegative=True)
    al, be = sp.symbols("alpha beta", positive=True)
    r1 = sp.sqrt(x1**2 + y1**2 + z1**2)
    r2 = sp.sqrt(x2**2 + y2**2 + z2**2)
    r = sp.sqrt((x1 - x2)**2 + (y1 - y2)**2 + (z1 - z2)**2)
    phi = r1**a * r2**b * r**c * sp.exp(-al * r1 - be * r2)
    phit = r2**a * r1**b * r**c * sp.exp(-al * r2 - be * r1)
    c1, c2 = (x1, y1, z1), (x2, y2, z2)
    Phi = [c1[i] * phi - c2[i] * phit for i in range(3)]
    div1 = sum(sp.diff(Phi[i], c1[i]) for i in range(3))
    div2 = sum(sp.diff(Phi[i], c2[i]) for i in range(3))
    s1 = (r1**2 + r**2 - r2**2) / (2 * r)
    s2 = (r1**2 - r2**2 - r**2) / (2 * r)
    t = (r1**2 + r2**2 - r**2) / 2
    f1 = phi * (3 + a - al * r1 + c * s1 / r) - phit * ((b / r1 - be) * t / r1 + c * s2 / r)
    f2 = phi * ((b / r2 - be) * t / r2 - c * s1 / r) - phit * (3 + a - al * r2 - c * s2 / r)
    return div1 - f1, div2 - f2


def _basis_arrays(p_basis):
    a = np.array([f.a for f in p_basis], float)
    b = np.array([f.b for f in p_basis], float)
    c = np.array([f.c for f in p_basis], float)
    al = np.array([float(f.alpha.p) / float(f.alpha.q) for f in p_basis])
    be = np.array([float(f.beta.p) / float(f.beta.q) for f in p_basis])
    return a, b, c, al, be


def _chunk_sums(ev, arrays, r1, r2, r, w):
    """The sums of one block of points: P^T F (N, 8) and Q^T F' (N, 8) for the point vectors below."""
    a, b, c, al, be = arrays
    psi, g, lap1, lap2, _ = el2.psi_fields(ev, r1, r2, r)
    kg = el2._k_apply(g, r1, r2, r)
    v1, v2, _ = qd.frame(r1, r2, r)
    s1 = (r1**2 + (r - r2) * (r + r2)) / (2 * r)
    s2 = ((r1 - r2) * (r1 + r2) - r**2) / (2 * r)
    t = (r1**2 + r2**2 - r**2) / 2
    l1, l2, lr = np.log(r1)[:, None], np.log(r2)[:, None], np.log(r)[:, None]
    R1, R2 = r1[:, None], r2[:, None]
    P = np.exp(a * l1 + b * l2 + c * lr - al * R1 - be * R2)          # phi
    Q = np.exp(a * l2 + b * l1 + c * lr - al * R2 - be * R1)          # phi with the electrons swapped
    w1, w2 = w * lap1, w * lap2
    FP = np.stack([w1, w1 * r1, w1 * s1 / r, w2 * t / r2**2, w2 * t / r2, w2 * s1 / r,
                   w * np.einsum("ni,ni->n", v1, g), w * np.einsum("ni,ni->n", v1, kg)], axis=1)
    FQ = np.stack([w1 * t / r1**2, w1 * t / r1, w1 * s2 / r, w2, w2 * r2, w2 * s2 / r,
                   w * np.einsum("ni,ni->n", v2, g), w * np.einsum("ni,ni->n", v2, kg)], axis=1)
    return P.T @ FP, Q.T @ FQ


def _combine(MP, MQ, arrays):
    """a_p3, a_K, b (before the factors 1/3 and 1/(2 pi^2)) from the summed moments."""
    a, b, c, al, be = arrays
    # sum w [lap1 div1 + lap2 div2]
    p_part = (3 + a) * MP[:, 0] - al * MP[:, 1] + c * MP[:, 2] + b * MP[:, 3] - be * MP[:, 4] - c * MP[:, 5]
    q_part = b * MQ[:, 0] - be * MQ[:, 1] + c * MQ[:, 2] + (3 + a) * MQ[:, 3] - al * MQ[:, 4] - c * MQ[:, 5]
    a_p3 = -0.5 * (p_part - q_part)
    a_k = -0.5 * (MP[:, 7] - MQ[:, 7])
    bq = MP[:, 6] - MQ[:, 6]
    return a_p3, a_k, bq


_W = {}


def _worker(span):
    ev, arrays, rule, chunk = _W["ev"], _W["arrays"], _W["rule"], _W["chunk"]
    r1, r2, r, w = rule
    N = arrays[0].size
    MP, MQ = np.zeros((N, 8)), np.zeros((N, 8))
    for s in range(span[0], span[1], chunk):
        sl = slice(s, min(s + chunk, span[1]))
        p, q = _chunk_sums(ev, arrays, r1[sl], r2[sl], r[sl], w[sl])
        MP += p
        MQ += q
    return MP, MQ


def lean_source_vectors(state, p_basis, rule, chunk=2000, workers=1):
    """a_N, its two parts and the quadrature b_N of el2_helium.source_vectors, for an S state.
    rule: (r1, r2, r12, w) as el2_helium.steep_rule or quadrature.symmetric_rule(n)[:4] returns."""
    r1, r2, r, w = rule[:4]
    arrays = _basis_arrays(p_basis)
    _W.update(ev=Evaluator2(state.float_coefficients()), arrays=arrays, rule=(r1, r2, r, w), chunk=chunk)
    n = r1.size
    if workers <= 1:
        MP, MQ = _worker((0, n))
    else:
        # contiguous spans; each worker sums its own points, so the result does not depend on the number of
        # workers beyond the order of the additions
        edges = np.linspace(0, n, 4 * workers + 1).astype(int)
        spans = [(int(lo), int(hi)) for lo, hi in zip(edges[:-1], edges[1:])]
        os.environ.setdefault("OMP_NUM_THREADS", "1")
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_worker, spans)
        MP = sum(p for p, _ in parts)
        MQ = sum(q for _, q in parts)
    a_p3, a_k, bq = _combine(MP, MQ, arrays)
    scale = 1 / (3 * 2 * math.pi**2)
    return {"a": (a_p3 + a_k) * scale, "b": bq * scale, "a_p3": a_p3 * scale, "a_K": a_k * scale,
            "points": int(n)}


def selftest():
    import time
    from pstate import pstate_set
    from states import solve_state
    res = [__import__("sympy").simplify(e) for e in divergence_forms()]
    print("SymPy residuals of the two divergences:", res)
    st = solve_state("2^3S", 4)
    pb = pstate_set(2, "5/2", "4/5") + pstate_set(2, "4/5", "5/2") + pstate_set(1, "40", "4/5")
    rule = el2.steep_rule(6, [0.01, 0.02, 0.05])
    t = time.time()
    ref = el2.source_vectors(st, pb, n=6, rule=rule)
    t1 = time.time() - t
    t = time.time()
    new = lean_source_vectors(st, pb, rule)
    t2 = time.time() - t
    for k in ("a", "b", "a_p3", "a_K"):
        d = float(np.max(np.abs(new[k] - ref[k])) / np.max(np.abs(ref[k])))
        print(f"{k:5s} lean against el2_helium.source_vectors: largest difference / largest entry = {d:.1e}")
    print(f"{len(pb)} functions, {rule[0].size} points: {t1:.1f} s (el2_helium) against {t2:.1f} s (lean)")


if __name__ == "__main__":
    if "--selftest" in sys.argv:
        selftest()
