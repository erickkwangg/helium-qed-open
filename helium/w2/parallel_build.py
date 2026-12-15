"""Task R3 (W2), run 4: the exact matrices of run_bethe_log.py, built on several cores.

    S, T, V, W = parallel_build.components_p(p_basis, workers=4)
    G = parallel_build.gradient_matrix(p_basis, s_basis, workers=4)

The entries are the same exact rationals as pstate.build_components_p and bethe_log.gradient_matrix
return: the same element classes are called, and only the loop over the rows is split among worker
processes. So the result does not depend on the number of workers; tests/test_w2_r3.py checks
equality with the serial builders on a small basis.

Why: in the product-rung bases of NOTES.md sections 8 and 9 the exact integrals take as long as the
spectrum step, and they are independent row by row. The rows are handed out in groups that share
the exponent pair (alpha, beta), so that the integral table of a pair of exponent pairs is built
in one worker only. Workers are forked, so they inherit the bases and the compiled kernels; each
returns its rows as pairs of Python integers (numerator, denominator).
"""
import multiprocessing

import flint

from bethe_log import _GradElements
from pstate import _PElements

_STATE = {}


def row_groups(basis):
    """[(start, stop)]: maximal runs of consecutive functions with the same exponent pair."""
    out, start = [], 0
    for i in range(1, len(basis) + 1):
        if i == len(basis) or (basis[i].alpha, basis[i].beta) != (basis[start].alpha, basis[start].beta):
            out.append((start, i))
            start = i
    return out


def _pq(x):
    return int(x.p), int(x.q)


def _rows_p(span):
    basis, el = _STATE["p"], _STATE["pel"]
    el.tables.clear()                       # a group's tables are not needed by the next group
    out = []
    for i in range(*span):
        f, row = basis[i], []
        for j in range(i, len(basis)):
            g = basis[j]
            d = el.pair(f, g, "direct")
            e = el.pair(f, g.swapped(), "exchange")
            row.append(tuple(_pq(x - y) for x, y in zip(d, e)))
        out.append((i, row))
    return out


def _rows_g(span):
    p_basis, s_basis, el = _STATE["p"], _STATE["s"], _STATE["gel"]
    el.tables.clear()
    out = []
    for i in range(*span):
        g = p_basis[i]
        out.append((i, [_pq(el.kernel(g, f) - el.kernel(g, f.swapped())) for f in s_basis]))
    return out


def _run(function, spans, workers):
    """The row lists of all spans, from a pool of forked workers (or in this process if workers < 2)."""
    if workers < 2:
        for span in spans:
            yield from function(span)
        return
    ctx = multiprocessing.get_context("fork")
    with ctx.Pool(workers) as pool:
        for rows in pool.imap_unordered(function, spans):
            yield from rows


def components_p(basis, workers=1):
    """(S, T, V, W) as fmpq_mat, equal to pstate.build_components_p(basis)."""
    _STATE.clear()
    _STATE.update({"p": basis, "pel": _PElements(max(f.a + f.b + f.c for f in basis))})
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    try:
        for i, row in _run(_rows_p, row_groups(basis), workers):
            for offset, entry in enumerate(row):
                j = i + offset
                for M, (p, q) in zip(mats, entry):
                    M[i, j] = M[j, i] = flint.fmpq(p, q)
    finally:
        _STATE.clear()
    return mats


def gradient_matrix(p_basis, s_basis, workers=1):
    """Exact G as fmpq_mat, equal to bethe_log.gradient_matrix(p_basis, s_basis)."""
    top = max(f.a + f.b + f.c for f in p_basis) + max(f.a + f.b + f.c for f in s_basis)
    _STATE.clear()
    _STATE.update({"p": p_basis, "s": s_basis, "gel": _GradElements(top + 10)})
    G = flint.fmpq_mat(len(p_basis), len(s_basis))
    try:
        for i, row in _run(_rows_g, row_groups(p_basis), workers):
            for j, (p, q) in enumerate(row):
                G[i, j] = flint.fmpq(p, q)
    finally:
        _STATE.clear()
    return G
