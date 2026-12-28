#!/usr/bin/env python3
"""W3b run 1 (2026-12-28; EXPLORATORY under D-007): exact matrices on exchange-SYMMETRIC odd P functions, the
first brick of W3b's items 1 and 2 (NOTES.md 37a, 37g). No value of E_L is formed here.

Why. The label-resolved "cross" part of P_L2 and P_L3 of a triplet state needs the resolvent G_+ on functions
of the other exchange symmetry (NOTES.md 37a):
    cross = (1/2) <D psi|G_-|d psi> - (1/2) <D^- psi|G_+|d^- psi>,     D^- = D_1 - D_2,  d^- = d_1 - d_2.
For 2^3S the functions that d^- psi lives on are 1P^o-like,
    Phi+_m = r1_m phi(r1, r2, r12) + r2_m phi(r2, r1, r12),     phi = r1^a r2^b r12^c exp(-alpha r1 - beta r2),
the functions of pstate.py with the sign of the exchange term turned. For an exchange-symmetric operator O
    <Phi+_f|O|Phi+_g> = 2 [<z1 phi_f|O|z1 phi_g> + <z1 phi_f|O|z2 phi_g'>]      (g' = g with the electrons swapped),
so every entry is pstate._PElements' "direct" element PLUS its "exchange" element, where pstate.build_components_p
and parallel_build._rows_p take the difference. Nothing else differs: the same element classes are called, the
same common factor is dropped (the norm of one component of Psi = sum x_f Phi+_f is 2 pi^2 x^T S x), and
H = T - Z V + W.

    S, T, V, W = sym_p.components_p_plus(basis, workers=4)

Tests (tests/test_w3b_sym_p.py; no published number in them): the overlap and the two potentials against a
quadrature of the Cartesian functions; the serial and the parallel builders agree entry by entry; with the sign
-1 the builder is pstate.build_components_p; the lowest eigenvalue of H on a small basis falls as the basis
grows, lies above our own E(2^3P) and below the He+(1s) threshold -2.

NOT here yet (the next bricks, NOTES.md section 39): the source vectors <Phi+|d^- psi> and <Phi+|D^- psi> by
quadrature (el2_lean's evaluator with the two electrons' terms subtracted), a family of such functions for
the response, and the rows.
"""
import pathlib
import sys

import flint

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import parallel_build  # noqa: E402
from pstate import _PElements  # noqa: E402

_SIGN = {"value": 1}


def _rows(span):
    """parallel_build._rows_p with the exchange element added with the sign _SIGN (+1: symmetric functions)."""
    basis, el = parallel_build._STATE["p"], parallel_build._STATE["pel"]
    sign = _SIGN["value"]
    el.tables.clear()
    out = []
    for i in range(*span):
        f, row = basis[i], []
        for j in range(i, len(basis)):
            g = basis[j]
            d = el.pair(f, g, "direct")
            e = el.pair(f, g.swapped(), "exchange")
            row.append(tuple(parallel_build._pq(x + sign * y) for x, y in zip(d, e)))
        out.append((i, row))
    return out


def components_p_signed(basis, sign, workers=1):
    """(S, T, V, W) as fmpq_mat on Phi_m = r1_m phi + sign r2_m phi~ (sign = -1: pstate.build_components_p)."""
    if sign not in (1, -1):
        raise ValueError("sign must be +1 or -1")
    state = parallel_build._STATE
    state.clear()
    state.update({"p": basis, "pel": _PElements(max(f.a + f.b + f.c for f in basis))})
    _SIGN["value"] = sign
    n = len(basis)
    mats = tuple(flint.fmpq_mat(n, n) for _ in range(4))
    try:
        for i, row in parallel_build._run(_rows, parallel_build.row_groups(basis), workers):
            for offset, entry in enumerate(row):
                j = i + offset
                for M, (p, q) in zip(mats, entry):
                    M[i, j] = M[j, i] = flint.fmpq(p, q)
    finally:
        state.clear()
        _SIGN["value"] = 1
    return mats


def components_p_plus(basis, workers=1):
    """(S, T, V, W) on the exchange-symmetric functions Phi+ of the docstring."""
    return components_p_signed(basis, 1, workers)
