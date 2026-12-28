"""W3b run 1 (exploratory): tests of helium/w3/sym_p.py, the exact matrices on exchange-symmetric odd P
functions Phi+_m = r1_m phi + r2_m phi~ (the first brick of W3b's items 1 and 2). No published number is used:
the references are a quadrature of the Cartesian functions, pstate.py's own builder, and our own E(2^3P)."""
import math
import pathlib
import sys
from fractions import Fraction

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
for sub in ("helium/w3", "helium/wavefunctions", "helium/w2"):
    sys.path.insert(0, str(ROOT / sub))
import quadrature as qd  # noqa: E402
import sym_p  # noqa: E402
from pstate import build_components_p, pstate_set  # noqa: E402
from solver import lowest_eigenvalue  # noqa: E402


def small_basis():
    """Every kind of function: both orders of an exponent pair, equal exponents, powers of r12."""
    return pstate_set(1, "5/2", "4/5") + pstate_set(1, "4/5", "5/2") + pstate_set(1, "2", "2")


def _f(x):
    return float(x.p) / float(x.q)


def quadrature_matrices(basis, sign, n=6):
    """S, V (1/r1 + 1/r2) and W (1/r12) on Phi_m = r1_m phi + sign r2_m phi~ by quadrature of the Cartesian
    functions in the body frame, summed over m and divided by 3 and by the dropped factor 2 pi^2."""
    r1, r2, r, w, *_ = qd.symmetric_rule(n)
    v1, v2, _ = qd.frame(r1, r2, r)
    cols = []
    for f in basis:
        al, be = _f(f.alpha), _f(f.beta)
        phi = r1**f.a * r2**f.b * r**f.c * np.exp(-al * r1 - be * r2)
        phit = r2**f.a * r1**f.b * r**f.c * np.exp(-al * r2 - be * r1)
        cols.append(v1 * phi[:, None] + sign * v2 * phit[:, None])
    F = np.stack(cols, axis=0)                                  # (N, n, 3)
    scale = 1 / (3 * 2 * math.pi**2)
    out = []
    for weight in (w, w * (1 / r1 + 1 / r2), w / r):
        out.append(np.einsum("ani,bni,n->ab", F, F, weight) * scale)
    return out


def _to_float(M):
    return np.array([[_f(M[i, j]) for j in range(M.ncols())] for i in range(M.nrows())])


@pytest.mark.parametrize("sign", [1, -1])
def test_overlap_and_potentials_against_a_quadrature_of_the_cartesian_functions(sign):
    basis = small_basis()
    S, T, V, W = sym_p.components_p_signed(basis, sign)
    for exact, quad in zip((S, V, W), quadrature_matrices(basis, sign)):
        e = _to_float(exact)
        scale = np.sqrt(np.outer(np.diag(e), np.diag(e)))
        assert np.max(np.abs(e - quad) / scale) < 2e-5


def test_sign_minus_is_pstates_builder_and_workers_do_not_matter():
    basis = small_basis()
    ref = build_components_p(basis)
    minus = sym_p.components_p_signed(basis, -1)
    plus1, plus2 = sym_p.components_p_plus(basis), sym_p.components_p_plus(basis, workers=2)
    n = len(basis)
    for k in range(4):
        assert all(minus[k][i, j] == ref[k][i, j] for i in range(n) for j in range(n))
        assert all(plus1[k][i, j] == plus2[k][i, j] for i in range(n) for j in range(n))
        assert all(plus1[k][i, j] == plus1[k][j, i] for i in range(n) for j in range(n))
    # direct = (plus + minus)/2 and exchange = (plus - minus)/2 are both non-trivial
    assert any(plus1[0][i, j] != minus[0][i, j] for i in range(n) for j in range(n))
    with pytest.raises(ValueError):
        sym_p.components_p_signed(basis, 0)


def test_lowest_symmetric_p_level_is_bound_and_above_the_triplet():
    """H = T - 2 V + W on the symmetric functions of a small double basis: the lowest eigenvalue falls as the
    basis grows (variational), lies below the He+(1s) threshold -2 and above our own E(2^3P)."""
    import json
    e3p = min(float(r["E"]) for r in json.loads(
        (ROOT / "helium/checks/h5/results_h5_23P.json").read_text())["runs"])
    energies = []
    for omega in (2, 3):
        basis = pstate_set(omega, "3/5", "2") + pstate_set(omega, "2", "3/5")
        S, T, V, W = sym_p.components_p_plus(basis)
        E, _ = lowest_eigenvalue(T - 2 * V + W, S, Fraction(-212, 100))
        energies.append(float(E.mid()))
    assert energies[1] < energies[0] < -2.0
    assert energies[1] > e3p
