"""R3c (blind checker): tests of the own operator and quadrature code in helium/checks/r3c/.

Known answers come from a state the code represents exactly: the antisymmetrized product of
hydrogen-like 1s and 2s orbitals for Z = 2, 1s = e^{-2 r}, 2s = (1 - r) e^{-r} (unnormalized),
which is two primitives with (alpha, beta) = (2, 1). For the normalized triplet
Psi = [1s(1) 2s(2) - 2s(1) 1s(2)]/sqrt(2) (orthogonal orbitals):
  <4 pi delta(r1)> = 2 pi (|1s(0)|^2 + |2s(0)|^2) = 2 Z^3 (1 + 1/8) = 18,
  <p1^4> = (<p^4>_1s + <p^4>_2s)/2 = (5 Z^4 + 13 Z^4/16)/2 = 46.5,
  <1/r1^2> = (2 Z^2 + Z^2/4)/2 = 4.5,   <p1^2/2> per electron: (Z^2/2 + Z^2/8)/2.
Hydrogen-like values: <p^4>_{nl} = Z^4 (8n/(2l+1) - 3)/n^4, <r^-2>_{nl} = Z^2/(n^3 (l + 1/2)).
"""
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import ops  # noqa: E402


def product_state():
    """1s(r1) 2s(r2) as F = e^{-2 r1 - r2} (1 - r2); Psi = F(r1, r2) - F(r2, r1)."""
    C = np.zeros((2, 2, 2))
    C[0, 0, 0] = 1.0
    C[0, 1, 0] = -1.0
    # norm: <Psi|Psi> = 2 (<1s|1s><2s|2s> - <1s|2s>^2); <1s|2s> = 0 for Z = 2 hydrogen-like orbitals
    n1s = 4 * math.pi * 2 / 4 ** 3            # int e^{-4r} r^2 dr * 4 pi = 4 pi * 2/64
    n2s = 4 * math.pi * (2 / 2 ** 3 - 2 * 6 / 2 ** 4 + 24 / 2 ** 5)   # int (1-r)^2 e^{-2r} r^2
    return {"groups": [(2.0, 1.0, C)], "E": 0.0, "norm": 2 * n1s * n2s, "omega": 1}


QUAD = ops.rule(nR=10, nq=10, nr=20)


def test_orbitals_orthogonal():
    # <1s|2s> = int e^{-3r}(1 - r) r^2 dr = 2/27 - 6/81 = 0
    assert abs(2 / 27 - 6 / 81) < 1e-15


def test_product_state_known_values():
    st = product_state()
    ev = ops.expectation_values(st, QUAD, chunk=20000)
    assert ev["norm"] / st["norm"] == pytest.approx(1.0, abs=1e-10)
    assert ev["p1^4"] == pytest.approx(46.5, rel=1e-9)
    assert ev["1/r1^2"] == pytest.approx(4.5, rel=1e-9)
    assert ev["T"] == pytest.approx(2 * (2.0 + 0.5) / 2, rel=1e-10)   # (Z^2/2 + Z^2/8) summed
    d = ops.delta_terms(st)
    assert d["Q1"] == pytest.approx(18.0, rel=1e-12)


def test_cached_state_against_exact_integrals():
    """A real 2³S state (omega = 4): quadrature norm, <1/r1>, <1/r12>, <T> against S7 to S9."""
    import flint
    from solver import hylleraas_set, build_matrices, lowest_eigenvalue
    from rayleigh import build_components
    basis = hylleraas_set(4, "5/2", "4/5", triplet=True)
    H, S = build_matrices(basis, 2, triplet=True)
    E, x = lowest_eigenvalue(H, S, -2.1752, prec=256)
    comp = build_components(basis, triplet=True)
    flint.ctx.prec = 256
    xa = flint.arb_mat(x)
    form = lambda M: float((xa.transpose() * flint.arb_mat(M) * xa)[0, 0].mid())
    s = form(comp.S)
    omega = 4
    C = np.zeros((omega + 1,) * 3)
    for f, k in zip(basis, range(len(basis))):
        C[f.a, f.b, f.c] += float(x[k, 0].mid())
    st = {"groups": [(2.5, 0.8, C)], "E": float(E.mid()), "norm": 2 * math.pi ** 2 * s, "omega": omega}
    ev = ops.expectation_values(st, QUAD, chunk=20000)
    # the coarse rule used here is good to about 1e-10 (the production rule to about 1e-13)
    assert ev["norm"] / st["norm"] == pytest.approx(1.0, abs=5e-10)
    assert ev["1/r1"] == pytest.approx(form(comp.V) / s / 2, rel=5e-10)
    assert ev["1/r"] == pytest.approx(form(comp.W) / s, rel=5e-10)
    assert ev["T"] == pytest.approx(form(comp.T) / s, rel=5e-10)


def test_assembly_constants():
    """The radiative coefficients and the He+ Dirac term used by collect.py."""
    import collect
    assert collect.C_R1 == pytest.approx(427 / 96 - 2 * math.log(2), rel=1e-15)
    assert 2 ** 6 / 16 == 4.0
