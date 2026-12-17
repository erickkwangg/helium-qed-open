"""R3c (blind checker), run 24: tests of rule XBC-1 (helium/checks/r3c/xbc_rule1.py, NOTES.md 8au) on made-up points, of its
bilinear solve on a tiny real P-even basis, and of xbc_store.py's function order.

(1) apply_term: a made-up geometric series passes every guard with the u the rule's formulas give; a series whose degree steps
    do not shrink, a quadrature change above 1e-8, an inconsistent store and a check point outside u each fail.
(2) Bilinear: 2 w b_X^T A^-1 b_R on a tiny basis equals a float64 solve of the same exact matrices, and is symmetric in the two
    sources (A is symmetric).
(3) The paths of the stores the rule reads exist for psi = S(14) (the stores of rules EB-2 and EC-2), and xbc_store's basis is
    run_ebc.ladder_basis's, in its order; the extra set is the n = 11 ladder minus the n = 10 one.
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import xbc_rule1 as xr  # noqa: E402


def made_up(q=0.3, a=0.05, dq=2e-10, c11=None, c16=None):
    P = {}
    for n in xr.NS:
        P[f"F14_n{n}"] = (a + 1e-4 * q ** n, 1e-12)
    F10 = P["F14_n10"][0]
    for k in range(4):
        P[f"F14_n10_D{k}"] = (F10 - 1e-7 * 0.2 ** k, 1e-12)
    P["F12_n10"] = (F10 - 3e-9, 1e-12)
    P["F10_n10"] = (F10 - 5e-9, 1e-12)
    P["Fq14_n10"] = (F10 + dq, 0.0)
    P["C11"] = (F10 + 1e-4 * q ** 11 if c11 is None else c11, 1e-12)
    P["C16"] = (F10 + 1e-9 if c16 is None else c16, 1e-12)
    return P


CONS = {"a": True, "b": True}


def test_made_up_series_passes_with_the_rule_u():
    P = made_up()
    res = xr.apply_term(P, CONS)
    assert res["value"] == P["F14_n10"][0]
    assert all(res["guards"].values())
    q = 0.3
    t10, t9 = 1e-4 * (q ** 10 - q ** 9), 1e-4 * (q ** 9 - q ** 8)
    r = abs(t10 / t9)
    u_deg = 2 * abs(t10) + abs(t10) * r / (1 - r)
    d4, d3 = 1e-7 * 0.2 ** 3, 1e-7 * (0.2 ** 2 - 0.2 ** 3)
    rd = abs(d4 / d3)
    u_dep = 2 * abs(d4) + abs(d4) * rd / (1 - rd)
    u_psi = 2 * 3e-9
    u = u_deg + u_dep + u_psi + 2e-10 + 1e-12
    assert res["u"] == pytest.approx(u, rel=1e-6)


def test_guards_fail():
    assert not xr.apply_term(made_up(q=1.2), CONS)["guards"]["G2 degree"]
    assert xr.apply_term(made_up(q=1.2), CONS)["value"] is None
    assert not xr.apply_term(made_up(dq=2e-8), CONS)["guards"]["G4 quadrature"]
    assert not xr.apply_term(made_up(), {"a": True, "b": False})["guards"]["G5 consistent"]
    P = made_up()
    assert not xr.apply_term(made_up(c11=P["F14_n10"][0] + 1e-3), CONS)["guards"]["G6 check C11"]
    assert not xr.apply_term(made_up(c16=P["F14_n10"][0] - 1e-3), CONS)["guards"]["G6 check C16"]


def test_converged_direction_needs_no_ratio():
    P = made_up()
    F10 = P["F14_n10"][0]
    for k in range(4):
        P[f"F14_n10_D{k}"] = (F10 - 1e-11 * (4 - k), 1e-12)
    res = xr.apply_term(P, CONS)
    assert res["guards"]["G3 depth"]
    assert res["parts of u"]["depth"] == pytest.approx(2e-11, rel=1e-6)


def test_bilinear_against_float_solve_and_symmetric():
    import pe
    import run_ebc
    from solver import Primitive  # noqa: F401
    basis = run_ebc.ladder_basis(2, +1, ())[:8]
    prims = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    bil = xr.Bilinear(prims, +1, 2.0 / 3.0)
    H, S = pe.build_matrices(basis, 2, +1)
    import flint
    Hf = np.array([[float(flint.arb(H[i, j]).mid()) for j in range(len(basis))] for i in range(len(basis))])
    Sf = np.array([[float(flint.arb(S[i, j]).mid()) for j in range(len(basis))] for i in range(len(basis))])
    E = "-2.17522937823679130573897"
    A = (Sf * float(E) - Hf) * np.pi ** 2
    rng = np.random.default_rng(1)
    bx, br = rng.standard_normal(len(basis)), rng.standard_normal(len(basis))
    idx = list(range(len(basis)))
    v_xr, v_rx = bil.solve(E, idx, [(bx, br), (br, bx)])
    ref = 2 * (2.0 / 3.0) * bx @ np.linalg.solve(A, br)
    assert v_xr == pytest.approx(ref, rel=1e-8)
    assert v_xr == pytest.approx(v_rx, rel=1e-12)
    sub = idx[:5]
    v_sub = bil.solve(E, sub, [(bx, br)])[0]
    assert v_sub == pytest.approx(2 * (2.0 / 3.0) * bx[:5] @ np.linalg.solve(A[:5, :5], br[:5]), rel=1e-8)


def test_store_paths_and_order():
    import run_ebc
    import xbc_store
    for term in ("B", "C"):
        assert os.path.exists(xr.x_path(term, 14))
        assert os.path.exists(xr.x_path(term, 14, extra=True))
    assert os.path.exists(xr.x_path("B", 14, "ladder5"))
    for sign in (+1, -1):
        full = xbc_store.basis_for(4, sign)
        assert xbc_store.keyed(full) == xbc_store.keyed(run_ebc.ladder_basis(4, sign, xr.DEEP))
        ex = xbc_store.basis_for(5, sign, extra=4)
        assert set(xbc_store.keyed(full + ex)) == set(xbc_store.keyed(run_ebc.ladder_basis(5, sign, xr.DEEP)))
        assert not set(xbc_store.keyed(ex)) & set(xbc_store.keyed(full))
