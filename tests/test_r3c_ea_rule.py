"""R3c (blind checker): tests of rule EA-1 (helium/checks/r3c/ea_rule.py) and of run 2's changes
to run_ea.py (one bordered solve for several b vectors; the pair sum over primitives).

The rule is checked on made-up points, so these tests say nothing about helium; they check that the
script does what helium/checks/r3c/NOTES.md section 4b says, guards included.
"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import ea_rule  # noqa: E402


def point(e, noise=(1e-7, -2e-7), first=-2.16447799, n=100):
    return {"N": n, "E'_A": e, "<H'_A> (first order)": first,
            "E'_A with b * (1 + noise), two draws": [e + noise[0], e + noise[1]]}


def made_up():
    # degree steps 0.010, 0.005 (r_n = 0.5); depth steps 0.004, 0.001 (r_d = 0.25)
    E = {"L_6": -17.170, "L_7": -17.175, "L_8": -17.180, "L_9": -17.185,
         "L3_9": -17.181, "L5_8": -17.1805, "L5_9": -17.186}
    E["L_7"] = E["L_8"] + 0.010
    pts = {k: point(v) for k, v in E.items()}
    fine = point(E["L_6"] + 2e-6)
    return pts, fine, E


def test_rule_value_and_u():
    pts, fine, E = made_up()
    rep = ea_rule.apply_rule(pts, fine)
    assert rep["reasons"] == []
    assert rep["value"] == E["L5_9"]
    dn = E["L5_9"] - E["L5_8"]
    r_n = abs(E["L_9"] - E["L_8"]) / abs(E["L_8"] - E["L_7"])
    dd = E["L5_9"] - E["L_9"]
    r_d = abs(dd) / abs(E["L_9"] - E["L3_9"])
    assert r_n == pytest.approx(0.5)
    assert r_d == pytest.approx(0.25)
    T_n = abs(dn) * max(1, r_n / (1 - r_n))
    T_d = abs(dd) * max(1, r_d / (1 - r_d))
    u = 2 * (T_n + T_d) + 2e-6 + 2e-7
    assert rep["u"] == pytest.approx(u, rel=1e-9)


def test_rule_guards():
    pts, fine, E = made_up()
    bad = dict(pts)
    bad["L_9"] = point(E["L_9"], noise=(2e-3, 0.0))          # G1 fails
    assert ea_rule.apply_rule(bad, fine)["value"] is None
    bad = dict(pts)
    bad["L5_8"] = point(E["L5_8"], first=-2.16446)           # G2 fails
    assert ea_rule.apply_rule(bad, fine)["value"] is None
    bad = dict(pts)
    bad["L3_9"] = None                                       # a point missing
    assert ea_rule.apply_rule(bad, fine)["value"] is None
    assert ea_rule.apply_rule(pts, None)["value"] is None     # quadrature check missing
    bad = dict(pts)
    bad["L_7"] = point(E["L_8"] + 0.0051)                     # r_n = 0.98: no sign of convergence
    rep = ea_rule.apply_rule(bad, fine)
    assert rep["value"] is None and "ratio" in rep["reasons"][0]
    # L(6) or its fine-quadrature twin failing a guard is not used, so there is no quadrature check
    bad = dict(pts)
    bad["L_6"] = point(E["L_6"], noise=(5e-3, 0.0))
    assert ea_rule.apply_rule(bad, fine)["value"] is None
    assert ea_rule.apply_rule(pts, point(fine["E'_A"], first=-2.1644))["value"] is None
    # d_noise is the largest shift among all points used, the quadrature pair included
    ok = dict(pts)
    ok["L_6"] = point(E["L_6"], noise=(4e-6, 0.0))
    rep = ea_rule.apply_rule(ok, fine)
    assert rep["d_noise"] == pytest.approx(4e-6)


def test_multi_rhs_solve_matches_single_solves():
    """second_order_many (run 2) gives the same numbers as one solve per b vector."""
    import run_ea
    from solver import hylleraas_set, build_matrices, lowest_eigenvalue
    import flint
    basis = hylleraas_set(3, "5/2", "4/5", triplet=True)
    H, S = build_matrices(basis, 2, triplet=True)
    energy, x = lowest_eigenvalue(H, S, -2.1752, prec=256)
    flint.ctx.prec = 256
    xa = flint.arb_mat(x)
    d = {"primitives": [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis],
         "energy": energy.str(40, radius=False),
         "x": [x[k, 0].str(40, radius=False) for k in range(len(basis))]}
    path = os.path.join(os.path.dirname(__file__), "_r3c_tmp_state.json")
    with open(path, "w") as fh:
        json.dump(d, fh)
    try:
        rng = np.random.default_rng(7)
        bs = [rng.standard_normal(len(basis)) for _ in range(3)]
        many, proj = run_ea.second_order_many(path, bs)
        for b, v in zip(bs, many):
            one, proj1 = run_ea.second_order(path, b)
            assert one == pytest.approx(v, rel=1e-14)
        # the reduced resolvent is negative definite here (2³S is the lowest triplet S state)
        assert all(v < 0 for v in many)
    finally:
        os.remove(path)
    assert xa.nrows() == len(basis)


def test_pair_sum_matches_add_at():
    """basis_scalars: the pair sum of run 2 equals np.add.at over the primitive index."""
    import run_ea
    prims = [[0, 1, 0, "5/2", "4/5"], [1, 0, 1, "5/2", "4/5"], [2, 1, 1, "10", "4/5"]]
    P = run_ea.prim_arrays(prims)
    r1 = np.array([0.3, 1.1, 2.0])
    r2 = np.array([0.7, 0.4, 1.5])
    r = np.array([0.5, 1.2, 0.9])
    got = run_ea.basis_scalars(P, len(prims), r1, r2, r)
    idx, sg, a, b, c, al, be = P
    f = sg[:, None] * r1[None, :] ** a[:, None] * r2[None, :] ** b[:, None] * r[None, :] ** c[:, None] \
        * np.exp(-al[:, None] * r1[None, :] - be[:, None] * r2[None, :])
    ref = np.zeros((len(prims), 3))
    np.add.at(ref, idx, f)
    assert np.allclose(got[0], ref, rtol=1e-14, atol=0)
