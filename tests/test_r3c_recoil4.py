"""R3c (blind checker), run 18: tests of rule MR4-1's code (helium/checks/r3c/recoil4.py, derive_recoil4.py).

Known answers only; no helium 2³S value is used or seen here.
- The recoil integrands from partials equal Cartesian differentiation (SymPy); two wrong variants fail.
- Hydrogen-like ns: E^(4,1) = Z^4 (n - 1)/(2 n^4), zero for 1s (the He+(1s) part of the row).
- The antisymmetrized 1s2s product for Z = 2 (1s = e^{-2r}, 2s = (1 - r) e^{-r}): R11 = (2 Z^3 + 3 Z^3/8)/2 = 9.5 and
  R12 = 0 (every <s|p|s'> vanishes), in both quadrature forms.
- Without electron repulsion that product is the exact lowest ³S level (E = -2.5) of a basis on the pair (2, 1) with
  Omega = 2, which also holds its dilation (r.grad + 3) psi. So the response to T is exact: its second-order energy equals E
  (H + xT = (1 + x)T + V has the level E/(1 + x)), and the normal cross term by the response equals the scaling form N_s.
"""
import math
import os
import sys

import flint
import numpy as np
import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import derive_recoil4  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402
from solver import hylleraas_set  # noqa: E402

QUAD = ops.rule(nR=10, nq=10, nr=20)


def test_partials_formula_against_cartesian():
    ok, bad = derive_recoil4.check_partials(n_points=2)
    assert ok
    assert all(bad.values())


def test_hydrogenic_recoil_coefficient():
    Z = sp.symbols("Z", positive=True)
    v1, parts1 = derive_recoil4.hydrogenic(1)
    v2, _ = derive_recoil4.hydrogenic(2)
    assert sp.simplify(v1) == 0
    assert sp.simplify(v2 - Z ** 4 / 32) == 0
    assert sp.simplify(parts1["p4"] - 5 * Z ** 4) == 0
    assert sp.simplify(parts1["pOp"] - 2 * Z ** 3) == 0


def _product_basis():
    prims = hylleraas_set(2, "2", "1", True)
    x = []
    for f in prims:
        x.append(1 if (f.a, f.b, f.c) == (0, 0, 0) else (-1 if (f.a, f.b, f.c) == (0, 1, 0) else 0))
    plist = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in prims]
    return prims, plist, x


def test_product_state_recoil_integrals():
    _, plist, x = _product_basis()
    st = recoil4.make_state(plist, x, 2)
    acc1, _ = recoil4.quad_pass([st], QUAD)
    n = acc1["norm"]
    assert acc1["R11c"] / n == pytest.approx(9.5, rel=1e-9)
    assert acc1["R11p"] / n == pytest.approx(9.5, rel=1e-9)
    assert abs(acc1["R12c"] / n) < 1e-9
    assert abs(acc1["R12p"] / n) < 1e-9
    assert acc1["p1^4"] / n == pytest.approx(46.5, rel=1e-9)


def test_noninteracting_response_is_exact():
    prims, plist, x = _product_basis()
    H, S, T = recoil4.build_HST(prims, 2, triplet=True, repulsion=False)
    flint.ctx.prec = 256
    xa = flint.arb_mat([[v] for v in x])
    E, res = recoil4.responses(H, S, [T], xa, prec=256)
    assert abs(float(E.mid()) + 2.5) < 1e-60
    tmean, xp, e2, border = res[0]
    assert abs(float(tmean.mid()) - 2.5) < 1e-60          # virial: <T> = -E
    assert abs(float(e2.mid()) + 2.5) < 1e-50              # second order of x T equals E
    assert abs(float(border.mid())) < 1e-50
    st = recoil4.make_state(plist, x, 2)
    sT = recoil4.make_state(plist, [float(xp[i, 0].mid()) for i in range(len(x))], 2)
    acc1, acc2 = recoil4.quad_pass([st, sT], QUAD)
    norm_exact = acc1["norm"]
    d_psi = recoil4.delta_bilinear(st, st)
    d_T = recoil4.delta_bilinear(st, sT)
    a = recoil4.assemble_point(acc1, acc2, d_psi, [d_T], norm_exact)
    assert a["Q1"] == pytest.approx(18.0, rel=1e-9)
    assert a["derivs"][0]["dE4"] == pytest.approx(a["N_s"], abs=1e-8)
    assert abs(a["derivs"][0]["ov"]) < 1e-10
    # the one-body part of N_s: 1s gives Z^4 = 16, 2s gives 13 Z^4/32 - 3 Z^4/16 = 3.5
    assert a["N_s"] - 1.5 * a["OO"] == pytest.approx(19.5, rel=1e-9)


def _made_up(ov16=1e-9, ov14=1e-11, step16=-1e-7, shift=(3e-9, -2e-9)):
    """Made-up points for the rule code (not helium values)."""
    E41 = {8: 1.0, 10: 1.0 - 1e-5, 12: 1.0 - 1.2e-5, 14: 1.0 - 1.25e-5}
    E41[16] = E41[14] + step16
    spread = {8: 2e-5, 10: 5e-6, 12: 1.5e-6, 14: 5e-7, 16: 1.5e-7}
    P = {}
    for om in recoil4.OMEGAS:
        ov = ov16 if om == 16 else (ov14 if om == 14 else 1e-12)
        P[om] = {"e2_P": "-0.05", "values": {"E41": E41[om], "N_s": 17.0, "N_r": 17.0 + spread[om], "M_r": 0.04,
                                             "dH4": -16.9, "R11c": 8.4, "R11p": 8.4, "R12c": 0.01, "R12p": 0.01,
                                             "E4": -2.1, "p1^4": 46.0, "Q1": 16.6, "OO": 0.1, "ov_T": ov, "ov_P": -ov}}
        P[om]["e2_T"] = "-2.17"
    P["12_fine"] = {"values": {"E41": E41[12] + 4e-9}}
    e2 = {om: "-0.05" for om in recoil4.OMEGAS}
    e4 = {om: -2.1 for om in recoil4.OMEGAS}
    probes = {sd: {"values": {"E41": E41[16] + d}} for sd, d in zip(recoil4.PROBE_SEEDS, shift)}
    return P, probes, e2, e4


def test_rule1_overlap_guard_on_made_up_points():
    P, _, e2, e4 = _made_up()
    out = recoil4.apply(P, e2, e4)
    assert out["outcome"] == "no value: G2 failed"
    P, _, e2, e4 = _made_up(ov16=1e-11)
    out = recoil4.apply(P, e2, e4)
    assert out["outcome"] == "value"
    assert out["u"] == pytest.approx(2e-7 + 4e-9)


def test_rule2_on_made_up_points():
    P, probes, e2, e4 = _made_up()
    out = recoil4.apply2(P, probes, e2, e4)
    assert out["outcome"] == "value"
    assert out["u"] == pytest.approx(2e-7 + 4e-9 + 3e-9)
    P, probes, e2, e4 = _made_up(shift=(2e-8, 0.0))
    assert recoil4.apply2(P, probes, e2, e4)["outcome"] == "no value: G2 failed"
    P, probes, e2, e4 = _made_up(ov14=2e-10)
    assert recoil4.apply2(P, probes, e2, e4)["outcome"] == "no value: G2 failed"
    P, probes, e2, e4 = _made_up(step16=-3e-6)
    assert recoil4.apply2(P, probes, e2, e4)["outcome"] == "no value: G1 failed"
    del probes[2]
    assert recoil4.apply2(P, probes, e2, e4)["outcome"] == "no value: a point is missing"


def test_rule3_on_made_up_points():
    P, _, e2, e4 = _made_up()
    E14 = P[14]["values"]["E41"]
    probes14 = {1: {"values": {"E41": E14 + 2e-9}}, 2: {"values": {"E41": E14 - 1e-9}}}
    out = recoil4.apply3(P, probes14, e2, e4)
    assert out["outcome"] == "value"
    assert out["E41"] == E14
    assert out["u"] == pytest.approx(max(2 * 5e-7, 5e-7) + 4e-9 + 2e-9)
    bad = {1: {"values": {"E41": E14 + 2e-7}}, 2: probes14[2]}
    assert recoil4.apply3(P, bad, e2, e4)["outcome"] == "no value: G2 failed"
    P, _, e2, e4 = _made_up(step16=-5e-6)
    assert recoil4.apply3(P, probes14, e2, e4)["outcome"] == "no value: G6 failed"
    assert recoil4.apply3(P, {1: probes14[1]}, e2, e4)["outcome"] == "no value: a point is missing"
