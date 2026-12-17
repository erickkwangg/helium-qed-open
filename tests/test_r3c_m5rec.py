"""R3c (blind checker), run 19: tests of the m alpha^5 recoil code (helium/checks/r3c/m5rec.py, derive_dilation.py).

Known answers only; no helium 2³S value is used or seen here.
- derive_dilation.check(): the dilation by T, the scaling of <delta> and of YP10's regularized <1/r^3>, and the -1 shift of
  ln k0 per unit m/M hold in SymPy; the controls fail.
- The antisymmetrized 1s2s product for Z = 2 (1s = e^{-2r}, 2s = (1 - r) e^{-r}; the two are orthogonal): the regularized
  sum_a <1/r_a^3> is <1/r^3>_1s + <1/r^3>_2s of the hydrogen-like orbitals, computed exactly in SymPy by YP10's `rcube`;
  the subtracted integrand gives it for two values of lam; D = 9/pi.
- The bilinear 1/r^3 and overlap integrals obey the polarization identity on the same quadrature.
- The rule code on made-up points: a value when every guard passes; no value when a guard fails or a point is missing.
"""
import math
import os
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import derive_dilation  # noqa: E402
import m5rec  # noqa: E402
import ops  # noqa: E402
import recoil4  # noqa: E402
from solver import hylleraas_set  # noqa: E402

QUAD = ops.rule(nR=10, nq=10, nr=20)
pytestmark = pytest.mark.slow


def test_dilation_derivation():
    oks, controls, _ = derive_dilation.check()
    assert all(oks.values()), oks
    assert not any(controls.values()), controls


def _product(coef_c=0.0):
    prims = hylleraas_set(2, "2", "1", True)
    x = []
    for f in prims:
        key = (f.a, f.b, f.c)
        x.append(1.0 if key == (0, 0, 0) else (-1.0 if key == (0, 1, 0) else (coef_c if key == (0, 0, 1) else 0.0)))
    plist = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in prims]
    return plist, x


def _exact_A():
    r = derive_dilation.r
    a2 = sp.exp(-4 * r)
    b2 = (1 - r) ** 2 * sp.exp(-2 * r)
    na = sp.integrate(4 * sp.pi * r ** 2 * a2, (r, 0, sp.oo))
    nb = sp.integrate(4 * sp.pi * r ** 2 * b2, (r, 0, sp.oo))
    A = derive_dilation._rcube(a2 / na, 4) + derive_dilation._rcube(b2 / nb, 2)
    return float(sp.N(A, 20)), float(sp.N(1 / na + 1 / nb, 20))


def test_product_state_regularized_r1_cube():
    plist, x = _product()
    st = recoil4.make_state(plist, x, 2)
    acc = m5rec.quad_pass(st, None, QUAD)
    d_psi = recoil4.delta_bilinear(st, st)
    v = m5rec.assemble(acc, d_psi, None, acc["norm"])
    A_exact, D_exact = _exact_A()
    assert D_exact == pytest.approx(9 / math.pi, rel=1e-15)
    assert v["D"] == pytest.approx(D_exact, rel=1e-10)
    for lam in m5rec.LAMS:
        assert v[f"A lam={lam}"] == pytest.approx(A_exact, abs=1e-8)
    # a wrong subtraction constant (ln lam missing) is far off
    assert abs(v[f"A lam={m5rec.LAMS[0]}"] + 4 * math.pi * math.log(m5rec.LAMS[0]) * v["D"] / 2 * 2 - A_exact) > 1.0


def test_bilinear_polarization_identity():
    plist, x = _product()
    _, y = _product(coef_c=1.0)
    chi = list(np.array(y) - np.array(x))           # the r12 primitive alone
    sp_ = recoil4.make_state(plist, x, 2)
    sc = recoil4.make_state(plist, chi, 2)
    acc = m5rec.quad_pass(sp_, sc, QUAD)
    plus = m5rec.quad_pass(recoil4.make_state(plist, list(np.array(x) + np.array(chi)), 2), None, QUAD)
    minus = m5rec.quad_pass(recoil4.make_state(plist, list(np.array(x) - np.array(chi)), 2), None, QUAD)
    assert acc["bil r^-3"] == pytest.approx((plus["r^-3"] - minus["r^-3"]) / 4, rel=1e-12)
    assert acc["ov"] == pytest.approx((plus["norm"] - minus["norm"]) / 4, rel=1e-12)
    # with phi = psi the first-order changes vanish
    acc2 = m5rec.quad_pass(sp_, sp_, QUAD)
    d = recoil4.delta_bilinear(sp_, sp_)
    v = m5rec.assemble(acc2, d, d, acc2["norm"])
    assert abs(v["dD"]) < 1e-10 and abs(v["dR3"]) < 1e-10 and v["ov_P"] == pytest.approx(1.0, rel=1e-14)


def _made_up(step14=1e-7, lam_diff=1e-12, probe=(1e-9, -2e-9), ov=1e-12):
    P = {}
    base = {"A": -30.0, "dD": 0.5, "dR3": 0.01}
    for k, om in enumerate(m5rec.OMEGAS):
        f = {8: 1e-4, 10: 1e-5, 12: 1e-6, 14: 1e-6 - step14}[om]
        vals = {"A lam=4.0": base["A"] + f, "A lam=2.0": base["A"] + f + lam_diff, "dD": base["dD"] + f,
                "dR3": base["dR3"] + f, "D": 2.6, "R3": 0.04, "ov_P": ov}
        P[om] = {"e2_P": "-0.0575", "values": vals}
    P["12_fine"] = {"values": dict(P[12]["values"], **{"A lam=4.0": P[12]["values"]["A lam=4.0"] + 1e-11})}
    probes = {sd: {"values": {k: (v + probe[i] if k in ("A lam=4.0", "dD", "dR3") else v)
                              for k, v in P[14]["values"].items()}} for i, sd in enumerate(m5rec.PROBE_SEEDS)}
    e2 = {om: "-0.0575" for om in m5rec.OMEGAS}
    r3 = {om: 0.04 for om in m5rec.OMEGAS}
    q1 = {om: 2.6 * 2 * math.pi for om in m5rec.OMEGAS}
    return P, probes, e2, r3, q1


def test_rule_on_made_up_points():
    out = m5rec.apply(*_made_up())
    assert out["outcome"] == "value", out["guards"]
    assert out["u"]["A"] == pytest.approx(2 * 1e-7 + 1e-11 + 2e-9, rel=1e-6)
    out = m5rec.apply(*_made_up(lam_diff=1e-8))
    assert out["outcome"] == "no value: G3 failed"
    out = m5rec.apply(*_made_up(probe=(1e-7, 0.0)))
    assert out["outcome"] == "no value: G5 failed"
    out = m5rec.apply(*_made_up(ov=1e-9))
    assert out["outcome"] == "no value: G2 failed"
    P, probes, e2, r3, q1 = _made_up()
    del P["12_fine"]
    assert m5rec.apply(P, probes, e2, r3, q1)["outcome"] == "no value: a point is missing"


def _made_up_dr3(d16=2e-9, pr16=1e-11):
    """MR5-1's made-up points with dR3 steps that do not shrink from Omega 12 to 14, and Omega 16 points for MR5-2."""
    P, probes, e2, r3, q1 = _made_up()
    base = 0.01
    vals = {8: base + 7.8e-8, 10: base, 12: base - 1.8e-9, 14: base - 6.6e-9}
    for om, v in vals.items():
        P[om]["values"]["dR3"] = v
    P["12_fine"]["values"]["dR3"] = vals[12]
    for i, sd in enumerate(m5rec.PROBE_SEEDS):
        probes[sd]["values"]["dR3"] = vals[14] + (1e-11, -2e-11)[i]
    p16 = {"m5r_point_16_std": {"values": dict(P[14]["values"], dR3=vals[14] + d16)}}
    p16["m5r_probe_16_1"] = {"values": dict(p16["m5r_point_16_std"]["values"],
                                            dR3=p16["m5r_point_16_std"]["values"]["dR3"] + pr16)}
    return P, probes, e2, r3, q1, p16


def test_rule2_on_made_up_points():
    P, probes, e2, r3, q1, p16 = _made_up_dr3()
    assert m5rec.apply(P, probes, e2, r3, q1)["outcome"] == "no value: G1 failed"
    out = m5rec.apply2(P, probes, e2, r3, q1, p16)
    assert out["outcome"] == "value", out["guards"]
    assert out["u"]["dR3"] == pytest.approx(2 * (1.8e-9 + 4.8e-9) + 2e-11, rel=1e-6)
    assert m5rec.apply2(*_made_up_dr3(d16=8e-9))["outcome"] == "no value: G6 failed"
    assert m5rec.apply2(*_made_up_dr3(pr16=3e-9))["outcome"] == "no value: G7 failed"
    P, probes, e2, r3, q1, p16 = _made_up_dr3()
    del p16["m5r_probe_16_1"]
    assert m5rec.apply2(P, probes, e2, r3, q1, p16)["outcome"] == "no value: a point is missing"
