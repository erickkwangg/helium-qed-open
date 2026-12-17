"""R3c (blind checker), run 24: tests of derive_eii.py (identities for PYP16's E_ii to E_iv) and of the recoil sources
G_RB, G_RC added to run_ebc.g_values.

(1) derive_eii's identities (4) to (7) hold, and each of its three controls fails.
(2) i (Z/2)(r1/r1^3 +- r2/r2^3) x (p1 + p2) psi = (r1 x r2) G_R(B|C), with PYP16's operators (eq. labels `49`, `50`) applied in
    Cartesian coordinates by finite differences to a triplet test state, at two points; G_RB on the RC operator fails.
(3) For a triplet psi, G_RB is symmetric and G_RC antisymmetric under 1 <-> 2, so d_M H_B psi lies in the 3P-even space of
    E_B (sign +1) and d_M H_C psi in the 1P-even space of E_C (sign -1), as run_ebc.SIGN says.
"""
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import derive_eii  # noqa: E402
import derive_pe  # noqa: E402
import run_ebc  # noqa: E402


def test_identities_hold():
    for name, lhs, rhs in derive_eii.identities():
        derive_pe.check(name, lhs, rhs)
    for name, (ok, k) in derive_eii.degree_checks().items():
        assert ok, name


@pytest.mark.parametrize("control,stem", [("swap", "(4)"), ("plus", "(6)")])
def test_identity_controls_fail(control, stem):
    rows = [x for x in derive_eii.identities(control) if x[0].startswith(stem)]
    assert rows
    with pytest.raises(AssertionError):
        for name, lhs, rhs in rows:
            derive_pe.check(name, lhs, rhs)


def test_degree_control_fails():
    res = derive_eii.degree_checks("deg")
    assert not res["G_B"][0]
    assert all(res[k][0] for k in ("G_C", "G_RB", "G_RC", "Q_D"))


def _state():
    C = np.zeros((3, 3, 3))
    C[0, 0, 0], C[0, 1, 0], C[1, 0, 1] = 1.0, -1.0, 0.3
    return {"groups": [(2.0, 1.0, C)], "norm": 1.0}


def _psi(v1, v2):
    r1, r2, r = np.linalg.norm(v1), np.linalg.norm(v2), np.linalg.norm(v1 - v2)
    F = lambda x, y, z: (1 - y + 0.3 * x * z) * math.exp(-2 * x - y)  # noqa: E731
    return F(r1, r2, r) - F(r2, r1, r)


def _grad(fun, v, h=1e-5):
    g = np.zeros(3)
    for k in range(3):
        e = np.zeros(3)
        e[k] = h
        g[k] = (fun(v + e) - fun(v - e)) / (2 * h)
    return g


def test_recoil_sources_against_cartesian_operators():
    state = _state()
    Z = run_ebc.Z
    for v1, v2 in ((np.array([0.3, -0.2, 0.5]), np.array([-0.4, 0.9, 0.1])),
                   (np.array([1.1, 0.4, -0.3]), np.array([0.2, -0.5, 0.8]))):
        g1 = _grad(lambda v: _psi(v, v2), v1)
        g2 = _grad(lambda v: _psi(v1, v), v2)
        r1, r2 = np.linalg.norm(v1), np.linalg.norm(v2)
        r = np.linalg.norm(v1 - v2)
        P = g1 + g2                       # i P psi = grad1 psi + grad2 psi
        iQRB = (Z / 2) * np.cross(v1 / r1 ** 3 + v2 / r2 ** 3, P)
        iQRC = (Z / 2) * np.cross(v1 / r1 ** 3 - v2 / r2 ** 3, P)
        cr = np.cross(v1, v2)
        a1, a2, a3 = np.array([r1]), np.array([r2]), np.array([r])
        GRB = run_ebc.g_values(state, a1, a2, a3, "RB")[0]
        GRC = run_ebc.g_values(state, a1, a2, a3, "RC")[0]
        assert np.allclose(iQRB, cr * GRB, rtol=1e-6, atol=1e-8)
        assert np.allclose(iQRC, cr * GRC, rtol=1e-6, atol=1e-8)
        assert not np.allclose(iQRC, cr * GRB, rtol=1e-3, atol=1e-6)      # control


def test_recoil_sources_exchange_symmetry():
    state = _state()
    a1, a2, a3 = np.array([0.4, 1.3]), np.array([0.9, 0.2]), np.array([0.7, 1.2])
    for which, sgn in (("RB", +1), ("RC", -1), ("B", +1), ("C", -1)):
        g = run_ebc.g_values(state, a1, a2, a3, which)
        gs = run_ebc.g_values(state, a2, a1, a3, which)
        assert np.allclose(gs, sgn * g, rtol=1e-12, atol=1e-14), which
        assert run_ebc.SIGN[which] == sgn
    assert run_ebc.WEIGHT["RB"] == run_ebc.WEIGHT["B"] and run_ebc.WEIGHT["RC"] == run_ebc.WEIGHT["C"]
