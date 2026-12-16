"""R3c (blind checker), run 4: tests of helium/checks/r3c/ea_p06c.py (P06's h with a cusp correction).

The claim behind the correction (NOTES.md 4f): near nucleus 1 the spherical average of P06's explicit
h = H'_A psi behaves like A(rho)/r1^2 with A = -(Z^2/2) psi(0, rho, rho) - (Z/4) (d psi/d r1)(0, rho, rho),
so A = -(Z^2/4) psi(0, rho, rho) only when psi obeys the cusp condition; and h_c = h + (Z/4) c(r2) w(r1)/r1^2
- (exchanged) has A_c = -(Z^2/4) psi(0, rho, rho) for any psi. Checked numerically on p06form.h_values
(the code that makes b), by Richardson extrapolation in r1 of r1^2 <h> averaged over the direction of r1,
for an exactly representable triplet with the right cusp (1s = e^{-2r}) and with a wrong one (e^{-2.1 r}).
"""
import json
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import ea_defect  # noqa: E402
import ea_p06c  # noqa: E402
import ops  # noqa: E402
import p06form  # noqa: E402
import run_ea  # noqa: E402

Z = 2


def state_file(tmp_path, a1s):
    """Psi = 1s(1) 2s(2) - 2s(1) 1s(2) with 1s = e^{-a1s r}, 2s = (1 - r) e^{-r}; norm from the exact integrals."""
    a = ops._frac(a1s)
    n1s = 4 * math.pi * 2 / (2 * a) ** 3
    n2s = 4 * math.pi * (2 / 2 ** 3 - 2 * 6 / 2 ** 4 + 24 / 2 ** 5)
    s12 = 4 * math.pi * (2 / (a + 1) ** 3 - 6 / (a + 1) ** 4)        # <1s|2s>
    norm = 2 * n1s * n2s - 2 * s12 ** 2
    d = {"state": "test", "Z": 2, "omega": 1, "kind": "test", "N": 2, "energy": "-2.5",
         "xSx": repr(norm / (2 * math.pi ** 2)),
         "primitives": [[0, 0, 0, a1s, "1"], [0, 1, 0, a1s, "1"]], "x": ["1", "-1"]}
    p = tmp_path / f"state_{a1s.replace('/', '_')}.json"
    p.write_text(json.dumps(d))
    return str(p)


def load(path):
    st = ops.load_state(path)
    with open(path) as fh:
        dd = json.load(fh)
    st["x_str"], st["E_str"] = dd["x"], dd["energy"]
    return st, dd


def singular_coefficient(st, rho, eps, corr_gamma=None, x_ld=None, prims=None):
    """Richardson limit of r1^2 <h>_(direction of r1) at r2 = rho, from r1 = eps and 2 eps."""
    u, wu = np.polynomial.legendre.leggauss(40)
    vals = []
    for r1v in (eps, 2 * eps):
        r1 = np.full(len(u), r1v)
        r2 = np.full(len(u), rho)
        r = np.sqrt(r1v ** 2 + rho ** 2 - 2 * r1v * rho * u)
        h = p06form.h_values(st, r1, r2, r)
        if corr_gamma is not None:
            c2 = float(ea_p06c.cusp_on(prims, x_ld, np.array([rho], dtype=np.longdouble))[0])
            c1 = float(ea_p06c.cusp_on(prims, x_ld, np.array([r1v], dtype=np.longdouble))[0])
            h = h + Z / 4 * (c2 * np.exp(-corr_gamma * r1) / r1 ** 2 - c1 * np.exp(-corr_gamma * r2) / r2 ** 2)
        vals.append(r1v ** 2 * 0.5 * float(wu @ h))
    return 2 * vals[0] - vals[1]


@pytest.mark.parametrize("a1s", ["2", "21/10"])
def test_singular_coefficient_of_p06_h(tmp_path, a1s):
    st, dd = load(state_file(tmp_path, a1s))
    x_ld = np.array([1, -1], dtype=np.longdouble) / np.sqrt(np.longdouble(st["norm"]))
    for rho in (0.4, 1.3):
        v, d1 = ea_defect.at_nucleus(dd["primitives"], np.array([rho], dtype=np.longdouble))
        psi0, psi1 = float((x_ld @ v)[0]), float((x_ld @ d1)[0])
        A = singular_coefficient(st, rho, 1e-5)
        assert A == pytest.approx(-(Z ** 2 / 2) * psi0 - (Z / 4) * psi1, rel=1e-7, abs=1e-12)
        Ac = singular_coefficient(st, rho, 1e-5, corr_gamma=4.0, x_ld=x_ld, prims=dd["primitives"])
        assert Ac == pytest.approx(-(Z ** 2 / 4) * psi0, rel=1e-7, abs=1e-12)
        if a1s == "2":           # right cusp: the uncorrected h already has the exact coefficient
            assert A == pytest.approx(-(Z ** 2 / 4) * psi0, rel=1e-7, abs=1e-12)
        else:                    # control that can fail: the wrong cusp shows in the uncorrected h
            assert abs(A - (-(Z ** 2 / 4) * psi0)) > 1e-3 * abs(psi0)


def test_cusp_function(tmp_path):
    """c(rho) for the e^{-2.1 r} state: -0.1 * 2s(rho) times the normalization (see test_r3c_ea_defect.py)."""
    st, dd = load(state_file(tmp_path, "21/10"))
    nrm = 1 / math.sqrt(st["norm"])
    x_ld = np.array([1, -1], dtype=np.longdouble) * np.longdouble(nrm)
    rho = np.array([0.3, 0.6, 2.5], dtype=np.longdouble)
    c = np.asarray(ea_p06c.cusp_on(dd["primitives"], x_ld, rho), float)
    r = np.asarray(rho, float)
    s2 = (1 - r) * np.exp(-r)
    expect = nrm * (2 * (s2 - np.exp(-2.1 * r)) + (-2.1 * s2 + 2 * np.exp(-2.1 * r)))
    assert np.allclose(c, expect, rtol=1e-14, atol=1e-18)
    st2, dd2 = load(state_file(tmp_path, "2"))
    c2 = ea_p06c.cusp_on(dd2["primitives"], x_ld, rho)
    assert np.max(np.abs(np.asarray(c2, float))) < 1e-15


def test_b_vectors_agree_with_run_ea_and_vanish_for_exact_cusp(tmp_path):
    st, dd = load(state_file(tmp_path, "2"))
    q = ops.rule(nR=4, nq=4, nr=6, graded0=6)
    b, bc, _ = ea_p06c.b_vectors(st, st["prims"], q)
    run_ea.DT = np.longdouble
    b2 = run_ea.b_vector_p06_ld(st, st["prims"], q)
    assert np.array_equal(np.asarray(b, float), np.asarray(b2, float))
    for g in ea_p06c.GAMMAS:
        assert np.max(np.abs(np.asarray(bc[g], float))) < 1e-14 * np.max(np.abs(np.asarray(b, float)))
    st3, dd3 = load(state_file(tmp_path, "21/10"))
    b3, bc3, _ = ea_p06c.b_vectors(st3, st3["prims"], q)
    assert np.max(np.abs(np.asarray(bc3[4], float))) > 1e-4 * np.max(np.abs(np.asarray(b3, float)))
