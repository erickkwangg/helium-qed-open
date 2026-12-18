"""Task H5 run 3: the P-state Laplacian tables of q40_q41_p.py against exact SymPy derivatives.

A small two-group basis with arbitrary coefficients; psi_m = x1_m F - x2_m G in Cartesian
coordinates; lap1 psi_m, lap2 psi_m and D_k of both are differentiated by SymPy and evaluated at a
point of quadrature.frame. Also psi and the Laplacians against hessian.cartesian_derivatives.
"""

import pathlib
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "checks" / "h5"))
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(ROOT / "helium" / "w2"))

import q40_q41_p as Q  # noqa: E402
import quadrature as qd  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402

pytestmark = pytest.mark.slow  # SymPy third derivatives: about 35 s

COEFFS = {
    (sp.Rational(3, 5), sp.Integer(2)): {(0, 0, 0): 0.7, (1, 0, 1): -0.3, (0, 2, 0): 0.25, (2, 1, 1): 0.11},
    (sp.Rational(5, 2), sp.Rational(5, 2)): {(0, 1, 0): -0.4, (1, 1, 2): 0.05, (0, 0, 1): 0.6},
}
POINT = (np.array([0.83]), np.array([1.37]), np.array([1.12]))


def _symbolic():
    x1 = sp.symbols("x1:4", real=True)
    x2 = sp.symbols("y1:4", real=True)
    r1 = sp.sqrt(sum(v**2 for v in x1))
    r2 = sp.sqrt(sum(v**2 for v in x2))
    r12 = sp.sqrt(sum((a - b) ** 2 for a, b in zip(x1, x2)))

    def phi(s, t, u):
        out = 0
        for (al, be), table in COEFFS.items():
            for (a, b, c), x in table.items():
                out += sp.Float(x, 30) * s**a * t**b * u**c * sp.exp(-al * s - be * t)
        return out

    F, G = phi(r1, r2, r12), phi(r2, r1, r12)
    psi = [x1[m] * F - x2[m] * G for m in range(3)]
    return x1, x2, psi


@pytest.fixture(scope="module")
def fields():
    ev = Q.PLaplacianTables({(float(a), float(b)): t for (a, b), t in COEFFS.items()})
    r1, r2, r12 = POINT
    return Q.cartesian_fields(ev(r1, r2, r12), r1, r2, r12)


@pytest.fixture(scope="module")
def symbolic_values():
    x1, x2, psi = _symbolic()
    v1, v2, _ = qd.frame(*POINT)
    subs = {**{x1[i]: sp.Float(v1[0, i], 30) for i in range(3)}, **{x2[i]: sp.Float(v2[0, i], 30) for i in range(3)}}
    out = {"psi": np.zeros(3), "A": np.zeros(3), "B": np.zeros(3), "DA": np.zeros((3, 3)), "DB": np.zeros((3, 3))}
    for m in range(3):
        lap1 = sum(sp.diff(psi[m], x1[i], 2) for i in range(3))
        lap2 = sum(sp.diff(psi[m], x2[i], 2) for i in range(3))
        out["psi"][m] = float(psi[m].evalf(25, subs=subs))
        out["A"][m] = float(lap1.evalf(25, subs=subs))
        out["B"][m] = float(lap2.evalf(25, subs=subs))
        for k in range(3):
            out["DA"][m, k] = float((sp.diff(lap1, x1[k]) + sp.diff(lap1, x2[k])).evalf(25, subs=subs))
            out["DB"][m, k] = float((sp.diff(lap2, x1[k]) + sp.diff(lap2, x2[k])).evalf(25, subs=subs))
    return out


@pytest.mark.parametrize("name", ["psi", "A", "B", "DA", "DB"])
def test_tables_against_sympy(fields, symbolic_values, name):
    ours = fields[name][0]
    ref = symbolic_values[name]
    assert np.max(np.abs(ours - ref)) <= 1e-11 * max(1.0, np.max(np.abs(ref)))


def test_tables_against_hessian(fields):
    ev = Evaluator2({(float(a), float(b)): t for (a, b), t in COEFFS.items()})
    psi, _, hess = cartesian_derivatives(ev, "P", *POINT)
    assert np.allclose(fields["psi"], psi, rtol=0, atol=1e-13)
    assert np.allclose(fields["A"], np.einsum("nmii->nm", hess[:, :, :3, :3]), rtol=0, atol=1e-11)
    assert np.allclose(fields["B"], np.einsum("nmii->nm", hess[:, :, 3:, 3:]), rtol=0, atol=1e-11)


def test_s_state_rejected():
    class Fake:
        sym = "S"

    with pytest.raises(ValueError):
        Q.laplacian_pass_p(Fake(), 4)
