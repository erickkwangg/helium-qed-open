"""H5 run 2: the integration-by-parts route for Q56 and Q57 (helium/checks/h5/q57_log.py)."""

import json
import math
import pathlib
import sys

import numpy as np
import pytest
import mpmath as mp

ROOT = pathlib.Path(__file__).resolve().parent.parent
H5 = ROOT / "helium" / "checks" / "h5"
sys.path.insert(0, str(ROOT / "helium" / "wavefunctions"))
sys.path.insert(0, str(H5))
import q57_log  # noqa: E402
from hessian import Evaluator2, cartesian_derivatives  # noqa: E402
from states import solve_state  # noqa: E402


@pytest.mark.parametrize("coeffs", [(1, 0, 0), (3, -2, 1), (2, 5, -1)])
def test_integration_by_parts_identities(coeffs):
    """The appendix-E definitions equal the log forms, for f = (c0 + c1 r + c2 r^2) e^{-2r}.

    40-digit mpmath: the definitions at a = 1e-24 (their error is O(a ln a)) against the log forms; mp.quad reaches about 1e-17, so the bound is 1e-12 (a wrong boundary term would be of order 1).
    (A SymPy limit took minutes and returned a spurious 2πi from a branch of the logarithm.)"""
    mp.mp.dps = 40
    c0, c1, c2 = map(mp.mpf, coeffs)
    f = lambda r: (c0 + c1 * r + c2 * r**2) * mp.exp(-2 * r)  # noqa: E731
    fp = lambda r: (c1 + 2 * c2 * r - 2 * (c0 + c1 * r + c2 * r**2)) * mp.exp(-2 * r)  # noqa: E731
    fpp = lambda r: mp.diff(fp, r)  # noqa: E731
    f0, f1, g, a = f(0), fp(0), mp.euler, mp.mpf("1e-24")
    pts = [a] + [mp.mpf(10) ** k for k in range(-22, 1, 2)] + [10, mp.inf]
    q56_def = mp.quad(lambda r: f(r) / r, pts) + f0 * (g + mp.log(a))
    q57_def = mp.quad(lambda r: f(r) / r**2, pts) - f0 / a + f1 * (g + mp.log(a))
    pts0 = [0] + pts
    q56_log = f0 * g - mp.quad(lambda r: fp(r) * mp.log(r), pts0)
    q57_log_ = f1 * (1 + g) - mp.quad(lambda r: fpp(r) * mp.log(r), pts0)
    assert abs(q56_def - q56_log) < mp.mpf("1e-12")
    assert abs(q57_def - q57_log_) < mp.mpf("1e-12")


@pytest.fixture(scope="module")
def state_s():
    return solve_state("2^3S", 4, prec=256)


def test_radial_derivatives_against_finite_differences(state_s):
    """∂_{r1}ρ and ∂²_{r1}ρ along the ray of r⃗1 at fixed r⃗2, against central differences."""
    ev = Evaluator2(state_s.float_coefficients())
    r1, r2, cos = 0.8, 1.7, 0.3
    rr = lambda x: math.sqrt(x**2 + r2**2 - 2 * x * r2 * cos)  # noqa: E731
    def rho(x):
        p, *_ = cartesian_derivatives(ev, "S", np.array([x]), np.array([r2]), np.array([rr(x)]))
        return float((p**2).sum())
    psi, grad, hess = cartesian_derivatives(ev, "S", np.array([r1]), np.array([r2]), np.array([rr(r1)]))
    _, d1, d2 = q57_log.radial_derivative_integrands(psi, grad, hess, np.array([r1]), np.array([r2]),
                                                     np.array([rr(r1)]))
    h = 1e-4
    assert abs(d1[0] - (rho(r1 + h) - rho(r1 - h)) / (2 * h)) < 1e-6 * max(1, abs(d1[0]))
    assert abs(d2[0] - (rho(r1 + h) - 2 * rho(r1) + rho(r1 - h)) / h**2) < 1e-4 * max(1, abs(d2[0]))


@pytest.mark.parametrize("tag", ["23S", "23P"])
def test_stored_rows(tag):
    """Stored rows: quadrature norm = exact norm, Q11 control = H5 run 1's Q11, Q56 = run 1's Q56."""
    path = H5 / f"q57_log_{tag}.json"
    if not path.exists():
        pytest.skip("rows not computed")
    data = json.loads(path.read_text())
    run1 = {r["omega"]: r for r in json.loads((H5 / f"results_h5_{tag}.json").read_text())["runs"]}
    for row in data["runs"]:
        c = row["checks"]
        assert abs(c["norm_quadrature"] / c["norm_exact"] - 1) < 1e-9
        old = run1[row["omega"]]["values"]
        assert abs(c["Q11_control"] - old["Q11"]) < 1e-6
        assert abs(row["values"]["Q56"] - old["Q56"]) < 2e-5
