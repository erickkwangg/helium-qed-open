"""Checks of the H3 expectation-value code (states.py, quadrature.py): Cartesian finite differences, exact values, and independent evaluations of the singular operators."""

import math
import pathlib
import sys

import mpmath
import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "helium" / "wavefunctions"))
import quadrature as qd  # noqa: E402
from states import RadialSum, solve_state  # noqa: E402


@pytest.fixture(scope="module", params=["2^3S", "2^3P"])
def state(request):
    return solve_state(request.param, 4, prec=256)


def cartesian_psi(st, v1, v2):
    """Ψ (S: shape (1,)) or Ψ_m (P: shape (3,)) at Cartesian positions, straight from the definition."""
    r1, r2, r12 = np.linalg.norm(v1), np.linalg.norm(v2), np.linalg.norm(v1 - v2)
    F = Fs = 0.0
    for c, f in zip(st.x, st.basis):
        c = float(c.mid())
        al, be = float(f.alpha), float(f.beta)
        F += c * r1**f.a * r2**f.b * r12**f.c * math.exp(-al * r1 - be * r2)
        Fs += c * r2**f.a * r1**f.b * r12**f.c * math.exp(-al * r2 - be * r1)
    if st.sym == "S":
        return np.array([F - Fs])
    return v1 * F - v2 * Fs


def test_delta_r1_restriction(state):
    """The radial sum used for Q1, Q3, Q52 equals Ψ(r1 = 0, r2) evaluated from the definition."""
    g = state._delta_r1_function()
    for r in (0.3, 1.1, 4.0):
        v2 = np.array([0.2, -0.5, 0.8])
        v2 = r * v2 / np.linalg.norm(v2)
        psi = cartesian_psi(state, np.zeros(3), v2)
        if state.sym == "S":
            assert psi[0] == pytest.approx(g.value(r), rel=1e-10, abs=1e-14)
        else:
            assert np.allclose(psi, -v2 * g.value(r), rtol=1e-10, atol=1e-14)


def test_q6t_reduction_by_finite_differences(state):
    """Σ_m |∇_r Ψ_m|²/n_m at r = 0 from the radial sums A, B equals central differences of Ψ."""
    A, B = state.q6t_radial()
    R = np.array([0.3, 0.4, 0.6])
    Rn = np.linalg.norm(R)
    # Terms with r12 = |r| make the central difference O(h) accurate here (not O(h²)), so
    # combine two step sizes (Richardson): G(0) ≈ 2 G(h/2) − G(h).

    def fd(h):
        grad = np.zeros((3 if state.sym == "P" else 1, 3))
        for i in range(3):
            e = np.zeros(3)
            e[i] = h
            # r = r1 − r2, R = (r1 + r2)/2: r1 = R + r/2, r2 = R − r/2
            plus = cartesian_psi(state, R + e / 2, R - e / 2)
            minus = cartesian_psi(state, R - e / 2, R + e / 2)
            grad[:, i] = (plus - minus) / (2 * h)
        return (grad**2).sum() / grad.shape[0]

    numeric = 2 * fd(5e-5) - fd(1e-4)
    a, b = A.value(Rn), B.value(Rn)
    formula = b**2 if state.sym == "S" else (3 * a**2 + 2 * Rn * a * b + Rn**2 * b**2) / 3
    assert numeric == pytest.approx(formula, rel=1e-7)


def test_log_moment_against_quadrature():
    """∫ r^n e^(−λr)(ln r + γ) dr = n!/λ^(n+1) (H_n − ln λ), as used for Q52."""
    import flint

    g = RadialSum()
    g.add(flint.arb(1), 2, flint.fmpq(5, 2))
    exact = float(g.square_moment(g, 1, log=True).mid())  # ∫ r^5 e^(−5r)(ln r + γ) dr
    numeric = mpmath.quad(lambda r: r**5 * mpmath.e ** (-5 * r) * (mpmath.log(r) + mpmath.euler), [0, 1, 5, mpmath.inf])
    assert exact == pytest.approx(float(numeric), rel=1e-13)


def test_local_gradients_by_finite_differences(state):
    """quadrature.local_quantities agrees with central differences of the Cartesian wave function."""
    ev = qd.Evaluator(state.float_coefficients())
    r1, r2, r12 = 0.7, 1.9, 1.6
    cos = (r1**2 + r2**2 - r12**2) / (2 * r1 * r2)
    v1 = np.array([0.0, 0.0, r1])
    v2 = np.array([r2 * math.sqrt(1 - cos**2), 0.0, r2 * cos])
    loc = qd.local_quantities(ev, state.sym, np.array([r1]), np.array([r2]), np.array([r12]))
    h = 1e-5
    ncomp = 3 if state.sym == "P" else 1
    g1, g2 = np.zeros((ncomp, 3)), np.zeros((ncomp, 3))
    for i in range(3):
        e = np.zeros(3)
        e[i] = h
        g1[:, i] = (cartesian_psi(state, v1 + e, v2) - cartesian_psi(state, v1 - e, v2)) / (2 * h)
        g2[:, i] = (cartesian_psi(state, v1, v2 + e) - cartesian_psi(state, v1, v2 - e)) / (2 * h)
    gr, gR = 0.5 * (g1 - g2), g1 + g2
    ur = (v1 - v2) / r12
    psi = cartesian_psi(state, v1, v2)
    assert loc["rho"][0] == pytest.approx((psi**2).sum() / ncomp, rel=1e-10)
    assert loc["grad_r2"][0] == pytest.approx((gr**2).sum() / ncomp, rel=1e-7)
    assert loc["grad_R2"][0] == pytest.approx((gR**2).sum() / ncomp, rel=1e-7)
    assert loc["rgrad_R2"][0] == pytest.approx(((gR @ ur) ** 2).sum() / ncomp, rel=1e-7)


def test_quadrature_reproduces_exact_values(state):
    """Norm, ⟨T⟩, ⟨1/r12⟩ (Q7) and ⟨1/r1⟩ (Q53) by quadrature agree with the exact matrix values."""
    res = qd.expectation_values(state, n=10, q6t=float(state.Q6T().mid()))
    assert res["norm_quadrature"] == pytest.approx(res["norm_exact"], rel=1e-10)
    for key in ("T", "Q7", "Q53"):
        assert res[key] == pytest.approx(float(state.exact[key].mid()), rel=1e-9)
    assert res["T_rR"] == pytest.approx(res["T"], rel=1e-12)
    # C4a [D3]: the r -> 0 limits of the shell densities give Q6T/3 and Q6T
    q6t = float(state.Q6T().mid())
    assert res["f2_from_density"] == pytest.approx(q6t / 3, rel=1e-4)
    assert res["Q6T_from_gradient"] == pytest.approx(q6t, rel=1e-4)


def _sums(state, r1, r2, r, w, kernels):
    ev = qd.Evaluator(state.float_coefficients())
    out = {k: 0.0 for k in kernels}
    out["norm"] = 0.0
    for start in range(0, r1.size, 20000):
        sl = slice(start, start + 20000)
        loc = qd.local_quantities(ev, state.sym, r1[sl], r2[sl], r[sl])
        out["norm"] += float(np.sum(w[sl] * loc["rho"]))
        for k, f in kernels.items():
            out[k] += float(np.sum(w[sl] * f(loc, r1[sl], r2[sl], r[sl])))
    return out


def test_q55_q60_against_cutoff_definition(state):
    """Q55 and Q60 from the subtracted integrals equal C4a's cutoff definitions, extrapolated in a."""
    res = qd.expectation_values(state, n=12, q6t=float(state.Q6T().mid()))
    q6t = float(state.Q6T().mid())
    full = qd.triangle_rule(12)
    norm = _sums(state, *full[:4], {})["norm"]
    kern = {"Q55": lambda loc, a1, a2, a: loc["rho"] / a**5, "Q60": lambda loc, a1, a2, a: loc["grad_r2"] / a**3}
    vals = {}
    for a in (1e-3, 5e-4):
        s = _sums(state, *qd.triangle_rule(12, rmin=a)[:4], kern)
        g = qd.EULER_GAMMA + math.log(a)
        vals[a] = (s["Q55"] / norm + q6t / 3 * g, s["Q60"] / norm + q6t * g)
    for i, key in enumerate(("Q55", "Q60")):
        # the cutoff error is close to linear in a for small a: extrapolate to a = 0. For Q60 the
        # error has a slower (a ln a type) part, so the extrapolation is good to about 1e-7 only.
        extrapolated = 2 * vals[5e-4][i] - vals[1e-3][i]
        assert res[key] == pytest.approx(extrapolated, abs=5e-8 if key == "Q55" else 2e-7)


def test_angle_singular_operators_do_not_depend_on_coordinate_order(state):
    """Q18, Q62, Q63: inner integral over r2 at fixed (r12, r1), or over r12 at fixed (r2, r1)
    (the literal angles-of-r⃗1-at-fixed-r⃗2 prescription), give the same value."""
    res = qd.expectation_values(state, n=12, q6t=float(state.Q6T().mid()))
    middle, inner, outer, w = qd.triangle_rule(12)[:4]
    # reassign the roles: outer variable = r2, middle = r1, inner = r12
    kern = {
        "Q18": lambda loc, a1, a2, a: qd.cos_r1_r(a1, a2, a) * loc["rho"] / (a1**2 * a**2),
        "Q62": lambda loc, a1, a2, a: (1 - 3 * qd.cos_r1_r(a1, a2, a) ** 2) * loc["rho"] / (a1**3 * a),
        "Q63": lambda loc, a1, a2, a: ((1 - 3 * qd.cos_r1_r(a1, a2, a) ** 2) * (np.log(a) + qd.EULER_GAMMA)
                                       * loc["rho"] / (a1**3 * a)),
    }
    s = _sums(state, middle, outer, inner, w, kern)
    for key in kern:
        assert res[key] == pytest.approx(s[key] / s["norm"], abs=1e-9)
