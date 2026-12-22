"""W3 run 9: tests of helium/w3/el1_pwf.py (P_pwf(k), the perturbed-wave-function half of the response of
E_L1, helium 2^3S; trial rows only).

No test looks at a published value. Marked slow (the SymPy identity and the small row take about two minutes).
"""
import argparse
import math
import pathlib
import sys

import numpy as np
import pytest

pytestmark = pytest.mark.slow

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w3"))
import el1_pwf  # noqa: E402


def test_one_electron_eta():
    """Hydrogen-like 1s, exact: ft = 0, so eta = -(Q_L + Q_Y - <Q_L + Q_Y>) psi; -2 <eta|P^2 psi> = -2 Z^4, which
    is run 1's exact A_1 of 1s; eta is orthogonal to psi."""
    ft, closure, ortho = el1_pwf.one_electron_eta(2)
    assert ft == 0 and closure == -32 and ortho == 0


def test_q_point_fields_against_sympy():
    """r1 . d(Q psi) and r2 . d(Q psi), d = grad_1 + grad_2, Q = Q_L + Q_Y, for a function that is an
    eigenfunction of nothing, against SymPy in Cartesian coordinates at random points."""
    import sympy as sp
    X = sp.symbols("x1 y1 z1 x2 y2 z2", real=True)
    c1, c2 = sp.Matrix(X[:3]), sp.Matrix(X[3:])
    r1, r2, r = sp.sqrt(c1.dot(c1)), sp.sqrt(c2.dot(c2)), sp.sqrt((c1 - c2).dot(c1 - c2))
    Zs = sp.Integer(2)
    psi = sp.exp(-sp.Rational(13, 10) * r1 - sp.Rational(7, 10) * r2) * (1 + sp.Rational(3, 10) * r + r1 * r2 / 5)
    Q = Zs**2 / 2 * (sp.log(r1) + sp.log(r2)) - (Zs / r1 + Zs / r2 - 2 / r) / 4
    d = lambda f: sp.Matrix([sp.diff(f, X[i]) + sp.diff(f, X[i + 3]) for i in range(3)])      # noqa: E731
    want = sp.lambdify(X, [Q, c1.dot(d(Q * psi)), c2.dot(d(Q * psi)), psi, *d(psi)], "numpy")
    rng = np.random.default_rng(5)
    pts = rng.uniform(-1.5, 1.5, (40, 6))
    for p in pts:
        q, f1, f2, ps, g0, g1, g2 = (float(v) for v in want(*p))
        v1, v2 = p[None, :3], p[None, 3:]
        a1, a2, a = np.linalg.norm(v1, axis=1), np.linalg.norm(v2, axis=1), np.linalg.norm(v1 - v2, axis=1)
        Qn, e1, e2 = el1_pwf.q_point_fields(np.array([ps]), np.array([[g0, g1, g2]]), a1, a2, a, v1, v2)
        assert Qn[0] == pytest.approx(q, rel=1e-12)
        assert e1[0] == pytest.approx(f1, rel=1e-10, abs=1e-12)
        assert e2[0] == pytest.approx(f2, rel=1e-10, abs=1e-12)


def _small():
    import el2_helium as el2
    from pstate import pstate_set
    from states import solve_state
    st = solve_state("2^3S", 4)
    pb = pstate_set(2, "5/2", "4/5") + pstate_set(2, "4/5", "5/2") + pstate_set(1, "20", "4/5")
    return st, pb, el2.steep_rule(8, [0.005, 0.01, 0.02, 0.05])


def test_q_source_vectors_by_parts():
    """q_N = (1/3) <Phi_N,i| d^i (Q psi)>/(2 pi^2) against the same integral by parts, -(1/3) <div Phi_N| Q psi>,
    with el2_lean.py's divergences (div_1 + div_2; the terms with c cancel), on the same rule; and the quadrature
    b_N against the exact gradient vector. The second form uses no gradient of Q."""
    import el2_helium as el2
    import el2_lean
    import flint
    import quadrature as qd
    from bethe_log import gradient_vector
    from hessian import Evaluator2
    st, pb, rule = _small()
    got = el1_pwf.q_source_vectors(st, pb, rule)
    r1, r2, r, w = rule[:4]
    ev = Evaluator2(st.float_coefficients())
    a, b, c, al, be = el2_lean._basis_arrays(pb)
    ref = np.zeros(len(pb))
    for s0 in range(0, r1.size, 20000):
        sl = slice(s0, s0 + 20000)
        x1, x2, x = r1[sl], r2[sl], r[sl]
        psi, g, _, _, _ = el2.psi_fields(ev, x1, x2, x)
        v1, v2, _ = qd.frame(x1, x2, x)
        Q = el1_pwf.q_point_fields(psi, g, x1, x2, x, v1, v2)[0]
        t = ((x1**2 + x2**2 - x**2) / 2)[:, None]
        R1, R2, lr = x1[:, None], x2[:, None], np.log(x)[:, None]
        P = np.exp(a * np.log(R1) + b * np.log(R2) + c * lr - al * R1 - be * R2)
        Pt = np.exp(a * np.log(R2) + b * np.log(R1) + c * lr - al * R2 - be * R1)
        div = P * (3 + a - al * R1 + (b / R2 - be) * t / R2) - Pt * (3 + a - al * R2 + (b / R1 - be) * t / R1)
        ref -= (w[sl] * Q * psi) @ div
    ref /= 3 * 2 * math.pi**2
    assert got["q"] == pytest.approx(ref, rel=2e-5, abs=2e-5 * float(np.max(np.abs(ref))))
    exact = gradient_vector(pb, st.basis, st.x)
    exact = np.array([float(exact[i, 0].mid()) for i in range(len(pb))])
    assert got["b"] == pytest.approx(exact, rel=1e-6, abs=1e-6 * float(np.max(np.abs(exact))))
    assert isinstance(flint.ctx.prec, int)


def test_small_row(tmp_path):
    """A small trial row runs end to end (Omega_S = 4, 88 functions of 3P symmetry). Its closure
    -(6/s) sum alpha beta is near this S basis's own A_1 (el1_a1_trial.json: -33.979; a small 3P basis misses
    part of it, so the tolerance is wide), the checks that are identities hold, and k P_pwf(k) rises
    monotonically toward the closure."""
    args = argparse.Namespace(omega_s=4, s_order=6, omega_p=3, rungs=3, extra=0, low=False, bulk44=None, amax=1,
                              cmax=1, order=6, reach=64.0, workers=1, s_cache=str(tmp_path / "s.npz"), out=None)
    row = el1_pwf.build(args)
    assert -34.2 < row["check2_closure"] < -33.0
    assert sum(row["closure_parts"].values()) == pytest.approx(row["check2_closure"], rel=1e-9)
    assert row["check1_b_quadrature_error"] < 1e-6
    assert abs(row["check3"]["chi_ft_psi"]) < 1e-15 and abs(row["check3"]["H_A_mean_minus_E4"]) < 1e-3
    assert row["check4_trk"] == pytest.approx(2, abs=0.02)
    kp = np.array(row["k_P_pwf"])
    assert np.all(np.diff(kp) < 0) and row["check2_closure"] < kp[-1] < 0
    again = el1_pwf.build(args)                    # the second call loads the stored vectors of the S basis
    assert again["check2_closure"] == pytest.approx(row["check2_closure"], rel=1e-12)
