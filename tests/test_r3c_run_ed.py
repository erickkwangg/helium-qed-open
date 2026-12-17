"""R3c (blind checker), run 10: tests of helium/checks/r3c/run_ed.py (E_D's source vector and solve, NOTES.md 5r): the
stable w_a against de.CONTRACTIONS, the integrand against explicit 3 x 3 tensors, and a small end-to-end run. No E_D value
of any rule is formed."""
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import de  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402


def _poly(mon, x1, x2, x):
    return sum(float(v.p) / float(v.q) * x1 ** p * x2 ** q * x ** s for (p, q, s), v in mon.items())


def _points(n=50, seed=7):
    rng = np.random.default_rng(seed)
    v1, v2 = rng.normal(size=(n, 3)), rng.normal(size=(n, 3))
    return v1, v2, np.linalg.norm(v1, axis=1), np.linalg.norm(v2, axis=1), np.linalg.norm(v1 - v2, axis=1)


def test_w_against_contractions():
    _, _, x1, x2, x = _points()
    C = de.CONTRACTIONS
    w = run_ed.w_values(x1, x2, x)
    for a, wa in zip((1, 2, 3), w):
        want = _poly(C[(a, 1)], x1, x2, x) + _poly(C[(a, 2)], x1, x2, x) - _poly(C[(a, 3)], x1, x2, x)
        assert np.allclose(wa, want, rtol=1e-11, atol=1e-12)
    assert np.allclose(w[0] + w[1] - w[2], (2 / 3) * x ** 4, rtol=1e-12)      # P[rr] : P[rr]


def test_w_keeps_accuracy_where_the_electrons_meet():
    # r1 = r2 + eps n: each w_a is O(eps^2), its expanded terms O(1)
    r2v = np.array([0.3, -0.4, 0.8])
    for eps in (1e-3, 1e-5, 1e-7):
        n = np.array([0.6, 0.0, 0.8])
        r1v = r2v + eps * n
        x1, x2, x = (np.array([np.linalg.norm(v)]) for v in (r1v, r2v, r1v - r2v))
        rr = np.outer(r1v - r2v, r1v - r2v)
        Prr = rr - np.eye(3) * np.trace(rr) / 3
        t1 = np.outer(r1v, r1v)
        exact = np.sum((t1 - np.eye(3) * np.trace(t1) / 3) * Prr)              # O(eps^2), computed with O(eps^2) terms
        got = run_ed.w_values(x1, x2, x)[0][0]
        assert abs(got - exact) <= 1e-6 * abs(exact)


def test_integrand_against_explicit_tensors():
    v1, v2, x1, x2, x = _points(20, seed=11)
    prim = de.Primitive(2, 1, 1, de.Q(5, 2), de.Q(4, 5))

    def phi(a1, a2, ar, p=prim):
        return a1 ** p.a * a2 ** p.b * ar ** p.c * np.exp(-float(p.alpha) * a1 - float(p.beta) * a2)
    w1, w2, w3 = run_ed.w_values(x1, x2, x)
    tr = lambda m: m - np.eye(3) * np.trace(m) / 3                             # noqa: E731
    for k in range(len(x1)):
        Prr = tr(np.outer(v1[k] - v2[k], v1[k] - v2[k]))
        f, fs = phi(x1[k], x2[k], x[k]), phi(x2[k], x1[k], x[k])
        F1 = tr(np.outer(v1[k], v1[k])) * f - tr(np.outer(v2[k], v2[k])) * fs
        F3 = tr(np.outer(v1[k], v2[k]) + np.outer(v2[k], v1[k])) * (f - fs)
        assert np.sum(F1 * Prr) == pytest.approx(w1[k] * f - w2[k] * fs, rel=1e-10, abs=1e-14)
        assert np.sum(F3 * Prr) == pytest.approx(w3[k] * (f - fs), rel=1e-10, abs=1e-14)


def test_small_end_to_end(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    basis = de.de_set(2, "5/2", "4/5")
    q1 = ops.rule(nR=6, nq=6, nr=10, graded0=12, q_levels=16)
    q2 = ops.rule(nR=8, nq=8, nr=14, graded0=14, q_levels=20)
    b1, b2 = run_ed.b_vector(state, basis, q1), run_ed.b_vector(state, basis, q2)
    assert np.all(np.isfinite(b1)) and np.max(np.abs(b1 - b2)) <= 1e-6 * np.max(np.abs(b1))
    v = run_ed.second_order(basis, state["energy_str"] if "energy_str" in state else str(state["E"]), [b1])[0]
    assert math.isfinite(v) and v < 0                                          # E - H < 0 on the ³Dᵉ space
