"""R3c (blind checker), run 30: ei_source.py (NOTES.md 8bq): D62 phi in S form (derive_ei.py) equals PYP16's eq. label `62`
applied in Cartesian form (derive_ei_7c.py, a separate transcription) to a made-up triplet S state; a wrong k fails;
state1_from rebuilds a state exactly; b_vectors with E'_A's h is ea_p06c.b_vectors' b, bit for bit."""
import os
import sys

import numpy as np
import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_ei_7c as m7  # noqa: E402
import ea_p06c  # noqa: E402
import ei_source as es  # noqa: E402
import ops  # noqa: E402
import p06form  # noqa: E402

PRIMS = [(0, 0, 1, "2", "1/2"), (1, 0, 0, "3/2", "1"), (0, 1, 1, "1", "2"), (2, 1, 0, "1", "1")]
X = [0.7, -0.3, 0.2, 0.05]
E0, K0 = -2.1, 0.3


def made_up_state():
    base = {"omega": 2, "prims": PRIMS, "E": E0, "norm": 1.0}
    st = es.state1_from(base, X)
    st["x"] = np.array(X)
    st["x_str"] = [repr(v) for v in X]
    return st


def cartesian_d62(k):
    f = 0
    for (a, b, c, al, be), x in zip(PRIMS, X):
        al, be = sp.Rational(al), sp.Rational(be)
        f += x * (m7.R1 ** a * m7.R2 ** b * m7.R12 ** c * sp.exp(-al * m7.R1 - be * m7.R2)
                  - m7.R2 ** a * m7.R1 ** b * m7.R12 ** c * sp.exp(-al * m7.R2 - be * m7.R1))
    expr = m7.D62(f).subs({m7.Z: 2, m7.E: E0, m7.k: k})
    return sp.lambdify(list(m7.X) + [m7.R1, m7.R2, m7.R12], expr, "numpy")


@pytest.fixture(scope="module")
def points():
    rng = np.random.default_rng(7)
    P = rng.uniform(-2.0, 2.0, size=(12, 6))
    r1 = np.linalg.norm(P[:, 0:3], axis=1)
    r2 = np.linalg.norm(P[:, 3:6], axis=1)
    r = np.linalg.norm(P[:, 0:3] - P[:, 3:6], axis=1)
    return P, r1, r2, r


def test_d62_s_form_equals_cartesian(points):
    P, r1, r2, r = points
    fn = cartesian_d62(K0)
    cart = np.array([fn(*P[i], r1[i], r2[i], r[i]) for i in range(len(r1))], dtype=float)
    sform = es.d62_values(made_up_state(), r1, r2, r, K0)
    assert np.max(np.abs(sform - cart)) < 1e-10 * max(1.0, np.max(np.abs(cart)))
    assert np.max(np.abs(cart)) > 1e-3        # not a trivial zero


def test_d62_wrong_k_fails(points):
    P, r1, r2, r = points
    fn = cartesian_d62(K0)
    cart = np.array([fn(*P[i], r1[i], r2[i], r[i]) for i in range(len(r1))], dtype=float)
    sform = es.d62_values(made_up_state(), r1, r2, r, K0 + 0.01)
    assert np.max(np.abs(sform - cart)) > 1e-4


def test_state1_from_rebuilds_the_state(points):
    _, r1, r2, r = points
    st = made_up_state()
    st2 = es.state1_from(st, st["x"])
    assert np.array_equal(p06form.h_values(st, r1, r2, r), p06form.h_values(st2, r1, r2, r))


def test_b_vectors_plumbing():
    st = made_up_state()
    quad = ops.rule(nR=4, nq=4, nr=6, graded0=6)
    prims = [(0, 0, 0, "2", "1"), (1, 0, 1, "1", "3/2"), (0, 2, 0, "5/2", "1/2")]
    b_es = es.b_vectors(st, prims, quad, which="h", chunk=700)
    b_ref = ea_p06c.b_vectors(st, prims, quad, gammas=(), chunk=700)[0]
    assert np.array_equal(b_es, b_ref)

