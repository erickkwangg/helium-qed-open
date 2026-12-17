"""R3c (blind checker), run 30: ei_deriv.py (NOTES.md 8bq): the derivative of the bordered second-order value under
H -> H + lambda K equals a central difference on made-up matrices, psi on a leading block smaller than the response basis;
each of its three parts is needed, and mu is <psi|h> when psi is exact on the whole basis."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ei_deriv as ed  # noqa: E402


def made_up(N, seed):
    rng = np.random.default_rng(seed)
    B = rng.normal(size=(N, N))
    S = B @ B.T / N + np.eye(N)
    H = rng.normal(size=(N, N))
    H = (H + H.T) / 2
    K = rng.normal(size=(N, N))
    K = (K + K.T) / 2
    return S, H, K, rng.normal(size=N), rng.normal(size=N)


@pytest.mark.parametrize("N, m, seed", [(7, 4, 1), (9, 5, 2), (8, 8, 3)])
def test_against_central_difference(N, m, seed):
    S, H, K, b, b1 = made_up(N, seed)
    def cd(h):
        return (ed.value(S, H, K, b, b1, m, h)[0] - ed.value(S, H, K, b, b1, m, -h)[0]) / (2 * h)
    h = 1e-4
    fd = (4 * cd(h / 2) - cd(h)) / 3          # Richardson: error O(h^4)
    g0, x, E = ed.value(S, H, K, b, b1, m, 0.0)
    d = ed.derivative(S, H, K, x, E, b, b1)
    assert abs(d["g"] - g0) < 1e-12 * max(1, abs(g0))
    assert abs(d["d"] - fd) < 1e-6 * max(1, abs(fd)), (d, fd)
    # every part is needed: dropping any one misses the central difference by far more than its tolerance
    for part in ("src", "res", "proj"):
        assert abs(d["d"] - d[part] - fd) > 1e-3 * max(1, abs(fd)), part


def test_mu_is_the_first_order_value_when_psi_is_exact():
    """psi exact on the whole basis (m = N): (E S - H) x = 0, so mu = x^T b = <psi|h> exactly."""
    S, H, K, b, b1 = made_up(6, 4)
    _, x, E = ed.value(S, H, K, b, b1, 6, 0.0)
    d = ed.derivative(S, H, K, x, E, b, b1)
    assert abs(d["mu"] - float(x @ b)) < 1e-10


def test_first_order_against_eigenvector_difference():
    """x1 from first_order equals the central difference of the normalized eigenvector (sign fixed), and k = dE/dlambda."""
    S, H, K, b, b1 = made_up(6, 5)
    h = 1e-5
    _, xp, Ep = ed.value(S, H, K, b, b1, 6, h)
    _, xm, Em = ed.value(S, H, K, b, b1, 6, -h)
    _, x, E = ed.value(S, H, K, b, b1, 6, 0.0)
    xp, xm = xp * np.sign(xp @ S @ x), xm * np.sign(xm @ S @ x)
    x1, k, _ = ed.first_order(S, H, K, x, E)
    x1 = np.array([float(x1[i, 0].mid()) for i in range(6)])
    assert np.max(np.abs(x1 - (xp - xm) / (2 * h))) < 1e-7
    assert abs(float(k.mid()) - (Ep - Em) / (2 * h)) < 1e-8
