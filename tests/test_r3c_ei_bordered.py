"""R3c (blind checker), run 31: ei_bordered.py (NOTES.md 8bw): the subset solve of E_i's derivative equals ei_deriv.derivative
(tested against a central difference in test_r3c_ei_deriv.py) on made-up matrices, on the whole basis and on subsets that keep
psi's block; its first-order pair (x^T b, x^T b1 + x1^T b) is the direct product."""
import math
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import ei_bordered  # noqa: E402
import ei_deriv as ed  # noqa: E402

from test_r3c_ei_deriv import made_up  # noqa: E402

TWO_PI2 = 2 * math.pi ** 2


def _setup(N, m, seed):
    S, H, K, b, b1 = made_up(N, seed)
    g0, x, E = ed.value(S, H, K, b, b1, m, 0.0)
    x1, k, _ = ed.first_order(S, H, K, x, E)
    x1 = [x1[i, 0].mid().str(40, radius=False) for i in range(m)]
    xs = [np.format_float_positional(v, precision=30, unique=False) for v in x]
    Es = np.format_float_positional(E, precision=30, unique=False)
    eb = ei_bordered.EIBordered(None, xs, x1, Es, k.mid().str(40, radius=False),
                                matrices=(H, S, K, np.zeros_like(K)), N=N)
    return S, H, K, b, b1, x, E, eb


@pytest.mark.parametrize("N, m, seed", [(7, 4, 1), (9, 5, 2)])
def test_whole_basis_equals_ei_deriv(N, m, seed):
    S, H, K, b, b1, x, E, eb = _setup(N, m, seed)
    ref = ed.derivative(S, H, K, x, E, b, b1)
    got = eb.solve(None, [(b, b1)])[0]
    for part in ("g", "src", "res", "proj", "d"):     # the 2 pi^2 of the helium convention scales every part alike
        assert abs(got[part] * TWO_PI2 - ref[part]) < 1e-11 * max(1, abs(ref[part])), part


def test_subset_keeping_psi_block_equals_ei_deriv_on_the_submatrices():
    N, m = 9, 4
    S, H, K, b, b1, x, E, eb = _setup(N, m, 3)
    idx = [0, 1, 2, 3, 5, 6, 8]
    sub = np.ix_(idx, idx)
    ref = ed.derivative(S[sub], H[sub], K[sub], x, E, b[idx], b1[idx])
    got = eb.solve(idx, [(b, b1), (b * 1.0, b1 * 1.0)])
    for part in ("g", "src", "res", "proj", "d"):
        assert abs(got[0][part] * TWO_PI2 - ref[part]) < 1e-11 * max(1, abs(ref[part])), part
        assert got[1][part] == got[0][part]


def test_first_pair_is_the_direct_product():
    N, m = 8, 5
    S, H, K, b, b1, x, E, eb = _setup(N, m, 4)
    f0, f1 = eb.first(b, b1)
    x1 = np.array([float(v) for v in eb.x1_strings])
    scale = 1 / math.sqrt(TWO_PI2 * float(x @ S[:m, :m] @ x))
    assert abs(f0 - scale * float(x @ b[:m])) < 1e-12
    assert abs(f1 - scale * float(x @ b1[:m] + x1 @ b[:m])) < 1e-12
