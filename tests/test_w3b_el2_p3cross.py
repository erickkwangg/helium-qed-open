"""W3b run 2 (exploratory): tests of helium/w3/el2_p3cross.py (the label-cross piece of the one-electron current
of E_L2 of 2^3S on matched pairs of rows). Made-up rows only: they pin the signs and the factors. No published
number is used."""
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium/w3"))
import el2_p3cross as pc  # noqa: E402


def piece(seed, n, scale):
    rng = np.random.default_rng(seed)
    return np.exp(rng.uniform(math.log(0.05), math.log(1e5), n)), scale * rng.normal(size=n)


def pair_from_pieces(direct, cross, k_direct, k_cross, s=1.7):
    """row(-) = direct + cross and row(+) = direct - cross for both parts of the source: the levels of the four
    pieces side by side, with beta = 1 and alpha carrying the weights (alpha = alpha_p3 + alpha_K)."""
    rows = []
    for sign in (1.0, -1.0):
        om, a, ak = [], [], []
        for (w, t), is_cross, is_k in ((direct, False, False), (cross, True, False), (k_direct, False, True),
                                      (k_cross, True, True)):
            t = t * (sign if is_cross else 1.0)
            om += list(w)
            ak += list(t if is_k else 0 * t)
            a += list(t)
        rows.append({"omegas": om, "alpha": a, "alpha_K": ak, "beta": [1.0] * len(om), "s": s})
    return rows


def kp_of(piece_, ks, s=1.7):
    w, t = piece_
    return np.array([-3 * k * np.sum(t / (w + k)) / s for k in ks])


def test_single_level():
    row = {"omegas": [4.0], "alpha": [0.9], "alpha_K": [0.2], "beta": [0.5], "s": 2.0}
    assert pc.kp_part(row, [6.0], "p3")[0] == pytest.approx(-3 * 6 * 0.7 * 0.5 / 10 / 2)
    assert pc.kp_part(row, [6.0], "K")[0] == pytest.approx(-3 * 6 * 0.2 * 0.5 / 10 / 2)
    assert pc.closure_part(row, "p3") == pytest.approx(-3 * 0.7 * 0.5 / 2)
    assert pc.closure_part(row, "K") == pytest.approx(-3 * 0.2 * 0.5 / 2)


def test_half_sums_and_half_differences_of_a_pair_give_the_pieces_back():
    direct, cross = piece(1, 30, 5.0), piece(2, 25, 0.01)          # a large direct piece, a small cross piece
    k_direct, k_cross = piece(3, 20, 0.02), piece(4, 35, 3.0)
    minus, plus = pair_from_pieces(direct, cross, k_direct, k_cross)
    ks = [0.1, 3.0, 100.0, 1e4]
    c, a_n = pc.cross_of_pair(minus, plus, ks, "p3")
    assert c == pytest.approx(kp_of(cross, ks), rel=1e-9, abs=1e-12)
    assert a_n == pytest.approx(-3 * np.sum(cross[1]) / 1.7, rel=1e-9, abs=1e-12)
    d, a_d = pc.direct_of_pair(minus, plus, ks, "K")
    assert d == pytest.approx(kp_of(k_direct, ks), rel=1e-9, abs=1e-12)
    assert a_d == pytest.approx(-3 * np.sum(k_direct[1]) / 1.7, rel=1e-9, abs=1e-12)
    # the other two combinations as well
    assert pc.cross_of_pair(minus, plus, ks, "K")[0] == pytest.approx(kp_of(k_cross, ks), rel=1e-9)
    assert pc.direct_of_pair(minus, plus, ks, "p3")[0] == pytest.approx(kp_of(direct, ks), rel=1e-9)


def test_large_k_form_of_a_piece():
    # k [c(k) - A_N] tends to the piece's own sum of t omega (its strength) when k is far above every level
    direct, cross = piece(5, 10, 1.0), piece(6, 12, 0.1)
    minus, plus = pair_from_pieces(direct, cross, piece(7, 5, 1.0), piece(8, 5, 1.0))
    k = 1e12
    c, a_n = pc.cross_of_pair(minus, plus, [k], "p3")
    strength = 3 * np.sum(cross[1] * cross[0]) / 1.7
    assert k * (c[0] - a_n) == pytest.approx(strength, rel=1e-4)
