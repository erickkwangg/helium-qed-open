"""R3c (blind checker), run 10: tests of helium/checks/r3c/derive_de.py (the D-even channels of E_D's response, NOTES.md 5r),
with controls that wrong variants are rejected."""
import os
import sys

import pytest
import sympy as sp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))

import derive_de as dd  # noqa: E402
import derive_pe as P  # noqa: E402


def test_identities():
    dd.check_source()
    dd.check_contractions()
    dd.check_channels()


def test_wrong_channel_coupling_is_rejected():
    def wrong(c, i, j, t):
        # channel 3 with half the coupling to channels 1 and 2
        return dd.channel_rhs(c, i, j, t) + 2 * (t[1][i, j] + t[2][i, j]) * P.d(0, 0, 1) / dd.R
    with pytest.raises(AssertionError):
        dd.check_channels(components=((0, 1),), channels=(3,), rhs=wrong)

    def no_delta(c, i, j, t):
        return dd.channel_rhs(c, i, j, t) - (2 * P.d(0, 0, 0) if i == j else 0)
    with pytest.raises(AssertionError):
        dd.check_channels(components=((0, 0),), channels=(1,), rhs=no_delta)


def test_wrong_contraction_is_rejected():
    f = dd.contraction_formulas()
    f[(3, 3)] = 2 * dd.R1 ** 2 * dd.R2 ** 2 + sp.Rational(4, 3) * ((dd.R1 ** 2 + dd.R2 ** 2 - dd.R ** 2) / 2) ** 2
    with pytest.raises(AssertionError):
        dd.check_contractions({(3, 3): f[(3, 3)]})
