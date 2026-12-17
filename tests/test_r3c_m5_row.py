"""R3c (blind checker), run 16: the m alpha^5 row's formula (helium/checks/r3c/m5_row.py, NOTES.md 6m) on made-up inputs."""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "r3c"))

import m5_row  # noqa: E402


def test_he_plus_like_inputs_cancel():
    """If the 2³S inputs were exactly those of He⁺(1s) (<sum delta> = Z^3/pi, so Q1 = 2 Z^3 = 16; the same ln k0;
    no electron-electron term), both A and B vanish."""
    lnk0 = m5_row.LNK0_1S_H + 2 * mp.log(2)
    A, B, uA, uB, parts = m5_row.form(lnk0, 0, 16, 0, 0, 0)
    assert abs(A) < mp.mpf("1e-25") and abs(B) < mp.mpf("1e-25")


def test_linear_coefficients_and_u():
    """dA/d ln k0 = -(4Z/3) Q1/(2 pi); dA/d<r^-3> = -7/(6 pi); B = (4Z/3)(Q1/(2 pi) - 8/pi); u adds linearly."""
    base = m5_row.form("4.3", 0, "16.6", 0, "0.04", 0)
    d1 = m5_row.form("4.4", 0, "16.6", 0, "0.04", 0)
    d2 = m5_row.form("4.3", 0, "16.6", 0, "0.05", 0)
    c = mp.mpf(8) / 3
    assert abs((d1[0] - base[0]) / mp.mpf("0.1") + c * mp.mpf("16.6") / (2 * mp.pi)) < mp.mpf("1e-20")
    assert abs((d2[0] - base[0]) / mp.mpf("0.01") + 7 / (6 * mp.pi)) < mp.mpf("1e-20")
    assert abs(base[1] - c * (mp.mpf("16.6") / (2 * mp.pi) - 8 / mp.pi)) < mp.mpf("1e-25")
    A, B, uA, uB, parts = m5_row.form("4.3", "1e-5", "16.6", "1e-7", "0.04", "1e-9")
    want = (c * mp.mpf("16.6") / (2 * mp.pi) * mp.mpf("1e-5") + c * abs(mp.mpf(19) / 30 - mp.mpf("4.3")) * mp.mpf("1e-7")
            / (2 * mp.pi) + 7 / (6 * mp.pi) * mp.mpf("1e-9") + c * 8 / mp.pi * m5_row.U_LNK0_1S_H)
    assert abs(uA - want) < mp.mpf("1e-25")
    assert abs(uB - c * mp.mpf("1e-7") / (2 * mp.pi)) < mp.mpf("1e-25")
