"""W3c run 62: he_2p_a3_fit.py (NOTES.md section 75), the fits of Φ's own A3 and D3 of P_L3 for 2³P to the rows, with
appendix C's B3 and C3 on Φ. Fast: the constants are appendix B's B_2 times the exact ratios (B3 = -2 B_2, C3 = sqrt 2 Z
B_2), and the window fits recover A3 to D3 from synthetic rows of the large-k form exactly; the stored output's fitted
A3 are read back.
"""
import json
import os
import re
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_a3_fit as F  # noqa: E402


def test_constants_are_appendix_b_times_exact_ratios():
    mp.mp.dps = 40
    d = json.load(open(F.CONSTANTS, encoding="utf-8"))
    for om in ("3", "6", "7"):
        c = F.constants(int(om))
        B2, rho = mp.mpf(d[om]["B2"]), mp.mpf(d[om]["rho"])
        # appendix C over appendix B: (2 sqrt 2 Z^2) / (-sqrt 2 Z^2) = -2 and (-2 Z^3) / (-sqrt 2 Z^2) = sqrt 2 Z
        assert c["B3"] == -2 * B2 and abs(c["C3"] - mp.sqrt(2) * 2 * B2) < mp.mpf("1e-35")
        assert abs(c["B3own"] / c["B3"] - 1 - rho) < mp.mpf("1e-35")
        # B_2 of a 2³P state is near -179 (he_2p_b2), so B3 near 358
        assert 355 < c["B3"] < 360


def test_window_fits_recover_synthetic_constants():
    mp.mp.dps = 40
    A3, B3, C3, D3, E, Fc = mp.mpf("-47.4"), mp.mpf("357.9"), mp.mpf("-506.2"), mp.mpf(830), mp.mpf(-900), mp.mpf(40)
    rows = {k: A3 + B3 / mp.sqrt(k) + C3 * mp.log(k) / k + D3 / k + (E * mp.log(k) + Fc) / mp.mpf(k) ** 1.5
            for k in F.KS}
    c = dict(B2=-B3 / 2, rho=mp.mpf(0), B3=B3, C3=C3, B3own=B3, C3own=C3)
    out = F.fits(rows, c, A3)
    assert out["win"] and out["winb"]
    for w, x1, x0 in out["win"]:
        assert abs(x1[0] - A3) < mp.mpf("1e-25") and abs(x1[1] - D3) < mp.mpf("1e-18")
    for w, x in out["winb"]:
        assert abs(x[1] - B3) < mp.mpf("1e-20")


def test_stored_output_has_both_ladders():
    path = os.path.join(HERE, "..", "helium", "checks", "w3c", "he_2p_a3_fit_output.txt")
    text = open(path, encoding="utf-8").read()
    heads = re.findall(r"^== python he_2p_a3_fit\.py (.*)$", text, flags=re.M)
    assert "3 5 10 40 160 640 2560 10240 40960 163840" in heads
    assert "3 5 10 40 160 640 2560 10240 40960 163840 655360" in heads
    # every window's A3 (B3, C3 of Phi) is a number near -47.3
    a3 = [mp.mpf(m) for m in re.findall(r"^  \[[0-9, ]+\]\s+(-4[67]\.[0-9]+)\s", text, flags=re.M)]
    assert len(a3) >= 2 * 8 and all(-47.6 < x < -47.1 for x in a3)
