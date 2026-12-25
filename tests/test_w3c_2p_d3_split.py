"""W3c run 65: which split of section 30's constants the stored 2³P rows follow (helium/checks/w3c/he_2p_d3_split.py,
NOTES.md section 78), and the omega 7 and 8 constants made with the fast products (he_2p_fastdot.py). Fast: synthetic rows
and the stored rows only (no row is computed, no integral over k).
"""
import json
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

mp = pytest.importorskip("mpmath")


def _synthetic(ks, A, B, C, D, E, F):
    return {k: A + B / mp.sqrt(k) + C * mp.log(k) / k + D / k + (E * mp.log(k) + F) / mp.mpf(k) ** 1.5 for k in ks}


def test_fits_recover_synthetic_constants():
    """fit_b_cd (C3, D3 fixed) and fit_aef (B3, C3, D3 fixed) return the constants of rows that follow the large-k form
    exactly."""
    import he_2p_d3_split as s
    mp.mp.dps = 30
    A, B, C, D, E, F = (mp.mpf(x) for x in ("-47.47", "358.2", "-506.6", "1120.6", "-98.4", "-3014"))
    w = [4096, 5793, 8192, 11585]
    rows = _synthetic(w, A, B, C, D, E, F)
    x = s.fit_b_cd(rows, w, C, D)
    assert all(abs(a - b) < mp.mpf("1e-15") * (1 + abs(b)) for a, b in zip(x, (A, B, E, F)))
    y = s.fit_aef(rows, w[:3], B, C, D)
    assert all(abs(a - b) < mp.mpf("1e-15") * (1 + abs(b)) for a, b in zip(y, (A, E, F)))


def test_omega4_rows_follow_per_part_b3():
    """On the stored omega 4 R2 rows (19 k), with Phi's own C3 and D3 fixed, B3 read on the two largest windows lies within
    1e-6 (relative) of the per-part B3, while the one-constant B3 lies 4e-5 away; with the per-part B3 and C3 fixed, D3
    lands on the per-part D3 to 0.2 there."""
    import he_2p_a3_fit as af
    import he_2p_d3_split as s
    mp.mp.dps = 30
    rw = af.stored()[(4, af.R2)]
    cp, co = s.own(4, "per part"), s.own(4, "one constant")
    assert abs(co["B3"] / cp["B3"] - 1) > 3e-5
    bw = s.b3_windows(rw, cp)
    for w, a, b, e, f in bw[-2:]:
        assert abs(b / cp["B3"] - 1) < 1e-6
        assert abs(b / co["B3"] - 1) > 3e-5
    dw = s.windows(rw, cp)
    for w, a, d, e, f in dw[-2:]:
        assert abs(d - cp["D3"]) < 0.2
    do = s.windows(rw, co)
    assert all(d - co["D3"] > 4 for w, a, d, e, f in do[-3:])


def test_omega7_and_8_constants_by_fast_products():
    """he_2p_d3_own.json holds omega 7 and 8 from he_2p_fastdot (run 65), with the fields the rule reads, and their B3 per
    part stays within 3e-4 of appendix C's -2 B2 on the same state (exact for an eigenstate)."""
    data = json.load(open(os.path.join(HERE, "he_2p_d3_own.json"), encoding="utf-8"))
    sh = json.load(open(os.path.join(HERE, "he_2p_own_d_shared.json"), encoding="utf-8"))
    for om in ("7", "8"):
        d = data[om]
        assert "he_2p_fastdot" in d["made_by"]
        for key in ("A3", "B3 per part", "C3", "D3 per part", "grid 1 D3 per part", "grid 1 B3 per part"):
            assert key in d
        assert abs(float(d["B3 per part"]) / (-2 * float(sh[om]["B2"])) - 1) < 3e-4
