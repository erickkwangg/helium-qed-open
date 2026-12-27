"""W3c run 113: the kept printouts of helium/checks/w3c/he_el1p_dec.py (P_ver's ³Pᵉ and ³Dᵉ source gaps of 2³P with
Phi's omega decoupled from the channel basis's; NOTES.md section 129). Reads stored text only; under a second.
"""
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_el1p_dec as dec  # noqa: E402


def test_gaps_are_exact_minus_projection():
    exact, rows = dec.read_output()
    assert ("Pe", 5, 5) in rows and ("Pe", 7, 4) in rows and ("Pe", 7, 5) in rows
    for (L, om, och), (n, c, g) in rows.items():
        assert g > 0                                         # a projection's norm approaches c_L(Phi) from below
        assert abs(exact[(L, om)] - c - g) <= mp.mpf("1e-5") * g


def test_coupled_case_reproduces_run_112():
    _, rows = dec.read_output()
    n, c, _ = rows[("Pe", 5, 5)]
    stored = dec.stored_w5_pe_sets()
    assert n == 770
    assert mp.nstr(c, len(stored) - 2) == stored or abs(c - mp.mpf(stored)) < mp.mpf("1e-19")


def test_gap_follows_the_channel_basis():
    """At omega_ch 5 the gap with Phi(7) is within 10 % of the one with Phi(5); at omega_ch 4 it falls with omega_Phi."""
    _, rows = dec.read_output()
    g = {key: v[2] for key, v in rows.items()}
    assert abs(g[("Pe", 7, 5)] / g[("Pe", 5, 5)] - 1) < mp.mpf("0.1")
    assert g[("Pe", 7, 4)] < g[("Pe", 5, 4)]
    assert g[("Pe", 7, 5)] < g[("Pe", 7, 4)] / 10


def test_3s_channel_after_the_first_push():
    """³S on cap1 c2 extra1: the coupled omega 4 case reproduces section 117's stored gap 9.6574e-10 (842 functions,
    he_2p_ver_s_tail_output.txt), and Phi(7)'s gap on the omega 5 basis is within 25 % of Phi(5)'s."""
    _, rows = dec.read_output()
    n, _, g = rows[("S", 4, 4)]
    assert n == 842 and abs(g / mp.mpf("9.6574e-10") - 1) < mp.mpf("1e-4")
    assert [rows[("S", 7, w)][0] for w in (4, 5, 6, 7)] == [842, 1099, 1371, 1659]
    assert abs(rows[("S", 7, 5)][2] / rows[("S", 5, 5)][2] - 1) < mp.mpf("0.25")
    gs = [rows[("S", 7, w)][2] for w in (4, 5, 6, 7)]
    assert all(a > b for a, b in zip(gs[:-1], gs[1:]))
