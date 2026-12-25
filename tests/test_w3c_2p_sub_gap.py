"""W3c run 58: he_2p_sub_gap.py assembles T + W - F3 from W3c's own reading outputs (NOTES.md section 71).

Fast: the parsers read the stored outputs and give back the sums NOTES.md section 70 printed.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_sub_gap as gap  # noqa: E402


def test_sums_of_section_70():
    rows, ts, ws, f3 = gap.table()
    t5 = ts[(5, 5, "std5", 1, False)]
    assert abs(t5[0] - mp.mpf("2.986415384")) < mp.mpf("1e-9")
    assert t5[1] == {"Fo": 720, "Do": 360, "Po": 744}
    w5 = ws[(5, "none", 0)]
    assert abs(w5[0] - mp.mpf("-0.9068839638")) < mp.mpf("1e-10")
    assert abs(f3[6] - mp.mpf("2.079835998")) < mp.mpf("1e-9")
    by = {(r["omega"], r["t_bases"], r["t_ladder"], r["w_ladder"], r["extra"]): r["gap"] for r in rows}
    # section 70 item 4: T + W - F3 = -2.4e-4 (omega 4), -1.8e-4 (omega 4, extra 1), -3.1e-4 (omega 5)
    assert abs(by[(4, 4, "std5", "none", 0)] - mp.mpf("-2.40e-4")) < mp.mpf("1e-6")
    assert abs(by[(4, 4, "std5", "none", 1)] - mp.mpf("-1.83e-4")) < mp.mpf("1e-6")
    assert abs(by[(5, 5, "std5", "none", 0)] - mp.mpf("-3.05e-4")) < mp.mpf("1e-6")
    # section 70 item 3: +0.0102 (omega 2) and -0.0039 (omega 3), both ladders std5
    assert abs(by[(2, 2, "std5", "std5", 0)] - mp.mpf("0.0102")) < mp.mpf("1e-4")
    assert abs(by[(3, 3, "std5", "std5", 0)] - mp.mpf("-0.0039")) < mp.mpf("1e-4")


def test_complete_needs_every_channel():
    blocks = {(1, "none", 0): {"S": (3, mp.mpf(1)), "Pe": (2, mp.mpf(2))}}
    assert gap.complete(blocks, gap.W_CHANNELS) == {}
    blocks[(1, "none", 0)]["De"] = (4, mp.mpf(4))
    assert gap.complete(blocks, gap.W_CHANNELS)[(1, "none", 0)][0] == 7


def test_header_with_another_state(tmp_path):
    p = tmp_path / "t.txt"
    p.write_text(
        "omega 6, steep 5, 10, 40, 160, 640, 2560, steep c <= 1 in ³Fᵒ and ³Dᵒ, both orders False, channels Fo, "
        "on the state Phi of omega 5 (each channel printed when done)\n"
        "  Fo (900 functions; matrices 1.0 s, sigma 2.0 s, 3 singular monomials {}): k = 0, subtracted (3/10) w s^T "
        "(H - E S)^-1 s / N = [1.25 +/- 1.0e-12], direct\n"
        "omega 6, steep none, steep c <= 1 in ³Fᵒ and ³Dᵒ, both orders False, channels Fo (each channel printed when done)\n"
        "  Fo (500 functions; matrices 1.0 s, sigma 2.0 s, 3 singular monomials {}): k = 0, subtracted (3/10) w s^T "
        "(H - E S)^-1 s / N = [1.5 +/- 1.0e-12], direct\n", encoding="utf-8")
    t = gap.parse_t(str(p))
    assert t[(5, 6, "std5", 1, False)]["Fo"] == (900, mp.mpf("1.25"))
    assert t[(6, 6, "none", 1, False)]["Fo"] == (500, mp.mpf("1.5"))


@pytest.mark.slow
def test_w_part_on_1s2p_is_minus_one():
    """Run 58: on the exact 1s2p state (lam 0) the even channels' plateau part sums to -1 (section 71), with the exact
    1s2s level of ³S taken out (its sources are orthogonal to it)."""
    import flint
    out, tsum, wsum, total = gap.plateau_1s2p(2, (), verbose=False, channels=("S", "Pe", "De"))
    assert abs(wsum + 1) < flint.arb("1e-60")
    assert len(out["S"]["orth"]) == 1 and out["S"]["orth"][0] < flint.arb("1e-100")
    assert len(out["Pe"]["orth"]) == 0 and len(out["De"]["orth"]) == 0
