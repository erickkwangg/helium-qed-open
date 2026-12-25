"""W3c run 56: the one-variable model of the steep ladder's reach (helium/checks/w3c/he_2p_sub_reach_model.py, NOTES.md
section 69 item 3): for f = r^s exp(-r) the missing norm falls with each fourfold top rung by 4^-(2s + 3) in the end,
and for a 1/r singularity (s = -1) the rest after the last rung is a third of the last step. Model only; about 2 s."""
import os
import sys

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_sub_reach_model as rm  # noqa: E402


def _ratios(rows):
    steps = [rows[i - 1][1] - rows[i][1] for i in range(1, len(rows))]
    return steps, [steps[i] / steps[i - 1] for i in range(1, len(steps))]


def test_one_over_r_gives_a_quarter_per_rung():
    rows = rm.missing_norms("-1")
    steps, ratios = _ratios(rows)
    assert all(m > 0 for _, m in rows)                       # the projection never exceeds the norm
    assert all(rows[i][1] < rows[i - 1][1] for i in range(1, len(rows)))   # nested bases: the missing norm falls
    assert abs(ratios[-1] - mp.mpf(1) / 4) < mp.mpf("0.002")
    assert abs(rows[-2][1] - steps[-2] / 3) / rows[-2][1] < mp.mpf("0.02")   # rest after a rung = last step / 3


def test_milder_singularity_falls_faster():
    _, ratios = _ratios(rm.missing_norms("-0.5", ladder=rm.LADDER[:6]))
    assert abs(ratios[-1] - mp.mpf(1) / 16) < mp.mpf("0.01")
