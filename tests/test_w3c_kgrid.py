"""W3c run 14: the k grid of he_kgrid.py (NOTES.md section 22). Fast: closed-form pole sums only, and the stored output."""
import os
import re
import sys

import mpmath as mp
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_kgrid  # noqa: E402


def _pole_sum(k, poles):
    """k P(k) for P = sum w / (Delta + k), the form P_N has on any basis."""
    return sum(w * k / (d + k) for d, w in poles)


def _exact(poles, a, b):
    """int_a^b k / (Delta + k) dk = (b - a) - Delta ln((Delta + b) / (Delta + a))."""
    return sum(w * ((b - a) - d * mp.log((d + b) / (d + a))) for d, w in poles)


# a model spectrum like helium 2³S -> ³Pᵒ: the 2³P pole just above d0, a Rydberg-like cluster, a pseudo-continuum
# and steep pseudostates out to 10^8
POLES = [("0.04207", "1.3"), ("0.11", "0.4"), ("0.14", "0.2"), ("0.175", "0.5"), ("0.9", "2"), ("7", "3"),
         ("60", "4"), ("900", "5"), ("2.0e4", "4"), ("6.0e5", "3"), ("1.0e8", "2")]


@pytest.mark.parametrize("panel", he_kgrid.PANELS)
def test_grid_on_pole_sums(panel):
    """G(12) integrates a sum of simple poles on the negative axis to 1e-9 relative on every panel."""
    with mp.workdps(40):
        poles = [(mp.mpf(d), mp.mpf(w)) for d, w in POLES]
        exact = _exact(poles, mp.mpf(panel[1]), mp.mpf(panel[2]))
        got = mp.fsum(wt * _pole_sum(k, poles) for k, wt in he_kgrid.nodes(panel, 12))
        assert abs(got - exact) < mp.mpf("1e-9") * abs(exact)
        got16 = mp.fsum(wt * _pole_sum(k, poles) for k, wt in he_kgrid.nodes(panel, 16))
        assert abs(got16 - exact) < abs(got - exact) + mp.mpf("1e-30")


def test_nodes_inside_panels():
    with mp.workdps(30):
        for p in he_kgrid.PANELS:
            ks = [k for k, _ in he_kgrid.nodes(p, 10)]
            assert all(p[1] < k < p[2] for k in ks)
            assert abs(mp.fsum(w for _, w in he_kgrid.nodes(p, 10)) - (p[2] - p[1])) < mp.mpf("1e-9") * (p[2] - p[1])


def test_stored_output():
    """The committed run: on every case and panel, G(12) is within 1e-8 of the reference (absolute, in the k integral;
    the largest, 5.2e-9, is P2 on the steep basis 'std'). Rule HE-E2 allows u_quad = 1e-6."""
    text = open(os.path.join(W3C, "he_kgrid_output.txt"), encoding="utf-8").read()
    blocks = re.split(r"\n(?=\d\. )", text)
    assert len([b for b in blocks if re.match(r"\d\. ", b)]) == 3
    for b in blocks:
        if not re.match(r"\d\. ", b):
            continue
        header = re.search(r"panel((?:\s+n = \d+)+)", b).group(1)
        ns = [int(x) for x in re.findall(r"n = (\d+)", header)]
        for row in re.findall(r"\n   (P\d) +(.*)", b):
            vals = [float(x) for x in row[1].split()]
            assert abs(vals[ns.index(12)]) < 1e-8, (b[:40], row)
