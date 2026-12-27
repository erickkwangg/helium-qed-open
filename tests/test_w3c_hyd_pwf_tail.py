"""W3c run 102: the dphi part of the one-electron ladder model (helium's P_pwf analogue) through rule HE-E1's tail
estimator (helium/checks/w3c/hyd_pwf_tail.py, NOTES.md section 118). One electron only; no helium number."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import hyd_pl1_ladder as hl  # noqa: E402
import hyd_pwf_tail as pt  # noqa: E402

W0 = (300, 10000)


@pytest.fixture(scope="module")
def out():
    with mp.workdps(40):
        res = pt.table(workers=1)
        res["intrinsic_2p"] = pt.intrinsic_2p(forms=("EFGHI", "EFGHI+d"), windows=(W0,))
        res["ver"] = pt.ver_offset(forms=("EFGHI", "EFGHI+d"), windows=(W0,))
        return res


def test_unit_offset_is_minus_dI1_dA1():
    """T1 + K equals the estimator's dI1/dA1 printed by run 31 (hep_el1_tail_output.txt, window (300, 1e4)), and the
    +d forms hold a unit offset exactly (d0 = 1, no tail)."""
    with mp.workdps(40):
        T1 = pt.unit_offset()
        for form, printed in (("EFGHI", "165383.0"), ("EGHI", "58390.7"), ("EFGH", "103172.0")):
            assert abs(T1[(form, W0)] + pt.K - mp.mpf(printed)) < mp.mpf("0.6"), form
        text = open(os.path.join(HERE, "hep_el1_tail_output.txt"), encoding="utf-8").read()
        assert "EFGHI   d/dA1 -165383.0" in text and "EGHI    d/dA1 -58390.7" in text
        pts = [(mp.mpf(k), mp.mpf(k) ** mp.mpf("1.5")) for k in pt.ks()]
        for form in pt.D_FORMS:
            T, d0 = pt.fit_tail_d(pts, form, W0)
            assert abs(d0 - 1) < mp.mpf("1e-25") and abs(T) < mp.mpf("1e-25"), form


def test_stored_rows_match_their_bases():
    """Every stored P2 record of the ladder model (hyd_pl1_ladder's 55 bases less the three L200 checks, which the
    tables do not use) has the 8 P2 nodes and the limit of hyd_pl1_ladder's record of the same basis; one small basis
    is rebuilt."""
    store = json.load(open(pt.ROWS))
    low = json.load(open(hl.ROWS))
    nodes = pt.ks()
    assert len(nodes) == 8
    n = 0
    for key, rec in store.items():
        if key.startswith("ver "):
            continue
        n += 1
        assert sorted(rec["rows"]) == sorted(nodes), key
        assert mp.almosteq(mp.mpf(rec["lim_d"]), mp.mpf(low[key]["lim_d"]), rel_eps=mp.mpf(10) ** -40), key
    assert n == 52 and not any(k.endswith(" L200") for k in store)
    key = "2p Z1 r2 core6 steep2"
    with mp.workdps(40):
        R = hl.GRows("2p", 1, hl.funcs_of("r2", 1, 6, 2, "2p"))
        for k in nodes[::3]:
            d, _ = R.parts(k)
            assert mp.almosteq(mp.mpf(d.mid().str(50, radius=False)), mp.mpf(store[key]["rows"][k][0]),
                               rel_eps=mp.mpf(10) ** -40)


def test_diffuse_2p_gap_is_an_offset(out):
    """The diffuse 2p's (Z = 1) bottom, density and core steps move its dphi rows by Delta gap on the whole fit
    window; with the exact A1 rule HE-E1's EFGHI makes their total 16.5 times Delta gap x K; the fitted offset
    (EFGHI+d) reads Delta gap to 1 % and leaves 100 to 800 per Delta gap."""
    steps = out[("2p", 1)]["steps"]
    offset_steps = [s for s in steps if s not in (("r2xa", "r2xxa"), ("r2xql", "r2xqll"))]
    assert len(offset_steps) == 19
    for s in offset_steps:
        dg, dI, shape, tot = steps[s]
        assert all(mp.mpf("0.99") < v < mp.mpf("1.07") for _, v in shape), s
        assert mp.mpf("1.0e4") < dI / dg < mp.mpf("1.03e4"), s
        assert mp.mpf("1.65e5") < tot[("EFGHI", W0)][0] / dg < mp.mpf("1.67e5"), s
        assert mp.mpf("100") < tot[("EFGHI+d", W0)][0] / dg < mp.mpf("800"), s
        assert abs(tot[("EFGHI+d", W0)][1] / dg - 1) < mp.mpf("0.01"), s


def test_compact_1s_gap_is_beyond_the_grid(out):
    """For 1s (Z = 2) the gap is not on the window: the steps' Delta Y / Delta gap stays below 0.02 there, the
    basis's own limit would remove an offset the rows do not carry (about -1.65e5 per Delta gap), and the fitted
    offset takes under 3 % of Delta gap."""
    for s, (dg, dI, shape, tot) in out[("1s", 2)]["steps"].items():
        assert all(abs(v) < mp.mpf("0.02") for _, v in shape), s
        assert tot[("EFGHI", W0)][1] / dg < mp.mpf("-1.6e5"), s
        assert abs(tot[("EFGHI+d", W0)][1] / dg) < mp.mpf("0.03"), s
    left = out[("1s", 2)]["lefts"]["r2xq"][2]
    assert abs(left[("EFGHI", W0)][0]) < mp.mpf("0.01") and left[("EFGHI", W0)][1] > 80


def test_intrinsic_and_ver(out):
    """The +d form's own error on the exact 2p rows (Z = 2) is about twice EFGHI's (run 75's -3.27e-5), and on run
    98's P_ver model it does not tame the bottom kind (EFGHI 3.95e7 per Delta g, section 114; EFGHI+d negative)."""
    intr = out["intrinsic_2p"]
    assert abs(intr[(2, "EFGHI", W0)][0] - mp.mpf("-3.27e-5")) < mp.mpf("1e-7")
    assert mp.mpf("-8e-5") < intr[(2, "EFGHI+d", W0)][0] < mp.mpf("-5e-5")
    dg, dI, res = out["ver"][("r2xa", "r2xa +5@5")]
    assert abs(res[("EFGHI", W0)][0] / dg / mp.mpf("3.95e7") - 1) < mp.mpf("0.01")
    assert mp.mpf("-2e7") < res[("EFGHI+d", W0)][0] / dg < mp.mpf("-1e7")


def test_low_part_is_small():
    """On [1, 10], which the 2p tables leave out, two offset steps of the diffuse 2p add a few units per Delta gap
    (int_1^10 (Delta Y - Delta gap) dk / Delta gap: -4.56 and +0.388 in the output), against the fitted offset's
    100 to 800 per Delta gap above 10."""
    lp = pt.low_part(steps=[("r2", "r2a"), ("r2xq", "r2xq5")])
    assert abs(lp[("r2", "r2a")] - mp.mpf("-4.56")) < mp.mpf("0.01")
    assert abs(lp[("r2xq", "r2xq5")] - mp.mpf("0.388")) < mp.mpf("0.001")
