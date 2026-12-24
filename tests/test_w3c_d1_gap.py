"""W3c run 32: the gap between psi's own D_1 of P_L1 and appendix A's printed D_1, measured by differences of the helium
rows between trial functions (helium/checks/w3c/he_d1_gap.py; NOTES.md section 43).

Fast: the stored rows (he_el1_rows/d1_gap_half7.json, about 15 minutes to make, not rerun here) against the certified
rows of runs 28 and 29 where both exist, A_1 on S(7) against section 39, the second-order terms against he_ea's E'_A
rows, and the fit run again against the stored output.
"""
import json
import os
import re
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_d1_gap as G  # noqa: E402


@pytest.fixture(autouse=True, scope="module")
def _restore_precision():
    """fit() and he_pl1_bown.moments set mpmath's precision; later tests in the same process must not inherit it."""
    import flint
    dps, prec = mp.mp.dps, flint.ctx.prec
    yield
    mp.mp.dps, flint.ctx.prec = dps, prec


def _rows():
    with open(G.ROWS) as fh:
        return json.load(fh)


def test_rows_cover_the_grid_and_pass_the_certified_check():
    """Every psi has every k; the approx solve's parts equal the certified solve's at k = 10^4 far below their use."""
    st = _rows()
    for om in G.PSIS:
        r = st[str(om)]
        assert set(r["rows"]) == set(G.KS)
        assert r["N"] == 848
        assert r["check"]["k"] == G.CHECK_K and r["check"]["max_diff"] < 1e-40 and r["check"]["max_rad"] < 1e-40
        assert r["serr"] < 1e-35 and float(r["qroute"]) < 1e-35


def test_s7_rows_meet_run29_certified_rows():
    """On psi = S(7) the approx-solve rows of T_A and T_Q equal run 29's certified rows (he_pl1_parts_rows/half.json)
    at all nine shared k, and A_1's delta psi_A part is the same number."""
    r = _rows()["7"]
    with open(os.path.join(HERE, "he_pl1_parts_rows", "half.json")) as fh:
        old = json.load(fh)
    mp.mp.dps = 30
    assert abs(mp.mpf(r["a1a"]) - mp.mpf(old["a1a"])) < 1e-20
    for kk in old["kTA"]:
        assert abs(mp.mpf(r["rows"][kk]["kTA"]) - mp.mpf(old["kTA"][kk])) < 1e-20
        assert abs(mp.mpf(r["rows"][kk]["kTQ"]) - mp.mpf(old["kTQ"][kk])) < 1e-20


def test_pver_meets_run28_rows():
    """k P_ver,N with the exact <P^2> equals run 28's rows on half at omega 7 (he_pl1_cn_output.txt) for S(5) to S(7)."""
    text = open(os.path.join(HERE, "he_pl1_cn_output.txt"), encoding="utf-8").read()
    st = _rows()
    mp.mp.dps = 30
    for om in G.PSIS:
        block = text.split(f"half at omega 7 (sub-matrix): psi S({om})")[1].split("seconds for this basis")[0]
        for kk in ("100", "1000", "10000", "100000", "1000000"):
            m = re.search(rf"\n  k +{kk}  P_ver,N = \S+   k P_ver,N = (\S+)", block)
            assert abs(mp.mpf(st[str(om)]["rows"][kk]["kPver_exact"]) - mp.mpf(m.group(1))) < 1e-14


def test_a1_on_s7_and_second_order_terms():
    """A_1 on S(7) is section 39's -33.988 936; each stored second-order solve gives he_ea's E'_A row on R(10; 8) + D5."""
    st = _rows()
    mp.mp.dps = 30
    a1 = mp.mpf(st["7"]["a1a"]) + mp.mpf(st["7"]["a1q"])
    assert abs(a1 - mp.mpf("-33.988936")) < 1e-6
    with open(G.SECOND) as fh:
        sec = json.load(fh)
    text = open(os.path.join(HERE, "he_ea_output.txt"), encoding="utf-8").read()
    for om in (5, 6):
        block = text.split(f"he_ea.py resp {om} 10")[1].split("\n## ")[0]
        row = re.search(r"F\(10; 8; D5\)  N 472  (\S+)", block).group(1)
        assert mp.nstr(mp.mpf(sec[str(om)]["EA"]), 12) == mp.nstr(mp.mpf(row), 12)
        assert abs(mp.mpf(st[str(om)]["EA"]) - mp.mpf(row)) < 1e-9


def test_fit_reproduces_stored_output():
    """`fit` run again prints the dD of the stored output, form by form and window by window."""
    out = G.fit()
    text = open(os.path.join(HERE, "he_d1_gap_output.txt"), encoding="utf-8").read()
    n = 0
    for (a, name, lo, hi), (dD, dg, kap, rms) in out.items():
        assert f"dD = {mp.nstr(dD, 6):>10s}" in text
        n += 1
    assert n >= 40
