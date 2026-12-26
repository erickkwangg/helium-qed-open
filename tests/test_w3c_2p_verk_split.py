"""W3c run 74: run 73's stored P_ver rows of 2³P split by channel at large k (helium/checks/w3c/he_2p_verk_split.py,
NOTES.md section 88): the channel limits c_L from the exact channel matrices add up to run 73's stored c_N, and the
channel parts D_L to its stored k (P_ver,N - c_N)."""
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c"))


def test_split_omega2():
    import he_2p_verk_split as sp
    out = sp.split(2, "none")
    for r in out["rows"]:
        assert abs(mp.mpf(r["sum - stored"])) < mp.mpf("1e-12")
    assert abs(mp.mpf(out["sum c_L - <P^2>/2 - stored c_N"])) < mp.mpf("1e-11")   # c_N is stored to 12 digits
    assert abs(mp.mpf(out["c_L"]["De"]) - mp.mpf("1.100096171")) < mp.mpf("1e-9")


def test_pk_limits_omega2():
    import he_2p_verk_split as sp
    out = sp.pk_split(2, "none", ks=("1000",))
    cl, sizes = sp.c_parts(2, "none")
    assert sizes == out["sizes"]
    for L, v in cl.items():          # two routes to W_L b^T S^-1 b / N (he_2p_pk.Channels and dp.State, two normalizations)
        assert abs(mp.mpf(out["l_L"][L]) - 2 * v) < mp.mpf("1e-18") * abs(v)
