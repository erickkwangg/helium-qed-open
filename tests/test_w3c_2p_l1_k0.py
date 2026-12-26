"""W3c run 74: the k = 0 guard g1 = T_d,N(0) + T_Q,N(0) + P_ver,N(0) - P_L1(0) of P_L1 for 2³P
(helium/checks/w3c/he_2p_l1_k0.py, NOTES.md section 89), re-formed at omega 2 against the stored row (35 s: slow)."""
import json
import os
import sys

import mpmath as mp
import pytest

pytestmark = pytest.mark.slow

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)


def test_guard_omega2():
    import he_2p_l1_k0 as g
    with open(os.path.join(HERE, "he_2p_l1_k0_rows_2_3_4_5.json")) as fh:
        stored = {r["omega"]: r for r in json.load(fh)}[2]
    r = g.guard(2, workers=2)
    for key in ("P_L1(0)", "T_d,N(0) B", "T_d,N(0) A", "T_Q,N(0)", "P_ver,N(0)", "g1 B", "g1 A"):
        assert abs(r[key] - mp.mpf(stored[key])) < mp.mpf("1e-15"), key
    assert abs(r["T_d(0) length B"] - mp.mpf("-1.3353491242557")) < mp.mpf("1e-12")   # section 83's length form
    assert mp.mpf("0.11") < r["g1 B"] < mp.mpf("0.13")
