"""W3c run 74: alpha' of P_ver's 2³S pole in 2³P from W3c's 2³S code (helium/checks/w3c/he_2p_alpha.py, NOTES.md
section 88). The first test checks the exact identities on small sets (25 s); the second compares with run 73's stored
Laurent coefficient (an estimate on both sides, so a tolerance from the measured gap; 107 s). Both are slow."""
import json
import os
import sys

import mpmath as mp
import pytest

pytestmark = pytest.mark.slow

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)


def test_exact_checks_small():
    import he_2p_alpha as al
    ps, prims, rs = al.side_small(2, 3)
    assert abs(rs["s_dot_c"]) < mp.mpf("1e-40")          # <s|delta psi_A> = 0 (the bordered solve's constraint)
    r = al.ratio(2, ps, prims, rs)
    assert r["Q->1 route against po.b_vector"] < mp.mpf("1e-40")   # q_side with Q -> 1 is po.b_vector (two codes)
    assert r["n_phi"] == 20
    assert 1 < r["t"] < 2.5                                 # a poor basis: only the sign and size are fixed


def test_against_run73():
    import he_2p_alpha as al
    ps, prims, rs = al.side_2s(7, 10)
    with open(os.path.join(HERE, "he_2p_alpha_rows", "psi7_R10.json")) as fh:
        stored = {r["omega"]: r for r in json.load(fh)}
    for omega in (4, 5):
        r = al.ratio(omega, ps, prims, rs)
        assert r["Q->1 route against po.b_vector"] < mp.mpf("1e-40")
        assert abs(r["t"] - mp.mpf(stored[omega]["t"])) < mp.mpf("1e-20")   # the stored row, reproduced
        gap = r["t"] - al.stored(omega)["alpha'/(2A)"]
        assert abs(gap) < mp.mpf("3e-4"), gap               # section 88: -1.2e-4 and -1.5e-4 at omega 4 and 5
