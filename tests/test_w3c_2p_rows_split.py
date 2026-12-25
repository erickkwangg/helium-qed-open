"""W3c run 65: the subtracted rows of P_L3 for 2³P in two jobs by channel group (helium/checks/w3c/he_2p_rows_split.py,
NOTES.md section 78). Fast: the stored omega 2 parts sum to the stored one-job rows. Slow: one part recomputed.
"""
import json
import os
import sys

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

mp = pytest.importorskip("mpmath")
STD5 = tuple("5 10 40 160 640 2560".split())


def test_parts_sum_to_one_job_rows_omega2():
    """The odd (Fo, Do, Po) and even (S, Pe, De) parts on omega 2 with the std5 ladder sum to the rows and A3_N that one
    job over all six channels stored (he_2p_sub_rows fastrows), to the stored digits."""
    import he_2p_a3_fit as af
    import he_2p_rows_split as rs
    rows, A3N = rs.combine(2, "std5", write=False)
    ref = af.stored()[(2, STD5)]
    for k in (1000, 10000):
        assert abs(rows[k] / ref[k] - 1) < 1e-10
    assert abs(A3N - ref["A3N"]) < 1e-9


@pytest.mark.slow
def test_even_part_recomputed_omega2():
    """part() on omega 2, std5, even channels at k = 1000 gives the stored part again (about 20 s)."""
    import he_2p_rows_split as rs
    out = rs.part(2, "std5", "even", ks=(1000,), save=False)
    ref = json.load(open(rs.part_path(2, "std5", "even"), encoding="utf-8"))
    assert abs(mp.mpf(out["rows"]["1000"]) / mp.mpf(ref["rows"]["1000"]) - 1) < 1e-30
