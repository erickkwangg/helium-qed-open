"""W3c run 29: P_pwf's parts T_A and T_Q at large k (helium/checks/w3c/he_pl1_parts.py; NOTES.md section 40).

Fast: the SymPy model of the per-part large-k terms, and the stored rows (he_pl1_parts_rows/) against run 24's stored
rows and against the stored output's table. The rows themselves take 10 to 15 minutes per ladder and are not rerun here.
"""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_pl1_parts as P  # noqa: E402


@pytest.fixture(autouse=True, scope="module")
def _restore_precision():
    """table() and the checks set mpmath's precision; later tests in the same process must not inherit it."""
    import flint
    dps, prec = mp.mp.dps, flint.ctx.prec
    yield
    mp.mp.dps, flint.ctx.prec = dps, prec


def test_model_splits_b_and_c():
    """Leading singular terms at one nucleus: T_Q carries twice the printed B_1, T_A twice the printed C_1."""
    bq, ca = P.model()
    assert bq == 2 and ca == 2


@pytest.mark.parametrize("ladder", ["half", "halfx"])
def test_stored_rows_meet_run24(ladder):
    """The stored rows cover the k list, are certified far below their use, and equal run 24's rows where both exist."""
    with open(os.path.join(P.ROWS, f"{ladder}.json")) as fh:
        r = json.load(fh)
    assert set(r["kTA"]) == set(P.KS) == set(r["kTQ"])
    assert r["rad"] < 1e-30
    ta, tq = P._stored_run24(ladder)
    mp.mp.dps = 30
    for kk in ("100", "1000", "10000"):
        assert abs(mp.mpf(r["kTA"][kk]) - ta[kk]) < 1e-12
        assert abs(mp.mpf(r["kTQ"][kk]) - tq[kk]) < 1e-12


def test_table_reproduces_stored_output():
    """`table` run again prints the implied D_1 that the stored output holds (to its 7 printed digits)."""
    R, out = P.table()
    text = open(os.path.join(HERE, "he_pl1_parts_output.txt"), encoding="utf-8").read()
    for kk in ("100", "1000", "10000"):
        assert mp.nstr(out[("half", kk)][1], 7) in text
