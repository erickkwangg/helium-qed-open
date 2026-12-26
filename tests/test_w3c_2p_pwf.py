"""W3c run 70: P_pwf of helium 2³P in the three even channels, its Q part by parts and its delta psi part, at k >= 0 with
the 2³S pole deflated (helium/checks/w3c/he_2p_pwf.py; helium/checks/w3c/NOTES.md section 84). Blind checker code; the
numbers are estimates on finite bases, the checks compare two routes to the same exact quantity."""
import json
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)


@pytest.fixture(scope="module")
def W():
    import mpmath as mp
    import he_2p_pwf as mod
    mp.mp.dps = mod.ea.DPS
    return mod


def test_q1_by_parts_equals_run36_sources(W):
    """(Q1): with Q -> 1 the by-parts vectors (derivative on the channel function) equal run 36's velocity sources
    (derivative on Phi, exact rationals) in all three channels, steep pairs included."""
    out = W.check_q1(2, steep=("10",))
    assert set(out) == {"S", "Pe", "De"}
    for L, (n, worst) in out.items():
        assert n > 20
        assert float(worst) < 1e-40, (L, worst)


def test_q1_fails_when_broken(W):
    """The controls: one term changed in the ³Pᵉ or the ³Dᵉ vector makes (Q1) fail in that channel only."""
    for L in ("Pe", "De"):
        out = W.check_q1(2, steep=(), broken=L)
        assert float(out[L][1]) > 0.1, L
        for other in set(out) - {L}:
            assert float(out[other][1]) < 1e-40


def test_q2_length_form_equals_closed_form(W):
    """(Q2) at k = 0: -2 sum_L W_L q'^T S^-1 l / N on chan_for(2) equals he_2p_dpsi.closed_k0's Q part
    2 <(Q - <Q>) Phi|R . grad Phi>/N (rgrad, another code), and that value is run 69's (NOTES.md section 83)."""
    out = W.check_q2(2)
    assert abs(float(out["length"] - out["closed"])) < 1e-35
    assert abs(float(out["closed"]) - (-1.044013432)) < 1e-9
    assert abs(float(out["solve"] - out["closed"])) < 0.02          # Phi's residual at omega 2
    for L, v in out["q1"].items():
        assert float(v) < 1e-40, L


@pytest.mark.slow
def test_rows_small_basis(W):
    """The rows on a small case (omega 2, channel ladder (10, 160)): check (a), deflated plus pole against plain
    solves, for all three parts; and the rows are finite and of the expected signs at large k."""
    W.LADDERS["t"] = ("10", "160")
    r = W.rows(2, "t", 2, ks=("0", "1", "1000"), check_k="1")
    a = [row for row in r["rows"] if "(a)" in row][0]["(a)"]
    for k, v in a.items():
        assert abs(float(v)) < 1e-60, (k, v)
    big = [row for row in r["rows"] if row["k"] == "1000"][0]
    for k in ("B", "A", "Q"):
        assert float(big[k]) < 0
        assert float(r["limit"][k]) < 0


def test_stored_rows(W):
    """The stored rows (he_2p_pwf_rows/*.json): check (a) small, the k = 0 Q part by the solves near the closed form
    (Phi's residual), and k T_u(k) at the top node within 2 % of the basis's limit."""
    folder = os.path.join(W3C, "he_2p_pwf_rows")
    files = sorted(f for f in os.listdir(folder) if f.endswith(".json")) if os.path.isdir(folder) else []
    assert files, "no stored rows"
    for name in files:
        with open(os.path.join(folder, name), encoding="utf-8") as fh:
            r = json.load(fh)
        rows = {row["k"]: row for row in r["rows"]}
        for k, v in [row for row in r["rows"] if "(a)" in row][0]["(a)"].items():
            assert abs(float(v)) < 1e-40, (name, k, v)
        q0 = float(rows["0"]["Q"])
        assert abs(q0 - float(r["T_Q(0) closed"])) < 1e-3, name
        top = max(rows, key=float)
        for k in ("B", "A", "Q"):
            kt = float(top) * float(rows[top][k])
            assert abs(kt - float(r["limit"][k])) < 0.02 * abs(float(r["limit"][k])), (name, k)
