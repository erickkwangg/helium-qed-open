"""Tests of helium/w5/fo_split_p.py (W5 run 91): run 81's 3F^o (Q_D) row with its quadrature split into parts and
merged. The fast tests use no state; the slow one runs the row code at a tiny basis (Omega = 2, Omega_F = 1, order 3)
unsplit and split into three parts, and compares every number."""

import copy
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "helium" / "w5"))

import fo_split_p as S  # noqa: E402

_RULES = {}
_LOG_RULE = S.fo.ep.log_rule


@pytest.fixture(autouse=True)
def cached_rule(monkeypatch):
    """ea_prime.log_rule, built once per order for the whole module (the arrays are only read)."""
    def cached(n=8, *args, **kwargs):
        if args or kwargs:
            return _LOG_RULE(n, *args, **kwargs)
        if n not in _RULES:
            _RULES[n] = _LOG_RULE(n)
        return _RULES[n]

    monkeypatch.setattr(S.fo.ep, "log_rule", cached)


def fake_parts(K, n=3, N_f=4):
    """Made-up part records of a row at order n: each part's sums are numbers tied to its chunks."""
    size = S.fo.ep.log_rule(n)[0].size
    starts = list(range(0, size, S.CHUNK))
    y = np.random.default_rng(1).standard_normal(N_f)
    recs = []
    for k in range(K):
        pts, mine = S.split.part_points(n, K, k)
        acc = {"norm": 0.25 * (k + 1), "split_X": 1e-16 * (k + 1), "split_u": 2e-16 * (K - k), "max_X": 3.0 + k,
               "max_u": 7.0 - k}
        for key in ("s_a", "s_a_ps", "s_g", "s_g_kin", "s_gy", "s_gy_kin"):
            acc[key] = np.arange(N_f, dtype=float) * (k + 1)
        for key in ("au", "guu", "ay", "gyy", "uu"):
            acc[key] = 0.5 * (k + 1)
        acc["seconds"] = 10.0 * (k + 1)
        acc["y"] = y
        acc["points"] = int(pts[0].size)
        recs.append({"tool": "fo_split_p", "omega": 2, "omega_f": 1, "quadrature_n": n, "chunk": S.CHUNK,
                     "parts": K, "index": k, "chunks": mine, "points": int(pts[0].size), "N": 20, "N_f": N_f,
                     "E": "-2.13", "sums": S.split.encode(acc), "seconds": 1, "host": {}, "threads": "1",
                     "peak_rss_kB": 1})
    assert sorted(c for r in recs for c in r["chunks"]) == list(range(len(starts)))
    return recs


def test_the_tool_shares_ea_prime_and_the_chunk():
    assert S.fo.ep is S.split.pt.ep and S.split.pt1.CHUNK == S.CHUNK == 1500


@pytest.mark.parametrize("K", [1, 2, 3])
def test_merge_adds_sums_takes_maxima_and_keeps_y(K):
    recs = fake_parts(K)
    acc = S.merge_sums(recs)
    assert acc["norm"] == sum(0.25 * (k + 1) for k in range(K))
    assert acc["split_X"] == 1e-16 * K and acc["split_u"] == 2e-16 * K
    assert acc["max_X"] == 3.0 + K - 1 and acc["max_u"] == 7.0
    assert np.array_equal(acc["s_g"], np.arange(4, dtype=float) * sum(k + 1 for k in range(K)))
    assert acc["au"] == 0.5 * sum(k + 1 for k in range(K))
    assert acc["points"] == S.fo.ep.log_rule(3)[0].size and isinstance(acc["points"], int)
    assert np.array_equal(acc["y"], S.split.decode(recs[0]["sums"])["y"])
    assert math.isclose(acc["seconds"], sum(10.0 * (k + 1) for k in range(K)))


def test_merge_refuses_incomplete_mixed_or_inconsistent_sets():
    recs = fake_parts(3)
    with pytest.raises(ValueError):
        S.merge_sums([])
    with pytest.raises(ValueError):
        S.merge_sums(recs[:2])                           # a part missing
    with pytest.raises(ValueError):
        S.merge_sums(recs + [copy.deepcopy(recs[0])])    # a part twice
    for key, val in (("omega_f", 2), ("E", "-2.14"), ("N_f", 5), ("tool", "pt_split_p"), ("quadrature_n", 4)):
        bad = copy.deepcopy(recs)
        bad[1][key] = val
        with pytest.raises(ValueError):
            S.merge_sums(bad)
    bad = copy.deepcopy(recs)                            # chunks not covered once each
    bad[1]["chunks"] = bad[0]["chunks"]
    with pytest.raises(ValueError):
        S.merge_sums(bad)
    bad = copy.deepcopy(recs)                            # y differs
    acc = S.split.decode(bad[2]["sums"])
    acc["y"] = acc["y"] + 1e-300
    acc["y"][0] += 1.0
    bad[2]["sums"] = S.split.encode(acc)
    with pytest.raises(ValueError):
        S.merge_sums(bad)
    bad = copy.deepcopy(recs)                            # sums formed on other points than the part's
    acc = S.split.decode(bad[0]["sums"])
    acc["points"] = acc["points"] + 1
    bad[0]["sums"] = S.split.encode(acc)
    with pytest.raises(ValueError):
        S.merge_sums(bad)


def test_merged_row_refuses_a_row_of_other_sizes(monkeypatch):
    recs = fake_parts(2)
    calls = {}

    def fake_row(omega, omega_f, n=8, chunk=1500, prec=512, noise_eps=1e-13, check_b=True, y=None):
        calls["args"] = (omega, omega_f, n, chunk, prec, noise_eps, check_b)
        st = type("St", (), {"basis": [0] * 21})()           # one basis function too many
        return S.fo.quadrature_sums(st, [0] * 4, n=n, chunk=chunk, check_b=check_b)

    monkeypatch.setattr(S.fo, "row", fake_row)
    with pytest.raises(RuntimeError):
        S.merged_row(recs)
    assert calls["args"] == (2, 1, 3, 1500, 512, 1e-13, True)
    assert S.fo.quadrature_sums.__name__ == "quadrature_sums"   # restored after the failure


@pytest.mark.slow
def test_split_row_equals_the_unsplit_row_on_a_small_basis():
    """fo.row at (2, 1, 3) unsplit, and as the merge of three parts: every number agrees to rounding, the integers
    and strings exactly."""
    ref = S.fo.row(2, 1, n=3)
    st = S.fo.sp1.solve_p(2, prec=512)[0]
    parts = [S.run_part(2, 1, 3, 3, k, state=st) for k in range(3)]
    nch = len(range(0, S.fo.ep.log_rule(3)[0].size, S.CHUNK))
    assert [p["chunks"] for p in parts] == [[c for c in range(nch) if c % 3 == k] for k in range(3)]
    m = S.merged_row(parts)
    skip = {"seconds", "seconds_state", "seconds_matrices", "seconds_quadrature", "split"}

    def walk(a, b, path=""):
        if isinstance(a, dict):
            assert set(a) == set(b) - {"split"} or set(a) == set(b), path
            for k in a:
                if k not in skip:
                    walk(a[k], b[k], f"{path}/{k}")
        elif isinstance(a, float) and path.endswith("checkB_dev"):
            assert abs(a - b) <= 1e-14 * ref["form"]["checkB_scale"], path     # a difference of two roundings
        elif isinstance(a, float):
            assert abs(a - b) <= 1e-14 * max(abs(a), 1e-300), (path, a, b)
        else:
            assert a == b, (path, a, b)

    walk(ref, m)
    assert m["split"]["parts"] == 3 and len(m["split"]["part_seconds"]) == 3
