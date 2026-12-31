"""Tests of helium/w5/pt_split_p.py (W5 run 68): rule PT1's row with its quadrature split into parts and merged.
The fast tests use no state; the slow one runs PT1's row code at a tiny basis (Omega = 2, order 3) unsplit and split
into two and three parts, and compares every number."""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
W5 = ROOT / "helium" / "w5"
sys.path.insert(0, str(W5))

import pt_split_p as S  # noqa: E402

_RULES = {}
_LOG_RULE = S.pt.ep.log_rule


@pytest.fixture(autouse=True)
def cached_rule(monkeypatch):
    """ea_prime.log_rule, built once per order for the whole module (the arrays are only read)."""
    def cached(n=8, *args, **kwargs):
        if args or kwargs:
            return _LOG_RULE(n, *args, **kwargs)
        if n not in _RULES:
            _RULES[n] = _LOG_RULE(n)
        return _RULES[n]

    monkeypatch.setattr(S.pt.ep, "log_rule", cached)


@pytest.mark.parametrize("parts", [1, 2, 3, 5])
def test_parts_hold_whole_chunks_in_order_and_cover_the_rule(parts):
    full = S.pt.ep.log_rule(3)
    size = full[0].size
    chunk = S.pt1.CHUNK
    starts = list(range(0, size, chunk))
    seen = []
    for k in range(parts):
        pts, mine = S.part_points(3, parts, k)
        assert mine == [c for c in range(len(starts)) if c % parts == k]
        assert all(a.size == pts[0].size for a in pts) and len(pts) == len(full) == 4
        # cut in order into chunks of 1500, the part's points are exactly the rule's chunks `mine`
        sub = list(range(0, pts[0].size, chunk))
        assert len(sub) == len(mine)
        for j, c in enumerate(mine):
            lo, hi = starts[c], min(starts[c] + chunk, size)
            for a, b in zip(pts, full):
                assert np.array_equal(a[sub[j]:sub[j] + chunk], b[lo:hi])
        seen += mine
    assert sorted(seen) == list(range(len(starts)))


def test_bad_part_refused():
    for parts, index in ((0, 0), (2, 2), (2, -1), (2.0, 0)):
        with pytest.raises(ValueError):
            S.part_points(3, parts, index)


def test_rule_replaced_restores_and_refuses_other_rules():
    pts, _ = S.part_points(3, 2, 0)
    original = S.pt.ep.log_rule
    with S.rule_replaced(pts, 3):
        assert S.pt.ep.log_rule(3) is pts
        with pytest.raises(RuntimeError):
            S.pt.ep.log_rule(8)
    assert S.pt.ep.log_rule is original


def made_up_acc(seed, n=4):
    rng = np.random.default_rng(seed)
    acc = {"norm": float(rng.random()), "checkA": float(rng.random()), "checkA_scale": float(rng.random()),
           ("B", "s_a", "N"): rng.standard_normal(n), ("C", "au", "N", "E"): float(rng.standard_normal()),
           "seconds": 3.0, "y": np.random.default_rng(7).standard_normal(n)}
    return acc


def test_encode_decode_round_trip_exactly():
    acc = made_up_acc(1)
    back = S.decode(json.loads(json.dumps(S.encode(acc))))
    assert list(back) == list(acc)
    for k in acc:
        if isinstance(acc[k], np.ndarray):
            assert np.array_equal(back[k], acc[k])
        else:
            assert back[k] == acc[k]


def made_up_parts(K=2):
    full = S.pt.ep.log_rule(3)[0].size
    nchunks = len(range(0, full, S.pt1.CHUNK))
    recs = []
    for k in range(K):
        pts, mine = S.part_points(3, K, k)
        recs.append({"tool": "pt_split_p", "omega": 2, "quadrature_n": 3, "chunk": S.pt1.CHUNK, "parts": K,
                     "index": k, "chunks": mine, "points": int(pts[0].size), "N": 4, "E": "-2.1",
                     "sums": S.encode(made_up_acc(10 + k)), "seconds": 1, "host": {}, "threads": "2",
                     "peak_rss_kB": 1})
    assert sorted(c for r in recs for c in r["chunks"]) == list(range(nchunks))
    return recs


def test_merge_sums_adds_takes_maxima_and_keeps_y():
    recs = made_up_parts(3)
    m = S.merge_sums(recs)
    accs = [made_up_acc(10 + k) for k in range(3)]
    assert m["norm"] == (accs[0]["norm"] + accs[1]["norm"]) + accs[2]["norm"]
    assert m["checkA"] == max(a["checkA"] for a in accs) and m["checkA_scale"] == max(a["checkA_scale"] for a in accs)
    assert np.array_equal(m[("B", "s_a", "N")], (accs[0][("B", "s_a", "N")] + accs[1][("B", "s_a", "N")])
                          + accs[2][("B", "s_a", "N")])
    assert m["seconds"] == 9.0 and np.array_equal(m["y"], accs[0]["y"])


@pytest.mark.parametrize("what", ["missing", "duplicate", "omega", "tool", "y", "chunks", "keys", "empty"])
def test_merge_refuses(what):
    recs = made_up_parts(2)
    if what == "missing":
        recs = recs[:1]
    elif what == "duplicate":
        recs = [recs[0], dict(recs[0])]
    elif what == "omega":
        recs[1]["omega"] = 3
    elif what == "tool":
        recs[1]["tool"] = "other"
    elif what == "y":
        acc = made_up_acc(11)
        acc["y"] = acc["y"] + 1e-16 * np.abs(acc["y"]).max() * 4
        recs[1]["sums"] = S.encode(acc)
    elif what == "chunks":
        recs[1]["chunks"] = recs[1]["chunks"][:-1]
    elif what == "keys":
        acc = made_up_acc(11)
        acc["extra"] = 1.0
        recs[1]["sums"] = S.encode(acc)
    else:
        recs = []
    with pytest.raises(ValueError):
        S.merge_sums(recs)


def test_cli_refuses_to_overwrite(tmp_path):
    f = tmp_path / "x.json"
    f.write_text("{}")
    with pytest.raises(SystemExit):
        S.main(["part", "--omega", "2", "--n", "3", "--parts", "2", "--index", "0", "--out", str(f)])


def numbers(d, path=""):
    """Every number in a row's 'forms', 'rows' and check fields, keyed by its path."""
    out = {}
    if isinstance(d, dict):
        for k, v in d.items():
            out.update(numbers(v, f"{path}/{k}"))
    elif isinstance(d, (list, tuple)):
        for i, v in enumerate(d):
            out.update(numbers(v, f"{path}/{i}"))
    elif isinstance(d, (int, float)) and not isinstance(d, bool):
        out[path] = float(d)
    return out


@pytest.mark.slow
def test_split_equals_unsplit_at_a_tiny_basis():
    """PT1's row code at (Omega, order) = (2, 3): split into 2 and into 3 parts, merged, against the unsplit row."""
    one = S.pt.row(2, n=3, chunk=S.pt1.CHUNK, noise_eps=S.pt1.NOISE_EPS, check_b=True)
    ref = numbers({k: one[k] for k in ("forms", "rows", "norm_ratio", "checkA_dev", "checkA_scale", "N")})
    for K in (2, 3):
        parts = [S.run_part(2, 3, K, k) for k in range(K)]
        parts = [json.loads(json.dumps(p, default=float)) for p in parts]  # as stored on disk
        two = S.merged_row(parts)
        assert two["E"] == one["E"] and two["N"] == one["N"] and two["split"]["parts"] == K
        got = numbers({k: two[k] for k in ("forms", "rows", "norm_ratio", "checkA_dev", "checkA_scale", "N")})
        assert set(got) == set(ref)
        assert two["checkA_dev"] == one["checkA_dev"] and two["checkA_scale"] == one["checkA_scale"]
        worst = 0.0
        for k, v in ref.items():
            scale = max(abs(v), 1e-30)
            if "checkD" in k or "checkC" in k or "checkB" in k or "noise" in k or "asymmetry" in k:
                continue  # differences of nearly equal numbers; compared absolutely below
            worst = max(worst, abs(got[k] - v) / scale)
        assert worst < 1e-11, worst
        for lab in ("3Po", "1Po"):
            for var in ("full", "nuclear"):
                a, b = one["rows"][var][lab], two["rows"][var][lab]
                assert math.isclose(a["row"], b["row"], rel_tol=1e-12)
                assert abs((a["row_noise"] - a["row"]) - (b["row_noise"] - b["row"])) < 1e-13 * abs(a["row"])
                fa, fb = one["forms"][var][lab], two["forms"][var][lab]
                for c in ("checkC_rel", "checkD_sg_dev", "checkD_T_rel"):
                    assert math.isclose(fa[c], fb[c], rel_tol=1e-6, abs_tol=1e-14), (c, fa[c], fb[c])
