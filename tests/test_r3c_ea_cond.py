"""R3c (blind checker), run 6: tests of helium/checks/r3c/ea_cond.py (E'_A with near-duplicate directions of the
response basis dropped by a pivoted Cholesky of the scaled overlap matrix; rule EA-4, NOTES.md 4m).

1. The pivoted Cholesky finds the rank of a matrix with known rank, takes pivots with non-increasing residuals,
   and gives nested subsets for decreasing thresholds.
2. On the full response basis the subset solver gives the same E'_A as run_ea_sep.second_order_sep.
3. The property the rule rests on: for one psi and one b, a subset gives a value that is not lower than the value
   on a larger subset that contains it (the subsets of decreasing thresholds are nested).
"""
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import flint  # noqa: E402
import ea_cond  # noqa: E402
import ea_p06c  # noqa: E402
import ops  # noqa: E402
import run_ea_sep  # noqa: E402
from solver import build_matrices, hylleraas_set, lowest_eigenvalue  # noqa: E402


def small_state(tmp_path, omega=3):
    basis = hylleraas_set(omega, "5/2", "4/5", triplet=True)
    H, S = build_matrices(basis, 2, triplet=True)
    energy, x = lowest_eigenvalue(H, S, -2.1752, prec=256)
    flint.ctx.prec = 256
    xa = flint.arb_mat(x)
    s = (xa.transpose() * flint.arb_mat(S) * xa)[0, 0]
    d = {"state": "2S3", "Z": 2, "omega": omega, "kind": "single", "pairs": [["5/2", "4/5"]], "N": len(basis),
         "energy": energy.str(40, radius=False), "xSx": s.str(40, radius=False),
         "primitives": [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis],
         "x": [x[k, 0].str(40, radius=False) for k in range(len(basis))]}
    p = tmp_path / f"2S3_single_{omega}.json"
    p.write_text(json.dumps(d))
    return str(p), d


def test_pivoted_cholesky_rank_and_nesting():
    rng = np.random.default_rng(3)
    G = rng.standard_normal((12, 7))
    A = G @ G.T
    dg = 1 / np.sqrt(np.diag(A))
    A = (A * dg[:, None] * dg[None, :]).astype(np.longdouble)
    piv, res = ea_cond.pivoted_cholesky(A, 1e-12)
    assert len(piv) == 7 and len(set(piv)) == 7
    assert all(res[k + 1] <= res[k] * (1 + 1e-15) for k in range(len(res) - 1))
    B = (np.eye(9) + 0.1 * np.ones((9, 9))).astype(np.longdouble)
    B = B / B[0, 0]
    piv2, _ = ea_cond.pivoted_cholesky(B, 1e-12)
    assert sorted(piv2) == list(range(9))
    s1 = ea_cond.subset_for(piv, res, res[3])
    s2 = ea_cond.subset_for(piv, res, res[5])
    assert len(s1) == 4 and len(s2) == 6 and set(s1) <= set(s2)


def test_full_subset_matches_sep(tmp_path):
    path, d = small_state(tmp_path)
    pr = run_ea_sep.response_primitives(d["primitives"], 3)
    x_pad = list(d["x"]) + ["0"] * (len(pr) - d["N"])
    rng = np.random.default_rng(0)
    b = rng.standard_normal(len(pr)).astype(np.longdouble)
    v_sep, _ = run_ea_sep.second_order_sep(pr, x_pad, d["energy"], [b])
    bo = ea_cond.Bordered(pr, x_pad, d["energy"])
    v_all = bo.solve(None, [b])
    v_idx = bo.solve(list(range(len(pr))), [b])
    assert v_all[0] == pytest.approx(v_sep[0], rel=1e-14)
    assert v_idx[0] == pytest.approx(v_sep[0], rel=1e-14)


def test_subsets_are_monotone(tmp_path):
    path, d = small_state(tmp_path)
    st = ops.load_state(path)
    st["x_str"], st["E_str"] = d["x"], d["energy"]
    q = ops.rule(nR=4, nq=4, nr=6, graded0=10)
    pr = run_ea_sep.response_primitives(d["primitives"], 4)
    b, _, _ = ea_p06c.b_vectors(st, pr, q)
    x_pad = list(d["x"]) + ["0"] * (len(pr) - d["N"])
    bo = ea_cond.Bordered(pr, x_pad, d["energy"])
    A = ea_cond.scaled_overlap_ld(bo.S_exact)
    assert np.allclose(np.diag(A).astype(float), 1.0, rtol=0, atol=1e-18)
    piv, res = ea_cond.pivoted_cholesky(A, 0.0)
    assert len(piv) == len(pr)
    K = len(piv)
    sizes = [K - 9, K - 6, K - 3, K]
    vals = [bo.solve(sorted(ea_cond.subset_for(piv, res, res[s - 1])), [b])[0] for s in sizes]
    full = bo.solve(None, [b])[0]
    assert vals[-1] == pytest.approx(full, rel=1e-13)
    for k in range(len(vals) - 1):
        assert vals[k + 1] <= vals[k] + 1e-12 * abs(vals[k])
    assert vals[0] >= full - 1e-12 * abs(full)


def test_split_responses_are_nested():
    """ea_split.py (run 6, NOTES.md 4o) solves psi = S(m) on the response of a smaller S(m'): that response must be
    a subset of psi's own, function by function (the same steep and deep pairs; S(m') within S(m))."""
    import ea_split
    for lo, hi in ((3, 5), (4, 6)):
        small = run_ea_sep.response_primitives(ea_split.single_prims(lo), 4, (10240, 40960))
        big = run_ea_sep.response_primitives(ea_split.single_prims(hi), 4, (10240, 40960))
        assert {tuple(p) for p in small} < {tuple(p) for p in big}
        assert len({tuple(p) for p in small}) == len(small)
        assert big[:len(ea_split.single_prims(hi))] == ea_split.single_prims(hi)
