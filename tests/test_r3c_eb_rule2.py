"""R3c (blind checker), run 10: tests of helium/checks/r3c/eb_rule2.py (rule EB-2 for E_B, NOTES.md 5q). The joined solve of
two rule pairs is checked against eb_sing.augmented_solve on a small real basis; the rule itself only on made-up points (no
real point is used)."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import eb_rule1 as r1b  # noqa: E402
import eb_rule2 as r  # noqa: E402
import eb_sing  # noqa: E402
import eb_store  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402
from test_r3c_eb_rule1 import made_up  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402


def test_solve_pair_on_a_small_basis(tmp_path):
    path = small_state(tmp_path)
    quads = {"q1": ops.rule(nR=4, nq=4, nr=6, graded0=12, q_levels=14),
             "q2": ops.rule(nR=5, nq=5, nr=7, graded0=14, q_levels=16)}
    pairs = []
    for q in ("q1", "q2"):
        base, _ = eb_store.store(path, 2, q, q, (640,), outdir=str(tmp_path), quads=quads, kind="sum")
        ext, nx = eb_store.store(path, 3, q, q, (640,), outdir=str(tmp_path), quads=quads, kind="sum", extra=2)
        assert nx > 0
        pairs.append((base, ext))
    rows, energy = r.solve_pair(pairs[0], pairs[1], 2, 3, (640,))
    assert rows["consistent2"][0] == 1.0
    for k, pr in enumerate(pairs):
        prims, b, a_k, alpha, beta, e, ok = r.joined(*pr)
        assert ok == 1.0 and e == energy
        bo = r1b.Bordered(prims, e)
        where = {tuple(p): i for i, p in enumerate(prims)}
        for n in (2, 3):
            idx = sorted(where[x] for x in r1b.keyed(run_ebc.ladder_basis(n, +1, (640,))))
            ref, coef = eb_sing.augmented_solve(bo.pl.A, b, a_k, alpha, beta, idx)
            got = rows[f"n{n}_r{k + 1}"]
            assert got[0] == pytest.approx(r1b.WEIGHT * ref[0], rel=1e-13)
            assert got[3] == pytest.approx(coef, rel=1e-12)
    assert rows["n3_r1"][0] < rows["n2_r1"][0] < 0                    # the n = 3 response holds the n = 2 one
    assert rows["n3_r1"][1] > 0 and rows["n3_r2"][1] is None           # probe noise only for the first pair
    assert rows["n3_r1"][0] != rows["n3_r2"][0]                        # two rules, two sets of inputs


def test_joined_flags_inconsistent_stores(tmp_path):
    path = small_state(tmp_path)
    quads = {"q1": ops.rule(nR=4, nq=4, nr=6, graded0=12, q_levels=14),
             "q2": ops.rule(nR=5, nq=5, nr=7, graded0=14, q_levels=16)}
    base1, _ = eb_store.store(path, 2, "q1", "q1", (640,), outdir=str(tmp_path), quads=quads, kind="sum")
    ext2, _ = eb_store.store(path, 3, "q2", "q2", (640,), outdir=str(tmp_path), quads=quads, kind="sum", extra=2)
    assert r.joined(base1, ext2)[-1] == 0.0                            # alpha, beta of two rules differ
    assert r.joined(base1, base1)[-1] == 0.0                           # common functions


def made_up2(P1, e10=2e-12, e11=-7e-12, consistent=1.0, repro=0.0, noise11=4e-7):
    return {"n10_r1": (P1["F14_n10"][0], 1e-11, 0.0, 1.0), "n10_r2": (P1["F14_n10"][0] + e10, None, 0.0, 1.0),
            "n11_r1": (P1["C11"][0] + repro, noise11, 0.0, 1.0), "n11_r2": (P1["C11"][0] + repro + e11, None, 0.0, 1.0),
            "consistent2": (consistent, 0.0, None, None)}


def test_real_error_replaces_the_probe_noise_of_c11():
    P1 = made_up(noise_next=1e-3)[0]
    res1 = r1b.apply(P1)
    assert res1["outcome"] != "value" and not res1["guards"]["G10 degree check"]
    res = r.apply(P1, made_up2(P1, e10=3e-12))
    assert res["outcome"] == "value", res
    assert res["V"] == res1["rejected V"]
    assert res["u"] == pytest.approx(res1["rejected u"] + 3e-12, rel=1e-15)
    assert res["checks"]["probe noise of C11 (reported, not tested)"] == 4e-7


@pytest.mark.parametrize("kw, guard", [({"e11": 1e-6}, "G10 degree check"),
                                       ({"e11": -1e-6}, "G10 degree check"),
                                       ({"e10": 2e-8}, "G12 rule change at S(14)"),
                                       ({"consistent": 0.0}, "G12 rule change at S(14)"),
                                       ({"repro": 1e-12}, "G12 rule change at S(14)")])
def test_eb2_guards(kw, guard):
    P1 = made_up()[0]
    res = r.apply(P1, made_up2(P1, **kw))
    assert res["outcome"] != "value" and not res["guards"][guard]
    assert "rejected V" in res and "V" not in res


def test_eb1_clauses_still_hold():
    for kw, guard in (({"t_next": +1e-11}, "G10 degree check"), ({"s3": -2e-7}, "G9 psi check"),
                      ({"repro": 1e-12}, "G11 reproduction")):
        P1 = made_up(**kw)[0]
        res = r.apply(P1, made_up2(P1))
        assert res["outcome"] != "value" and not res["guards"][guard]
    P1 = made_up(coef=1.06)[0]                                         # EB-1 stops before its check points
    res = r.apply(P1, made_up2(P1))
    assert res["outcome"].startswith("no value: EB-1's guards") and "V" not in res


def test_missing_point():
    P1 = made_up()[0]
    P2 = made_up2(P1)
    del P2["n11_r2"]
    res = r.apply(P1, P2)
    assert res["outcome"] == "no value: a point is missing" and res["missing"] == ["n11_r2"]


def test_store_names_of_the_second_pair():
    assert os.path.basename(r1b.store_path(14, *r.RULE2)) == \
        "eb_single_14_P_10_deep10240_40960_163840_655360_ladder5_ladder4q40_sum.npz"
    assert os.path.basename(r1b.store_path(14, *r.RULE2, extra="_extra_n10", n=11)) == \
        "eb_single_14_P_11_deep10240_40960_163840_655360_ladder5_ladder4q40_sum_extra_n10.npz"
    assert np.isclose(r.E10_MAX, 1e-8) and r1b.CHECK_NOISE == 0.1
