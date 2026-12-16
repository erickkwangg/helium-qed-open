"""R3c (blind checker), run 4: tests of helium/checks/r3c/run_ea_sep.py (separate bases for psi and the response).

1. With the response basis equal to psi's own basis, the separate-bases solve gives the same E'_A as
   run_ea.second_order_many (the same-basis code of runs 1 to 3) for the same b.
2. response_primitives keeps psi's primitives first, in order, and adds the steep pairs of P(n) once.
3. Monotonicity, the property the route rests on: for one psi and one source sampled by one rule, a larger
   nested response basis gives a value that is not higher (E - H is negative on the complement of psi).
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
import ea_p06c  # noqa: E402
import ops  # noqa: E402
import run_ea  # noqa: E402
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


def test_same_basis_matches_run_ea(tmp_path):
    path, d = small_state(tmp_path)
    rng = np.random.default_rng(0)
    b = rng.standard_normal(d["N"]).astype(np.longdouble)
    v1, _ = run_ea.second_order_many(path, [b])
    v2, _ = run_ea_sep.second_order_sep(d["primitives"], d["x"], d["energy"], [b])
    assert v2[0] == pytest.approx(v1[0], rel=1e-14)


def test_response_primitives(tmp_path):
    path, d = small_state(tmp_path)
    pr = run_ea_sep.response_primitives(d["primitives"], 4)
    assert pr[:d["N"]] == [list(p) for p in d["primitives"]]
    assert len({tuple(p) for p in pr}) == len(pr)
    steep = pr[d["N"]:]
    assert steep and all(p[3] != "5/2" for p in steep)
    assert all(p[0] <= 2 and p[2] <= 2 for p in steep)


def test_monotone_in_the_response_basis(tmp_path):
    path, d = small_state(tmp_path)
    st = ops.load_state(path)
    st["x_str"], st["E_str"] = d["x"], d["energy"]
    q = ops.rule(nR=4, nq=4, nr=6, graded0=10)
    vals = []
    for n in (2, 3, 4):
        pr = run_ea_sep.response_primitives(d["primitives"], n)
        b, bc, _ = ea_p06c.b_vectors(st, pr, q)
        x_pad = list(d["x"]) + ["0"] * (len(pr) - d["N"])
        v, _ = run_ea_sep.second_order_sep(pr, x_pad, d["energy"], [b])
        vals.append(v[0])
    assert vals[1] <= vals[0] + 1e-12 * abs(vals[0])
    assert vals[2] <= vals[1] + 1e-12 * abs(vals[1])
    assert vals[2] < vals[0]


def test_deep_pairs(tmp_path):
    """--deep adds, per exponent, the 12 functions of a + b + c <= 3 with a, c <= 1, after the P(n) pairs."""
    path, d = small_state(tmp_path)
    base = run_ea_sep.response_primitives(d["primitives"], 4)
    deep = run_ea_sep.response_primitives(d["primitives"], 4, (10240, 40960))
    assert deep[:len(base)] == base
    extra = deep[len(base):]
    assert len(extra) == 24
    assert {p[3] for p in extra} == {"10240", "40960"}
    assert all(p[0] <= 1 and p[2] <= 1 and p[0] + p[1] + p[2] <= 3 for p in extra)


def test_deep_cap(tmp_path):
    """Run 5 (rule EA-3): --deepcap=5 gives 20 functions per deep pair (a + b + c <= 5, a, c <= 1), and the
    response basis of the degree step contains the one it is measured against (n = 10 with cap 5 against
    n = 8 with cap 3), so the step can only lower E'_A."""
    path, d = small_state(tmp_path)
    deep = (10240, 40960, 163840, 655360)
    lo = run_ea_sep.response_primitives(d["primitives"], 4, deep)
    hi = run_ea_sep.response_primitives(d["primitives"], 4, deep, deepcap=5)
    base = run_ea_sep.response_primitives(d["primitives"], 4)
    assert len(lo) - len(base) == 48 and len(hi) - len(base) == 80
    assert all(p[0] <= 1 and p[2] <= 1 and p[0] + p[1] + p[2] <= 5 for p in hi[len(base):])
    big = run_ea_sep.response_primitives(d["primitives"], 6, deep, deepcap=5)
    assert {tuple(p) for p in lo} <= {tuple(p) for p in big}
    assert len({tuple(p) for p in big}) == len(big)
