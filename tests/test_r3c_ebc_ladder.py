"""R3c (blind checker), run 5: tests of run_ebc.py's pruned P-even ladder with deep pairs (ladder_basis).

1. Counts and pruning: the steep pairs keep only low powers of r1 and r; each deep pair has 12 functions
   (a + b + c <= 3, a, c <= 1), 20 with deepcap 5.
2. Nesting: a larger omega, deep set or deepcap gives a superset.
3. Monotonicity, the property a rule for E_B and E_C would rest on: for one psi and one source sampled by
   one rule, the value falls as the nested P-even basis grows (E - H is negative definite there).
No computed, published or lead value of E_B or E_C appears here.
"""
import json
import os
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import flint  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402
from solver import build_matrices, hylleraas_set, lowest_eigenvalue  # noqa: E402

DEEP = (10240, 40960)


def keys(fs):
    return {(f.a, f.b, f.c, str(f.alpha), str(f.beta)) for f in fs}


@pytest.mark.parametrize("sign", [+1, -1])
def test_counts_pruning_and_nesting(sign):
    base = run_ebc.ladder_basis(6, sign)
    assert len(keys(base)) == len(base)
    steep = [f for f in base if str(f.alpha) != "5/2"]
    assert steep and all(f.a <= 2 and f.c <= 2 for f in steep)
    assert all(f.a <= 1 and f.c <= 1 for f in steep if str(f.alpha) != "10")
    deep = run_ebc.ladder_basis(6, sign, DEEP)
    assert len(deep) - len(base) == 24
    deep5 = run_ebc.ladder_basis(6, sign, DEEP, deepcap=5)
    assert len(deep5) - len(base) == 40
    assert keys(base) <= keys(deep) <= keys(deep5) <= keys(run_ebc.ladder_basis(8, sign, DEEP, deepcap=5))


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
    return str(p)


@pytest.mark.parametrize("which", ["B", "C"])
def test_monotone_in_the_ladder(tmp_path, which):
    state = ops.load_state(small_state(tmp_path))
    sign = run_ebc.SIGN[which]
    q = ops.rule(nR=4, nq=4, nr=6, graded0=12)
    vals = []
    for omega, deep in ((1, ()), (2, ()), (2, (640,))):
        basis = run_ebc.ladder_basis(omega, sign, deep)
        b = run_ebc.b_vector(state, basis, sign, q, which)
        vals.append(run_ebc.second_order(basis, sign, state["E"], [b])[0])
    assert all(v < 0 for v in vals)
    assert vals[1] <= vals[0] * (1 - 1e-12)
    assert vals[2] <= vals[1] * (1 - 1e-12)
    assert vals[2] < vals[0]
