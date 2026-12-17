"""R3c (blind checker), run 7: tests of ebc_split.py (E_B's source split into its two parts, NOTES.md 5f) and of
ea_b_extra.py's choice of extra functions (rule EA-5, NOTES.md 4q).

1. The two parts of G_B add up to run_ebc.py's G_B: b1 + b2 equals run_ebc.b_vector's b on a small basis.
2. Each part on its own gives a negative second-order value (E - H is negative definite on the P-even space).
3. The extra functions of ea_b_extra.py: the deep pair 2621440 has 12, the degree step adds the functions of
   response_primitives(..., 10, D4, 5) that response_primitives(..., 8, D4) lacks, and none repeats a stored one.
No computed, published or lead value of E_B or E'_A appears here.
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))

import ea_b_extra  # noqa: E402
import ebc_split  # noqa: E402
import ops  # noqa: E402
import run_ea_sep  # noqa: E402
import run_ebc  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402
from solver import hylleraas_set  # noqa: E402


def test_parts_add_up_and_each_part_is_negative(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    sign = run_ebc.SIGN["B"]
    q = ops.rule(nR=4, nq=4, nr=6, graded0=12)
    basis = run_ebc.ladder_basis(2, sign, (640,))
    b = run_ebc.b_vector(state, basis, sign, q, "B")
    b1, b2 = ebc_split.b_parts(state, basis, sign, q)
    assert np.max(np.abs(b1 + b2 - b)) <= 1e-12 * np.max(np.abs(b))
    assert np.max(np.abs(b1)) > 0 and np.max(np.abs(b2)) > 0
    v1, v2, v = run_ebc.second_order(basis, sign, state["E"], [b1, b2, b1 + b2])
    assert v1 < 0 and v2 < 0 and v < 0


def test_extra_functions_of_rule_ea5():
    psi = [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in hylleraas_set(4, "5/2", "4/5", triplet=True)]
    stored = run_ea_sep.response_primitives(psi, 8, ea_b_extra.D4)
    deep5 = ea_b_extra.extra_prims(psi, ["deep5"])
    deg10 = ea_b_extra.extra_prims(psi, ["deg10"])
    both = ea_b_extra.extra_prims(psi, ["deep5", "deg10"])
    assert len(deep5) == 12 and all(p[3] == str(ea_b_extra.KAPPA5) and p[0] <= 1 and p[2] <= 1 for p in deep5)
    want = {tuple(p) for p in run_ea_sep.response_primitives(psi, 10, ea_b_extra.D4, 5)} - {tuple(p) for p in stored}
    assert {tuple(p) for p in deg10} == want
    assert [tuple(p) for p in both] == [tuple(p) for p in deep5 + deg10]
    assert not ({tuple(p) for p in both} & {tuple(p) for p in stored})


@pytest.mark.parametrize("m", [12, 13])
def test_rule_ea5_subsets_are_nested(m):
    """The response series, the depth series and the degree point of rule EA-5 are nested sets of functions."""
    from ea_split import single_prims
    deep5 = (10240, 40960, 163840, 655360, 2621440)

    def keys(lst):
        return {tuple(p) for p in lst}
    series = [keys(run_ea_sep.response_primitives(single_prims(k), 8, deep5[:4])) for k in range(8, m + 1)]
    assert all(a < b for a, b in zip(series, series[1:]))
    depth = [keys(run_ea_sep.response_primitives(single_prims(m), 8, deep5[:k])) for k in range(6)]
    assert all(a < b for a, b in zip(depth, depth[1:]))
    assert series[-1] < keys(run_ea_sep.response_primitives(single_prims(m), 10, deep5[:4], 5))


@pytest.mark.parametrize("which", ["B", "C"])
def test_stored_b_matches_run_ebc(tmp_path, which):
    """ebc_store_b.py writes run_ebc.b_vector's b with the primitives of ladder_basis, in order."""
    import ebc_store_b
    path = small_state(tmp_path)
    q = ops.rule(nR=4, nq=4, nr=6, graded0=12)
    out, N = ebc_store_b.store(path, which, 2, "test", (640,), outdir=str(tmp_path), quad=q)
    z = np.load(out)
    import json
    prims = json.loads(str(z["prims"]))
    sign = run_ebc.SIGN[which]
    basis = run_ebc.ladder_basis(2, sign, (640,))
    assert N == len(basis) == len(prims) == len(z["b"])
    assert prims == [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    b = run_ebc.b_vector(ops.load_state(path), basis, sign, q, which)
    assert np.array_equal(z["b"], b)
    assert int(z["sign"]) == sign
