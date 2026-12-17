"""R3c (blind checker), run 8: test of helium/checks/r3c/eb_store.py: the stored b and chi_s elements are those of
run_ebc.b_vector and eb_sing.singular_elements on the same basis and rule, and they are stored in basis order (small psi,
small rules; no real point)."""
import json
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import eb_sing  # noqa: E402
import eb_store  # noqa: E402
import ops  # noqa: E402
import run_ebc  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402


def test_store_matches_direct(tmp_path):
    path = small_state(tmp_path)
    q = ops.rule(nR=4, nq=4, nr=6, graded0=8, q_levels=14)
    out, N = eb_store.store(path, 1, "qb", "qs", (640,), outdir=str(tmp_path), quads={"qb": q, "qs": q})
    z = np.load(out)
    basis = run_ebc.ladder_basis(1, +1, (640,))
    assert N == len(basis) == len(z["b"]) == len(z["a_k"])
    prims = json.loads(str(z["prims"]))
    assert prims == [[f.a, f.b, f.c, str(f.alpha), str(f.beta)] for f in basis]
    state = ops.load_state(path)
    assert np.array_equal(z["b"], run_ebc.b_vector(state, basis, +1, q, "B"))
    a_k, alpha, beta, s_k = eb_sing.singular_elements(state, basis, q)
    assert np.array_equal(z["a_k"], a_k) and float(z["alpha"]) == alpha and float(z["beta"]) == beta
    assert np.array_equal(z["s_k"], s_k)
    with open(path) as fh:
        assert str(z["energy"]) == json.load(fh)["energy"]
