"""R3c (blind checker), run 27: tests of helium/checks/r3c/xb_sing.py, the element beta_R = <chi_s'| d_M H_B psi> that X_B needs
on rule EB-2's bordered space (NOTES.md 8bh). No X_B value of any real basis is formed.

1. With which = 'B', beta_element equals beta of chi_s' from eb_sing.singular_elements (kind 'sum') on the same state and rule:
   the same quadrature form, so the new element differs from a tested one only in G.
2. beta_R is a bilinear form in psi through G_RB and y_s: scaling psi's coefficients leaves it unchanged (the state is
   normalized), and the RB source is the one the stored ladder sources use (run_ebc.g_values 'RB'); a wrong source ('RC')
   gives a different number.
3. It converges as the rule is refined (the integrand is finite where the electrons meet and integrable at the nuclei).
"""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import eb_sing  # noqa: E402
import ops  # noqa: E402
import pe  # noqa: E402
import xb_sing  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

pytestmark = pytest.mark.slow     # about 80 s beside the stores (the fine rules of test 3)


def test_beta_b_equals_eb_sings_beta(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    q = ops.rule(nR=6, nq=6, nr=10, graded0=12, q_levels=16)
    basis = pe.pe_set(0, "5/2", "4/5", +1)
    ref = eb_sing.singular_elements(state, basis, q, kind="sum")[2]
    got = xb_sing.beta_element(state, q, "B")
    assert got == pytest.approx(ref, rel=1e-12, abs=0)


def test_beta_r_scale_free_and_source_specific(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    q = ops.rule(nR=6, nq=6, nr=10, graded0=12, q_levels=16)
    r = xb_sing.beta_element(state, q, "RB")
    s2 = dict(state)
    s2["groups"] = [(al, be, 2 * C) for al, be, C in state["groups"]]
    s2["norm"] = 4 * state["norm"]
    assert xb_sing.beta_element(s2, q, "RB") == pytest.approx(r, rel=1e-12)
    assert abs(xb_sing.beta_element(state, q, "RC") - r) > 1e-3 * abs(r)


def test_beta_r_converges_with_the_rule(tmp_path):
    state = ops.load_state(small_state(tmp_path))
    vals = [xb_sing.beta_element(state, ops.rule(nR=n, nq=n, nr=2 * n, graded0=16, q_levels=20), "RB") for n in (6, 8, 10)]
    assert abs(vals[2] - vals[1]) < abs(vals[1] - vals[0]) or abs(vals[2] - vals[1]) < 1e-10 * abs(vals[2])
    assert abs(vals[2] - vals[1]) < 1e-5 * abs(vals[2])
    assert np.isfinite(vals).all()


def test_beta_pair_equals_beta_element(tmp_path):
    """Run 27 (NOTES.md 8bj): the one-pass beta_pair gives the same two integrals as beta_element with 'RB' and 'B'."""
    state = ops.load_state(small_state(tmp_path))
    q = ops.rule(nR=6, nq=6, nr=10, graded0=12, q_levels=16)
    bR, bB = xb_sing.beta_pair(state, q)
    assert bR == pytest.approx(xb_sing.beta_element(state, q, "RB"), rel=1e-13, abs=0)
    assert bB == pytest.approx(xb_sing.beta_element(state, q, "B"), rel=1e-13, abs=0)
