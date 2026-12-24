"""W3c run 11 (blind checker): x1/r1 functions in the 3Pᵒ basis of P_L2 (helium/checks/w3c/he_x1r1.py, NOTES.md
section 19).

The new S and H elements are po.py's formulas with integrals down to index -2 (he_pl2's quadrature). H comes from a
non-symmetric formula (H acting on the ket), so computing an element both ways is a test of the new terms. Small bases
only (about 30 s alone, 65 s beside other jobs; marked slow). The last test reads the committed ladder runs
(he_x1r1_output.txt). No value of E_L2 and no integral over k.
"""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_x1r1 as X  # noqa: E402
import po  # noqa: E402

pytestmark = pytest.mark.slow

_REAL_QUAD = X.he_pl2.quad_I          # taken at collection, before any test body has swapped it


@pytest.fixture(autouse=True)
def _real_quad_and_empty_caches():
    """W3c run 41: run alone, these tests meet 1e-50; run in one process after a test that called he_pl3_sub.use_exact_rm2
    (or another swap of he_pl2.quad_I), test_new_block_and_new_old_elements_are_symmetric got 5.0e-41 (NOTES.md section
    54): the swapped quad_I and he_pl2's integral and contracted are lru-caches keyed without the working precision, so
    values made at 40 digits came back at 60. Each test here starts from the real quad_I and empty value caches; what was
    installed before is put back after it."""
    before = X.he_pl2.quad_I
    X.he_pl2.quad_I = _REAL_QUAD
    X.he_pl2.integral.cache_clear()
    X.he_pl2.contracted.cache_clear()
    yield
    X.he_pl2.quad_I = before
    X.he_pl2.integral.cache_clear()
    X.he_pl2.contracted.cache_clear()


def _mp(q):
    return mp.mpf(int(q.p)) / int(q.q)


def test_new_functions_are_x1_over_r1():
    fs = X.new_set(("3",), ("4/5", "5/2"), (1, 2, 3))
    assert len(fs) == 6
    assert all(f.a == -1 and f.b >= 1 and f.c == 0 for f in fs)


def test_new_block_and_new_old_elements_are_symmetric():
    """H_fg (H acting on g) equals H_gf (H acting on f) to 1e-50 relative: between two new functions, and between a
    new function and every old function with r2 power b >= 1 (for b = 0 the order H-on-new has terms that diverge one
    by one, so he_x1r1 always lets H act on the old function)."""
    with mp.workdps(40):
        old = po.po_set(2, "5/2", "4/5") + po.po_set(1, "40", "4/5", max_a=1, max_c=1)
        new = X.new_set(("3", "6"), ("4/5", "5/2"), (1, 2))
        rows, asym = X.new_rows(old, new)
        assert asym < mp.mpf(10) ** -50
        worst, count = mp.mpf(0), 0
        with mp.workdps(60):
            for j, g in enumerate(old):
                if g.b < 1:
                    continue
                for r, f in enumerate(new[:4]):
                    h1 = rows[(r, j)][1]
                    h2 = X.pair_SH(g, X.ket_actions(f))[1]
                    worst = max(worst, abs(h1 - h2) / (abs(h1) + abs(h2)))
                    count += 1
        assert count >= 20
        assert worst < mp.mpf(10) ** -50


@pytest.mark.parametrize("lam", [0, 1])
def test_variational_with_new_functions(lam):
    """lam = 0 (no repulsion), Z = 2: the basis holds 1s2p exactly, so the lowest 3Pᵒ value is -5/2 with and without
    the new functions (it would fall below -5/2 if their elements were wrong). lam = 1: adding them lowers the lowest
    value, as a larger space must."""
    with mp.workdps(50):
        old = po.po_set(1, "1", "2") + po.po_set(1, "2", "1")
        new = X.new_set(("3",), ("1", "2"), (1, 2))
        H0, S0 = po.build_matrices(old, 2, sign=-1, lam=lam)
        rows, _ = X.new_rows(old, new, lam=lam)
        n0 = len(old)
        low = []
        for nn in (n0, n0 + len(new)):
            H, S = mp.matrix(nn, nn), mp.matrix(nn, nn)
            for i in range(n0):
                for j in range(n0):
                    H[i, j], S[i, j] = _mp(H0[i, j]), _mp(S0[i, j])
            for r in range(nn - n0):
                for j in range(nn):
                    s_, h_ = rows[(r, j)]
                    S[n0 + r, j] = S[j, n0 + r] = s_
                    H[n0 + r, j] = H[j, n0 + r] = h_
            Li = mp.inverse(mp.cholesky(S))
            low.append(min(mp.eigsy(Li * H * Li.T, eigvals_only=True)))
        if lam == 0:
            for v in low:
                assert abs(v + mp.mpf(5) / 2) < mp.mpf(10) ** -35
        else:
            assert low[1] < low[0] - mp.mpf(10) ** -4


def test_ladder_runs_with_and_without_the_new_functions():
    """he_x1r1_output.txt (four runs at psi omega 5): the ladder alone reproduces run 7's 'dense' rows; with the 12 new
    functions the step ext - dense is at least 20 times smaller up to k = 300, but has the other sign and is larger
    than without them from k = 1e5 on; the basis limit A2N - A2(psi) goes from about -42/kappa_max - 0.0044 to about
    +12/kappa_max."""
    import numpy as np
    import he_tail_model
    import he_x1r1_compare as C
    r = C.runs()
    ks, base, _ = r[("dense", "none")]
    k7, r7 = C.run7_dense()
    assert np.max(np.abs(base - r7)) < 1e-13
    d0 = r[("ext", "none")][1] - r[("dense", "none")][1]
    d1 = r[("ext", "new")][1] - r[("dense", "new")][1]
    small = (ks >= 10) & (ks <= 300)
    assert np.all(np.abs(d0[small] / d1[small]) > 20)
    assert np.all(d0[ks >= 10] > 0) and np.all(d1[ks >= 10] < 0)
    assert np.all(np.abs(d1[ks >= 1e5]) > np.abs(d0[ks >= 1e5]))
    A2 = he_tail_model.own_constants()[5][0]
    lim = {key: r[key][2] - A2 for key in C.RUNS}
    assert -0.013 < lim[("dense", "none")] < -0.012 and -0.009 < lim[("ext", "none")] < -0.008
    for (ladder, kind), kap in ((("dense", "new"), 5120), (("ext", "new"), 10240)):
        assert 11 < lim[(ladder, kind)] * kap < 13


def test_half_ladder_with_the_new_functions_follows_the_extrapolated_rows_to_1e4():
    """Part 5 of he_x1r1_compare: on the half ladder (ratio sqrt 2) the 12 functions give k^1.5 delta within 0.02 of run
    10's rows extrapolated in 1/kappa_max up to k = 1e3 and within 0.6 at 1e4, above them, with the overshoot growing
    beyond (more than 50 at 1e5); the half ladder alone lies below them; the basis limit overshoots A2(psi)."""
    import numpy as np
    import he_tail_model
    import he_x1r1_compare as C
    r = C.runs()
    c = he_tail_model.own_constants()[5]
    kt, rt = he_tail_model.ladder_rows(5)
    ext = he_tail_model.k15_delta(kt, he_tail_model.extrapolated(rt)[0], c)
    kh, rh, a2h = r[("half", "new")]
    assert np.array_equal(kh, kt)
    new = he_tail_model.k15_delta(kt, rh, c) - ext
    alone = he_tail_model.k15_delta(kt, rt[0], c) - ext
    assert np.all(np.abs(new[kt <= 1000]) < 0.02)
    m = (kt >= 1000) & (kt <= 10000)
    assert np.all(new[m] > 0) and np.all(alone[m] < 0) and np.all(np.abs(new[m]) < np.abs(alone[m]))
    assert 0.4 < new[kt == 10000][0] < 0.6 and new[kt == 100000][0] > 50
    assert 0.003 < a2h - c[0] < 0.005
