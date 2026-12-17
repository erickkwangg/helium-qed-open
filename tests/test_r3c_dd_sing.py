"""R3c (blind checker), run 28: dd_sing.py, the elements of the two coalescence families K_m[psi], K_m[phi1] that a sharper D_D
needs (NOTES.md 8bk). Each element is checked against ed_sing's own one-state functions (which tests/test_r3c_ed_sing.py and
tests/test_r3c_ed_mp.py check against de.py's exact matrices, Green's identity and the gradient forms), for the first state and
for the second state alone; the mixed blocks by linearity in the second state and by the pairwise gradient form."""
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "helium", "checks", "r3c"))
sys.path.insert(0, os.path.join(ROOT, "helium", "wavefunctions"))
sys.path.insert(0, os.path.join(ROOT, "tests"))

import dd_sing  # noqa: E402
import de  # noqa: E402
import ed_sing  # noqa: E402
import ops  # noqa: E402
import run_ed  # noqa: E402
from test_r3c_ebc_ladder import small_state  # noqa: E402

pytestmark = pytest.mark.slow          # about 35 s in all (run 28)

DAMPS = [(0.5, 1), (0.5, 2)]
K = 0.0074


def _two_states(tmp_path):
    d0, d1 = tmp_path / "a", tmp_path / "b"
    d0.mkdir()
    d1.mkdir()
    s0 = ops.load_state(small_state(d0, omega=3))
    s1 = ops.load_state(small_state(d1, omega=2))
    s1["norm"] = s0["norm"]
    s1["E"] = s0["E"]            # ed_sing's functions take E from the state; the families share psi's E
    return s0, s1


def _interleave(ay, az):
    """ed_sing's (D, N) a_y, a_z in alpha_family's order [(y, d1), (z, d1), ...]."""
    out = np.zeros((2 * ay.shape[0], ay.shape[1]))
    out[0::2], out[1::2] = ay, az
    return out


def _close(x, y, rel):
    return np.max(np.abs(np.asarray(x) - np.asarray(y))) <= rel * np.max(np.abs(np.asarray(y)))


def test_chi_and_source_and_channels_are_ed_sings(tmp_path):
    s0, _ = _two_states(tmp_path)
    q = ops.rule(nR=4, nq=4, nr=6, q_levels=8)
    x1, x2, x = q[0], q[1], q[2]
    yp, zp, src = dd_sing.chi_and_source(s0, x1, x2, x)
    yq, zq = ed_sing.chi_parts(s0, x1, x2, x)
    for u, v in zip(yp + zp, yq + zq):
        assert np.array_equal(u, v)
    assert np.array_equal(src, run_ed.source_values(s0, x1, x2, x))
    arrs = ed_sing._arrays(de.de_set(2, "5/2", "4/5"))
    heff, mp, _ = dd_sing.channels(arrs, x1, x2, x, s0["E"], K)
    for u, v in zip(heff, ed_sing.heff_channels(arrs, x1, x2, x, s0["E"])):
        assert np.array_equal(u, v)
    for u, v in zip(mp, ed_sing.mp_channels(arrs, x1, x2, x, K)):
        assert np.array_equal(u, v)


def test_cross_elements_against_ed_sing(tmp_path):
    s0, s1 = _two_states(tmp_path)
    basis = de.de_set(1, "5/2", "4/5")
    q = ops.rule(nR=6, nq=6, nr=10, q_levels=12)
    el = dd_sing.cross_elements([s0, s1], basis, q, DAMPS, K, chunk=3000)
    D = len(DAMPS)
    for i, st in enumerate((s0, s1)):
        ay, az, _ = ed_sing.a_beta_damped(st, basis, q, DAMPS)
        my, mz = ed_sing.mp_cross(st, basis, q, DAMPS, K)
        blk = slice(2 * D * i, 2 * D * (i + 1))
        assert _close(el["a"][blk], _interleave(ay, az), 1e-12)
        assert _close(el["m"][blk], _interleave(my, mz), 1e-12)
        assert _close(el["b"][i], run_ed.b_vector(st, basis, q), 1e-12)
    # linear in the second state, the first state's elements unchanged
    s2 = dict(s1)
    s2["groups"] = [(al, be, 3 * C) for al, be, C in s1["groups"]]
    el2 = dd_sing.cross_elements([s0, s2], basis, q, DAMPS, K, chunk=3000)
    for key in ("a", "m"):
        assert _close(el2[key][2 * D:], 3 * el[key][2 * D:], 1e-12)
        assert np.array_equal(el2[key][:2 * D], el[key][:2 * D])
    assert _close(el2["b"][1], 3 * el["b"][1], 1e-12)


def test_family_blocks_against_ed_sing(tmp_path):
    s0, s1 = _two_states(tmp_path)
    q = ops.rule(nR=6, nq=6, nr=10, q_levels=12)
    fb = dd_sing.family_blocks([s0, s1], q, DAMPS, K, chunk=3000)
    D = len(DAMPS)
    for i, st in enumerate((s0, s1)):
        blk = slice(2 * D * i, 2 * D * (i + 1))
        assert _close(fb["alpha"][blk, blk], ed_sing.alpha_family(st, q, DAMPS), 1e-12)
        assert _close(fb["mu"][blk, blk], ed_sing.mp_family(st, q, DAMPS, K), 1e-12)
        _, _, beta = ed_sing.a_beta_damped(st, de.de_set(0, "5/2", "4/5"), q, DAMPS)
        assert _close(fb["beta"][i, blk], beta.reshape(-1), 1e-12)          # beta (D, 2) -> [(y, d1), (z, d1), ...]
    # the mixed blocks by the pairwise gradient form (ed_sing.k_by_gradient, mp_density)
    E = s0["E"]

    def fields(st):
        def make(d, which):
            def F(x1, x2, x, vecs):
                fy, fz = ed_sing.chi_fields_damped(st, x1, x2, x, vecs, d)
                return fy if which == "y" else fz
            return F
        return [make(d, w) for d in DAMPS for w in ("y", "z")]
    want = ed_sing.k_by_gradient(E, fields(s0), fields(s1), q)
    assert _close(fb["alpha"][:2 * D, 2 * D:], want, 1e-12)
    r1q, r2q, rq, wq = q
    mu01 = np.zeros((2 * D, 2 * D))
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        vecs = ed_sing.frame(X1, X2, rq)
        A = [F(X1, X2, rq, vecs) for F in fields(s0)]
        B = [F(X1, X2, rq, vecs) for F in fields(s1)]
        for i, Fa in enumerate(A):
            for j, Fb in enumerate(B):
                mu01[i, j] += wq @ ed_sing.mp_density(Fa, Fb, K)
    assert _close(fb["mu"][:2 * D, 2 * D:], mu01, 1e-12)
    for key in ("alpha", "mu", "sigma"):
        assert np.array_equal(fb[key], fb[key].T)
    assert np.all(np.linalg.eigvalsh(fb["sigma"]) > 0)
    # linear in the second state
    s2 = dict(s1)
    s2["groups"] = [(al, be, 2 * C) for al, be, C in s1["groups"]]
    fb2 = dd_sing.family_blocks([s0, s2], q, DAMPS, K, chunk=3000)
    n = 2 * D
    assert _close(fb2["alpha"][:n, n:], 2 * fb["alpha"][:n, n:], 1e-12)
    assert _close(fb2["mu"][n:, n:], 4 * fb["mu"][n:, n:], 1e-12)
    assert _close(fb2["beta"][1, n:], 4 * fb["beta"][1, n:], 1e-12)
    assert _close(fb2["beta"][0, n:], 2 * fb["beta"][0, n:], 1e-12)
    assert _close(fb2["alpha"][:n, :n], fb["alpha"][:n, :n], 1e-14)


@pytest.mark.parametrize("swap", [False, True])
def test_wrong_sign_of_the_mixed_gradient_fails(tmp_path, swap):
    """A control: mu built with the e = 1 and e = 2 gradients swapped in only one factor (the p1.p2 form turned into p1.p1)
    misses the pairwise mp_density by order 1, so the comparison above can fail."""
    s0, s1 = _two_states(tmp_path)
    q = ops.rule(nR=4, nq=4, nr=8, q_levels=10)
    fb = dd_sing.family_blocks([s0, s1], q, DAMPS[:1], K, chunk=3000)
    r1q, r2q, rq, wq = q
    wrong = 0.0
    for X1, X2 in ((r1q, r2q), (r2q, r1q)):
        vecs = ed_sing.frame(X1, X2, rq)
        fy0, _ = ed_sing.chi_fields_damped(s0, X1, X2, rq, vecs, DAMPS[0])
        fy1, _ = ed_sing.chi_fields_damped(s1, X1, X2, rq, vecs, DAMPS[0])
        G = fy1[1]
        Gs = np.concatenate([G[:, 3:], G[:, :3]], axis=1) if swap else -G
        wrong += wq @ ed_sing.mp_density(fy0, (fy1[0], Gs), K)
    assert abs(wrong - fb["mu"][0, 2]) > 1e-3 * abs(fb["mu"][0, 2])
