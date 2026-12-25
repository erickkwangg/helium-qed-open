"""W3c run 65: the exact products of he_2p_d3_own's contractions by FLINT's fmpq_mpoly (helium/checks/w3c/he_2p_fastdot.py,
NOTES.md section 78) equal the old pure-Python routines term by term. Fast: random tensors and the model state's integrands.
Slow: every integrand of the shared omega 2 state (the old build takes about a minute).
"""
import os
import random
import sys
from fractions import Fraction

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

flint = pytest.importorskip("flint")
if not hasattr(flint, "fmpq_mpoly_ctx"):
    pytest.skip("python-flint without fmpq_mpoly", allow_module_level=True)


def _rand_fn(rnd, n=6):
    Q = flint.fmpq
    f = {}
    for key in [(Q(1), Q(1, 2)), (Q(3, 2), Q(1)), (Q(2), Q(2))][:rnd.randint(1, 3)]:
        f[key] = {(rnd.randint(-3, 3), rnd.randint(-2, 3), rnd.randint(-3, 2)): Q(rnd.randint(-9, 9), rnd.randint(1, 7))
                  for _ in range(n)}
    return f


def test_vdot_tdot_equal_old_on_random_tensors():
    """vdot and tdot on random vectors and rank-2 tensors (negative powers, up to three exponent pairs, some empty
    components) equal he_2p_own_d's term by term."""
    import he_2p_fastdot as F
    import he_2p_own_d as od
    rnd = random.Random(11)
    for _ in range(15):
        V, W = {1: _rand_fn(rnd), 2: _rand_fn(rnd)}, {1: _rand_fn(rnd), 2: _rand_fn(rnd)}
        T = {0: _rand_fn(rnd), **{k: (_rand_fn(rnd) if rnd.random() > 0.2 else {}) for k in od.KEYS}}
        U = {0: _rand_fn(rnd), **{k: (_rand_fn(rnd) if rnd.random() > 0.2 else {}) for k in od.KEYS}}
        assert F.same(F.OLD["vdot"](V, W), F.vdot(V, W))
        assert F.same(F.OLD["tdot"](T, U), F.tdot(T, U))
    assert F.same(F.vdot({1: {}, 2: {}}, {1: _rand_fn(rnd), 2: {}}), {})


def test_integrands_equal_old_on_model_state():
    """Every integrand of he_2p_d3_own.integrands (norm, X.X, Y.v, the A3 and D3 pairings) on the model P state with an
    r12 factor is the same with the fast products as with the old ones, and install/uninstall restore the old routines."""
    import he_2p_d3_own as m
    import he_2p_dj as dj
    import he_2p_fastdot as F
    import he_2p_own_d as od
    from solver import Primitive
    pb = [Primitive(i, j, k, od._q(Fraction(A)), od._q(Fraction(B))) for i, j, k, A, B, _ in m.CHECK_PRIMS]
    xs = [od._q(Fraction(x)) for *_, x in m.CHECK_PRIMS]
    _, _, V = dj.state_functions(pb, xs)
    F.uninstall()
    old, _ = m.integrands(V, m.CHECK_E, 2, lam=1)
    F.install()
    try:
        new, _ = m.integrands(V, m.CHECK_E, 2, lam=1)
    finally:
        F.uninstall()
    assert od.vdot is F.OLD["vdot"] and od.tdot is F.OLD["tdot"]
    assert set(old) == set(new)
    for k in old:
        assert F.same(old[k], new[k]), k


@pytest.mark.slow
def test_integrands_equal_old_on_shared_omega2():
    """The same on the shared 2³P state at omega 2 (20 functions): all nine integrands equal term by term."""
    import he_2p_fastdot as F
    r = F.compare(2)
    assert all(r["equal"].values()), r["equal"]
    assert r["monomials"]["D3X"] > 1000
