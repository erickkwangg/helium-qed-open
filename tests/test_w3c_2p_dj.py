"""W3c run 37: the delta_j source of 2³P in the ³S, ³Pᵉ and ³Dᵉ channels (helium/checks/w3c/he_2p_dj.py, NOTES.md
section 50). Identities only; no QED number."""
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_2p_dj as dj  # noqa: E402
import he_im2 as im2  # noqa: E402
import he_pl2 as hp  # noqa: E402


def _clear():
    for f in (hp.integral, hp.quad_I, hp.contracted, im2.im2_exact, im2.im2_parts, im2.contracted):
        if hasattr(f, "cache_clear"):
            f.cache_clear()


@pytest.fixture(autouse=True)
def _precision():
    """he_pl2's value caches are not keyed by precision (NOTES.md section 39): empty them before and after, and work at
    he_pl2.DPS = 40 digits."""
    dps = mp.mp.dps
    _clear()
    mp.mp.dps = hp.DPS
    yield
    mp.mp.dps = dps
    _clear()


def test_tensors_reproduce_run36_velocity_sources():
    """(U): with grad Phi in place of D Phi, sum_ij <Xi^ij|T^ij> is run 36's exact velocity source in each channel."""
    res = dj.check_u()
    assert {L: v[0] for L, v in res.items()} == {"S": 27, "Pe": 7, "De": 13}
    for L, (n, worst, scale) in res.items():
        assert worst < mp.mpf(10) ** -32 * scale, L


def test_s_channel_against_he_pl2_by_parts():
    """(K): <chi|D . Phi> = -<D chi|Phi>, the right side from run 5's he_pl2.a_vector with psi = chi."""
    n, m, worst, scale = dj.check_k()
    assert (n, m) == (10, 4)
    assert worst < mp.mpf(10) ** -32 * scale


def test_double_commutator_sum_rule_and_its_failures():
    """(J): sum_L W_L d^T S^-1 l = (5/4)<p1^2 + p2^2> + 2<1/r>; every channel contributes; and a wrong weight, a missing
    Breit term, a wrong divergence term or a wrong ³Dᵉ trace term each break a check."""
    left, right, parts = dj.check_j()
    assert abs(left - right) < mp.mpf(10) ** -32 * abs(right)
    assert all(abs(v) > 40 for v in parts.values())
    w = dict(dj.hc.WEIGHTS)
    w["Pe"] = dj.Q(1, 3)
    left2, right2, _ = dj.check_j(weights=w)
    assert abs(left2 - right2) > 40
    out = dj.sabotage()
    assert abs(out["S1"]) > 5 and abs(out["S2"]) > 100 and out["S3"] > 30
