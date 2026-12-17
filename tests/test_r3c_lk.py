"""R3c (blind checker), run 15: the Bethe logarithm by the photon-energy integral (helium/checks/r3c/lk_hyd.py,
lk_he.py). Small, fast versions of run 15's checks."""
import os
import sys

import flint
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
R3C = os.path.join(HERE, "..", "helium", "checks", "r3c")
sys.path.insert(0, R3C)
sys.path.insert(0, os.path.join(HERE, "..", "helium", "wavefunctions"))

import lk_he  # noqa: E402
import lk_hyd  # noqa: E402
from solver import Primitive  # noqa: E402

Q = flint.fmpq


def test_hydrogen_two_paths_agree_and_value():
    """Pseudostates in closed form against Gauss-Legendre over linear solves, and ln k0(1s) against JM05
    (arXiv:quant-ph/0504002v1, table, n = 1, l = 0: 2.984 128 56) on a small basis."""
    r = lk_hyd.run(Z=1, n=30, z0="0.05", g="1.8", K0=1000, nodes=64, dps=40)
    assert abs(r["low_a"] - r["low_b"]) < mp.mpf("1e-12") * r["low_a"]
    for k in (1, 50, 1000):
        assert abs(lk_hyd.f_closed(r, k) - lk_hyd.f_of_k(r, k)) < mp.mpf("1e-20")
    v, _ = lk_hyd.lnk0(r, 1000, "M3")
    # a smoke test: at K0 = 1000 the tail fit alone limits the big basis of run 15 to 1.1e-5 (NOTES.md 6b),
    # and this coarse 30-function ladder gives 4.8e-4
    assert abs(v - mp.mpf("2.98412856")) < mp.mpf("1e-3")
    # the exact sum rule <p^2> = Z^2 is approached from below
    assert r["p2N"] < 1 and r["p2N"] > 1 - mp.mpf("1e-4")      # 1 - 1.6e-5 on this ladder


def test_hydrogen_tail_leading_term():
    """k^(3/2) (D/k - f) / (2 sqrt 2 Z D) rises toward 1 at large k (the derived leading term)."""
    r = lk_hyd.run(Z=1, n=30, z0="0.05", g="1.8", K0=100, nodes=8, dps=40)
    D = r["D"]
    vals = [k ** mp.mpf(1.5) * (D / k - lk_hyd.f_closed(r, k)) / (2 * mp.sqrt(2) * D) for k in (1e2, 1e3, 1e4)]
    assert vals[0] < vals[1] < vals[2] < 1
    assert vals[2] > mp.mpf("0.9")


def test_exact_D_and_p2_noninteracting_1s2s():
    """psi = 1s(1) 2s(2) - 2s(1) 1s(2) at Z = 2 (unnormalized): <delta(r1) + delta(r2)> = 9/pi, so D = 36;
    <(p1 + p2)^2> = 2 (2 + 1/2) = 5 (the cross term vanishes: p links s only to p)."""
    prims = [Primitive(0, 0, 0, Q(2), Q(1)), Primitive(0, 1, 0, Q(2), Q(1))]
    x = [Q(1), Q(-1)]
    norm, D, p2 = lk_he.exact_psi_terms(prims, x)
    assert D == 36
    assert p2 == 5
    assert norm > 0
