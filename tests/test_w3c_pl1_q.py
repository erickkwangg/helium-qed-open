"""W3c run 22: the Q part of P_pwf for 2³S (he_pl1_q.py; NOTES.md section 33): its source vector c = <F|P (Q psi)> on the
smallest 3P^o basis of psi's pair. The same route with Q -> 1 must give R3c's exact b, and at k = 0 the vector must meet
the closed form 2 <(Q - <Q>) psi|R.grad psi> / N (an integration by parts). About 2 minutes, so marked slow."""
import os
import sys

import mpmath as mp
import pytest

pytestmark = pytest.mark.slow

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
W3C = os.path.join(ROOT, "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_pl1_q  # noqa: E402


def test_route_and_k0_closed_form():
    o = he_pl1_q.checks(1, 1)
    assert o["route_err"] < mp.mpf("1e-35")
    assert abs(o["TQ0_basis"] - o["TQ0_closed"]) < mp.mpf("1e-35")
    assert -1.2 < float(o["TQ0_closed"]) < -1.1 and -19 < float(o["A1_Q"]) < -18
