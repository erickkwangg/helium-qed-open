"""W3c run 28: the spectral identities behind P_ver's large-k behaviour and the model of its finite-basis constant
(helium/checks/w3c/he_pl1_cn.py; NOTES.md section 39). Exact symbolic checks and a round trip of the model; no physics
value is tested here.
"""
import os
import sys

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

import he_pl1_cn as C  # noqa: E402


def test_spectral_terms_fall_off_as_k_squared():
    """The k-dependent terms of P_ver per state (a), per pair (c: Q_B, b: H_B) equal their closed forms, each O(k^-2):
    so P_ver gives no 1/k term (no part of A_1) on the exact spectrum."""
    r = C.identities()
    assert r["ra"] == 0 and r["rc"] == 0 and r["rb"] == 0
    e, en = sp.symbols("epsilon epsilon_n", positive=True)
    assert sp.simplify(r["lead"]["a"] - e ** 2 / 2) == 0
    assert sp.simplify(r["lead"]["c"] - 2 * en) == 0
    assert r["lead"]["b"] == 1


def test_model_energy_round_trip():
    """A step made by the model at E_add gives E_add back at every k; a step outside the model gives None."""
    for E in (30.0, 3e3, 3e5):
        for k in (10.0, 1e3, 1e5):
            dc = -2.5e-8
            step = dc * k * (1 - (E / (E + k)) ** 2)
            got = C.e_add(step, dc, k)
            assert got is not None and abs(got / E - 1) < 1e-6
    assert C.e_add(0.0, -1e-8, 1e3) is None
    assert C.e_add(-2e-5, -1e-8, 1e3) is None            # more than dc k: not this model


def test_stored_rows_favour_the_basis_p2():
    """Run 28's stored rows (he_pl1_cn_output.txt): at fixed psi, growing the basis moves k P_ver,N by about
    (c_big - c_small) k with the exact <P^2>, and by at least 50 times less with <P^2>_N, at k = 10^4 to 10^6."""
    rows, steps = C.table()
    assert len(rows) == 6
    for st, ste in steps.values():
        for k in ("10000", "100000", "1000000"):
            assert abs(st[k]) * 50 < abs(ste[k])
