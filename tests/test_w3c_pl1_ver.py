"""W3c run 25: the P_ver code for helium 2³S (helium/checks/w3c/he_pl1_ver.py) on a small case.

psi = S(1) and R3c's ³Pᵒ basis on psi's pair in both orders to omega 1 (N = 8). The checks compare two routes to the
same exact quantity; no physics value is tested here (NOTES.md section 36 has the values).
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))

pytestmark = pytest.mark.slow          # about 25 s in full

import mpmath as mp  # noqa: E402

import he_pl1_ver as V  # noqa: E402


@pytest.fixture(scope="module")
def small():
    return V.check(1, 1)


@pytest.fixture(scope="module")
def closed():
    return V.k0(1)


def test_kinetic_and_overlap_meet_po(small):
    """(1/2) sum_e <grad_e F|grad_e F'> + <F|V|F'> is po.py's exact H; mult(F, F', 1) is its exact S."""
    assert small["errT"] < mp.mpf("1e-40")
    assert small["errS"] < mp.mpf("1e-40")


def test_every_hb_part_is_symmetric(small):
    """Each part of H_B comes from a non-symmetric formula (lap1 on the bra, lap2 on the ket; grad1 against grad2 in
    the Breit term), so its symmetry on the antisymmetric basis is a test."""
    for name, a in small["asym"].items():
        assert a < mp.mpf("1e-40"), name


def test_closed_form_two_routes(small, closed):
    """P_ver(0)'s closed form with R psi as one vector function (k0) and as sum rho_m F_m on the basis."""
    assert abs(small["closed_basis"] - closed["ver0"]) < mp.mpf("1e-35")
    assert abs(small["p2"] - closed["p2"]) < mp.mpf("1e-35")


def test_scalar_exchange_symmetry():
    """<psi|p1 f p1|psi> = <psi|p2 f p2|psi> for f = 1/r1 + 1/r2 (exchange symmetry), by two different formulas."""
    mp.mp.dps = V.ea.DPS
    ps = V.ea.PsiSide(1)
    hs = V.hb_scalar(ps.psi, V.fq(ps.E))
    assert abs(hs["g11_minus_g22"]) < mp.mpf("1e-40")


def test_large_k_tends_to_the_basis_constant(small):
    """On a finite basis P_ver,N(k) tends to (1/2)(b^T S^-1 b / N - <P^2>), not to 0 (the -(1/2)<P^2> term is exact,
    the k^2 and k terms see only the basis's projection of grad psi): NOTES.md section 36."""
    lim = (small["bSb"] - small["p2"]) / 2
    assert abs(small["rows"]["10000"] - lim) < mp.mpf("1e-3")
    assert abs(small["rows"]["1000"] - lim) > abs(small["rows"]["10000"] - lim)
