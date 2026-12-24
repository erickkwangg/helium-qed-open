"""W3c run 44: the shared helium 2³P states' own large-k constants A_2, B, C and D of P_L2
(helium/checks/w3c/he_2p_own_d_shared.py, NOTES.md section 57). The checks on the omega 2 state (about 5 s), and the stored
constants of every omega against each other. Estimates (double-precision quadrature): tolerances allow run 41's CPU noise."""
import json
import math
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_2p_own_d_shared as sh  # noqa: E402
import he_own_d as OD  # noqa: E402


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = dps


def _stored():
    with open(sh.JSON, encoding="utf-8") as fh:
        return json.load(fh)


def test_omega2_checks_and_stored_value():
    """On the shared omega 2 state: A_2 equals run 37's he_2p_dj route (20 digits stored), C(Phi) equals he_2p_b2's exact
    C_2 (1 + rho), <Phi|R>/N = 0, the singular coefficients equal -4 pi S and 4 pi Z S, the halves r1 < r2 and r2 < r1
    agree, and D(Phi) reproduces the stored value."""
    o = sh.shared(2)
    a37 = float(sh.a2_run37(2))
    assert abs(o["A2"] - a37) < 1e-12 * abs(a37)
    co = o["co"]
    cref = float(co["C2"] * (1 + co["rho_m"]))
    assert abs(o["C"] - cref) < 1e-12 * abs(cref)
    assert abs(o["psiR/N"]) < 1e-14
    assert abs(o["c2 check"]) < 1e-12 and abs(o["c1 check"]) < 1e-12
    h = o["halves FP"]
    assert abs(h[0] - h[1]) < 1e-9 * abs(h[0])
    d = _stored()["2"]
    assert abs(o["D"] - float(d["D"])) < 1e-8
    assert abs(o["A2"] - float(d["A2"])) < 1e-10


def test_stored_constants_consistent():
    """Every stored omega (2 to 8): D = FP/N + 2 gamma C, C equals the exact C_2 (1 + rho) (to 1e-10, the quadrature's
    double-precision sums on the omega 8 state's 26 685 monomials) and B = B_2 (1 + rho), A_2 equals
    run 37's value where run 37 has one (omega 2 to 6), and the fine-grid D (where stored) is within 1e-6 of the default."""
    data = _stored()
    assert sorted(int(k) for k in data) == [2, 3, 4, 5, 6, 7, 8]
    for om, d in data.items():
        C, D, fp = float(d["C"]), float(d["D"]), float(d["FP/N"])
        assert abs(D - (fp + 2 * OD.GAMMA * C)) < 1e-11
        assert abs(C - float(d["C_exact"])) < 1e-10 * C          # omega 8: 1.7e-11 relative (double-precision sums)
        rho = float(d["rho"])
        assert abs(float(d["B"]) - float(d["B2"]) * (1 + rho)) < 1e-12 * abs(float(d["B"]))
        assert abs(float(d["C_exact"]) - float(d["C2"]) * (1 + rho)) < 1e-12 * C
        a37 = sh.a2_run37(int(om))
        if a37 is not None:
            assert abs(float(d["A2"]) - float(a37)) < 1e-12 * float(a37)
        if "D_fine" in d:
            assert abs(float(d["D_fine"]) - D) < 1e-6
        assert math.isfinite(D)
