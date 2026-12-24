"""W3c run 42: a P state's own large-k constant D of P_L2 (helium/checks/w3c/he_2p_own_d.py, NOTES.md section 55), on model
states only (no helium number). The tensor algebra against Cartesian derivatives (slow), A_2 against he_2p_dj's route, C(Phi)
against he_2p_b2's C_2 (1 + rho), the exact non-interacting 1s2p check, and the stored output."""
import math
import os
import re
import sys
from fractions import Fraction

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_2p_own_d as od  # noqa: E402


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = dps


@pytest.mark.slow
@pytest.mark.parametrize("prims, seed", [([(0, 0, 1, "1", "2", "1")], 3), ([(1, 0, 0, "1", "3/2", "1")], 4)])
def test_tensors_against_cartesian_derivatives(prims, seed):
    """a.w, a.v, Phi.R and Phi.Phi from the function dicts equal SymPy's Cartesian derivatives (H - E applied to c directly,
    the Breit tensor written out) at a random point, to 40 digits; one state with an r12 factor (about 27 s), one with r1."""
    worst = od.cartesian_check(prims, Fraction(-2), points=1, seed=seed)
    assert max(worst.values()) < 1e-35, worst


def test_a2_against_dj_route():
    """sum <a|v>/N from the tensors equals he_2p_dj's -d_entry(grad Phi)/N (by parts, exact integrals) on a product with a
    wrong cusp; <Phi|R> = 0 at E = <H>; the halves r1 < r2 and r2 < r1 agree."""
    pb, x, V, E = od.model_state(("3/5:3/2:1",))
    out = od.d_own_p(V, E, 2, verbose=False)
    a2 = float(od.a2_dj(pb, x))
    assert abs(out["A2"] - a2) < 1e-12 * abs(a2)
    assert abs(out["psiR/N"]) < 1e-14
    h = out["halves FP"]
    assert abs(h[0] - h[1]) < 1e-10 * abs(h[0])


def test_c_against_b2_and_singular_coefficients():
    """C(Phi) = C_2 (1 + rho) of he_2p_b2 (section 52's rho) on a sum of two products, and the integrals of the 1/r1^2 and 1/r1
    coefficients equal -4 pi S and 4 pi Z S (S the summed squared s-wave slopes)."""
    import he_2p_b2 as b2
    pb, x, V, E = od.model_state(("3/5:3/2:1", "2:5/2:10"))
    co = b2.constants(pb, x)
    out = od.d_own_p(V, E, 2, verbose=False)
    cref = float(co["C2"] * (1 + co["rho_m"]))
    assert abs(out["C"] - cref) < 1e-12 * cref
    assert abs(out["c2 check"]) < 1e-12 and abs(out["c1 check"]) < 1e-12


@pytest.mark.parametrize("Z", [1, 2])
def test_noninteracting_1s2p(Z):
    """The non-interacting 1s(Z) 2p(Z) determinant: the two-electron route gives D(1s) + D(2p) + Pauli term from one-electron
    integrals (exact; D(2p) = -Z^6/48, the Pauli term 0) to 1e-10."""
    out, pred, parts = od.noninteracting_check(Z)
    assert abs(out["D"] - float(pred)) < 1e-10 * max(1.0, abs(float(pred)))
    assert parts["pauli"] == 0
    assert float(parts["d2p"]) == pytest.approx(-Z ** 6 / 48, abs=1e-30)


def test_stored_output():
    """The printed D(Phi) of run 40's control state in he_2p_own_d_output.txt is reproduced (to 1e-6; a double-precision
    quadrature, so the last printed digits may move with the machine, NOTES.md section 54)."""
    text = open(os.path.join(W3C, "he_2p_own_d_output.txt"), encoding="utf-8").read()
    block = text.split("model state 3/5:2:1 (run 40)")[1]
    stored = float(re.search(r"D\(Phi\) = (-?[\d.]+)", block).group(1))
    _, _, V, E = od.model_state(("3/5:2:1",))
    out = od.d_own_p(V, E, 2, verbose=False)
    assert abs(out["D"] - stored) < 1e-6
    assert math.isfinite(out["D"])
