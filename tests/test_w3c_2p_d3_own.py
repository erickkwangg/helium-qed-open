"""W3c run 64: a P state's own A3, B3, C3, D3 of P_L3 by finite parts (helium/checks/w3c/he_2p_d3_own.py, NOTES.md
section 77). Fast: the non-interacting 1s2p state (exact poles) and G3 against appendix C's exact route on a model state.
"""
import math
import os
import sys
from fractions import Fraction

import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

flint = pytest.importorskip("flint")


def _mod():
    import he_2p_d3_own as m
    return m


def test_noninteracting_1s2p_poles_exact():
    """1s2p (Z = 2, no e-e) is an eigenstate of H0: B3 = 8 sqrt2 Z^5, C3 = -8 Z^6 (appendix C), F3 = -E (virial),
    no 1/eps^2 or 1/eps^3 term, the halves agree, and the T and W parts of the poles stand 6 : 1 (P1) and 4 : 1 (Lam) as on
    s states."""
    m = _mod()
    res, exact = m.noninteracting(Z=2, verbose=False, grids=(m.GRIDS[0],))
    o = res["grid 0"]
    assert abs(o["B3 per part"] - exact["B3"]) < 1e-9 * exact["B3"]
    assert abs(o["B3 one constant"] - exact["B3"]) < 1e-9 * exact["B3"]
    assert abs(o["C3"] - exact["C3"]) < 1e-9 * abs(exact["C3"])
    assert abs(o["F3 = -(3<X|aX> - 2<Y|av>)/10"] - 2.5) < 1e-10
    assert all(abs(v) < 1e-9 for v in o["poles eps^-o, o >= 2"].values())
    assert all(abs(v) < 1e-9 for v in o["A3 poles"].values())
    h = o["halves D3 (FP)"]
    assert abs(h[0] - h[1]) < 1e-9 * abs(h[0])
    assert abs(o["P1 ratio T/W"] - 6) < 1e-10 and abs(o["Lam ratio T/W"] - 4) < 1e-10


def test_product_1s2p_is_1s_plus_2p():
    """(Q) The product 1s(r1) 2p(r2) (Z = 2, no e-e): A3 and D3 are the exact 1s values plus the one-electron 2p values of
    hyd_2p_pl3.py (another route: SymPy derivatives and a numerical quadrature; stored in hyd_2p_pl3_output.txt), and B3, C3
    are the 1s values (the p electron has no pole)."""
    m = _mod()
    res, one_s = m.product_1s2p(Z=2, verbose=False, grids=(m.GRIDS[0],))
    o = res["grid 0"]
    line = open(os.path.join(HERE, "hyd_2p_pl3_output.txt"), encoding="utf-8").read().split("one-electron 2p")[1]
    a3_2p = float(line.split("A3 ")[1].split(",")[0])
    d3_2p = float(line.split("D3 ")[1].split()[0])
    assert abs(o["A3"] - one_s["A3"] - a3_2p) < 1e-10
    assert abs(o["D3 per part"] - one_s["D3"] - d3_2p) < 1e-9
    assert abs(o["B3 per part"] - one_s["B3"]) < 1e-9 and abs(o["C3"] - one_s["C3"]) < 1e-9


def test_g3_against_appendix_c_route_on_model_state():
    """G3 = -(3 ||X||^2 - 2 <Y|v>)/(10 N) - <L^2>/4 by the Cartesian tensors equals he_2p_g3's appendix C matrix route
    (exact tables) on a P state with an r12 factor: an identity for any P function (he_2p_g3 (GD))."""
    m = _mod()
    import he_2p_dj as dj
    import he_2p_g3 as g3m
    import he_2p_own_d as od
    from solver import Primitive
    pb = [Primitive(i, j, k, od._q(Fraction(A)), od._q(Fraction(B))) for i, j, k, A, B, _ in m.CHECK_PRIMS]
    xs = [od._q(Fraction(x)) for *_, x in m.CHECK_PRIMS]
    _, _, V = dj.state_functions(pb, xs)
    g3 = m.g3_only(V, m.CHECK_E, 2)
    G = g3m.matrix(pb, "g3")
    O = g3m.matrix(pb, "overlap")
    x = flint.fmpq_mat([[v] for v in xs])
    ref = (x.transpose() * G * x)[0, 0] / (x.transpose() * O * x)[0, 0] / 5
    ref = float(ref.p) / float(ref.q)
    assert abs(g3 - ref) < 1e-12


def test_stored_constants_present():
    """The stored constants of the shared states (he_2p_d3_own.json) hold the fields the coming rule reads."""
    m = _mod()
    import json
    data = json.load(open(m.JSON, encoding="utf-8"))
    for om, d in data.items():
        for key in ("A3", "B3 per part", "C3", "D3 per part", "grid 1 D3 per part"):
            assert key in d
        assert math.isfinite(float(d["B3 per part"]))


@pytest.mark.slow
def test_operators_pointwise_against_sympy():
    """(H): Ham.rank3, Ham.tensor and the contractions on random tensors with every field filled and r12 dependence equal
    SymPy's direct Cartesian H - E at random points (about 5 minutes)."""
    m = _mod()
    w = m.operator_check(seed=5, points=2)
    assert all(v < 1e-25 for v in w.values()), w
