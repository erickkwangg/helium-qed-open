"""W3c run 79: the one-electron 2p model of an error in dphi (helium/checks/w3c/hyd_2p_dphi_basis.py; NOTES.md
section 94). One electron only. The identity is exact (SymPy); the basis values are ball arithmetic at 400 bits."""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "helium", "checks", "w3c"))


@pytest.fixture(scope="module")
def M():
    import hyd_2p_dphi_basis as mod
    return mod


def test_identity_exact(M):
    """On the exact dphi of 2p (Z = 2): the rows' dphi part of D1 by section 90's channel split equals 2Z<dphi|K phi>/N
    = 7/3, T1's dphi part is its negative, A1's dphi part is A1 = -7/3; the operator step div((grad V) F) = Z K F holds
    away from the nucleus for a generic F = x h(r)."""
    import sympy as sp
    out = M.identity(2)
    assert out["lapV"] == 0 and out["residual (a)"] == 0
    rho = sp.Symbol("rho", positive=True)
    h = sp.Function("h")
    assert sp.simplify(out["r.grad(x h)/x"] - (h(rho) + rho * sp.diff(h(rho), rho))) == 0
    assert out["rows D dphi part"] == out["2Z<dphi|K phi>/N"] == sp.Rational(7, 3)
    assert out["T1 dphi part"] == -sp.Rational(7, 3)
    assert out["A1 dphi part"] == out["A1 exact"] == -sp.Rational(7, 3)
    assert out["(E-H)(x r f) - (2/r - beta) phi"] == 0


def test_identity2_two_electrons(M):
    """The two-electron operator step (generic F): P(1/r12) = 0, P^2 V = 0 away from the nuclei, the step holds with
    the cross term X, and fails without it."""
    out = M.identity2()
    assert out["residual"] == 0 and out["P^2 V"] == 0 and all(v == 0 for v in out["P(1/r12)"])
    assert out["control without X fails"]


def test_bases_small_ladder(M):
    """On two bases (no steep functions; one rung, kappa 8) with the sparse ladder L96: dA1 = 0 (the basis holds
    x r e^(-beta r), and (E - H) of it is 2 phi/r - beta phi), dD = -dT1 to the working precision, the stored dT1 of
    the output (L240) to 30 digits (dphi_basis does not depend on the ladder; on the core basis dT1 = 76/135), and the
    control dD = +dT1 fails."""
    import mpmath as mp
    import sympy as sp
    import hyd_2p_pl1_tail as tp
    out = M.table(2, "L96", ks=(sp.Integer(10) ** 8,), names=["core", "core+8"])
    mp.mp.dps = 40
    stored = {"core": mp.mpf(76) / 135, "core+8": mp.mpf("0.10562917164193847534050624777033")}
    for name, e in out["rows"].items():
        dA1, dT1, dD = (tp.to_mp(e[key]) for key in ("dA1", "dT1", "dD"))
        assert abs(dA1) < mp.mpf(10) ** -70
        assert abs(tp.to_mp(e["dD"] + e["dT1"])) < mp.mpf(10) ** -100          # summed in balls
        assert abs(dD - dT1) > mp.mpf("0.1")                      # the control
        assert abs(dT1 - stored[name]) < mp.mpf(10) ** -30, (name, dT1)
        w = tp.to_mp(e["W"][0][1])
        assert abs(w - dD) < mp.mpf("0.02") * abs(dD), (name, w, dD)      # W(1e8) near dD (L96 is sparse)


def test_product_state_cross_term(M):
    """The non-interacting 1s2p 3P state: product_angular's 36 angular factors and the assembly of X are exact (SymPy);
    on the core basis and with one rung, <eps|p> = 0, dT2 = dT1 and X/dT2 is within 1e-3 of 128/81 (the limit for an
    error at the nucleus), so the rows' D moves by about +0.58 dT2 (one electron: -1)."""
    import mpmath as mp
    import sympy as sp
    import hyd_2p_pl1_tail as tp
    pa = M.product_angular()
    assert pa["all zero"] and pa["assembly residual"] == 0 and pa["<s|s>"] == sp.pi / sp.Symbol("Z", positive=True) ** 3
    out = M.product_x(2, names=["core", "core+8"])
    for name, (d, x, rt, ep) in out.items():
        assert abs(tp.to_mp(ep)) < mp.mpf(10) ** -100
        assert abs(tp.to_mp(rt) - mp.mpf(128) / 81) < mp.mpf(10) ** -3, (name, rt)
        assert tp.to_mp(rt) - 1 > mp.mpf("0.5")
    assert abs(tp.to_mp(out["core"][0]) - mp.mpf(76) / 135) < mp.mpf(10) ** -30
