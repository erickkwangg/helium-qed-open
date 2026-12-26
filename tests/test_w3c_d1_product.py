"""W3c run 76: YPP18 appendix A's printed D1 on non-interacting product states (helium/checks/w3c/he_d1_product.py;
NOTES.md section 91). Exact one-electron closed forms only: no helium number."""
import os
import random
import sys

import mpmath as mp
import pytest
import sympy as sp

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_d1  # noqa: E402
import he_d1_product as t  # noqa: E402
import hyd_2p_pl1_tail as hp1  # noqa: E402


def test_parts_at_lam_1_equal_he_d1():
    """The lam form is he_d1.d1_parts (the transcription rule HE-E1 used) at lam = 1, on random averages."""
    rnd = random.Random(76)
    keys = ("E", "r1m1", "rm1", "r1m2", "r1m1_r2m1", "r1m1_rm1", "r1m3_reg", "r1m1_r2m2", "r1m1_rm2", "r1m2_r2m1",
            "r1m2_rm1", "r1m1_r2m1_rm1", "g1_r1m2", "g2_r1m2", "lap1_r1m1_lap2", "grad1_r1m1_B_grad2", "d0", "d1", "dp",
            "P1b", "P1c")
    mp.mp.dps = 30
    for _ in range(3):
        av = {k: mp.mpf(rnd.uniform(-3, 3)) for k in keys}
        E4, T1 = mp.mpf(rnd.uniform(-1, 1)), mp.mpf(rnd.uniform(-1, 1))
        ref = he_d1.d1_parts(av, E4, T1)["parts"]
        once, doubled, X1 = t.parts_lam(av, E4, 1, mp.mpf(he_d1.Z), mp.log(2))
        mine = dict(once, **doubled)
        assert set(mine) | {"second order"} == set(ref)
        for k, v in mine.items():
            assert abs(v - ref[k]) < mp.mpf(10) ** -25, k
        assert abs(X1 - he_d1.d1_parts(av, E4, T1)["X1"]) < mp.mpf(10) ** -25


@pytest.mark.parametrize("Z", [1, 2, 3])
def test_orbital_averages(Z):
    Zs = sp.Integer(Z)
    o1, o2s, o2p = (t.orbital(n, Z) for n in ("1s", "2s", "2p"))
    assert (o1["E4"], o2s["E4"], o2p["E4"]) == (-Zs ** 4 / 8, -5 * Zs ** 4 / 128, -7 * Zs ** 4 / 384)   # Dirac values
    for o, n, l in ((o1, 1, 0), (o2s, 2, 0), (o2p, 2, 1)):
        assert o["inv1"] == Zs / n ** 2
        assert o["inv2"] == Zs ** 2 / (n ** 3 * (l + sp.Rational(1, 2)))
        assert o["p2"] == Zs ** 2 / n ** 2 and o["lap_self"] == -o["p2"]
    assert o2p["inv3reg"] == Zs ** 3 / 24                                 # n^3 l (l + 1/2)(l + 1) = 24 for 2p
    assert t.canon(o1["inv3reg"] + 4 * Zs ** 3 * sp.log(2 * Zs)) == 0    # appendix A's regularized <1/r^3> on 1s
    assert o1["dA_overlap"] == 0 and o2p["dA_overlap"] == 0              # <delta phi_A|phi> = 0


@pytest.mark.parametrize("Z", [1, 2, 3])
def test_one_electron_terms(Z):
    """The reduction to one electron gives section 9's 1s terms and section 90's 2p terms, and D1 under reading (b)."""
    z = sp.Symbol("Z", positive=True)
    ref, _ = he_d1.hydrogen_reading()
    tt, pdp = t.one_electron("1s", Z)
    names = {"second order": "second order", "E4(-4E)": "E4(<2/r> - 4E)", "(Z/r)(E-V)^2": "(Z/r1)(E-V)^2",
             "-X1/2": "-X1/2", "delta bracket": "delta bracket"}
    for k, mine in names.items():
        assert t.canon(tt[mine] - ref[k].subs(z, Z)) == 0, k
    assert pdp == {"(a) total L = 0": 0, "(b) l1 = 0": 0, "no projection": sp.Integer(Z) ** 6 / 2}
    assert t.canon(sum(tt.values()) - t.exact_one("1s", Z)) == 0
    tp, pdp = t.one_electron("2p", Z)
    pr = hp1.printed_d1_2p(Z)
    assert tp["second order"] == pr["T1"] and tp["E4(<2/r> - 4E)"] == pr["T2"]
    assert tp["(Z/r1)(E-V)^2"] == pr["T3"] and tp["-X1/2"] == pr["T4"] and tp["delta bracket"] == 0
    assert set(pdp.values()) == {pr["T5"]} == {sp.Integer(Z) ** 6 / 64}


@pytest.mark.parametrize("Z", [1, 2])
@pytest.mark.parametrize("pair", [("1s", "2p"), ("1s", "2s"), ("2s", "2p")])
def test_cross_terms_cancel(Z, pair):
    """On A(r1) B(r2) without e-e terms the formula's cross terms sum to zero, with no e-e average left."""
    res = t.product_d1(*pair, Z)
    assert res["cross total"] == 0
    assert any(v != 0 for v in res["cross"].values())                   # they cancel as a sum, not one by one
    free = set().union(*[sp.sympify(v).free_symbols for v in res["terms"].values()])
    assert not free
    if "second order cross" in res:
        assert res["second order cross"] == 0


@pytest.mark.parametrize("Z", [1, 2])
def test_readings_on_1s_2p(Z):
    """Reading (b) gives D1(1s) + D1(2p) exactly; (a) adds Z^6/18 (1/9 of 1s's cusp term); no projection Z^6/2."""
    Zs = sp.Integer(Z)
    res = t.product_d1("1s", "2p", Z)
    assert res["D1 - exact"] == {"(a) total L = 0": Zs ** 6 / 18, "(b) l1 = 0": 0, "no projection": Zs ** 6 / 2}
    assert t.l0_fraction(True, 1) == sp.Rational(1, 9) and t.l0_fraction(False, 0) == 1
    assert t.l0_fraction(True, 0) == 0
    s2 = t.product_d1("1s", "2s", Z)                                    # an S state: (a) and (b) both drop the cusps
    assert s2["pdp"]["(a) total L = 0"] == 0 and s2["pdp"]["(b) l1 = 0"] == 0


def test_controls_break_the_cancellation():
    for drop in (("g2_r1m2",), ("lap1_r1m1_lap2",), ("dp",)):
        assert t.product_d1("1s", "2p", 2, drop=drop)["cross total"] != 0
