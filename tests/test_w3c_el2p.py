"""W3c run 45: rule HE2P-E2's estimator and row jobs (helium/checks/w3c/he_el2p.py, he_el2p_rows.py; NOTES.md sections 58
and 59), and run 45's tail calibration (he_2p_tail_calib.py). He⁺ only (exact rows on L96), with and without a synthetic
pole; no helium 2³P row is computed here. The He⁺ test builds 36 exact rows (about a minute), so it is marked slow."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
W3C = os.path.join(HERE, "..", "helium", "checks", "w3c")
sys.path.insert(0, W3C)

import he_el2p  # noqa: E402


@pytest.fixture(autouse=True)
def _precision():
    dps = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = dps


def test_grid():
    """36 nodes, 12 per panel, inside each panel; the weights integrate 1/(1 + k)^2 over [0, 1e3] to 1e-9."""
    G = he_el2p.grid()
    assert len(G) == 36
    for name, a, b in he_el2p.PANELS:
        ks = [mp.mpf(g[2]) for g in G if g[0] == name]
        assert len(ks) == 12 and all(a < k < b for k in ks)
    s = sum(w / (1 + mp.mpf(ks)) ** 2 for _, _, ks, w in G)
    assert abs(s - (1 - mp.mpf(1) / 1001)) < 1e-9
    assert G == he_el2p.grid()                         # the same strings every time


def test_fit_exact():
    """The EGHI fit recovers exact EGHI data on the P2 nodes, and T is its integral beyond K."""
    E, G_, H, I = mp.mpf(120), mp.mpf(300), mp.mpf(-20), mp.mpf(500)
    pts = [(mp.mpf(g[2]), None) for g in he_el2p.grid() if g[0] == "P2"]
    pts = [(k, E + (G_ + H * mp.log(k)) / mp.sqrt(k) + I / k) for k, _ in pts]
    (e, g, h, i), T, rms = he_el2p.fit_tail(pts)
    assert abs(e - E) < 1e-20 and abs(i - I) < 1e-16 and rms < 1e-20
    K = mp.mpf(he_el2p.K)
    ref = mp.quad(lambda k: (E + (G_ + H * mp.log(k)) / mp.sqrt(k) + I / k) / k ** 1.5, [K, 10 * K, mp.inf])
    assert abs(T - ref) < 1e-15                        # mpmath's quadrature to infinity is good to about 1e-20


@pytest.mark.slow
def test_hep_and_pole():
    """He⁺: the estimator with K = 1e3 lies within its own u_tail of rule H-E2's I2 (0.035 high, the fitted tail's bias);
    with a synthetic pole k a/(k0 - k), the estimate moves by a k0 ln k0, the principal value's exact answer."""
    r1, r2, shift, exact = he_el2p.hep_test()
    assert abs(r1["I2"] - he_el2p.HEP_I2) < he_el2p.u_tail(r1)
    assert 0.02 < r1["I2"] - he_el2p.HEP_I2 < 0.05
    assert abs(shift - exact) < 1e-9


def test_constants_match_json():
    js = json.load(open(os.path.join(W3C, "he_2p_own_d_shared.json")))
    for om in (5, 6, 7):
        c = he_el2p.constants(om)
        for key, name in (("A", "A2"), ("B", "B"), ("C", "C"), ("D", "D")):
            assert c[key] == mp.mpf(js[str(om)][name])


def test_row_jobs():
    """he_el2p_rows.jobs: 36 nodes; guard (a) at the 7th node of each panel, (e) only at the top node of P2."""
    pytest.importorskip("flint")
    import he_el2p_rows as R
    js = R.jobs()
    assert len(js) == 36
    assert [(p, i) for p, i, _, f in js if "a" in f] == [("P0", 6), ("P1", 6), ("P2", 6)]
    assert [(p, i) for p, i, _, f in js if "e" in f] == [("P2", 11)]
    assert set(R.LADDERS) == {"r2", "half", "t"}


def test_combine_and_guards():
    """Rule HE2P-E2's value and u from four estimates (made-up numbers), and the guard table of a stored rows dict."""
    def est(I2, T=mp.mpf(10), Ta=mp.mpf("10.1"), Tb=mp.mpf("9.95")):
        return {"I2": mp.mpf(I2), "T": T, "T_a": Ta, "T_b": Tb}
    res = {"r2_w5": est(100), "r2_w6": est(101), "r2_w7": est("100.6"), "half_w6": est("101.2")}
    I2, u, geometric, D6, D7 = he_el2p.combine(res)
    assert I2 == mp.mpf("101.2") + mp.mpf("100.6") - 101
    assert geometric and u["omega"] == 2 * abs(D7) and abs(D7 + mp.mpf("0.4")) < 1e-30
    assert abs(u["density"] - mp.mpf("0.4")) < 1e-30
    assert abs(u["tail"] - (mp.mpf("0.1") + mp.mpf("0.2"))) < 1e-30
    res["r2_w7"] = est("101.8")                              # |D7| = 0.8 > |D6|/2: not geometric
    I2, u, geometric, D6, D7 = he_el2p.combine(res)
    assert not geometric and abs(u["omega"] - mp.mpf("1.8")) < 1e-30
    d = {"(c) solve": "-2.2e-5", "(b)": "3.8e-62", "(c) mixed": "-9.9e-37",
         "rows": [{"(a)": "-2.2e-61"}, {"(a)": "1e-70"}, {"(e)": "1e-90"}, {}]}
    g = he_el2p.guards(d)
    assert all(v < lim for v, lim in g.values())
    d["rows"] = d["rows"][:2]                                # guard (e) missing: it fails
    assert not g["(e)"][0] < g["(e)"][1] or not he_el2p.guards(d)["(e)"][0] < he_el2p.GUARD_LIMITS["(e)"]
