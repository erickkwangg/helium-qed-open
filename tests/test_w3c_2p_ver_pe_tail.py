"""W3c run 99: P_ver's 3Pe part of 2³P on rule HE-E1's k grid, and basis steps through W3c's tail estimator
(helium/checks/w3c/he_2p_ver_pe_tail.py; NOTES.md section 115). Estimates on finite bases; no integral over k for a
value, no value of E_L1, no QED number."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_2p_ver_pe_tail as t  # noqa: E402


def test_nodes():
    """The 16 stored nodes and G(12)'s 36 (he_el2.weights' strings), increasing; G(12)'s weights integrate 1 and k on
    [0, 1e4] (Gauss-Legendre in ln k is not exact for polynomials in k: 3.6e-19 and 6.9e-9 here)."""
    ks = t.nodes_all()
    assert len(ks) == 52 and set(t.vl.KS) <= set(ks) and set(t.g12()) <= set(ks)
    with mp.workdps(50):
        v = [mp.mpf(k) for k in ks]
        assert all(a < b for a, b in zip(v, v[1:]))
        W = t.g12()
        assert abs(mp.fsum(w for _, w in W.values()) - 10000) < mp.mpf("1e-15")
        assert abs(mp.fsum(w * mp.mpf(k) for k, (_, w) in W.items()) - mp.mpf(10) ** 8 / 2) < mp.mpf("1e-6")


def test_step_table_on_known_rows():
    """On Delta Y = k^-1.5 (E + G/sqrt k + H ln k/sqrt k + I/k) the EGHI fit is exact, so the tail is its closed form,
    and the trapezoid integrates Delta Y = k exactly (G(12) to 1e-6)."""
    mp.mp.dps = 40
    E, G, H, I = mp.mpf(3), mp.mpf(-2), mp.mpf("0.5"), mp.mpf(7)

    def f(k):
        k = mp.mpf(k)
        return k ** mp.mpf("-1.5") * (E + G / mp.sqrt(k) + H * mp.log(k) / mp.sqrt(k) + I / k) if k > 0 else mp.mpf(0)
    dy = {k: f(k) for k in t.nodes_all()}
    out = t.step_table(dy, mp.mpf(1), True, forms=("EGHI",), windows=((300, 10000),))
    K = mp.mpf(10000)
    exact = mp.quad(lambda k: k ** mp.mpf("-1.5") * (E + G / mp.sqrt(k) + H * mp.log(k) / mp.sqrt(k) + I / k),
                    [K, 10 * K, mp.inf])
    assert abs(out[("g12", (300, 10000), "EGHI")] - exact) < mp.mpf("1e-18")
    assert abs(out[("proxy", (300, 10000), "EGHI")] - exact) < mp.mpf("1e-18")
    lin = t.step_table({k: mp.mpf(k) for k in t.nodes_all()}, mp.mpf(1), True, forms=("EGHI",),
                       windows=((300, 10000),))
    assert lin["trap16"] == mp.mpf(10) ** 8 / 2 and lin["above"] == (mp.mpf(10) ** 10 - mp.mpf(10) ** 8) / 2
    assert abs(lin["g12"] - mp.mpf(10) ** 8 / 2) < mp.mpf("1e-6")


def test_stored_omega4_bottom_steps():
    """Section 115's first table: every stored bottom-kind step of P_ver's 3Pe part at omega 4 moves the rows on
    [1e4, 1e5] 24 to 25.1 times more than below 1e4, Delta Y grows as k^0.40 to 0.42 from 1e4 to 1e5, and K below 1e4
    is section 113's (1.21 to 1.27e6)."""
    mp.mp.dps = 40
    out = t.stored()
    bottom = [("4 r2x", "4 r2xa"), ("4 r2xa", "4 r2xq"), ("4 r2xa", "4 r2xa extra1"), ("4 r2x", "4 r2x extra1"),
              ("4 r2xa", "Pe 4 r2xa top:3/5,2"), ("4 r2xa", "Pe 4 r2xa set:5,3/5@4"),
              ("4 r2xa extra1", "Pe 4 r2xa extra1+set:5,3/5@4"), ("4 r2x", "4 halfx")]
    for s in bottom:
        d = out[s]
        ratio = d["above"] / d["trap16"]
        assert 24 < ratio < 25.1, (s, ratio)
        assert mp.mpf("0.40") < d["growth"] < mp.mpf("0.42"), (s, d["growth"])
        assert mp.mpf("1.21e6") < d["trap16"] / d["dg"] < mp.mpf("1.27e6"), s
    top = out[("4 r2xa", "4 r2xxa")]
    assert top["above"] < 0 < top["trap16"] and top["growth"] > mp.mpf("1.3")


def test_shape_against_model():
    """Section 115: per unit gap, helium's omega 4 bottom steps are 0.85 to 0.99 times the model's bottom piece at every
    stored node from k = 100 to 1e5."""
    for s, d in t.shape().items():
        q = [r for k, r in d["nodes"] if mp.mpf(k) >= 100]
        assert len(q) == 13 and all(mp.mpf("0.85") < r < mp.mpf("0.99") for r in q), (s, [mp.nstr(r, 4) for r in q])
        assert mp.mpf("0.87") < d["K ratio"] < mp.mpf("0.92"), s


def test_omega2_g12_records():
    """The stored G12 builds at omega 2 (section 115): the plain bases equal their stored 16-node records exactly (c_Pe
    and Y_Pe), and every step's total through W3c's tail estimator (G(12)'s P2 nodes, window (300, 1e4)) is 25 to 29
    (EFGHI), 7.5 to 8.1 (EGHI) and 14 to 15.6 (EFGH) times its part below 1e4, as on the model's r2x -> r2xa
    (28.0, 8.07, 15.5), computed here at the same nodes."""
    mp.mp.dps = 40
    chk = t.check_against_stored(2)
    assert len(chk) == 3 and all(dg == 0 and mx == 0 for dg, mx in chk.values())
    out = t.steps(2)
    assert len(out) == 6
    win = (300, 10000)
    bounds = {"EFGHI": (25, 29), "EGHI": (mp.mpf("7.5"), mp.mpf("8.1")), "EFGH": (14, mp.mpf("15.6"))}
    for s, d in out.items():
        for form, (lo, hi) in bounds.items():
            q = (d["g12"] + d[("g12", win, form)]) / d["g12"]
            assert lo < q < hi, (s, form, q)
    import hyd_ver_gap as hv
    ks = t.nodes_all()
    ys, gaps = {}, {}
    for nm in ("r2x", "r2xa"):
        R = hv.VRows(hv.basis(nm))
        ys[nm] = {k: mp.mpf(R.y(k).mid().str(40, radius=False)) if k != "0" else mp.mpf(0) for k in ks}
        gaps[nm] = mp.mpf(R.gap.mid().str(40, radius=False))
    m = t.step_table({k: ys["r2xa"][k] - ys["r2x"][k] for k in ks}, gaps["r2x"] - gaps["r2xa"], True,
                     windows=(win,))
    h = out[("r2x base", "r2xa base")]
    for form in t.FORMS:
        qm = (m["g12"] + m[("g12", win, form)]) / m["g12"]
        qh = (h["g12"] + h[("g12", win, form)]) / h["g12"]
        assert abs(qh / qm - 1) < mp.mpf("0.01"), (form, qm, qh)

def test_channel_steps_omega2():
    """Section 115: at omega 2 the set step 2 r2x -> r2x set:5,3/5@2 and the stored extra step 2 r2x -> 2 r2x extra1
    have the same K below 1e4 per Delta g in P_ver's ³Pᵉ and ³Dᵉ parts to 6 %, the same ratio of [1e4, 1e5] to below
    1e4 to 1 % and the same growth of Delta Y to 0.005."""
    out = t.channel_steps()
    assert len(out) == 4
    for b in ("set:5,3/5@2 G12", "2 r2x extra1"):
        pe = next(d for (x, y, L), d in out.items() if L == "Pe" and y.endswith(b))
        de = next(d for (x, y, L), d in out.items() if L == "De" and y.endswith(b))
        kp, kd = pe["trap16"] / pe["dg"], de["trap16"] / de["dg"]
        assert abs(kd / kp - 1) < mp.mpf("0.06"), (b, kp, kd)
        assert abs((de["above"] / de["trap16"]) / (pe["above"] / pe["trap16"]) - 1) < mp.mpf("0.01"), b
        assert abs(de["growth"] - pe["growth"]) < mp.mpf("0.005"), b

def test_omega4_three_set_build():
    """Section 115, after the first push: the omega 4 build on chan_for's ³Pᵉ basis plus set:5,3/5@4+set:5,2@4+
    set:5/4,2@4 (546 functions) has proj's c_Pe (run 97's route, S and b alone) to every stored digit, and against
    run 97's set:5,3/5@4 record moves I1 below 1e4 by +0.00109 (K 0.60e6 per Delta g 1.82e-9), with a flat Delta Y
    (growth k^0.057)."""
    import he_2p_ver_pe_v as vpv
    mp.mp.dps = 40
    r3 = json.load(open(t.OUT))["Pe 4 r2xa set:5,3/5@4+set:5,2@4+set:5/4,2@4 G12"]
    assert r3["sizes"]["Pe"] == 546 and r3["c_L"]["Pe"] == "0.70144234714608952286"
    r1 = json.load(open(vpv.OUT))["Pe 4 r2xa set:5,3/5@4"]
    dy, dg = t._dy(r1, r3)
    d = t.step_table(dy, dg, False)
    assert abs(dg - mp.mpf("1.8229e-9")) < mp.mpf("1e-13")
    assert mp.mpf("0.00108") < d["trap16"] < mp.mpf("0.00110")
    assert mp.mpf("0.05") < d["growth"] < mp.mpf("0.07")

@pytest.mark.slow
def test_small_de_build(monkeypatch):
    """At omega 1 on a one-kappa ladder (10): build_de with set:5,3/5@1 stores its own record in its own file, undoes
    the swap, keeps Phi, adds the set's ³Dᵉ functions, does not lower c_De (a projection's norm), and proj_de gives the
    builds' c_De; the plain ³Dᵉ part (he_2p_ver_pe.rows_one) is OnlyDe([])'s."""
    import tempfile
    import he_2p_channels as C
    import he_2p_pwf as pw
    import he_2p_ver_pe as vpe
    import he_2p_ver_pe_v as vpv
    tmp = tempfile.mkdtemp()
    monkeypatch.setitem(pw.LADDERS, "w3c99", ("10",))
    monkeypatch.setattr(t, "OUT", os.path.join(tmp, "tail.json"))
    ks = ("0", "1", "10", "100", "1000", "10000")
    p0 = vpe.rows_one(1, "w3c99", 1, "De", ks)
    r0 = t.build_de("w3c99", 1, 1, "base", ks=ks)
    r1 = t.build_de("w3c99", 1, 1, "set:5,3/5@1", ks=ks)
    assert C.chan_for is vpv.ORIGINAL
    assert list(json.load(open(t.OUT))) == ["De 1 w3c99 base", "De 1 w3c99 set:5,3/5@1"]
    n_set = len(C.channel_basis("De", 1, [vpv._pair("5,3/5")]))
    assert n_set > 0 and r1["sizes"]["De"] == p0["sizes"]["De"] + n_set and r0["sizes"] == p0["sizes"]
    mp.mp.dps = 30
    assert r0["c_L"] == p0["c_L"] and [e["De"] for e in r0["rows"]] == [e["De"] for e in p0["rows"]]
    assert r1["E"] == p0["E"] and r1["<P^2>"] == p0["<P^2>"] and r1["chan"] == "De"
    assert mp.mpf(r1["c_L"]["De"]) >= mp.mpf(p0["c_L"]["De"])
    pr = t.proj_de("w3c99", 1, ["base", "set:5,3/5@1"])
    for name, r in (("base", r0), ("set:5,3/5@1", r1)):
        assert pr[name][0] == r["sizes"]["De"] and abs(pr[name][1] - mp.mpf(r["c_L"]["De"])) < mp.mpf("1e-18")
