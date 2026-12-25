"""W3c run 68: rule HE2P-E3 (helium/checks/w3c/he_el3p.py, NOTES.md section 81) and its row driver (he_el3p_rows.py),
tested on synthetic and one-electron rows only. When these tests were written no row of the rule's bases on its grid
existed and no integral of 2³P rows over k had been formed; nothing here forms one."""
import json
import os
import sys

import mpmath as mp
import pytest

HERE = os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c")
sys.path.insert(0, HERE)

import he_el3p as R  # noqa: E402


@pytest.fixture(autouse=True)
def _dps():
    old = mp.mp.dps
    mp.mp.dps = 40
    yield
    mp.mp.dps = old


def test_grid_and_flagged_nodes():
    G = R.grid()
    assert len(G) == 36 and [sum(1 for g in G if g[0] == p) for p in ("P0", "P1", "P2")] == [12, 12, 12]
    for p, a, b in R.PANELS:
        ks = [mp.mpf(g[2]) for g in G if g[0] == p]
        assert a < min(ks) and max(ks) < b
    # the weights integrate a constant and 1/k exactly enough
    assert abs(sum(g[3] for g in G) - R.K) < mp.mpf("1e-15") * R.K
    p2 = [mp.mpf(g[2]) for g in G if g[0] == "P2"]
    assert sum(1 for k in p2 if R.WINDOW[0] <= k <= R.WINDOW[1]) == 8
    assert sum(1 for k in p2 if R.WINDOW_A[0] <= k <= R.WINDOW_A[1]) == 7
    assert sum(1 for k in p2 if R.WINDOW_B[0] <= k <= R.WINDOW_B[1]) == 7
    a, e = R.flagged()
    assert [round(float(mp.mpf(k)), 3) for _, _, k in a] == [0.126, 7.495, 749.491]
    assert len(e) == 1 and e[0][:2] == ("P2", 0) and abs(mp.mpf(e[0][2]) - mp.mpf("9584.31")) < mp.mpf("0.01")
    # the trial rows of runs 60 to 67 were all at integer k: no node of the rule's grid is one
    assert all(mp.mpf(g[2]) != mp.nint(mp.mpf(g[2])) for g in G)


def test_pole_closed_form_against_exact():
    for A, k0, est, exact in R.pole_test():
        assert abs(est - exact) <= mp.mpf("1e-7") * abs(exact) + mp.mpf("1e-30")
    # the realistic 2³S pole: much better than the rule needs
    A, k0, est, exact = R.pole_test()[0]
    assert abs(est - exact) < mp.mpf("1e-9")


def _zero():
    return {k: mp.mpf(0) for k in ("A3", "B3", "C3", "D3")}


def test_constant_offset_removed_except_on_p0():
    d = mp.mpf("1.5e-3")
    rows = {g[2]: (d, d) for g in R.grid()}
    r = R.estimate(rows, _zero())
    # the panel weights integrate a constant to about 1e-18 relative (section 76 item 6)
    assert abs(r["d0"] - d) < mp.mpf("1e-30") and abs(r["I3"] - d) < mp.mpf("1e-18") * d * R.K
    assert abs(r["I3_a"] - d) < mp.mpf("1e-18") * d * R.K and abs(r["I3_b"] - d) < mp.mpf("1e-18") * d * R.K


def test_estimator_is_linear():
    G = R.grid()
    f1 = {g[2]: (1 / (mp.mpf(g[2]) + 2) ** 2, 1 / (mp.mpf(g[2]) + 3) ** 2) for g in G}
    f2 = {g[2]: (mp.mpf(g[2]) / (mp.mpf(g[2]) + 6), mp.mpf(g[2]) / (mp.mpf(g[2]) + 7)) for g in G}
    s = {k: (f1[k][0] + 3 * f2[k][0], f1[k][1] + 3 * f2[k][1]) for k in f1}
    c = {"A3": mp.mpf(-47), "B3": mp.mpf(358), "C3": mp.mpf(-506), "D3": mp.mpf(1121)}
    r1, r2, rs = R.estimate(f1, c, [(mp.mpf("1e-4"), mp.mpf("0.042"))]), R.estimate(f2, _zero()), R.estimate(
        s, c, [(mp.mpf("1e-4"), mp.mpf("0.042"))])
    for key in ("I3", "I3_a", "I3_b", "T", "d0"):
        assert abs(rs[key] - r1[key] - 3 * r2[key]) < mp.mpf("1e-20") * (1 + abs(rs[key]))


def test_cal_eg_fixed_value():
    assert abs(R.cal_eg() - mp.mpf(R.CAL_EG)) < mp.mpf("1e-4")
    # rule HE-E3's `hep`: an offset 5e-4 k/(k + 6) moved its error from +0.012 to -0.0165
    assert abs(mp.mpf("0.0120451") + mp.mpf("5e-4") * R.cal_eg() - mp.mpf("-0.0164662")) < mp.mpf("1e-6")


@pytest.mark.slow
def test_cal_e0_fixed_value():
    e0 = R.cal_e0(show=False)
    assert abs(e0["1s"][0] - mp.mpf("0.0120451")) < mp.mpf("1e-6")       # section 79 item 3: +0.012 0
    assert abs(e0["2p"][0] - mp.mpf("0.0002517")) < mp.mpf("1e-7")       # section 79 item 3: +2.5e-4
    assert abs(e0["1s+2p"][0] - mp.mpf(R.CAL_E0)) < mp.mpf("1e-6")
    assert abs(e0["1s"][1] - mp.mpf("-81.188124")) < mp.mpf("1e-5")


def _synthetic_sets(tmp_path, scale):
    """Five synthetic set files in the format of he_el3p_rows.merge: rows c/(k + 2)^2 + d k/(k + 6) and two poles."""
    G = R.grid()
    a, e = R.flagged()
    fa, fe = {g[2] for g in a}, {g[2] for g in e}
    for n, s in enumerate(R.SETS):
        c, d = mp.mpf(1 + n) * scale, mp.mpf("1e-3") * (1 - n / 10)
        poles = {"Po": (mp.mpf("1e-15"), mp.mpf("1e-6")), "S": (mp.mpf("2e-4"), mp.mpf("0.04207"))}
        rows = []
        for p, i, ks, _ in G:
            k = mp.mpf(ks)
            sm = c / (k + 2) ** 2 + d * k / (k + 6)
            full = sm - sum(k * A / (k0 - k) for A, k0 in poles.values())
            r = {"panel": p, "i": i, "k": ks, "kR": mp.nstr(full, 45), "kS": mp.nstr(sm, 45), "est": "1e-40"}
            if ks in fa:
                r["(a)"] = "1e-60"
            if ks in fe:
                r["(e)"] = "1e-60"
            rows.append(r)
        out = {"set": s, "poles": {L: {"A": mp.nstr(A, 30), "k": mp.nstr(k0, 30)} for L, (A, k0) in poles.items()},
               "Q_N(0)": "2.0798", "rows": rows}
        json.dump(out, open(tmp_path / f"{s}.json", "w"))


def test_combination_and_guards_on_synthetic_sets(tmp_path, monkeypatch):
    _synthetic_sets(tmp_path, mp.mpf(1))
    monkeypatch.setattr(R, "ROWS", str(tmp_path))
    monkeypatch.setattr(R, "constants", lambda omega, which="rule": _zero())
    value, u, g = R.helium()
    assert all(g.values())
    res = {s: R.estimate(*R.load(s)[:1], _zero(), R.load(s)[1]) for s in R.SETS}
    I = {s: res[s]["I3"] for s in res}
    assert abs(value - (I["half_w6"] + I["r2_w7"] - I["r2_w6"])) < mp.mpf("1e-25")
    assert abs(u["u_dens"] - 2 * abs(I["half_w6"] - I["r2_w6"])) < mp.mpf("1e-25")
    assert abs(u["u_reach"] - 2 * abs(I["ext_w5"] - I["r2_w5"])) < mp.mpf("1e-25")
    assert abs(u["u_onset"] - 300 * abs(res["half_w6"]["d0"])) < mp.mpf("1e-25")
    d0 = res["half_w6"]["d0"]
    assert abs(u["u_cal"] - 2 * max(abs(mp.mpf(R.CAL_E0)), abs(mp.mpf(R.CAL_E0) + d0 * mp.mpf(R.CAL_EG)))) < 1e-25
    assert u["u_quad"] == mp.mpf(R.U_QUAD)
    # u_omega's two branches
    assert R.u_omega(mp.mpf(-2), mp.mpf("0.9")) == (mp.mpf("1.8"), True)
    assert R.u_omega(mp.mpf(-2), mp.mpf("1.5")) == (mp.mpf("3.5"), False)
    # a failed guard is reported: a k = 0 plateau that moves by more than 1e-3
    d = json.load(open(tmp_path / "r2_w7.json"))
    d["Q_N(0)"] = "2.0820"
    json.dump(d, open(tmp_path / "r2_w7.json", "w"))
    assert R.helium()[2]["g1"] is False


@pytest.mark.slow
def test_row_driver_smoke_on_a_small_basis(tmp_path, monkeypatch):
    """he_el3p_rows on omega 2 with rungs 5 and 40 (t_w2: a smoke test, never a basis of the rule), into tmp_path:
    both groups, merged; full minus smooth is the two poles' term at every node; the guards are tiny."""
    import he_el3p_rows as RR
    monkeypatch.setattr(RR, "OUT", str(tmp_path))
    for g in ("odd", "even"):
        RR.main("t_w2", g, 1)
    m = RR.merge("t_w2")
    assert [r["k"] for r in m["rows"]] == [g[2] for g in R.grid()]
    (Ap, kp), (As, ks) = [(mp.mpf(m["poles"][L]["A"]), mp.mpf(m["poles"][L]["k"])) for L in ("Po", "S")]
    for r in m["rows"]:
        k = mp.mpf(r["k"])
        pole = -k * Ap / (kp - k) - k * As / (ks - k)
        assert abs(mp.mpf(r["kR"]) - mp.mpf(r["kS"]) - pole) < mp.mpf("1e-30")
        assert float(r["est"]) < 1e-25
    assert sum(1 for r in m["rows"] if "(a)" in r) == 3 and sum(1 for r in m["rows"] if "(e)" in r) == 1
    assert all(float(r[key]) < 1e-25 for r in m["rows"] for key in ("(a)", "(e)") if key in r)
    assert 0.0420 < float(ks) < 0.0422 and abs(float(kp)) < 1e-3


def test_stored_row_files_cover_the_grid_and_pass_their_guards():
    """Every merged set file in he_el3p_rows/ (r2_w5 since run 68) covers the rule's grid once, with its per-set guards
    (g4's indicator, (a) and (e), and g5's pole positions) inside the rule's limits. No integral is formed."""
    names = [s for s in R.SETS if os.path.exists(os.path.join(R.ROWS, f"{s}.json"))]
    assert "r2_w5" in names
    for s in names:
        rows, poles, d = R.load(s)
        assert set(rows) == {g[2] for g in R.grid()} and len(d["rows"]) == 36
        assert all(mp.mpf(r["est"]) < mp.mpf(R.GUARD_EST) for r in d["rows"])
        a = [mp.mpf(r["(a)"]) for r in d["rows"] if "(a)" in r]
        e = [mp.mpf(r["(e)"]) for r in d["rows"] if "(e)" in r]
        assert len(a) == 3 and len(e) == 1 and max(abs(x) for x in a + e) < mp.mpf(R.GUARD_A)
        (Ap, kp), (As, ks) = poles
        assert abs(kp) < mp.mpf("1e-4") and mp.mpf("0.0420") < ks < mp.mpf("0.0421")
        for p in d["parts"]:
            assert p.startswith(f"he_el3p_rows.py {s} ")
