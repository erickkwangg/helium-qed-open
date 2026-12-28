"""W3c run 81: the ln k / k^2 coefficient of P_pwf's parts for 2³P, refitted on run 80's and run 78's stored rows
(helium/checks/w3c/he_2p_lnk_refit.py; NOTES.md section 97). Fast: fits of stored rows only (about 2 s)."""
import os
import sys

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "helium", "checks", "w3c"))

import he_2p_lnk_refit as rf  # noqa: E402


def test_fit_recovers_an_exact_form():
    """The least-squares helper returns the coefficients of rows made exactly from its own terms (fixed ones too)."""
    mp.mp.dps = 30
    true = {"k": mp.mpf("2e-4"), "sqrt k": mp.mpf("89.5"), "ln k": mp.mpf("-63.25"), "1": mp.mpf("-11.5"),
            "1/sqrt k": mp.mpf("40"), "ln k/sqrt k": mp.mpf("-7"), "1/k": mp.mpf("300")}
    pts = [(mp.mpf(k), sum(v * rf.TERMS[t](mp.mpf(k)) for t, v in true.items()))
           for k in ("100", "200", "300", "500", "1000", "2000", "3000", "5000", "10000", "20000")]
    names = ["k", "ln k", "1", "1/sqrt k", "ln k/sqrt k", "1/k"]
    co, res = rf.fit(pts, names, {"sqrt k": true["sqrt k"]})
    assert res < mp.mpf("1e-20")
    for t in names:
        assert abs(co[t] - true[t]) < mp.mpf("1e-18") * max(1, abs(true[t]))


def test_constants():
    c1, b1 = rf.constants()
    assert abs(c1 - mp.mpf("63.28335")) < mp.mpf("1e-5")
    assert abs(b1 - mp.mpf("44.748086")) < mp.mpf("1e-6")


def test_r2x_split():
    """On r2x at omega 4: with b at its one-electron value and a 1/k term in W, the delta psi part reads 2 C1 to 2 %,
    and that form fits 4 times better or more than run 80's b-fixed form without 1/k; the Q part with b = 2 B1 reads
    -0.98 C1 to 1 %; run 80's own form gives its 2.07 to 2.28 C1 for the delta psi part (the excess this run explains)."""
    tab = rf.table("Q rows 4 r2x")
    for lo, hi in rf.WINDOWS:
        b1 = tab[("B", "b fixed, + 1/k", lo, hi)]
        b0 = tab[("B", "b fixed (one electron's)", lo, hi)]
        assert abs(b1["c/C1"] - 2) < mp.mpf("0.035")
        assert b1["res"] * 4 < b0["res"]
        q = tab[("Q", "b fixed (one electron's)", lo, hi)]
        assert abs(q["c/C1"] + mp.mpf("0.982")) < mp.mpf("0.01")
        r80 = tab[("B", "run 80's: a, b, c, d, e, f free", lo, hi)]
        assert mp.mpf("2.07") < r80["c/C1"] < mp.mpf("2.28")


def test_dpsi_rows_all_omega():
    """Run 78's stored delta psi rows (omega 4 to 6, r2 and half, four delta psi each): with the 1/k terms the delta psi
    part reads 2 C1 to 2 % on every window (1.978 to 2.032), and without them (run 80's lnk form) 2.01 to 2.12 C1."""
    tab = rf.dpsi_table()
    assert len(tab) == 4 * 4 * 3 * len(rf.WINDOWS)
    for (name, key, label, lo, hi), v in tab.items():
        if label.startswith("b = 0, +"):
            assert abs(v["c/C1"] - 2) < mp.mpf("0.04"), (name, key, label, lo, hi)
        else:
            assert mp.mpf("2.01") < v["c/C1"] < mp.mpf("2.12"), (name, key, label, lo, hi)


def test_dpsi_offset_r2_half():
    """The delta psi part's rows on r2 and `half` (omega 4) differ by their gap difference from k ~ 10^2 on (ratios 0.94
    to 1.36 from 10^2 to 10^5), and the difference integrates over [0, 10^4] to the gap difference times 10^4 to 1 %."""
    v = rf.offsets()["dpsi r2 - half (B0)"]
    g = v["gap difference"]
    assert abs(v["integral"] / (g * 10000) - 1) < mp.mpf("0.01")
    for k, y in v["points"]:
        if k >= 100:
            assert mp.mpf("0.93") < y / g < mp.mpf("1.37")


def test_ver_channels_r2x():
    """P_ver's ³S and ³Pᵉ parts on r2x at omega 4 (he_2p_ver_lnk_rows.json): the 2³S pole coefficients equal run 73's
    on r4 (section 87) to 10^-6 relative; the ³S part's B term is 1/9 of -B1 to 1.2 % (b free) and its ln k term about
    zero, |c| < 0.005 C1 on every window with b fixed and a k^2 term; ³Pᵉ's |c| < 0.03 C1 on (100, 10^4) alone."""
    import json
    import he_2p_ver_lnk as vl
    r = json.load(open(vl.OUT))["4 r2x"]
    assert abs(mp.mpf(r["alpha W_S/N"]) / mp.mpf("-4.458586e-2") - 1) < mp.mpf("1e-6")
    assert abs(mp.mpf(r["beta W_S/N"]) / mp.mpf("-2.237853e-3") - 1) < mp.mpf("1e-6")
    f = vl.fits(r)
    for lo, hi in rf.WINDOWS:
        assert abs(f[("S", "a, b, c, d, e, f free", lo, hi)]["b/B1"] * 9 + 1) < mp.mpf("0.012")
        assert abs(f[("S", "+ k^2, b fixed", lo, hi)]["c/C1"]) < mp.mpf("0.005")
    for label in ("+ k^2, b fixed", "+ k^2, b fixed, + 1/k", "+ k^2"):
        assert abs(f[("Pe", label, 100, 10000)]["c/C1"]) < mp.mpf("0.03")
    # after the second push: on r2xx (top 655 360) every fit's c is r2x's to 0.7 % or 1e-3 C1
    fx = vl.fits(json.load(open(vl.OUT))["4 r2xx"])
    for key, v in f.items():
        if key[0] not in ("S", "Pe"):   # W3c run 141: task W3c3's ³Dᵉ entry on r2x (DGX Spark); r2xx has none
            continue
        assert abs(fx[key]["c/C1"] - v["c/C1"]) < mp.mpf("1e-3") + mp.mpf("0.007") * abs(v["c/C1"]), key


def test_gap_d4():
    """A channel ladder of exactly delta psi's steep exponents (d4) cuts the delta psi part's gap only 1.5-fold
    against r4 and r4x (3.1e-3; section 84), so the exponents' match is not the cause (he_2p_pwf_gap_rows.json)."""
    import json
    import he_2p_pwf_gap as pg
    g = pg.gaps(json.load(open(pg.OUT))["4 d4"])
    assert mp.mpf("1.9e-3") < g["B"] < mp.mpf("2.1e-3")
    assert mp.mpf("1.4") < mp.mpf("3.1e-3") / g["B"] < mp.mpf("1.7")


def test_q_top_step():
    """The Q part's rows below 10^4 move about 22 times less from r2x to r2xx (top 40 960 to 655 360) than from r2 to
    r2x (top 2 560 to 40 960), at every k; the delta psi gap does not depend on the top (he_2p_pwf_gap_rows.json)."""
    import json
    import he_2p_pwf_gap as pg
    o = rf.offsets()
    a, b = o["Q r2 - r2x"], o["Q r2x - r2xx"]
    assert mp.mpf("20") < a["integral"] / b["integral"] < mp.mpf("24")
    bk = dict(b["points"])
    for k, y in a["points"]:
        if k >= 10:
            assert mp.mpf("21") < y / bk[k] < mp.mpf("23")
    g = pg.gaps(json.load(open(pg.OUT))["4 r2xx"])
    assert abs(g["B"] / mp.mpf("2.0616e-4") - 1) < mp.mpf("0.005")


def test_onset_five_ladders():
    """After the first push: the delta psi part's rows on five channel ladders against `half` at omega 4 integrate over
    [0, 10^4] to their gap difference times 10^4 within 11 % (0.90 to 1.10), and reach 0.97 to 1.07 of it at k = 10^4."""
    out = rf.onset_pairs()
    assert set(out) == {"r2", "r2x", "r4x", "r2xx", "d4"}
    for name, v in out.items():
        g = v["gap difference"]
        assert mp.mpf("0.89") < v["integral"] / (g * 10000) < mp.mpf("1.11"), name
        y = dict(v["points"])[mp.mpf(10000)]
        assert mp.mpf("0.96") < y / g < mp.mpf("1.08"), name
